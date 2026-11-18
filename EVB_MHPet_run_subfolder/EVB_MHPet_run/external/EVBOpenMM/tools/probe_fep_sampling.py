"""Probe: compare current setParameter+getEnergy FEP sampling vs
force-group-mask alternative.

For each of the two approaches, time `sample_diabatic_state_energies_kj_mol`
equivalents on the standing tutorial system. Print per-call time and any
energy differences.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import openmm
from openmm import app, unit

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

from evbopenmm import EVBSystem  # noqa: E402
from evbopenmm.models import MorseBondParameter  # noqa: E402
def lambda_param_name(state_name: str) -> str:
    return f"lambda_{state_name}"

TUTORIAL = REPO / "tutorials/scaas_mapping_fep/ch3cl_cl_evb_scaas_mapping_fep_walkthrough"
INP = TUTORIAL / "inputs"


def build():
    mapping = {
        ("reactant", "A", 1, "C1"): ("product", "B", 2, "C1"),
        ("reactant", "A", 1, "H1"): ("product", "B", 2, "H1"),
        ("reactant", "A", 1, "H2"): ("product", "B", 2, "H2"),
        ("reactant", "A", 1, "H3"): ("product", "B", 2, "H3"),
        ("reactant", "A", 1, "CL1"): ("product", "A", 1, "CL1"),
        ("reactant", "B", 2, "CL1"): ("product", "B", 2, "CL1"),
    }
    cache = TUTORIAL / "outputs/walkthrough_run/openff_cache"
    evb = EVBSystem(
        reactant=INP / "pdb/CH3Cl_Cl-.pdb",
        product=INP / "pdb/Cl-_CH3Cl.pdb",
        atom_mapping=mapping,
        ligand_sdf_files={"CCL": INP / "mol/CH3Cl.sdf", "CL": INP / "mol/Cl-.sdf"},
        ligand_charges={"CCL": 0.0, "CL": -1.0},
        parameterization_output=cache,
        reactive_morse_parameters=MorseBondParameter(
            r0_nm=0.178, de_kj_mol=330.0, alpha_per_nm=20.0
        ),
        verbose=False,
    )
    solvation = evb.solvate_scaas_sphere_states(
        solvent_radius_angstrom=18.0,
        reference_state="reactant",
        sphere_buffer_angstrom=2.0,
        neutralize=False,
        ionic_strength=None,
    )
    center = openmm.Vec3(*[float(x) for x in solvation["sphere_center_nm"]]) * unit.nanometer
    evb.enable_scaas(
        solvent_radius_angstrom=18.0,
        center=center,
        polarisation=True,
        charge_correction=True,
        pol_update_steps=100,
        backend="cpp",
    )
    return evb


def build_state_group_masks(evb):
    """For each diabatic state, build a bitmask of force groups that
    contribute to its diabatic energy (the state's per-state forces +
    all shared forces).

    Returns: (state_masks: dict[state_name -> mask_int], shared_mask: int).
    """
    defs = evb._force_group_definitions  # {group_id -> (state_name|None, term)}
    shared_mask = 0
    state_groups: dict[str, int] = {s: 0 for s in evb.state_names}
    for group_id, (state, term) in defs.items():
        bit = 1 << group_id
        if state is None:
            shared_mask |= bit
        else:
            state_groups[state] |= bit
    return state_groups, shared_mask


def snapshot(context, state_names):
    return {s: float(context.getParameter(lambda_param_name(s))) for s in state_names}


def restore(context, snap):
    for s, v in snap.items():
        context.setParameter(lambda_param_name(s), v)


def sample_via_setparam(simulation, state_names):
    context = simulation.context
    snap = snapshot(context, state_names)
    out = []
    try:
        for s_active in state_names:
            for s in state_names:
                context.setParameter(lambda_param_name(s), 1.0 if s == s_active else 0.0)
            out.append(
                context.getState(getEnergy=True)
                .getPotentialEnergy()
                .value_in_unit(unit.kilojoules_per_mole)
            )
    finally:
        restore(context, snap)
    return tuple(out)


def sample_via_groupmask(simulation, state_names, state_groups, shared_mask):
    """Set all lambdas to 1.0 once, then read per-state energies via group masks."""
    context = simulation.context
    snap = snapshot(context, state_names)
    out = []
    try:
        for s in state_names:
            context.setParameter(lambda_param_name(s), 1.0)
        for s in state_names:
            mask = shared_mask | state_groups[s]
            out.append(
                context.getState(getEnergy=True, groups=mask)
                .getPotentialEnergy()
                .value_in_unit(unit.kilojoules_per_mole)
            )
    finally:
        restore(context, snap)
    return tuple(out)


def main():
    evb = build()
    state_names = list(evb.state_names)
    topology = evb._modellers[evb._evb_system_source_state].topology
    integrator = openmm.LangevinMiddleIntegrator(
        300.0 * unit.kelvin, 5.0 / unit.picosecond, 0.5 * unit.femtosecond
    )
    integrator.setRandomNumberSeed(7)
    platform = openmm.Platform.getPlatformByName("CUDA")
    sim = app.Simulation(topology, evb._evb_system_scaffold, integrator, platform)
    sim.context.setPositions(evb.evb_initial_positions)
    evb.set_state_lambdas(sim, 0.5)
    sim.minimizeEnergy(maxIterations=200)
    evb.attach_scaas(sim, initialize=True)
    sim.step(300)  # warmup

    state_groups, shared_mask = build_state_group_masks(evb)
    print(f"State group masks:")
    print(f"  shared = 0x{shared_mask:x}  (bits: {bin(shared_mask)})")
    for s in state_names:
        print(f"  state {s} = 0x{state_groups[s]:x}  (bits: {bin(state_groups[s])})")
    print()

    # Single-call comparison for energy parity
    e_set = sample_via_setparam(sim, state_names)
    e_grp = sample_via_groupmask(sim, state_names, state_groups, shared_mask)
    print(f"Energy parity:")
    for s, a, b in zip(state_names, e_set, e_grp):
        print(f"  state {s}:  setparam={a:14.6f}  groupmask={b:14.6f}  delta={b-a:+.4e} kJ/mol")
    print()

    # Timing
    N = 200
    # Warm
    for _ in range(5):
        sample_via_setparam(sim, state_names)
        sample_via_groupmask(sim, state_names, state_groups, shared_mask)
    t0 = time.perf_counter()
    for _ in range(N):
        sample_via_setparam(sim, state_names)
    t_set = (time.perf_counter() - t0) / N
    t0 = time.perf_counter()
    for _ in range(N):
        sample_via_groupmask(sim, state_names, state_groups, shared_mask)
    t_grp = (time.perf_counter() - t0) / N
    print(f"Timing ({N} reps each):")
    print(f"  setparam   : {t_set*1e6:7.1f} us/call")
    print(f"  groupmask  : {t_grp*1e6:7.1f} us/call")
    print(f"  speedup    : {t_set/t_grp:.2f}x")


if __name__ == "__main__":
    main()
