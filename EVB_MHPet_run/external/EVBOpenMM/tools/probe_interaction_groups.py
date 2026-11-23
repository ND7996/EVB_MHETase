"""Quick probe: would addInteractionGroup on the per-state CustomNonbondedForces
shrink work proportionally to active-atom count?

Per-state forces use ``(1 - (1-active1)*(1-active2))`` as a mask. That makes
the result zero for inactive-inactive pairs, but the GPU still evaluates the
expression. addInteractionGroup({active}, {all}) would skip those pairs at
the neighbor-list level.

This script patches the system after build, adds interaction groups to every
per-state CustomNonbondedForce, and re-runs the same benchmark.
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


def find_active_indices(force: openmm.CustomNonbondedForce):
    """Locate the 'active' per-particle parameter and return atoms with active=1."""
    n_params = force.getNumPerParticleParameters()
    names = [force.getPerParticleParameterName(i) for i in range(n_params)]
    if "active" not in names:
        return None
    j = names.index("active")
    out = []
    for i in range(force.getNumParticles()):
        params = force.getParticleParameters(i)
        if float(params[j]) > 0.5:
            out.append(i)
    return out


def patch_with_interaction_groups(system: openmm.System) -> int:
    """Add interaction groups on every per-state CustomNonbondedForce (those
    that have an 'active' per-particle parameter). Returns count patched."""
    patched = 0
    for f in system.getForces():
        if not isinstance(f, openmm.CustomNonbondedForce):
            continue
        active = find_active_indices(f)
        if active is None or not active:
            continue
        all_idx = set(range(f.getNumParticles()))
        active_set = set(active)
        f.addInteractionGroup(active_set, all_idx)
        patched += 1
    return patched


def make_sim(evb, system, platform_name="CUDA"):
    topology = evb._modellers[evb._evb_system_source_state].topology
    integrator = openmm.LangevinMiddleIntegrator(
        300.0 * unit.kelvin,
        5.0 / unit.picosecond,
        0.5 * unit.femtosecond,
    )
    platform = openmm.Platform.getPlatformByName(platform_name)
    sim = app.Simulation(topology, system, integrator, platform)
    sim.context.setPositions(evb.evb_initial_positions)
    evb.set_state_lambdas(sim, 0.5)
    sim.minimizeEnergy(maxIterations=200)
    evb.attach_scaas(sim, initialize=True)
    return sim


def bench(sim, n_steps=2000, warmup=300):
    sim.step(warmup)
    sim.context.getState(getEnergy=False)
    t0 = time.perf_counter()
    sim.step(n_steps)
    sim.context.getState(getEnergy=False)
    return (time.perf_counter() - t0) / n_steps


def main():
    # Baseline
    print("Baseline build…")
    evb = build()
    system_baseline = evb._evb_system_scaffold
    sim_b = make_sim(evb, system_baseline)
    t_baseline = bench(sim_b)
    print(f"  baseline:           {t_baseline*1e6:.1f} us/step")
    del sim_b

    # Energy validation BEFORE patching to compare
    sim_b2 = make_sim(evb, system_baseline)
    e_baseline = sim_b2.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
        unit.kilojoules_per_mole
    )
    del sim_b2

    # Rebuild fresh and patch
    print("Patched build…")
    evb2 = build()
    system_patched = evb2._evb_system_scaffold
    n_patched = patch_with_interaction_groups(system_patched)
    print(f"  patched {n_patched} per-state CustomNonbondedForces with addInteractionGroup")
    sim_p = make_sim(evb2, system_patched)
    e_patched = sim_p.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
        unit.kilojoules_per_mole
    )
    print(f"  baseline E (pre-min): {e_baseline:.4f} kJ/mol")
    print(f"  patched  E (pre-min): {e_patched:.4f} kJ/mol")
    print(f"  delta E:              {e_patched - e_baseline:.4e} kJ/mol")

    t_patched = bench(sim_p)
    print(f"  patched:            {t_patched*1e6:.1f} us/step")
    print(f"  speedup:            {t_baseline/t_patched:.2f}x")


if __name__ == "__main__":
    main()
