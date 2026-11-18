"""Probe: unified mm/qm cutoff vs the current split defaults.

Sweeps single-point energy AND step rate against several unified cutoffs.
Energy is measured at IDENTICAL minimized positions so the only variable
is the cutoff. Step rate is measured after a short equilibration from
those positions on a fresh integrator per cutoff.

Reports:
  - per-state diabatic energy delta vs baseline (mm=10, qm=20) at fixed
    positions
  - step rate (us/step) at each cutoff
  - count of CustomNonbondedForce instances (always 6 today; unchanged
    by cutoff)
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


def build(mm_cutoff_nm: float, qm_cutoff_nm: float):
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
    # The mm/qm cutoffs are set by add_vdw_forces/add_reactive_softpair_vdw_forces
    # via the public solvate_states pipeline. EVBSystem.add_vdw_forces accepts
    # mm_cutoff_distance / qm_cutoff_distance; default solvate path uses defaults.
    # We override by re-driving add_vdw_forces after solvation? That's risky.
    # Cleanest: invoke add_vdw_forces with custom cutoffs ourselves.
    # But solvate_scaas_sphere_states + enable_scaas already invoke nonbonded
    # construction. Instead: tear down forces and rebuild with custom cutoffs.
    # Simpler: pass mm_cutoff_distance / qm_cutoff_distance to the build at
    # solvate time. Check EVBSystem signature.
    # In fact looking at the code add_vdw_forces is called inside solvate;
    # we can't easily inject cutoffs without reaching into internals.
    #
    # Workaround: build the system at default cutoffs, then mutate every
    # CustomNonbondedForce's cutoff distance AFTER the fact. OpenMM allows
    # setCutoffDistance() before Context creation.
    target_qm_nm = qm_cutoff_nm
    target_mm_nm = mm_cutoff_nm
    for f in evb._evb_system_scaffold.getForces():
        if not isinstance(f, openmm.CustomNonbondedForce):
            continue
        # Distinguish QM-channel vs MM-channel by the expression mask:
        # QM-channel forces include `1 - (1 - qm1)*(1 - qm2)` (at least one
        # atom is reactive); MM-channel forces include `(1 - qm1)*(1 - qm2)`
        # without the leading `1 -`. Cutoff cannot distinguish them once the
        # defaults coincide.
        expr = f.getEnergyFunction()
        if "1 - (1 - qm1)*(1 - qm2)" in expr:
            f.setCutoffDistance(target_qm_nm * unit.nanometer)
        else:
            f.setCutoffDistance(target_mm_nm * unit.nanometer)
    evb.enable_scaas(
        solvent_radius_angstrom=18.0,
        center=center,
        polarisation=True,
        charge_correction=True,
        pol_update_steps=100,
        backend="cpp",
    )
    return evb


def setup_sim(evb, positions=None):
    topology = evb._modellers[evb._evb_system_source_state].topology
    integrator = openmm.LangevinMiddleIntegrator(
        300.0 * unit.kelvin, 5.0 / unit.picosecond, 0.5 * unit.femtosecond
    )
    integrator.setRandomNumberSeed(11)
    platform = openmm.Platform.getPlatformByName("CUDA")
    sim = app.Simulation(topology, evb._evb_system_scaffold, integrator, platform)
    sim.context.setPositions(positions if positions is not None else evb.evb_initial_positions)
    evb.set_state_lambdas(sim, 0.5)
    evb.attach_scaas(sim, initialize=True)
    return sim


def sample_diabatic(sim, evb):
    return evb._sample_diabatic_state_energies_kj_mol(sim)


def bench(sim, n=1500, warm=400):
    sim.step(warm)
    sim.context.getState(getEnergy=False)
    times = []
    for _ in range(3):
        t0 = time.perf_counter()
        sim.step(n)
        sim.context.getState(getEnergy=False)
        times.append((time.perf_counter() - t0) / n)
    return min(times)


def count_nb_forces(system):
    return sum(1 for f in system.getForces() if isinstance(f, openmm.CustomNonbondedForce))


def main():
    print("=== Baseline (mm=10A, qm=20A) — minimise to get reference positions ===")
    evb_b = build(mm_cutoff_nm=1.0, qm_cutoff_nm=2.0)
    sim_b = setup_sim(evb_b)
    sim_b.minimizeEnergy(maxIterations=200)
    state = sim_b.context.getState(getPositions=True, getEnergy=True)
    ref_positions = state.getPositions(asNumpy=False)
    e_b_total = state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    e_b_diabatic = sample_diabatic(sim_b, evb_b)
    print(f"  E_total          = {e_b_total:.4f} kJ/mol")
    print(f"  E_diabatic       = {[f'{x:.4f}' for x in e_b_diabatic]} kJ/mol")
    print(f"  N_custom_nb      = {count_nb_forces(evb_b._evb_system_scaffold)}")
    print()
    del sim_b

    sweep = [
        ("mm=10  qm=20  (current default)", 1.0, 2.0),
        ("mm=20  qm=20  (unified at QM, physics-safe)", 2.0, 2.0),
        ("mm=12  qm=12  (unified, tight)",  1.2, 1.2),
        ("mm=15  qm=15  (unified, mid)",    1.5, 1.5),
        ("mm=18  qm=18  (unified, ~sphere)",1.8, 1.8),
        ("mm=10  qm=10  (unified at MM)",   1.0, 1.0),
    ]
    print(f"{'config':<40s} {'N_nb':>4s} {'ΔE_total':>11s} {'ΔE_state0':>11s} {'ΔE_state1':>11s} {'us/step':>9s}")
    for label, mm_nm, qm_nm in sweep:
        evb_x = build(mm_cutoff_nm=mm_nm, qm_cutoff_nm=qm_nm)
        sim_x = setup_sim(evb_x, positions=ref_positions)
        e_total = sim_x.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
        e_diab = sample_diabatic(sim_x, evb_x)
        n_nb = count_nb_forces(evb_x._evb_system_scaffold)
        # tiny equilibration before bench so we're not in a strained state
        t_step = bench(sim_x, n=1500, warm=300)
        d_tot = e_total - e_b_total
        d_d0 = e_diab[0] - e_b_diabatic[0]
        d_d1 = e_diab[1] - e_b_diabatic[1]
        print(f"{label:<40s} {n_nb:>4d} {d_tot:>11.4f} {d_d0:>11.4f} {d_d1:>11.4f} {t_step*1e6:>9.1f}")
        del sim_x


if __name__ == "__main__":
    main()
