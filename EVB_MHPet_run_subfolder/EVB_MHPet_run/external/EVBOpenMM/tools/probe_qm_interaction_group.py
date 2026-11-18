"""Probe: addInteractionGroup({qm}, {all}) on the shared QM CustomNonbondedForce."""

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


def find_shared_qm_force(system):
    for f in system.getForces():
        if not isinstance(f, openmm.CustomNonbondedForce):
            continue
        if "1 - (1 - qm1)*(1 - qm2)" in f.getEnergyFunction():
            return f
    return None


def find_qm_indices(force):
    names = [force.getPerParticleParameterName(i) for i in range(force.getNumPerParticleParameters())]
    j = names.index("qm")
    out = set()
    for i in range(force.getNumParticles()):
        p = force.getParticleParameters(i)
        if float(p[j]) > 0.5:
            out.add(i)
    return out


def setup_sim(evb, system):
    topology = evb._modellers[evb._evb_system_source_state].topology
    integrator = openmm.LangevinMiddleIntegrator(
        300.0 * unit.kelvin, 5.0 / unit.picosecond, 0.5 * unit.femtosecond
    )
    integrator.setRandomNumberSeed(42)
    platform = openmm.Platform.getPlatformByName("CUDA")
    sim = app.Simulation(topology, system, integrator, platform)
    sim.context.setPositions(evb.evb_initial_positions)
    evb.set_state_lambdas(sim, 0.5)
    evb.attach_scaas(sim, initialize=True)
    return sim


def bench(sim, n=2000, warm=300):
    sim.step(warm)
    sim.context.getState(getEnergy=False)
    t0 = time.perf_counter()
    sim.step(n)
    sim.context.getState(getEnergy=False)
    return (time.perf_counter() - t0) / n


def main():
    print("=== Baseline (current main = Stage 1 applied) ===")
    evb = build()
    system = evb._evb_system_scaffold
    qm_force = find_shared_qm_force(system)
    if qm_force is None:
        print("  shared QM force not found")
        return
    qm = find_qm_indices(qm_force)
    print(f"  shared QM CustomNonbondedForce: {qm_force.getNumParticles()} particles, {len(qm)} QM")
    sim = setup_sim(evb, system)
    e0 = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    t0 = bench(sim)
    print(f"  E_total = {e0:.4f} kJ/mol")
    print(f"  step rate = {t0*1e6:.1f} us/step")
    del sim

    print("\n=== Patched: addInteractionGroup({qm}, {all}) on shared QM ===")
    evb2 = build()
    system2 = evb2._evb_system_scaffold
    qm_force2 = find_shared_qm_force(system2)
    all_idx = set(range(qm_force2.getNumParticles()))
    qm_force2.addInteractionGroup(qm, all_idx)
    sim2 = setup_sim(evb2, system2)
    e1 = sim2.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    t1 = bench(sim2)
    print(f"  E_total = {e1:.4f} kJ/mol")
    print(f"  E delta = {e1 - e0:.4e} kJ/mol")
    print(f"  step rate = {t1*1e6:.1f} us/step")
    print(f"  speedup = {t0/t1:.2f}x")


if __name__ == "__main__":
    main()
