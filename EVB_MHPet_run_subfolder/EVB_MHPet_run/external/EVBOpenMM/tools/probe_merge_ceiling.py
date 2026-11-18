"""Probe: how much could merging per-state vdW + electrostatics save?

Strips the per-state electrostatics CustomNonbondedForces entirely (sets
all per-particle params to zero so they contribute nothing) and measures
step rate. The delta vs baseline is the UPPER BOUND on what Stage 3 could
save by collapsing 8 per-state nonbonded forces into 4.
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


def is_per_state_electro(force):
    """Detect per-state electrostatics CustomNonbondedForce by per-particle
    parameter names = {charge, active, qm} and an expression containing
    'charge1*charge2'."""
    if not isinstance(force, openmm.CustomNonbondedForce):
        return False
    names = {force.getPerParticleParameterName(i) for i in range(force.getNumPerParticleParameters())}
    if names != {"charge", "active", "qm"}:
        return False
    return "charge1 * charge2" in force.getEnergyFunction()


def setup_sim(evb, system):
    topology = evb._modellers[evb._evb_system_source_state].topology
    integrator = openmm.LangevinMiddleIntegrator(
        300.0 * unit.kelvin, 5.0 / unit.picosecond, 0.5 * unit.femtosecond
    )
    integrator.setRandomNumberSeed(7)
    platform = openmm.Platform.getPlatformByName("CUDA")
    sim = app.Simulation(topology, system, integrator, platform)
    sim.context.setPositions(evb.evb_initial_positions)
    evb.set_state_lambdas(sim, 0.5)
    sim.minimizeEnergy(maxIterations=200)
    evb.attach_scaas(sim, initialize=True)
    return sim


def bench(sim, n=2000, warm=400):
    sim.step(warm)
    sim.context.getState(getEnergy=False)
    times = []
    for _ in range(3):
        t0 = time.perf_counter()
        sim.step(n)
        sim.context.getState(getEnergy=False)
        times.append((time.perf_counter() - t0) / n)
    return min(times)


def main():
    print("=== Baseline (all 10 CustomNonbondedForces) ===")
    evb = build()
    sys_b = evb._evb_system_scaffold
    n_electro = sum(1 for f in sys_b.getForces() if is_per_state_electro(f))
    print(f"  per-state electro forces detected: {n_electro}")
    sim_b = setup_sim(evb, sys_b)
    t_b = bench(sim_b)
    print(f"  step rate (best of 3): {t_b*1e6:.1f} us/step")
    del sim_b

    print("\n=== Stripped (per-state electrostatics zeroed) ===")
    evb2 = build()
    sys_s = evb2._evb_system_scaffold
    zeroed = 0
    for f in sys_s.getForces():
        if is_per_state_electro(f):
            for i in range(f.getNumParticles()):
                # (charge, active, qm) — set charge=0 and active=0 so the
                # neighbor list still runs but contribution is zero.
                params = list(f.getParticleParameters(i))
                params[0] = 0.0  # charge
                f.setParticleParameters(i, params)
            zeroed += 1
    print(f"  zeroed {zeroed} per-state electro forces")
    sim_s = setup_sim(evb2, sys_s)
    t_s = bench(sim_s)
    print(f"  step rate (best of 3): {t_s*1e6:.1f} us/step")
    print(f"  speedup vs baseline:   {t_b/t_s:.2f}x")
    print(f"  absolute saving:       {(t_b-t_s)*1e6:.1f} us/step")


if __name__ == "__main__":
    main()
