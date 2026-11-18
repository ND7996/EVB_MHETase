"""Single-point energy and short-traj energy on the tutorial system. Used to
compare main vs feature branch via two separate python invocations."""

from __future__ import annotations

import sys
from pathlib import Path

import openmm
from openmm import app, unit

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

from evbopenmm import EVBSystem  # noqa: E402
from evbopenmm.models import MorseBondParameter  # noqa: E402

TUTORIAL = REPO / "tutorials/scaas_mapping_fep/ch3cl_cl_evb_scaas_mapping_fep_walkthrough"
INP = TUTORIAL / "inputs"


def main():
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

    topology = evb._modellers[evb._evb_system_source_state].topology
    system = evb._evb_system_scaffold
    integrator = openmm.LangevinMiddleIntegrator(
        300.0 * unit.kelvin,
        5.0 / unit.picosecond,
        0.5 * unit.femtosecond,
    )
    integrator.setRandomNumberSeed(42)
    platform = openmm.Platform.getPlatformByName("CUDA")
    sim = app.Simulation(topology, system, integrator, platform)
    sim.context.setPositions(evb.evb_initial_positions)
    evb.set_state_lambdas(sim, 0.5)
    evb.attach_scaas(sim, initialize=True)

    e_pre = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
        unit.kilojoules_per_mole
    )
    print(f"E_pre_min: {e_pre:.6f} kJ/mol")

    sim.minimizeEnergy(maxIterations=200)
    e_min = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
        unit.kilojoules_per_mole
    )
    print(f"E_min:     {e_min:.6f} kJ/mol")

    sim.context.setVelocitiesToTemperature(300.0 * unit.kelvin, 13)
    sim.step(500)
    e_500 = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
        unit.kilojoules_per_mole
    )
    print(f"E_500fs:   {e_500:.6f} kJ/mol")


if __name__ == "__main__":
    main()
