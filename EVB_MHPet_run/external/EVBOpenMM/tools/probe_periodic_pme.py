"""Smoke probe: periodic (PBC) EVB build via solvate_periodic_box_states.

PR1 milestone: confirms the periodic box is stamped onto the scaffold, the
custom nonbonded forces report CutoffPeriodic, and a short MD step runs on the
Reference platform.
"""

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
    summary = evb.solvate_periodic_box_states(padding=1.2, neutralize=True)
    print("solvation summary:", dict(summary))
    evb.add_vdw_forces(mm_cutoff_distance=1.0, qm_cutoff_distance=1.0)
    return evb


def main():
    evb = build()
    system = evb._evb_system_scaffold

    box = system.getDefaultPeriodicBoxVectors()
    print("scaffold default box (nm):", [round(float(box[i][i].value_in_unit(unit.nanometer)), 3) for i in range(3)])

    methods = {}
    for f in system.getForces():
        if isinstance(f, openmm.CustomNonbondedForce):
            methods.setdefault(f.getNonbondedMethod(), 0)
            methods[f.getNonbondedMethod()] += 1
    print("CustomNonbondedForce methods (2=CutoffPeriodic):", methods)

    topology = evb._modellers[evb._evb_system_source_state].topology
    integrator = openmm.LangevinMiddleIntegrator(
        300.0 * unit.kelvin, 5.0 / unit.picosecond, 0.5 * unit.femtosecond
    )
    platform = openmm.Platform.getPlatformByName("Reference")
    sim = app.Simulation(topology, system, integrator, platform)
    sim.context.setPositions(evb.evb_initial_positions)
    evb.set_state_lambdas(sim, 0.5)
    e = sim.context.getState(getEnergy=True).getPotentialEnergy()
    print("E_total =", e.value_in_unit(unit.kilojoules_per_mole), "kJ/mol")
    sim.step(20)
    print("step(20) OK")


if __name__ == "__main__":
    main()
