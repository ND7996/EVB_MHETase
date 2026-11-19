"""Probe: do vdW-active and electro-active atom sets match for each state,
across a sample of systems? Determines whether Stage 3 can assume they're
equal (simple merge) or must handle them separately (per-term mask)."""

from __future__ import annotations

import sys
from pathlib import Path

import openmm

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
    return EVBSystem(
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


def main():
    evb = build()
    # Trigger partition computation by calling the same builder system.py uses
    evb._vdw_partition_terms(tolerance=1e-6)
    evb._electrostatics_partition_terms(tolerance=1e-6)
    vdw_partition = evb._vdw_partition
    elec_partition = evb._electrostatics_partition
    print("State-specific atoms per partition:")
    for state in evb.state_names:
        vdw_active = set(vdw_partition.state_specific_atoms.get(state, {}).keys())
        elec_active = set(elec_partition.state_specific_atoms.get(state, {}).keys())
        union = vdw_active | elec_active
        only_vdw = vdw_active - elec_active
        only_elec = elec_active - vdw_active
        print(f"\n  state {state}:")
        print(f"    vdW active   ({len(vdw_active)}): {sorted(map(str, vdw_active))}")
        print(f"    elec active  ({len(elec_active)}): {sorted(map(str, elec_active))}")
        print(f"    only vdW     ({len(only_vdw)}): {sorted(map(str, only_vdw))}")
        print(f"    only elec    ({len(only_elec)}): {sorted(map(str, only_elec))}")
        print(f"    union size   {len(union)};  identical: {vdw_active == elec_active}")


if __name__ == "__main__":
    main()
