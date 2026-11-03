"""Static identity/parameter-order audit for original P3 and filtered R endpoint.

Checks atom count, ordered atom names/elements, exact coordinates, water residue renumbering,
FFLD row-to-PDB element/order correspondence, and the two R-state reactive harmonic terms.
No OpenMM Context, energy, minimization, or dynamics is created.
"""
from __future__ import annotations
import json
import os
from pathlib import Path
import sys
import numpy as np
from openmm import unit
from openmm.app import PDBFile

EVB_SRC = Path(os.environ.get("EVBOPENMM_SRC", r"D:\EVBOpenMM\src")).resolve()
if not (EVB_SRC / "evbopenmm" / "__init__.py").is_file():
    raise ImportError(f"EVBOpenMM source checkout not found: {EVB_SRC}")
sys.path.insert(0, str(EVB_SRC))
from evbopenmm.parameterizer.opls import parse_ffld

ROOT = Path(r"D:\MHETase")
P3 = ROOT / "P3_MHETase"
ORIGINAL = P3 / "initial_structure.pdb"
FILTERED = ROOT / "mhetase_P3_reactant_endpoint.pdb"
FFLD = P3 / "SMT_param.log"
OUT = ROOT / "mhetase_openmm_inputs" / "p3_source_endpoint_alignment_audit.json"

def atom_ref(atom):
    return {"chain": atom.residue.chain.id, "resname": atom.residue.name,
            "resid": atom.residue.id, "atom": atom.name, "element": atom.element.symbol if atom.element else None}

def main():
    for path in (ORIGINAL, FILTERED, FFLD):
        if not path.is_file():
            raise FileNotFoundError(path)
    src, end = PDBFile(str(ORIGINAL)), PDBFile(str(FILTERED))
    sa, ea = list(src.topology.atoms()), list(end.topology.atoms())
    if len(sa) != len(ea):
        raise ValueError(f"Atom count differs: original {len(sa)} vs filtered R {len(ea)}")
    x = src.positions.value_in_unit(unit.angstrom)
    y = end.positions.value_in_unit(unit.angstrom)
    identity_mismatches, distances = [], []
    for i, (a, b) in enumerate(zip(sa, ea)):
        if a.name != b.name or (a.element.symbol if a.element else None) != (b.element.symbol if b.element else None):
            identity_mismatches.append({"index": i, "original": atom_ref(a), "filtered": atom_ref(b)})
        distances.append(float(np.linalg.norm(np.asarray(x[i]) - np.asarray(y[i]))))
    if identity_mismatches:
        raise ValueError(f"Ordered atom identity mismatch at {len(identity_mismatches)} positions")
    if max(distances, default=0.0) > 1.0e-6:
        raise ValueError(f"Coordinates differ; maximum displacement {max(distances):.8g} A")

    # The FFLD parser emits the same global atom order as the input structure. Confirm that
    # by checking the element encoded in every OPLS vdw symbol against the PDB element.
    ff = parse_ffld(FFLD)
    if len(ff.atoms) != len(sa):
        raise ValueError(f"FFLD/PDB atom count differs: {len(ff.atoms)} vs {len(sa)}")
    element_mismatches = []
    for i, (atom, row) in enumerate(zip(sa, ff.atoms)):
        pdb_element = atom.element.symbol.upper() if atom.element else None
        ff_element = row.vdw_symbol[:1].upper()
        if pdb_element != ff_element:
            element_mismatches.append({"index": i, "pdb": atom_ref(atom), "ffld_name": row.name,
                                       "ffld_vdw_symbol": row.vdw_symbol})
    if element_mismatches:
        raise ValueError(f"FFLD/PDB ordered element mismatch at {len(element_mismatches)} positions")

    idx = ff.index_of()
    def find_ref(struct, refs):
        matches = [a for a in struct if (a.residue.name, a.residue.id, a.name) == refs]
        if len(matches) != 1:
            raise ValueError(f"Expected one atom {refs}; found {len(matches)}")
        return matches[0].index
    reactives = {
        "acyl_C1": ("SMT", "183", "C1"),
        "ser_ester_O1": ("SMT", "183", "O1"),
        "carbonyl_O2": ("SMT", "183", "O2"),
        "attacking_water_O": ("HOH", "616", "O"),
        "attacking_water_H2": ("HOH", "616", "H2"),
    }
    original_indices = {name: find_ref(sa, ref) for name, ref in reactives.items()}
    filtered_refs = {}
    for name, i in original_indices.items():
        atom = ea[i]
        filtered_refs[name] = atom_ref(atom)
    xyz = np.asarray(x)
    distances_A = {}
    pairs = {
        "C1_O1": ("acyl_C1", "ser_ester_O1"),
        "C1_O2": ("acyl_C1", "carbonyl_O2"),
        "waterO_C1": ("attacking_water_O", "acyl_C1"),
        "waterO_H2": ("attacking_water_O", "attacking_water_H2"),
    }
    ff_stretches = {}
    ff_idx_to_name = {v: k for k, v in idx.items()}
    for label, (an, bn) in pairs.items():
        i, j = original_indices[an], original_indices[bn]
        distances_A[label] = float(np.linalg.norm(xyz[i] - xyz[j]))
        terms = []
        for atom1, atom2, k_kcal_A2, r0_A in ff.stretch:
            i1, i2 = idx[atom1], idx[atom2]
            if {i1, i2} == {i, j}:
                terms.append({"ffld_atom_names": [atom1, atom2], "k_kcal_mol_A2": k_kcal_A2,
                              "r0_A": r0_A})
        ff_stretches[label] = terms
    result = {
        "schema": "p3_source_endpoint_alignment_audit_v1",
        "status": "PASS_STATIC_IDENTITY_AND_ORDER",
        "inputs": {"original_P3": str(ORIGINAL), "filtered_R_endpoint": str(FILTERED), "FFLD": str(FFLD)},
        "atom_count": len(sa),
        "ordered_atom_names_and_elements_match": True,
        "FFLD_row_order_element_check": "PASS",
        "coordinate_displacement_A": {"max": max(distances, default=0.0),
                                       "rms": float(np.sqrt(np.mean(np.square(distances))))},
        "water_residue_alias": {"original_P3": atom_ref(sa[original_indices["attacking_water_O"]]),
                                "filtered_R_endpoint": filtered_refs["attacking_water_O"],
                                "identity_basis": "same ordered atom index, element, name and exactly identical coordinates"},
        "reactive_atom_indices_zero_based": original_indices,
        "reactive_geometry_A": distances_A,
        "FFLD_harmonic_stretches_for_R_pairs": ff_stretches,
        "limits": ["This proves ordered coordinate identity, not chemical proton mapping beyond atom names.",
                   "It does not reconcile disulfide terms/charges or the modified SMT force field.",
                   "It does not validate product parameters, an EVB fit, energy, or a mechanism."],
    }
    OUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": result["status"], "atoms": len(sa),
                      "max_coordinate_displacement_A": result["coordinate_displacement_A"]["max"],
                      "water_alias": [result["water_residue_alias"]["original_P3"]["resid"],
                                      result["water_residue_alias"]["filtered_R_endpoint"]["resid"]],
                      "reactive_geometry_A": distances_A,
                      "reactive_FFLD_stretches": ff_stretches,
                      "report": str(OUT)}, indent=2))

if __name__ == "__main__": main()
