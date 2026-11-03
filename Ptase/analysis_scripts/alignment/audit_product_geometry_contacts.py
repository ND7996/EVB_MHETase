"""Coordinate-only close-contact audit for the mapped full product candidate.

This reads PDB coordinates/topology only. It does not create an OpenMM System
or Context, evaluate energies, minimize, or simulate.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from openmm import unit
from openmm.app import PDBFile

ROOT = Path(__file__).resolve().parents[1]
PDB = ROOT / "mhetase_product_geometry_candidate.pdb"
OUT = Path(__file__).resolve().parent / "product_candidate_contact_audit.json"
ACTIVE = {("Z", "1", "TPA"), ("1", "183", "SER")}
PAIR_RADIUS_A = 2.5
HEAVY_HEAVY_FLAG_A = 2.30
H_HEAVY_FLAG_A = 1.20

def ref(atom):
    return (str(atom.residue.chain.id).strip(), str(atom.residue.id), atom.residue.name, atom.name)

def is_expected_peptide_bond(ai, aj):
    if str(ai.residue.chain.id).strip() != str(aj.residue.chain.id).strip():
        return False
    try:
        ri, rj = int(ai.residue.id), int(aj.residue.id)
    except ValueError:
        return False
    return ((ai.name == "C" and aj.name == "N" and rj == ri + 1) or
            (aj.name == "C" and ai.name == "N" and ri == rj + 1))

def is_expected_peptide_13(ai, aj):
    if str(ai.residue.chain.id).strip() != str(aj.residue.chain.id).strip():
        return False
    try:
        ri, rj = int(ai.residue.id), int(aj.residue.id)
    except ValueError:
        return False
    return ((ai.name == "O" and aj.name == "N" and rj == ri + 1) or
            (aj.name == "O" and ai.name == "N" and ri == rj + 1))

def main():
    pdb = PDBFile(str(PDB))
    atoms = list(pdb.topology.atoms())
    xyz = np.asarray(pdb.positions.value_in_unit(unit.angstrom), dtype=float)
    active = np.asarray([((str(a.residue.chain.id).strip(), str(a.residue.id), a.residue.name) in ACTIVE) for a in atoms])
    if len(atoms) != 73608 or int(active.sum()) != 28:
        raise ValueError(f"Unexpected full-system atom/active-fragment counts: {len(atoms)}, {int(active.sum())}")
    bonded = {tuple(sorted((b.atom1.index, b.atom2.index))) for b in pdb.topology.bonds()}
    tree = cKDTree(xyz)
    pairs = tree.query_pairs(PAIR_RADIUS_A, output_type="ndarray")
    flagged = []
    for i, j in pairs:
        if not (active[i] or active[j]):
            continue
        ai, aj = atoms[int(i)], atoms[int(j)]
        if ai.residue == aj.residue:
            continue
        if tuple(sorted((int(i), int(j)))) in bonded or is_expected_peptide_bond(ai, aj) or is_expected_peptide_13(ai, aj):
            continue
        ei = ai.element.symbol if ai.element is not None else ai.name[:1]
        ej = aj.element.symbol if aj.element is not None else aj.name[:1]
        d = float(np.linalg.norm(xyz[i] - xyz[j]))
        if ei.upper() != "H" and ej.upper() != "H" and d < HEAVY_HEAVY_FLAG_A:
            flagged.append({"distance_A": d, "atom_i": ref(ai), "atom_j": ref(aj), "type": "heavy_heavy"})
        elif ((ei.upper() == "H") != (ej.upper() == "H")) and d < H_HEAVY_FLAG_A:
            flagged.append({"distance_A": d, "atom_i": ref(ai), "atom_j": ref(aj), "type": "H_heavy"})
    flagged.sort(key=lambda x: x["distance_A"])
    nearest = []
    for i, atom in enumerate(atoms):
        if not active[i]:
            continue
        k = min(64, len(atoms))
        ds, js = tree.query(xyz[i], k=k)
        found = None
        for d, j in zip(np.atleast_1d(ds), np.atleast_1d(js)):
            j = int(j)
            if j == i or active[j] or atoms[j].residue == atom.residue or tuple(sorted((i, j))) in bonded or is_expected_peptide_bond(atom, atoms[j]) or is_expected_peptide_13(atom, atoms[j]):
                continue
            found = {"distance_A": float(d), "active_atom": ref(atom), "nearest_other_atom": ref(atoms[j])}
            break
        if found is not None:
            nearest.append(found)
    result = {
        "schema": "mhetase_product_candidate_coordinate_contact_audit_v1",
        "status": "coordinate_only_no_energy_or_forcefield_evaluation",
        "input": str(PDB), "atom_count": len(atoms), "active_fragment_atom_count": int(active.sum()),
        "active_residues": [list(x) for x in sorted(ACTIVE)],
        "thresholds": {"heavy_heavy_flag_A": HEAVY_HEAVY_FLAG_A, "hydrogen_heavy_flag_A": H_HEAVY_FLAG_A, "pair_search_radius_A": PAIR_RADIUS_A},
        "bonded_pairs_from_PDB_topology_excluded": len(bonded),
        "flagged_contact_count": len(flagged), "flagged_contacts_sorted": flagged,
        "flagged_contact_interpretation": "A short O...N pair may be a hydrogen bond; geometric flags require chemical/context review and are not automatically steric clashes.",
        "nearest_environment_contact_per_active_atom": nearest,
        "expected_peptide_geometry_ignored": "adjacent same-chain C-N covalent pairs and O(i)...N(i+1) 1-3 geometry pairs are excluded despite absent PDB CONECT records",
        "limitations": ["PDB CONECT/topology bonds, inferred peptide C-N bonds, and peptide O(i)...N(i+1) 1-3 pairs are excluded; missing or unusual bond records can affect contact classification.", "Thresholds are conservative geometric flags, not a force-field clash score or proof of strain.", "No OpenMM force field/System/Context was loaded and no energy or simulation was evaluated."]
    }
    OUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"output": str(OUT), "atoms": len(atoms), "active_atoms": int(active.sum()), "flagged_contacts": len(flagged), "closest_flagged_A": flagged[0]["distance_A"] if flagged else None}, indent=2))

if __name__ == "__main__":
    main()



