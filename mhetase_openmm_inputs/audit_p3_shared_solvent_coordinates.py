"""Read-back audit for the P3 shared-solvent coordinate candidates."""
from __future__ import annotations

import gzip
import json
import os
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from openmm import unit
from openmm.app import PDBFile

ROOT = Path(r"D:\MHETase")
PKG = ROOT / "mhetase_openmm_inputs"
OUT = ROOT / "P3_outputs" / "solvation_candidate"
SRC = Path(os.environ.get("EVBOPENMM_SRC", r"D:\EVBOpenMM\src")).resolve()
R_FILE = OUT / "mhetase_P3_R_solvated_coordinates_candidate.pdb"
P_FILE = OUT / "mhetase_P3_P_solvated_coordinates_candidate.pdb"
MAP_FILE = OUT / "mhetase_P3_R_to_P_solvated_coordinate_map.json.gz"
DRY_MAP_FILE = ROOT / "mhetase_P3_R_to_P_mapping.json.gz"
FFLD_FILE = ROOT / "P3_MHETase" / "SMT_param.log"
JSON_OUT = OUT / "solvation_coordinate_audit.json"
MD_OUT = OUT / "solvation_coordinate_audit.md"
SOLUTE_COUNT = 8091
VDW_RADIUS_PER_SIGMA = 0.5612310241546865
WATER_RADIUS_NM = 0.3150752406575124 * VDW_RADIUS_PER_SIGMA


def atom_ref(atom, state):
    return (state, str(atom.residue.chain.id), str(atom.residue.id), atom.name.strip())


def read_pairs(path):
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        rows = json.load(handle).get("pairs")
    if not isinstance(rows, list):
        raise ValueError(f"No pairs list in {path}")
    return rows


def clash_summary(solute_positions, water_positions, radii, box_lengths, chunk=128):
    clashes = 0
    minimum_clearance = float("inf")
    for start in range(0, len(water_positions), chunk):
        stop = min(start + chunk, len(water_positions))
        delta = solute_positions[None, :, :] - water_positions[start:stop, None, :]
        delta -= box_lengths[None, None, :] * np.round(delta / box_lengths[None, None, :])
        distances = np.sqrt(np.einsum("wij,wij->wi", delta, delta))
        clearance = distances - radii[None, :]
        minimum_clearance = min(minimum_clearance, float(np.min(clearance)))
        clashes += int(np.count_nonzero(np.any(clearance < 0.0, axis=1)))
    return {"clashing_water_oxygen_count": clashes, "minimum_vdw_clearance_nm": minimum_clearance}


def main():
    package_init = (SRC / "evbopenmm" / "__init__.py").resolve()
    if not package_init.is_file():
        raise FileNotFoundError(f"EVBOpenMM source checkout not found: {SRC}")
    sys.path.insert(0, str(SRC))
    import evbopenmm
    if Path(evbopenmm.__file__).resolve() != package_init:
        raise ImportError(f"EVBOpenMM import resolved outside checkout: {evbopenmm.__file__}")
    from evbopenmm.parameterizer.opls import parse_ffld

    r, p = PDBFile(str(R_FILE)), PDBFile(str(P_FILE))
    ra, pa = list(r.topology.atoms()), list(p.topology.atoms())
    if len(ra) != len(pa) or len(ra) <= SOLUTE_COUNT:
        raise ValueError(f"Unexpected R/P solvated atom counts: {len(ra)}, {len(pa)}")
    r_refs = {atom_ref(atom, "R"): atom for atom in ra}
    p_refs = {atom_ref(atom, "P"): atom for atom in pa}
    if len(r_refs) != len(ra) or len(p_refs) != len(pa):
        raise ValueError("Duplicate atom references in PDB output")

    pairs = read_pairs(MAP_FILE)
    dry_pairs = read_pairs(DRY_MAP_FILE)
    if len(pairs) != len(ra) or len(dry_pairs) != SOLUTE_COUNT:
        raise ValueError("Map row count does not match dry or solvated structures")
    mapped_r, mapped_p = set(), set()
    for index, (left, right) in enumerate(pairs):
        a = (str(left[0]), str(left[1]), str(left[2]), str(left[3]).strip())
        b = (str(right[0]), str(right[1]), str(right[2]), str(right[3]).strip())
        if a not in r_refs or b not in p_refs or a in mapped_r or b in mapped_p:
            raise ValueError(f"Invalid or duplicate map row {index}: {a} -> {b}")
        mapped_r.add(a); mapped_p.add(b)
        if r_refs[a].element != p_refs[b].element:
            raise ValueError(f"Element mismatch at map row {index}: {a} -> {b}")
        if index < SOLUTE_COUNT:
            old_left, old_right = dry_pairs[index]
            old_a = (str(old_left[0]), str(old_left[1]), str(old_left[2]), str(old_left[3]).strip())
            old_b = (str(old_right[0]), str(old_right[1]), str(old_right[2]), str(old_right[3]).strip())
            if a != old_a or b != old_b:
                raise ValueError(f"Dry solute map changed at row {index}: {a} -> {b}")
        else:
            if a[1:3] != b[1:3] or a[3] != b[3] or a[3] not in {"O", "H1", "H2"}:
                raise ValueError(f"Not an identity-mapped common water atom: {a} -> {b}")
    if mapped_r != set(r_refs) or mapped_p != set(p_refs):
        raise ValueError("Extended map does not cover both PDB atom inventories")

    # Preserve the supplied P3 histidine identity exactly and confirm its ring
    # hydrogens survive the PDB/OpenMM readback. The input labels this residue
    # HIS (with HD1 and no HE2); do not silently relabel it HID.
    from evbopenmm.input_reader.system_reader import read_pdb_state
    r_state, p_state = read_pdb_state(R_FILE), read_pdb_state(P_FILE)
    r_his = sorted((res.chain.id, res.id, res.name, {a.name for a in res.atoms()} & {"HD1", "HE2"}) for res in r_state.topology.residues() if res.name in {"HID", "HIE", "HIP", "HIS"})
    p_his = sorted((res.chain.id, res.id, res.name, {a.name for a in res.atoms()} & {"HD1", "HE2"}) for res in p_state.topology.residues() if res.name in {"HID", "HIE", "HIP", "HIS"})
    r_his486 = [x for x in r_his if str(x[1]) == "486"]
    p_his486 = [x for x in p_his if str(x[1]) == "486"]
    if len(r_his486) != 1 or len(p_his486) != 1 or r_his486[0][2] != "HIS" or p_his486[0][2] != "HIS" or "HD1" not in r_his486[0][3] or "HE2" in r_his486[0][3] or "HD1" not in p_his486[0][3] or "HE2" in p_his486[0][3]:
        raise ValueError("P3 His486 residue name or HD1/HE2 ring-hydrogen inventory changed during PDB readback")

    solvent_r_atoms = [atom for atom in ra if atom.index >= SOLUTE_COUNT]
    solvent_p_atoms = [atom for atom in pa if atom.index >= SOLUTE_COUNT]
    def residue_groups(atoms):
        by_residue = {}
        for atom in atoms:
            key = (str(atom.residue.chain.id), str(atom.residue.id), atom.residue.name)
            by_residue.setdefault(key, []).append(atom)
        return by_residue
    r_groups, p_groups = residue_groups(solvent_r_atoms), residue_groups(solvent_p_atoms)
    if set(r_groups) != set(p_groups) or len(r_groups) * 3 != len(solvent_r_atoms):
        raise ValueError("R/P water residue groups differ or contain non-three-site residues")
    if any({a.name.strip() for a in atoms} != {"O", "H1", "H2"} for atoms in r_groups.values()):
        raise ValueError("Added solvent does not consist exclusively of three-site TIP3P-like waters")

    r_xyz = np.asarray(r.positions.value_in_unit(unit.nanometer), dtype=float)
    p_xyz = np.asarray(p.positions.value_in_unit(unit.nanometer), dtype=float)
    solvent_key_to_idx_r = {(str(a.residue.chain.id), str(a.residue.id), a.name.strip()): a.index for a in solvent_r_atoms}
    solvent_key_to_idx_p = {(str(a.residue.chain.id), str(a.residue.id), a.name.strip()): a.index for a in solvent_p_atoms}
    if set(solvent_key_to_idx_r) != set(solvent_key_to_idx_p):
        raise ValueError("Solvent atom references differ between endpoints")
    max_water_delta = max(float(np.linalg.norm(r_xyz[solvent_key_to_idx_r[k]] - p_xyz[solvent_key_to_idx_p[k]])) for k in solvent_key_to_idx_r)

    r_vectors = np.asarray(r.topology.getPeriodicBoxVectors().value_in_unit(unit.nanometer), dtype=float)
    p_vectors = np.asarray(p.topology.getPeriodicBoxVectors().value_in_unit(unit.nanometer), dtype=float)
    if not np.allclose(r_vectors, p_vectors, atol=1e-10, rtol=0.0):
        raise ValueError("R/P periodic boxes differ")
    if not np.allclose(r_vectors, np.diag(np.diag(r_vectors)), atol=1e-10, rtol=0.0):
        raise ValueError("Expected the prepared orthorhombic cube")
    box_lengths = np.diag(r_vectors)

    ffld = parse_ffld(FFLD_FILE)
    if len(ffld.atoms) != SOLUTE_COUNT:
        raise ValueError("R FFLD atom count does not match the dry solute count")
    r_solute_ref_to_index = {atom_ref(atom, "R"): atom.index for atom in ra[:SOLUTE_COUNT]}
    p_solute_ref_to_index = {atom_ref(atom, "P"): atom.index for atom in pa[:SOLUTE_COUNT]}
    r_radii = np.empty(SOLUTE_COUNT, dtype=float)
    for r_index, atom in enumerate(ra[:SOLUTE_COUNT]):
        row = ffld.atoms[r_index]
        if atom.element is None or atom.element.symbol.upper() != row.vdw_symbol[:1].upper():
            raise ValueError(f"R solute/FFLD mapped element mismatch at particle {atom.index}")
        r_radii[r_index] = WATER_RADIUS_NM + row.sigma * 0.1 * VDW_RADIUS_PER_SIGMA if row.epsilon else WATER_RADIUS_NM
    p_radii = np.empty(SOLUTE_COUNT, dtype=float)
    for left, right in dry_pairs:
        r_ref = (str(left[0]), str(left[1]), str(left[2]), str(left[3]).strip())
        p_ref = (str(right[0]), str(right[1]), str(right[2]), str(right[3]).strip())
        r_index = r_solute_ref_to_index[r_ref]
        p_index = p_solute_ref_to_index[p_ref]
        p_radii[p_index] = r_radii[r_index]
    water_oxygen_indices_r = [idx for key, idx in solvent_key_to_idx_r.items() if key[2] == "O"]
    water_oxygen_indices_p = [idx for key, idx in solvent_key_to_idx_p.items() if key[2] == "O"]
    r_clearance = clash_summary(r_xyz[:SOLUTE_COUNT], r_xyz[water_oxygen_indices_r], r_radii, box_lengths)
    p_clearance = clash_summary(p_xyz[:SOLUTE_COUNT], p_xyz[water_oxygen_indices_p], p_radii, box_lengths)

    result = {
        "schema": "p3_shared_solvent_coordinate_audit_v1",
        "status": "PASS_COORDINATE_MAPPING_AND_BOX__NOT_PARAMETERIZED",
        "source_checkout": str(SRC),
        "inputs": {"R_pdb": str(R_FILE), "P_pdb": str(P_FILE), "extended_map": str(MAP_FILE), "dry_map": str(DRY_MAP_FILE), "R_ffld": str(FFLD_FILE)},
        "counts": {"R_atoms": len(ra), "P_atoms": len(pa), "mapped_atoms": len(pairs), "dry_solute_atoms": SOLUTE_COUNT, "added_water_residues": len(r_groups), "added_water_atoms": len(solvent_r_atoms)},
        "mapping": {"one_to_one_complete": True, "dry_map_preserved_exactly": True, "element_mismatches": 0, "added_water_atoms_identity_mapped": True, "solvent_reference_sets_equal": True},
        "histidine_readback": {"source_residue_name_preserved_as_HIS": True, "His486_HD1_present_HE2_absent_in_both_states": True, "atom_inventory_corresponds_to_neutral_delta_protonated_HID": True, "paper_reports_His528_HID": True, "R_histidines": len(r_his), "P_histidines": len(p_his), "note": "The P3 PDB residue label is HIS, but the ring inventory (HD1 present, HE2 absent) corresponds to the neutral delta-protonated tautomer called HID in the paper. The PDB atom inventory is preserved; force-field template/parameter compatibility still needs audit."},
        "solvent_coordinates": {"max_R_P_delta_nm": max_water_delta, "exactly_identical_after_roundtrip": max_water_delta == 0.0},
        "periodic_box_nm": r_vectors.tolist(),
        "R_vdw_clearance": r_clearance,
        "P_vdw_clearance": p_clearance,
        "limitations": [
            "TIP3P coordinates were placed with a temporary FFLD-radius helper only; the temporary forcefield System was discarded.",
            "No ions were added; settle the reconciled R/P charge and ion model before production System construction.",
            "No production water/ion terms, solute-water cross interactions, or state Systems were built.",
            "The report is not an energy/stability validation and authorizes no simulation.",
        ],
    }
    JSON_OUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    summary = [
        "# P3 shared-solvent coordinate audit",
        "",
        "- Status: PASS for atom-reference/element map, common solvent coordinates, and identical periodic box; coordinates only.",
        f"- R/P atoms and map rows: {len(ra)} / {len(pa)} / {len(pairs)}.",
        f"- Added waters: {len(r_groups)} (TIP3P geometry), {len(solvent_r_atoms)} atoms.",
        f"- Maximum R/P water-coordinate difference: {max_water_delta:.3g} nm.",
        f"- Cubic box vectors (nm): {r_vectors.tolist()}.",
        f"- Water oxygen VDW-radius overlap count (R/P): {r_clearance['clashing_water_oxygen_count']} / {p_clearance['clashing_water_oxygen_count']}.",
        "",
        "These PDB files are shared-solvent coordinate candidates, not parameterized OpenMM Systems. The solvent is split over chains W/X/Y so PDB residue-number fields remain valid. Ions and the final water model/solute-water interaction parameters remain to be added from the selected, reconciled force-field route. P3 labels His486 HIS but contains HD1 and not HE2, corresponding to the neutral delta-protonated HID tautomer reported in the paper; the coordinate round-trip preserves this inventory, while force-field template compatibility still needs audit. No energy, Context, minimization, MD, or FEP was run.",
    ]
    MD_OUT.write_text("\n".join(summary) + "\n", encoding="utf-8")
    print(json.dumps({"status": result["status"], "counts": result["counts"],
                      "water_coordinate_max_delta_nm": max_water_delta,
                      "R_clashing_water_oxygens": r_clearance["clashing_water_oxygen_count"],
                      "P_clashing_water_oxygens": p_clearance["clashing_water_oxygen_count"],
                      "json": str(JSON_OUT), "markdown": str(MD_OUT)}, indent=2))


if __name__ == "__main__":
    main()
