from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(r"D:\MHETase")
DEFAULT_SDF = ROOT / "mhetase_openmm_inputs" / "p3_TPA_product_O3_negative_geometry.sdf"
DEFAULT_MAP = ROOT / "mhetase_openmm_inputs" / "TPA_parameterization_P3_geometry" / "TPA_product_P3_geometry_atom_map.csv"
DEFAULT_INVENTORY = ROOT / "mhetase_openmm_inputs" / "TPA_parameterization_P3_geometry" / "p3_product_local_bonded_term_inventory.json"
DEFAULT_OUTPUT = ROOT / "mhetase_openmm_inputs" / "future_product_TPA_FFLD_audit.json"
EXPECTED_TOTAL_CHARGE = -1.0
TOL = 2e-2


def canonical_path(indices):
    seq = tuple(indices)
    rev = tuple(reversed(seq))
    return min(seq, rev)


def canonical_angle(indices):
    seq = tuple(indices)
    return min(seq, tuple(reversed(seq)))


def main():
    ap = argparse.ArgumentParser(description="Audit, but do not promote, a generated 17-atom P3 TPA FFLD assignment.")
    ap.add_argument("--ffld-log", type=Path, required=True, help="Completed FFLD output generated from the mapped 17-atom TPA SDF.")
    ap.add_argument("--sdf", type=Path, default=DEFAULT_SDF)
    ap.add_argument("--atom-map", type=Path, default=DEFAULT_MAP)
    ap.add_argument("--term-inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = ap.parse_args()

    evb_src = Path(os.environ.get("EVBOPENMM_SRC", r"D:\EVBOpenMM\src")).resolve()
    sys.path.insert(0, str(evb_src))
    from evbopenmm.parameterizer.opls import parse_ffld
    from rdkit import Chem

    mol = Chem.MolFromMolFile(str(args.sdf), removeHs=False, sanitize=True)
    if mol is None:
        raise ValueError(f"Could not parse product TPA SDF: {args.sdf}")
    atom_rows = list(csv.DictReader(args.atom_map.open(newline="", encoding="utf-8")))
    atom_rows.sort(key=lambda row: int(row["index_1based"]))
    expected_names = [row["atom_name"] for row in atom_rows]
    expected_elements = [row["element"].upper() for row in atom_rows]
    expected_indices = [int(row["index_1based"]) for row in atom_rows]
    if expected_indices != list(range(1, len(expected_indices) + 1)):
        raise ValueError("Atom-map indices must be contiguous and start at 1.")
    if len(expected_names) != mol.GetNumAtoms():
        raise ValueError("Atom-map and SDF atom counts differ.")
    if len(set(expected_names)) != len(expected_names):
        raise ValueError("Product atom map contains duplicate atom names.")
    sdf_order_map = {}
    if mol.HasProp("ATOM_INDEX_TO_NAME"):
        for item in mol.GetProp("ATOM_INDEX_TO_NAME").split(";"):
            idx_text, name = item.split(":", 1)
            sdf_order_map[int(idx_text)] = name
    if [sdf_order_map.get(i) for i in range(1, mol.GetNumAtoms() + 1)] != expected_names:
        raise ValueError("Mapped SDF atom order does not match the supplied atom-map CSV.")
    inventory = json.loads(args.term_inventory.read_text(encoding="utf-8"))["term_inventory"]["TPA"]
    ff = parse_ffld(args.ffld_log)

    # FFLD atom order follows the prepared input molecule order. Map every output row
    # to stable P3 atom names by this audited input order, independent of FFLD row labels.
    ff_elements = [str(atom.vdw_symbol[:1]).upper() for atom in ff.atoms]
    # EVBOpenMM documents that FFLD atom rows retain SDF input order, while
    # FFLD bonded records refer to FFLD-local names. Validate unique names,
    # then translate each term through row index -> stable mapped P3 atom name.
    ff_names = [str(atom.name) for atom in ff.atoms]
    element_order_ok = ff_elements == expected_elements
    atom_count_ok = len(ff.atoms) == len(expected_names)
    ff_atom_names_unique = len(set(ff_names)) == len(ff_names)
    charge_sum = sum(float(atom.charge) for atom in ff.atoms)
    charge_ok = (abs(charge_sum - EXPECTED_TOTAL_CHARGE) <= TOL and
                 abs(float(ff.total_charge) - EXPECTED_TOTAL_CHARGE) <= TOL and
                 abs(charge_sum - float(ff.total_charge)) <= TOL)

    expected_bonds = Counter(tuple(sorted(row)) for row in inventory["bonds"])
    ff_name_to_index = ff.index_of()
    def map_term(names):
        if any(name not in ff_name_to_index for name in names):
            return None
        indices = tuple(ff_name_to_index[name] for name in names)
        if any(index < 0 or index >= len(expected_names) for index in indices):
            return None
        return tuple(expected_names[index] for index in indices)
    ff_bonds = Counter()
    for a, b, *_ in ff.stretch:
        mapped = map_term((a, b))
        if mapped is not None:
            ff_bonds[tuple(sorted(mapped))] += 1
    expected_angles = Counter(canonical_angle(row) for row in inventory["angles"])
    ff_angles = Counter()
    for row in ff.bending:
        mapped = map_term(row[:3])
        if mapped is not None:
            ff_angles[canonical_angle(mapped)] += 1
    expected_propers = Counter(canonical_path(row) for row in inventory["proper_torsions"])
    ff_propers = Counter()
    for row in ff.proper:
        mapped = map_term(row[:4])
        if mapped is not None:
            ff_propers[canonical_path(mapped)] += 1
    # Inventory tuples store the central atom first; EVBOpenMM's FFLD parser
    # documents it as the third atom in each improper record.
    expected_impropers = Counter(
        (row[0], *sorted(row[1:])) for row in inventory["improper_centers"]
    )
    ff_impropers = Counter()
    for row in ff.improper:
        mapped = map_term(row[:4])
        if mapped is not None:
            center = mapped[2]
            ff_impropers[(center, *sorted(mapped[:2] + mapped[3:]))] += 1

    # Atom properties are reported in their checked SDF order.
    i_o3, i_o4 = expected_names.index("O3"), expected_names.index("O4")
    o3, o4 = (ff.atoms[i_o3], ff.atoms[i_o4]) if len(ff.atoms) > max(i_o3, i_o4) else (None, None)
    o3_o4_equal = (
        o3.opls_type == o4.opls_type and o3.vdw_symbol == o4.vdw_symbol and
        abs(o3.charge - o4.charge) <= 1e-6 and
        abs(o3.sigma - o4.sigma) <= 1e-6 and abs(o3.epsilon - o4.epsilon) <= 1e-6
    ) if o3 is not None and o4 is not None else False

    checks = {
        "atom_count_17": atom_count_ok and len(ff.atoms) == 17,
        "element_order_matches_map": element_order_ok,
        "net_charge_minus_one_and_reported_sum_closes": charge_ok,
        "all_17_expected_bonds_present_no_extra": ff_bonds == expected_bonds,
        "all_25_expected_angles_present_no_extra": ff_angles == expected_angles,
        "all_34_expected_propers_present_no_extra": ff_propers == expected_propers,
        "improper_record_count_8": len(ff.improper) == int(inventory["counts"]["improper_centers"]),
        "all_expected_improper_centers_present_no_extra": ff_impropers == expected_impropers,
        "O3_O4_parameters_resonance_equivalent": o3_o4_equal,
        "unique_ffld_atom_names": ff_atom_names_unique and len(ff_name_to_index) == len(ff.atoms),
        "all_bonded_atom_names_resolve": all(
            map_term(row) is not None for row in ff.stretch
        ) and all(map_term(row[:3]) is not None for row in ff.bending)
          and all(map_term(row[:4]) is not None for row in ff.proper)
          and all(map_term(row[:4]) is not None for row in ff.improper),
    }
    if not atom_count_ok:
        status = "FAIL_ATOM_COUNT"
    elif (not element_order_ok or not charge_ok or
          not checks["all_17_expected_bonds_present_no_extra"]):
        status = "FAIL_CORE_INPUT_MAPPING_OR_CHEMISTRY"
    elif not all(checks[k] for k in (
            "all_25_expected_angles_present_no_extra", "all_34_expected_propers_present_no_extra",
            "improper_record_count_8", "all_expected_improper_centers_present_no_extra",
            "unique_ffld_atom_names",
            "all_bonded_atom_names_resolve")):
        status = "FAIL_BONDED_TERM_COVERAGE"
    elif not o3_o4_equal:
        status = "PASS_PARSE_AND_TOPOLOGY__RESONANCE_EQUIVALENCE_REVIEW_REQUIRED"
    else:
        status = "PASS_STATIC_TPA_FFLD_AUDIT__NOT_PRODUCT_SYSTEM_APPROVAL"

    report = {
        "schema": "p3_future_TPA_FFLD_output_audit_v1",
        "status": status,
        "inputs": {"ffld_log": str(args.ffld_log), "sdf": str(args.sdf),
                   "atom_map": str(args.atom_map), "term_inventory": str(args.term_inventory)},
        "source_sha256": {
            "ffld_log": hashlib.sha256(args.ffld_log.read_bytes()).hexdigest(),
            "sdf": hashlib.sha256(args.sdf.read_bytes()).hexdigest(),
            "atom_map": hashlib.sha256(args.atom_map.read_bytes()).hexdigest(),
            "term_inventory": hashlib.sha256(args.term_inventory.read_bytes()).hexdigest(),
        },
        "atom_order_map": [{"index_1based": i + 1, "atom_name": name, "element": expected_elements[i],
                             "ffld_row_name": ff.atoms[i].name if i < len(ff.atoms) else None}
                            for i, name in enumerate(expected_names)],
        "counts": {"atoms": len(ff.atoms), "bonds": len(ff.stretch), "angles": len(ff.bending),
                   "proper_records": len(ff.proper), "improper_records": len(ff.improper)},
        "charge": {"reported_e": float(ff.total_charge), "sum_of_atom_charges_e": charge_sum,
                   "target_e": EXPECTED_TOTAL_CHARGE, "tolerance_e": TOL},
        "O3_O4_parameters": {"identical": o3_o4_equal,
                             "O3": ({"type": o3.opls_type, "vdw": o3.vdw_symbol, "charge_e": o3.charge,
                                     "sigma_angstrom": o3.sigma, "epsilon_kcal_mol": o3.epsilon} if o3 is not None else None),
                             "O4": ({"type": o4.opls_type, "vdw": o4.vdw_symbol, "charge_e": o4.charge,
                                     "sigma_angstrom": o4.sigma, "epsilon_kcal_mol": o4.epsilon} if o4 is not None else None)},
        "checks": checks,
        "limitations": [
            "Static output audit only; it does not generate parameters or create an OpenMM System.",
            "Passing this local-fragment audit does not validate FFLD-to-EVBOpenMM source compatibility, Ser boundary terms, disulfides, solvent/ions, cross interactions, or the full R/P Systems.",
            "O3/O4 asymmetry requires an explicit reviewed resonance/charge treatment; do not silently average output parameters.",
            "Do not promote this report to an approved P endpoint without the global endpoint and EVB audits.",
        ],
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": status, "output": str(args.output), "checks": checks}, indent=2))


if __name__ == "__main__":
    main()
