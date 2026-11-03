"""Create a mapped TPA MOL2 from P3 geometry and reviewed RESP charges.

This input-preparation helper invokes Open Babel only when explicitly run to
convert the mapped SDF graph/coordinates to MOL2, then inserts a previously
reviewed 17-charge JSON array. It does not calculate charges or assign GAFF2.
"""
from __future__ import annotations

import csv
import argparse
import json
import shutil
import subprocess
import tempfile
from pathlib import Path


ROOT = Path(r"D:\MHETase")
WORK = ROOT / "mhetase_openmm_inputs"
GEOM_DIR = WORK / "TPA_parameterization_P3_geometry"
SDF = WORK / "p3_TPA_product_O3_negative_geometry.sdf"
ATOM_MAP = GEOM_DIR / "TPA_product_P3_geometry_atom_map.csv"
CHARGE_JSON = GEOM_DIR / "qm_resp_run" / "TPA_product_O3_RHF_6-31Gstarstar_RESP_charges.json"
OUTPUT = GEOM_DIR / "qm_resp_run" / "TPA_product_O3_RESP.mol2"
OBABEL_FALLBACK = (
    ROOT / "parameterization_toolchain" / ".local_tools" / "envs"
    / "mhetase-structure-tools" / "Library" / "bin" / "obabel.exe"
)
EXPECTED_NAMES = [
    "C1", "O2", "OH", "HH", "C2", "C3", "H3", "C4", "H4",
    "C5", "C6", "H6", "C7", "H7", "C8", "O3", "O4",
]
EXPECTED_ELEMENTS = ["C", "O", "O", "H", "C", "C", "H", "C", "H", "C", "C", "H", "C", "H", "C", "O", "O"]
COORD_TOLERANCE_A = 0.002
CHARGE_TOLERANCE_E = 1.0e-5


def read_sdf_graph_and_coordinates(path: Path):
    lines = path.read_text(encoding="utf-8").splitlines()
    if len(lines) < 10 or "V2000" not in lines[3]:
        raise ValueError("Expected an SDF V2000 molecule.")
    atom_count = int(lines[3][0:3])
    bond_count = int(lines[3][3:6])
    atoms = []
    for row in lines[4:4 + atom_count]:
        atoms.append((row[31:34].strip().upper(), tuple(float(row[i:i + 10]) for i in (0, 10, 20))))
    if atom_count != 17:
        raise ValueError(f"Expected 17 TPA atoms, found {atom_count}.")
    bonds = set()
    for row in lines[4 + atom_count:4 + atom_count + bond_count]:
        a, b = int(row[0:3]), int(row[3:6])
        bonds.add(tuple(sorted((a, b))))
    atom_map = {}
    for index, row in enumerate(lines):
        if row.strip().startswith(">") and "<ATOM_INDEX_TO_NAME>" in row and index + 1 < len(lines):
            for item in lines[index + 1].split(";"):
                atom_index, name = item.strip().split(":", 1)
                atom_map[int(atom_index)] = name
    if [atom_map.get(i) for i in range(1, atom_count + 1)] != EXPECTED_NAMES:
        raise ValueError("SDF atom-name map is not in the expected stable order.")
    if [element for element, _ in atoms] != EXPECTED_ELEMENTS:
        raise ValueError("SDF element order does not match the mapped TPA contract.")
    if len(bonds) != 17:
        raise ValueError(f"Expected 17 TPA graph bonds, found {len(bonds)}.")
    return atoms, bonds


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--review", type=Path, required=True,
                        help="Completed scientific review JSON copied from the supplied template.")
    args = parser.parse_args()
    if not CHARGE_JSON.is_file():
        raise FileNotFoundError(f"Reviewed RESP charge JSON is missing: {CHARGE_JSON}")
    charge_record = json.loads(CHARGE_JSON.read_text(encoding="utf-8"))
    if charge_record.get("schema") != "mhetase_tpa_product_resp_charge_fit_v1":
        raise ValueError("Unsupported RESP charge record schema.")
    if charge_record.get("status") != "RESP_COMPLETED__PARAMETER_REVIEW_REQUIRED":
        raise ValueError("RESP record is not marked as completed and review-required.")
    expected_resp_checks = {
        "17_finite_partial_charges",
        "charge_sum_is_minus_one",
        "O3_O4_equal_charge_constraint_satisfied",
        "O3_O4_formal_equivalence_group_indices_16_17",
    }
    if set(charge_record.get("checks", {})) != expected_resp_checks or not all(charge_record["checks"].values()):
        raise ValueError("RESP record contains failed validation checks.")
    if charge_record.get("equal_charge_indices_1based") != [16, 17]:
        raise ValueError("RESP record does not declare the mapped O3/O4 equivalence group.")
    charges = [float(value) for value in charge_record.get("charges_e", [])]
    if len(charges) != len(EXPECTED_NAMES):
        raise ValueError("RESP record must contain exactly 17 mapped charges.")
    if abs(sum(charges) + 1.0) > CHARGE_TOLERANCE_E:
        raise ValueError("RESP charge sum is not −1 e.")
    if abs(charges[15] - charges[16]) > 1.0e-8:
        raise ValueError("RESP O3/O4 equality constraint is not satisfied.")
    review = json.loads(args.review.read_text(encoding="utf-8"))
    if review.get("schema") != "mhetase_tpa_resp_review_v1":
        raise ValueError("Unsupported TPA RESP review-record schema.")
    if review.get("review_status") != "approved" or not review.get("reviewed_by") or not review.get("review_date"):
        raise ValueError("Scientific review must be approved and identify reviewer/date before MOL2 creation.")
    required_review_checks = (
        "product_microstate_and_atom_order",
        "geometry_optimization_convergence_and_geometry",
        "resp_fit_method_and_fit_quality",
        "charge_sum_and_O3_O4_equivalence",
        "planned_GAFF2_use_and_force_field_scope",
    )
    review_checks = review.get("checks", {})
    if any(review_checks.get(key) is not True for key in required_review_checks):
        raise ValueError("All required scientific review checks must be explicitly true.")

    map_rows = list(csv.DictReader(ATOM_MAP.open(newline="", encoding="utf-8-sig")))
    map_rows.sort(key=lambda row: int(row["index_1based"]))
    if [(row["atom_name"], row["element"].upper()) for row in map_rows] != list(zip(EXPECTED_NAMES, EXPECTED_ELEMENTS)):
        raise ValueError("Atom-map CSV differs from the fixed TPA atom contract.")
    sdf_atoms, sdf_bonds = read_sdf_graph_and_coordinates(SDF)

    obabel = shutil.which("obabel") or (str(OBABEL_FALLBACK) if OBABEL_FALLBACK.is_file() else None)
    if obabel is None:
        raise FileNotFoundError("Open Babel executable not found; activate mhetase-structure-tools.")
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="tpa_mol2_") as temporary:
        temporary_mol2 = Path(temporary) / "TPA_from_P3_SDF.mol2"
        subprocess.run(
            [obabel, str(SDF), "-O", str(temporary_mol2)],
            check=True,
            capture_output=True,
            text=True,
        )
        text = temporary_mol2.read_text(encoding="utf-8").splitlines()

    atom_start = next((i for i, row in enumerate(text) if row.strip() == "@<TRIPOS>ATOM"), None)
    bond_start = next((i for i, row in enumerate(text) if row.strip() == "@<TRIPOS>BOND"), None)
    if atom_start is None or bond_start is None or bond_start <= atom_start:
        raise ValueError("Open Babel MOL2 output lacks atom/bond sections.")
    atom_line_indices = [i for i in range(atom_start + 1, bond_start) if text[i].strip()]
    if len(atom_line_indices) != 17:
        raise ValueError(f"Open Babel MOL2 has {len(atom_line_indices)} atom rows, expected 17.")

    mol2_bonds = set()
    patched_atom_rows = []
    for index, line_index in enumerate(atom_line_indices):
        fields = text[line_index].split()
        if len(fields) < 9:
            raise ValueError(f"Malformed MOL2 atom row: {text[line_index]!r}")
        atom_id = int(fields[0])
        if atom_id != index + 1:
            raise ValueError("MOL2 atom IDs/order are not contiguous and preserved.")
        tripos_element = fields[5].split(".", 1)[0].upper()
        if tripos_element != EXPECTED_ELEMENTS[index]:
            raise ValueError(f"MOL2 element mismatch at index {index + 1}: {fields[5]}")
        xyz = tuple(float(fields[i]) for i in (2, 3, 4))
        if max(abs(a - b) for a, b in zip(xyz, sdf_atoms[index][1])) > COORD_TOLERANCE_A:
            raise ValueError(f"MOL2 coordinates/order differ from P3 SDF at index {index + 1}.")
        fields[1] = EXPECTED_NAMES[index]
        fields[8] = f"{charges[index]:.10f}"
        patched_atom_rows.append(" ".join(fields))

    for row in text[bond_start + 1:]:
        fields = row.split()
        if len(fields) >= 4 and fields[0].isdigit() and fields[1].isdigit() and fields[2].isdigit():
            mol2_bonds.add(tuple(sorted((int(fields[1]), int(fields[2])))))
    if mol2_bonds != sdf_bonds:
        raise ValueError("Open Babel MOL2 connectivity differs from the mapped SDF graph.")
    for index, row in zip(atom_line_indices, patched_atom_rows):
        text[index] = row
    OUTPUT.write_text("\n".join(text) + "\n", encoding="utf-8")
    report = {
        "schema": "mhetase_tpa_resp_mol2_preparation_v1",
        "status": "MAPPED_RESP_MOL2_PREPARED__GAFF2_NOT_ASSIGNED",
        "source_sdf": str(SDF),
        "source_charge_record": str(CHARGE_JSON),
        "scientific_review_record": str(args.review),
        "output_mol2": str(OUTPUT),
        "atoms": 17,
        "bonds": len(sdf_bonds),
        "charge_sum_e": sum(charges),
        "O3_O4_equal": abs(charges[15] - charges[16]) <= 1.0e-8,
        "reviewed_by": review["reviewed_by"],
        "review_date": review["review_date"],
        "coordinates_from_P3_geometry": True,
        "limitations": ["No GAFF2 typing or bonded/LJ terms assigned.", "No OpenMM System or EVB model built."],
    }
    report_path = OUTPUT.with_suffix(".preparation.json")
    report_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": report["status"], "output_mol2": str(OUTPUT), "report": str(report_path)}, indent=2))


if __name__ == "__main__":
    main()
