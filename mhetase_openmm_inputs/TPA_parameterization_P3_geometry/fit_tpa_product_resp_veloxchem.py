"""Prepare/run mapped TPA RESP charge fitting with VeloxChem.

Run only after reviewing a converged optimized XYZ produced by the companion
Psi4 script. This script fits RHF/6-31G** Merz-Kollman RESP charges, enforcing
equal charges on mapped O3/O4 (1-based indices 16/17). It does not assign
GAFF2 parameters or create an OpenMM System.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
import veloxchem
from veloxchem import MolecularBasis, Molecule, RespChargesDriver


ROOT = Path(r"D:\MHETase")
WORK = ROOT / "mhetase_openmm_inputs"
GEOM_DIR = WORK / "TPA_parameterization_P3_geometry"
XYZ_IN = GEOM_DIR / "qm_resp_run" / "TPA_product_O3_B3LYP_6-31plusGd_optimized.xyz"
ATOM_MAP = GEOM_DIR / "TPA_product_P3_geometry_atom_map.csv"
OUTPUT_DIR = GEOM_DIR / "qm_resp_run"
CHARGES_CSV = OUTPUT_DIR / "TPA_product_O3_RHF_6-31Gstarstar_RESP_charges.csv"
CHARGES_JSON = OUTPUT_DIR / "TPA_product_O3_RHF_6-31Gstarstar_RESP_charges.json"
EXPECTED_ATOMS = [
    ("C1", "C"), ("O2", "O"), ("OH", "O"), ("HH", "H"),
    ("C2", "C"), ("C3", "C"), ("H3", "H"), ("C4", "C"),
    ("H4", "H"), ("C5", "C"), ("C6", "C"), ("H6", "H"),
    ("C7", "C"), ("H7", "H"), ("C8", "C"), ("O3", "O"), ("O4", "O"),
]
TARGET_CHARGE = -1.0
CHARGE_TOLERANCE = 1.0e-5
EQUALITY_TOLERANCE = 1.0e-8


def main() -> None:
    if not XYZ_IN.is_file():
        raise FileNotFoundError(
            f"Optimized geometry is missing: {XYZ_IN}. Run the reviewed Psi4 stage first."
        )
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    lines = XYZ_IN.read_text(encoding="utf-8").splitlines()
    if len(lines) < 2 or int(lines[0].strip()) != len(EXPECTED_ATOMS):
        raise ValueError("Optimized XYZ must contain exactly 17 atoms.")
    xyz_atoms = [line.split() for line in lines[2:] if line.strip()]
    if len(xyz_atoms) != len(EXPECTED_ATOMS) or any(len(row) < 4 for row in xyz_atoms):
        raise ValueError("Invalid XYZ atom rows or atom count.")
    symbols = [row[0].upper() for row in xyz_atoms]
    if symbols != [element for _, element in EXPECTED_ATOMS]:
        raise ValueError("Optimized XYZ atom elements/order do not match the mapped TPA input.")

    atom_map_rows = list(csv.DictReader(ATOM_MAP.open(newline="", encoding="utf-8-sig")))
    atom_map_rows.sort(key=lambda row: int(row["index_1based"]))
    if [(row["atom_name"], row["element"].upper()) for row in atom_map_rows] != EXPECTED_ATOMS:
        raise ValueError("Atom-map CSV differs from the fixed 17-atom TPA contract.")

    molecule = Molecule.read_xyz_string("\n".join(lines))
    molecule.set_charge(-1)
    molecule.set_multiplicity(1)
    basis = MolecularBasis.read(molecule, "6-31G**")

    driver = RespChargesDriver()
    driver.filename = str(OUTPUT_DIR / "veloxchem_resp")
    driver.xcfun = "HF"
    driver.net_charge = TARGET_CHARGE
    driver.multiplicity = 1
    driver.grid_type = "mk"
    driver.number_layers = 4
    driver.density = 1.0
    driver.equal_charges = [[16, 17]]
    driver.weak_restraint = 0.0005
    driver.strong_restraint = 0.001
    driver.fitting_max_iter = 50
    driver.fitting_threshold = 1.0e-6
    charges = driver.compute(molecule, basis=basis)
    if charges is None:
        raise RuntimeError("VeloxChem returned no charge array on this MPI rank.")
    charges = np.asarray(charges, dtype=float).reshape(-1)
    if charges.size != len(EXPECTED_ATOMS) or not np.isfinite(charges).all():
        raise RuntimeError("RESP output has the wrong length or non-finite values.")
    total_charge = float(charges.sum())
    o3_o4_delta = float(charges[15] - charges[16])
    checks = {
        "17_finite_partial_charges": charges.size == 17 and bool(np.isfinite(charges).all()),
        "charge_sum_is_minus_one": abs(total_charge - TARGET_CHARGE) <= CHARGE_TOLERANCE,
        "O3_O4_equal_charge_constraint_satisfied": abs(o3_o4_delta) <= EQUALITY_TOLERANCE,
        "O3_O4_formal_equivalence_group_indices_16_17": driver.equal_charges == [[16, 17]],
    }
    if not all(checks.values()):
        raise RuntimeError(f"RESP charge output failed validation: {checks}; sum={total_charge}")

    with CHARGES_CSV.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["index_1based", "atom_name", "element", "partial_charge_e"])
        for index, ((name, element), charge) in enumerate(zip(EXPECTED_ATOMS, charges), 1):
            writer.writerow([index, name, element, f"{charge:.10f}"])
    report = {
        "schema": "mhetase_tpa_product_resp_charge_fit_v1",
        "status": "RESP_COMPLETED__PARAMETER_REVIEW_REQUIRED",
        "input_xyz": str(XYZ_IN),
        "input_atom_map_csv": str(ATOM_MAP),
        "output_csv": str(CHARGES_CSV),
        "software": f"VeloxChem {getattr(veloxchem, '__version__', 'version-not-exposed-by-package')} ",
        "method": "RHF/6-31G** electrostatic potential; two-stage Merz-Kollman RESP",
        "formal_charge_e": -1,
        "partial_charge_sum_e": total_charge,
        "O3_O4_charge_difference_e": o3_o4_delta,
        "equal_charge_indices_1based": [16, 17],
        "settings": {
            "grid_type": driver.grid_type,
            "number_layers": driver.number_layers,
            "density_points_per_angstrom_squared": driver.density,
            "weak_restraint": driver.weak_restraint,
            "strong_restraint": driver.strong_restraint,
            "fitting_max_iter": driver.fitting_max_iter,
            "fitting_threshold": driver.fitting_threshold,
        },
        "checks": checks,
        "charges_e": [float(value) for value in charges],
        "scientific_review": {
            "status": "pending",
            "reviewed_by": None,
            "review_date": None,
            "review_notes": None,
        },
        "limitations": [
            "Product-fragment RESP charges only; this does not provide GAFF2 bonded/LJ/1-4 parameters.",
            "Charges require scientific review of geometry, charge protocol, fit residuals, and compatibility before use.",
            "This is not the paper's QM/MM reaction path and cannot set the EVB Morse, coupling, or state-offset parameters.",
        ],
    }
    report["software"] = report["software"].strip()
    CHARGES_JSON.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": report["status"], "charges_csv": str(CHARGES_CSV), "report": str(CHARGES_JSON)}, indent=2))


if __name__ == "__main__":
    main()
