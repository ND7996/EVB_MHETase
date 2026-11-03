"""Prepare/run isolated TPA product geometry optimization with Psi4.

This script performs a QM optimization only when explicitly run. It does not
fit RESP charges, assign GAFF2 parameters, build an OpenMM System, or run EVB.
The geometry and atom order are taken from the audited P3-mapped O3-localized
TPA SDF. This isolated-molecule job is a proposed product-parameter extension,
not the paper's protein QM/MM reaction-path calculation.
"""
from __future__ import annotations

import json
import csv
from pathlib import Path

from rdkit import Chem
import psi4


ROOT = Path(r"D:\MHETase")
WORK = ROOT / "mhetase_openmm_inputs"
GEOM_DIR = WORK / "TPA_parameterization_P3_geometry"
SDF = WORK / "p3_TPA_product_O3_negative_geometry.sdf"
ATOM_MAP = GEOM_DIR / "TPA_product_P3_geometry_atom_map.csv"
OUTPUT_DIR = GEOM_DIR / "qm_resp_run"
XYZ_OUT = OUTPUT_DIR / "TPA_product_O3_B3LYP_6-31plusGd_optimized.xyz"
REPORT_OUT = OUTPUT_DIR / "TPA_product_O3_B3LYP_6-31plusGd_optimization.json"
EXPECTED_ATOM_NAMES = [
    "C1", "O2", "OH", "HH", "C2", "C3", "H3", "C4", "H4",
    "C5", "C6", "H6", "C7", "H7", "C8", "O3", "O4",
]


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    mol = Chem.MolFromMolFile(str(SDF), removeHs=False, sanitize=True)
    if mol is None or mol.GetNumAtoms() != len(EXPECTED_ATOM_NAMES):
        raise ValueError(f"Expected the mapped 17-atom TPA SDF: {SDF}")
    if Chem.GetFormalCharge(mol) != -1 or mol.GetNumConformers() != 1:
        raise ValueError("Input must be the 3D TPA monoanion, formal charge −1.")
    atom_map = mol.GetProp("ATOM_INDEX_TO_NAME").split(";")
    observed_names = [item.split(":", 1)[1] for item in atom_map]
    if observed_names != EXPECTED_ATOM_NAMES:
        raise ValueError(f"Unexpected mapped SDF atom order: {observed_names}")
    with ATOM_MAP.open(newline="", encoding="utf-8-sig") as handle:
        atom_rows = list(csv.DictReader(handle))
    atom_rows.sort(key=lambda row: int(row["index_1based"]))
    expected_pairs = [
        (name, atom.GetSymbol().upper())
        for name, atom in zip(EXPECTED_ATOM_NAMES, mol.GetAtoms())
    ]
    if [(row["atom_name"], row["element"].upper()) for row in atom_rows] != expected_pairs:
        raise ValueError("SDF atom order/elements do not match the mapped atom-map CSV.")

    conformer = mol.GetConformer()
    geometry_rows = []
    for index, atom in enumerate(mol.GetAtoms()):
        xyz = conformer.GetAtomPosition(index)
        geometry_rows.append(
            f"{atom.GetSymbol():2s} {xyz.x: .10f} {xyz.y: .10f} {xyz.z: .10f}"
        )
    geometry = "\n".join(
        ["-1 1", *geometry_rows, "units angstrom", "no_com", "no_reorient", "symmetry c1"]
    )

    psi4.set_memory("4 GB")
    psi4.core.set_num_threads(4)
    psi4.set_output_file(str(OUTPUT_DIR / "psi4_geometry_optimization.out"), False)
    molecule = psi4.geometry(geometry)
    psi4.set_options(
        {
            "basis": "6-31+G(d)",
            "reference": "rhf",
            "scf_type": "df",
            "e_convergence": 8,
            "d_convergence": 8,
            "g_convergence": "gau_tight",
            "dft_radial_points": 99,
            "dft_spherical_points": 590,
            "geom_maxiter": 100,
        }
    )
    energy_hartree, wavefunction = psi4.optimize(
        "b3lyp", molecule=molecule, return_wfn=True
    )
    final_molecule = wavefunction.molecule()
    coordinates_angstrom = (
        final_molecule.geometry().np * psi4.constants.bohr2angstroms
    )
    if final_molecule.natom() != len(EXPECTED_ATOM_NAMES):
        raise RuntimeError("Psi4 optimization changed the expected atom count.")
    if [final_molecule.symbol(i).strip().upper() for i in range(final_molecule.natom())] != [
        atom.GetSymbol().upper() for atom in mol.GetAtoms()
    ]:
        raise RuntimeError("Psi4 output atom order/elements differ from the mapped SDF.")
    xyz_lines = [str(final_molecule.natom()), "Optimized with Psi4 B3LYP/6-31+G(d); order from mapped P3 SDF"]
    xyz_lines.extend(
        f"{final_molecule.symbol(i):2s} {row[0]: .10f} {row[1]: .10f} {row[2]: .10f}"
        for i, row in enumerate(coordinates_angstrom)
    )
    XYZ_OUT.write_text("\n".join(xyz_lines) + "\n", encoding="ascii")
    report = {
        "schema": "mhetase_tpa_product_psi4_geometry_optimization_v1",
        "status": "QM_GEOMETRY_OPTIMIZATION_COMPLETED__NOT_RESP_OR_GAFF2",
        "input_sdf": str(SDF),
        "input_atom_map_csv": str(ATOM_MAP),
        "output_xyz": str(XYZ_OUT),
        "output_log": str(OUTPUT_DIR / "psi4_geometry_optimization.out"),
        "method": "B3LYP/6-31+G(d)",
        "software": f"Psi4 {psi4.__version__}",
        "charge_e": -1,
        "multiplicity": 1,
        "energy_hartree": float(energy_hartree),
        "atom_order": EXPECTED_ATOM_NAMES,
        "limitations": [
            "Isolated-fragment geometry optimization only; it is not a QM/MM reaction path or an EVB reference surface.",
            "No RESP charges or GAFF2 terms are generated by this script.",
            "Review optimization convergence and product microstate before charge fitting.",
        ],
    }
    REPORT_OUT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": report["status"], "xyz": str(XYZ_OUT), "report": str(REPORT_OUT)}, indent=2))


if __name__ == "__main__":
    main()
