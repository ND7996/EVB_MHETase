"""Static audit of product TPA SDF atom mapping, coordinates, charges and bonds.

This script parses only the local JSON/PDB/SDF text records. It does not invoke
RDKit/OpenFF, derive parameters, optimize structures, or run any simulation.
Run from the workspace root with: python mhetase_openmm_inputs/audit_tpa_sdf_inputs.py
"""
from __future__ import annotations

import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
PKG = Path(__file__).resolve().parent
SPEC = json.loads((PKG / "tpa_product_parameterization_input.json").read_text())
PDB = ROOT / "mhetase_product_geometry_candidate.pdb"


def read_product_pdb() -> dict[int, tuple[str, str, tuple[float, float, float]]]:
    atoms = {}
    for line in PDB.read_text().splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        if line[17:20].strip() != "TPA" or line[21:22] != "Z" or line[22:26].strip() != "1":
            continue
        serial = int(line[6:11])
        xyz = tuple(float(line[a:b]) for a, b in ((30, 38), (38, 46), (46, 54)))
        atoms[serial] = (line[12:16].strip(), line[76:78].strip(), xyz)
    return atoms


def parse_v2000(path: Path):
    lines = path.read_text().splitlines()
    counts_i = next(i for i, line in enumerate(lines) if "V2000" in line)
    atom_count, bond_count = int(lines[counts_i][:3]), int(lines[counts_i][3:6])
    atom_lines = lines[counts_i + 1 : counts_i + 1 + atom_count]
    bond_lines = lines[counts_i + 1 + atom_count : counts_i + 1 + atom_count + bond_count]
    atoms = []
    for line in atom_lines:
        atoms.append({
            "xyz": tuple(float(line[a:b]) for a, b in ((0, 10), (10, 20), (20, 30))),
            "element": line[31:34].strip(),
        })
    bonds = {}
    for line in bond_lines:
        a, b, order = int(line[:3]), int(line[3:6]), int(line[6:9])
        bonds[tuple(sorted((a, b)))] = order
    formal_charges = {}
    for line in lines[counts_i + 1 + atom_count + bond_count :]:
        if line.startswith("M  CHG"):
            fields = line.split()
            n = int(fields[2])
            for j in range(n):
                formal_charges[int(fields[3 + 2 * j])] = int(fields[4 + 2 * j])
    atom_names = None
    for i, line in enumerate(lines):
        if "<ATOM_INDEX_TO_NAME>" in line and i + 1 < len(lines):
            atom_names = {}
            for item in lines[i + 1].split(";"):
                idx, name = item.split(":", 1)
                atom_names[int(idx)] = name
            break
    return atoms, bonds, formal_charges, atom_names


def main() -> None:
    pdb_atoms = read_product_pdb()
    if len(pdb_atoms) != 17:
        raise SystemExit(f"FAIL: expected 17 PDB TPA atoms; found {len(pdb_atoms)}")
    spec_atoms = SPEC["atoms"]
    if len(spec_atoms) != 17 or len({a["name"] for a in spec_atoms}) != 17:
        raise SystemExit("FAIL: JSON must contain 17 uniquely named TPA atoms")

    for sdf_name in ("tpa_product_O3_negative.sdf", "tpa_product_O4_negative.sdf",
                     "tpa_product_O3_negative_3D.sdf", "tpa_product_O4_negative_3D.sdf"):
        atoms, bonds, charges, names = parse_v2000(PKG / sdf_name)
        errors = []
        if len(atoms) != 17 or len(bonds) != 17:
            errors.append(f"counts are {len(atoms)} atoms/{len(bonds)} bonds, expected 17/17")
        if names is None or len(names) != 17:
            errors.append("ATOM_INDEX_TO_NAME record missing/incomplete")
        else:
            for item in spec_atoms:
                idx = item["parameterization_atom_index"]
                if names.get(idx) != item["name"]:
                    errors.append(f"atom {idx}: SDF name {names.get(idx)} != JSON {item['name']}")
                serial = item["P_PDB_serial"]
                pdb_atom = pdb_atoms.get(serial)
                if pdb_atom is None:
                    errors.append(f"PDB serial {serial} absent")
                    continue
                if pdb_atom[:2] != (item["name"], item["element"]):
                    errors.append(f"PDB serial {serial} identity {pdb_atom[:2]} != JSON {(item['name'], item['element'])}")
                sdf_atom = atoms[idx - 1]
                if sdf_atom["element"] != item["element"]:
                    errors.append(f"SDF atom {idx} element {sdf_atom['element']} != JSON {item['element']}")
                max_delta = max(abs(x - y) for x, y in zip(sdf_atom["xyz"], pdb_atom[2]))
                if max_delta > 0.0011:
                    errors.append(f"atom {idx} coordinate mismatch {max_delta:.4f} A")
        total_charge = sum(charges.values())
        if total_charge != -1:
            errors.append(f"formal charge sum is {total_charge}, expected -1")
        localized = "O3" in sdf_name
        o3_idx, o4_idx, c8_idx = 16, 17, 15
        expected_charges = {o3_idx: -1} if localized else {o4_idx: -1}
        if charges != expected_charges:
            errors.append(f"localized formal-charge record {charges} != expected {expected_charges}")
        expected_orders = (
            {(15, 16): 1, (15, 17): 2} if localized else {(15, 16): 2, (15, 17): 1}
        )
        if any(bonds.get(pair) != order for pair, order in expected_orders.items()):
            errors.append(f"C8/O3/O4 resonance bond orders incorrect: {[(p, bonds.get(p)) for p in expected_orders]}")
        # Ensure all atom-name references in the JSON graph correspond to SDF bonds.
        index = {a["name"]: a["parameterization_atom_index"] for a in spec_atoms}
        for bond in SPEC["bonds_by_atom_name"]:
            a, b = (index[n] for n in bond["atoms"])
            if tuple(sorted((a, b))) not in bonds:
                errors.append(f"JSON bond {bond['atoms']} absent from SDF")
        if errors:
            print(f"FAIL {sdf_name}")
            for error in errors:
                print(f"  - {error}")
        else:
            print(f"PASS {sdf_name}: 17 atoms, 17 bonds, atom names/order and PDB coordinates match, formal charge -1, localized C8 resonance form encoded")


if __name__ == "__main__":
    main()
