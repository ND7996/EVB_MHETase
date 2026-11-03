"""Correct the P3 TPA geometry CSV serial references against the current endpoint PDB."""
from __future__ import annotations
import csv, json
from pathlib import Path

ROOT = Path(r"D:\MHETase")
PDB = ROOT / "mhetase_P3_product_endpoint_candidate.pdb"
CSV_PATH = ROOT / "mhetase_openmm_inputs" / "TPA_parameterization_P3_geometry" / "TPA_product_P3_geometry_atom_map.csv"
AUDIT = CSV_PATH.with_name("p3_TPA_product_geometry_atom_map_serial_audit.json")


def main():
    pdb_atoms = {}
    for line in PDB.read_text(encoding="ascii").splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and line[17:20].strip() == "TPA":
            name = line[12:16].strip()
            if name in pdb_atoms:
                raise ValueError(f"Duplicate atom {name} in final P3 TPA residue")
            pdb_atoms[name] = {
                "serial": int(line[6:11]),
                "element": line[76:78].strip().upper(),
                "xyz": [float(line[i:i+8]) for i in (30, 38, 46)],
                "chain": line[21].strip(),
                "resid": int(line[22:26]),
            }
    with CSV_PATH.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        fields = reader.fieldnames
        rows = list(reader)
    if not fields or "P_PDB_serial" not in fields:
        raise ValueError("Atom map CSV lacks P_PDB_serial column")
    if set(pdb_atoms) != {row["atom_name"] for row in rows}:
        raise ValueError("CSV atom inventory does not exactly match final P3 TPA residue")
    corrections = []
    max_abs_delta = 0.0
    for row in rows:
        name = row["atom_name"]
        atom = pdb_atoms[name]
        if row["element"].upper() != atom["element"]:
            raise ValueError(f"Element mismatch for {name}")
        deltas = [abs(float(row[k]) - v) for k, v in zip(("P3_x_A", "P3_y_A", "P3_z_A"), atom["xyz"])]
        max_abs_delta = max(max_abs_delta, *deltas)
        if max(deltas) > 0.0011:
            raise ValueError(f"P3 coordinates in atom map disagree for {name}: {deltas}")
        old = int(row["P_PDB_serial"])
        new = atom["serial"]
        if old != new:
            corrections.append({"atom_name": name, "old_serial": old, "current_P3_serial": new,
                               "P_chain": atom["chain"], "P_resid": atom["resid"]})
            row["P_PDB_serial"] = str(new)
    with CSV_PATH.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    report = {
        "schema": "p3_tpa_product_atom_map_serial_audit_v1",
        "status": "SERIAL_REFERENCES_CORRECTED_COORDINATES_MATCH",
        "source_endpoint_pdb": str(PDB),
        "corrected_csv": str(CSV_PATH),
        "atom_count": len(rows),
        "coordinate_max_abs_delta_angstrom": max_abs_delta,
        "serial_mismatches_corrected": len(corrections),
        "corrections": corrections,
        "scope": "Static PDB/CSV identity and coordinate check only; no QM, force-field assignment, OpenMM System, or energy calculation.",
    }
    AUDIT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": report["status"], "atom_count": report["atom_count"],
                      "coordinate_max_abs_delta_angstrom": max_abs_delta,
                      "serial_mismatches_corrected": len(corrections),
                      "audit": str(AUDIT)}, indent=2))

if __name__ == "__main__":
    main()
