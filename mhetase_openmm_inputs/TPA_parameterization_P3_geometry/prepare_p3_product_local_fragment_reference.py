"""Extract the mapped P3 TPA+Ser183 product geometry and R/P atom references."""
from __future__ import annotations
import csv, gzip, json
from pathlib import Path

ROOT = Path(r"D:\MHETase")
BASE = ROOT / "mhetase_openmm_inputs"
OUTDIR = BASE / "TPA_parameterization_P3_geometry"
PDB_IN = ROOT / "mhetase_P3_product_endpoint_candidate.pdb"
MAP_IN = ROOT / "mhetase_P3_R_to_P_mapping.json.gz"
SDF_O3 = BASE / "p3_TPA_product_O3_negative_geometry.sdf"
SDF_O4 = BASE / "p3_TPA_product_O4_negative_geometry.sdf"
SER_TEMPLATE = ROOT / "P3_product_ser_same_source_parameter_candidate.json"
PDB_OUT = OUTDIR / "mhetase_P3_product_TPA_SER183_local_28atom_geometry_only.pdb"
CSV_OUT = OUTDIR / "mhetase_P3_product_TPA_SER183_local_28atom_atom_map.csv"
JSON_OUT = OUTDIR / "mhetase_P3_product_TPA_SER183_local_28atom_manifest.json"
TPA_NAMES = {"C1", "O2", "OH", "HH", "C2", "C3", "H3", "C4", "H4", "C5", "C6", "H6", "C7", "H7", "C8", "O3", "O4"}
SER_NAMES = {"N", "H", "CA", "HA", "CB", "HB2", "HB3", "OG", "HG", "C", "O"}


def parse_atom(line: str):
    return {
        "line": line,
        "serial": int(line[6:11]),
        "name": line[12:16].strip(),
        "resname": line[17:20].strip(),
        "chain": line[21].strip(),
        "resid": int(line[22:26]),
        "element": line[76:78].strip().upper(),
        "xyz": [float(line[i:i+8]) for i in (30, 38, 46)],
    }


def main():
    with gzip.open(MAP_IN, "rt", encoding="utf-8") as stream:
        mapping = json.load(stream)
    p_to_r = {}
    for r_ref, p_ref in mapping["pairs"]:
        key = (str(p_ref[1]), int(p_ref[2]), str(p_ref[3]))
        if key in p_to_r:
            raise ValueError(f"Duplicate P mapping key: {key}")
        p_to_r[key] = r_ref

    records = []
    for line in PDB_IN.read_text(encoding="ascii").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        atom = parse_atom(line)
        if (atom["resname"], atom["chain"], atom["resid"]) in (("TPA", "Z", 1), ("SER", "1", 183)):
            records.append(atom)
    tpa = [a for a in records if a["resname"] == "TPA"]
    ser = [a for a in records if a["resname"] == "SER"]
    if {a["name"] for a in tpa} != TPA_NAMES or {a["name"] for a in ser} != SER_NAMES:
        raise ValueError(f"Product local inventory mismatch: TPA={sorted(a['name'] for a in tpa)}; Ser={sorted(a['name'] for a in ser)}")
    if len(records) != 28:
        raise ValueError(f"Expected 28 product local atoms, found {len(records)}")

    from rdkit import Chem
    for sdf in (SDF_O3, SDF_O4):
        mol = Chem.SDMolSupplier(str(sdf), removeHs=False, sanitize=True)[0]
        if mol is None or mol.GetNumAtoms() != 17 or Chem.GetFormalCharge(mol) != -1:
            raise ValueError(f"Invalid TPA molecule input: {sdf}")

    ser_data = json.loads(SER_TEMPLATE.read_text(encoding="utf-8"))
    ser_expected = set(ser_data["target_product_ser"]["expected_atom_names"])
    if ser_expected != SER_NAMES:
        raise ValueError("Same-source Ser candidate atom inventory does not match mapped P3 Ser183")

    lines = ["REMARK  Geometry-only extraction from the mapped final P3 product endpoint.",
             "REMARK  Use the accompanying CSV and TPA SDF for mapping/connectivity."]
    rows = []
    last_chain_res = None
    serial = 0
    for atom in records:
        this_chain_res = (atom["chain"], atom["resid"], atom["resname"])
        if last_chain_res is not None and this_chain_res != last_chain_res:
            lines.append(f"TER   {serial+1:5d}")
        serial += 1
        line = atom["line"]
        line = line[:6] + f"{serial:5d}" + line[11:]
        lines.append(line)
        last_chain_res = this_chain_res
        key = (atom["chain"], atom["resid"], atom["name"])
        if key not in p_to_r:
            raise ValueError(f"No R/P atom-map pair for product atom {key}")
        r_ref = p_to_r[key]
        rows.append({
            "local_serial": serial,
            "source_PDB_serial": atom["serial"],
            "P_state": "P",
            "P_chain": atom["chain"],
            "P_resid": atom["resid"],
            "P_resname": atom["resname"],
            "P_atom_name": atom["name"],
            "element": atom["element"],
            "R_state": r_ref[0],
            "R_chain": r_ref[1],
            "R_resid": r_ref[2],
            "R_atom_name": r_ref[3],
            "x_A": atom["xyz"][0], "y_A": atom["xyz"][1], "z_A": atom["xyz"][2],
        })
    lines.extend([f"TER   {serial+1:5d}", "END"])
    PDB_OUT.write_text("\n".join(lines) + "\n", encoding="ascii")
    with CSV_OUT.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    manifest = {
        "schema": "p3_product_local_fragment_geometry_handoff_v1",
        "status": "28_ATOM_GEOMETRY_AND_MAP_ONLY__NO_PRODUCT_PARAMETERS",
        "source_product_pdb": str(PDB_IN),
        "source_reactant_product_atom_map": str(MAP_IN),
        "files": {"pdb_geometry_only": str(PDB_OUT), "atom_map_csv": str(CSV_OUT),
                  "TPA_bond_order_input_O3": str(SDF_O3), "TPA_bond_order_input_O4": str(SDF_O4),
                  "same_source_Ser_parameter_candidate": str(SER_TEMPLATE)},
        "counts": {"total": len(rows), "TPA": len(tpa), "SER183": len(ser)},
        "TPA_microstate": {"formula": "C8H5O4-", "formal_charge_e": -1,
                           "bond_order_source": "O3/O4 localized resonance SDF alternatives"},
        "R_to_P_bond_changes": [
            "break R SMT183:C1-O1 (mapped P TPA:C1 to SER183:OG)",
            "form P TPA:C1-OH", "retain P TPA:OH-HH", "form P SER183:OG-HG",
            "R water HOH562:O/H1/H2 map to P TPA:OH/HH and SER183:HG"],
        "limitations": ["PDB is a coordinate/reference extract only; it does not encode all TPA bond orders.",
                        "Use the SDF alternatives for TPA bond order and the separate Ser candidate for internal Ser terms.",
                        "No FFLD/OPLS or GAFF parameters, OpenMM endpoint System, EVB term, or energy was generated.",
                        "The previous 25-atom smt2.pdb is not the product endpoint; see p3_smt2_endpoint_identity_audit.json."],
        "atom_count_check": "17 TPA + 11 Ser183 = 28, one-to-one R/P atom map",
    }
    JSON_OUT.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": manifest["status"], "counts": manifest["counts"],
                      "PDB": str(PDB_OUT), "map": str(CSV_OUT), "manifest": str(JSON_OUT)}, indent=2))

if __name__ == "__main__":
    main()
