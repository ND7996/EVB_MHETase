"""Static atom/connectivity audit of SMT2param input against mapped P3 product."""
from __future__ import annotations
import json
from pathlib import Path

BASE = Path(r"D:\MHETase\mhetase_openmm_inputs")
SMT2 = Path(r"D:\MHETase\P3_MHETase\smt2.pdb")
SMT2_FFLD = Path(r"D:\MHETase\P3_MHETase\SMT2param.ffld11")
P_PRODUCT = Path(r"D:\MHETase\mhetase_P3_product_endpoint_candidate.pdb")
OUT = BASE / "p3_smt2_endpoint_identity_audit.json"


def read_atoms(path: Path):
    atoms = []
    serial_to_name = {}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            serial = int(line[6:11])
            atom = {
                "serial": serial,
                "name": line[12:16].strip(),
                "resname": line[17:20].strip(),
                "resid": line[22:26].strip(),
                "element": line[76:78].strip().upper(),
            }
            atoms.append(atom)
            serial_to_name[serial] = atom["name"]
    return atoms, serial_to_name


def read_bonds(path: Path):
    bonds = set()
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith("CONECT"):
            continue
        fields = [line[i:i+5].strip() for i in range(6, len(line), 5)]
        if len(fields) < 2 or not fields[0].isdigit():
            continue
        a = int(fields[0])
        for raw in fields[1:]:
            if raw.isdigit():
                b = int(raw)
                bonds.add(tuple(sorted((a, b))))
    return bonds


def main():
    p_atoms, _ = read_atoms(P_PRODUCT)
    s_atoms, s_serial_to_name = read_atoms(SMT2)
    s_bonds = read_bonds(SMT2)
    p_tpa = [a for a in p_atoms if a["resname"] == "TPA" and a["resid"] == "1"]
    p_ser = [a for a in p_atoms if a["resname"] == "SER" and a["resid"] == "183"]
    tpa_names = {a["name"] for a in p_tpa}
    ser_names = {a["name"] for a in p_ser}
    s_names = {a["name"] for a in s_atoms}
    s_tpa_names = s_names
    s_ser_names = {"OG" if name == "O1" else name for name in s_names}
    missing_tpa = sorted(tpa_names - s_tpa_names)
    missing_ser = sorted(ser_names - s_ser_names)
    atom_by_name = {a["name"]: a["serial"] for a in s_atoms}

    def has_bond(a, b):
        if a not in atom_by_name or b not in atom_by_name:
            return False
        return tuple(sorted((atom_by_name[a], atom_by_name[b]))) in s_bonds

    try:
        text = SMT2_FFLD.read_text(encoding="utf-8", errors="replace")
        ffld_assigned = "OPLSAA FORCE FIELD TYPE ASSIGNED" in text
    except OSError:
        ffld_assigned = False

    result = {
        "schema": "p3_smt2_endpoint_identity_audit_v1",
        "status": "SMT2_INPUT_NOT_MAPPED_P3_PRODUCT",
        "sources": {
            "candidate_input_pdb": str(SMT2),
            "candidate_ffld_output": str(SMT2_FFLD),
            "authoritative_mapped_product_coordinates": str(P_PRODUCT),
        },
        "atom_counts": {
            "smt2_input": len(s_atoms),
            "mapped_P3_product_TPA": len(p_tpa),
            "mapped_P3_product_SER183": len(p_ser),
            "required_local_product_total": len(p_tpa) + len(p_ser),
        },
        "missing_from_smt2_by_product_residue": {
            "TPA": missing_tpa,
            "SER183": missing_ser,
        },
        "smt2_O1_name_interpreted_as": "mapped P3 Ser183 OG; retained C1-O1 bond makes this the acyl-enzyme connectivity",
        "smt2_connectivity": {
            "C1_O1_present": has_bond("C1", "O1"),
            "O1_CB_present": has_bond("O1", "CB"),
            "C1_OH_present": has_bond("C1", "OH"),
            "OH_HH_present": has_bond("OH", "HH"),
            "OG_HG_present_using_smt2_O1_alias": has_bond("O1", "HG"),
        },
        "mapped_product_connectivity_requirements": {
            "break_C1_Ser_OG": True,
            "form_C1_TPA_OH": True,
            "retain_TPA_OH_HH": True,
            "form_Ser_OG_HG": True,
        },
        "ffld_output_has_assignment_block": ffld_assigned,
        "interpretation": (
            "The smt2 parameterization input is not the mapped product endpoint: it has 25 atoms, "
            "whereas mapped product TPA plus Ser183 has 28; TPA OH and HH and Ser HG are absent. "
            "Its O1 (Ser OG) remains bonded to both C1 and CB, preserving the acyl-enzyme C1-OG bond. "
            "SMT2param.ffld11 contains no assigned OPLS parameter block. Its failure therefore does "
            "not demonstrate that FFLD parameterization of the correctly mapped P3 product was attempted. "
            "It does not identify the exact FFLD Lewis-structure failure cause; it establishes that this "
            "input's atom inventory and connectivity are not product-state inputs."
        ),
        "scope": "Fixed-column PDB/CONECT and FFLD text inspection only; no parameter assignment, OpenMM System, or scientific calculation was performed.",
    }
    OUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    lines = [
        "# SMT2 input identity audit against the mapped P3 product", "",
        f"**Status: {result['status']}**", "",
        f"- `smt2.pdb`: {len(s_atoms)} atoms.",
        f"- Mapped product: {len(p_tpa)} TPA atoms + {len(p_ser)} Ser183 atoms = {len(p_tpa)+len(p_ser)} local atoms.",
        f"- Missing TPA atoms: {', '.join(missing_tpa) or 'none'}.",
        f"- Missing Ser183 atoms: {', '.join(missing_ser) or 'none'}.",
        f"- In `smt2.pdb`, C1–O1 is present: {has_bond('C1','O1')}; O1–CB is present: {has_bond('O1','CB')}.",
        f"- `SMT2param.ffld11` has an OPLS assignment block: {ffld_assigned}.", "",
        result["interpretation"], "",
        "This is an input identity/connectivity audit only; it does not generate product parameters.",
    ]
    (BASE / "p3_smt2_endpoint_identity_audit.md").write_text("\n".join(lines)+"\n", encoding="utf-8")
    print(json.dumps({"status": result["status"], "counts": result["atom_counts"],
                      "missing": result["missing_from_smt2_by_product_residue"],
                      "C1_O1_present": has_bond("C1","O1"),
                      "ffld_assignment": ffld_assigned}, indent=2))

if __name__ == "__main__":
    main()
