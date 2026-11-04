from __future__ import annotations
import json
import re
from pathlib import Path
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
PKG = ROOT / "mhetase_openmm_inputs"
PDB = ROOT / "P3_outputs" / "solvation_candidate" / "mhetase_P3_P_solvated_coordinates_candidate.pdb"
SOURCES = {
    "O3": PKG / "tpa_product_O3_negative_3D.sdf",
    "O4": PKG / "tpa_product_O4_negative_3D.sdf",
}
EXPECTED = ["C1", "O2", "OH", "HH", "C2", "C3", "H3", "C4", "H4", "C5", "C6", "H6", "C7", "H7", "C8", "O3", "O4"]

def main():
    pdb_atoms = {}
    for line in PDB.read_text(encoding="ascii").splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and line[17:20].strip() == "TPA":
            name = line[12:16].strip()
            if name in pdb_atoms:
                raise ValueError(f"Duplicate TPA atom name in P3 PDB: {name}")
            pdb_atoms[name] = (line[76:78].strip().upper(), tuple(float(line[i:i+8]) for i in (30,38,46)))
    if set(pdb_atoms) != set(EXPECTED):
        raise ValueError(f"P3 TPA inventory mismatch: missing={sorted(set(EXPECTED)-set(pdb_atoms))}; extra={sorted(set(pdb_atoms)-set(EXPECTED))}")
    report = {"status": "P3_coordinate_mapped_parameterization_handoff_only", "source_pdb": str(PDB), "atom_order": EXPECTED, "states": {}}
    for label, source in SOURCES.items():
        supplier = Chem.SDMolSupplier(str(source), removeHs=False, sanitize=True)
        mol = supplier[0] if len(supplier) else None
        if mol is None or mol.GetNumAtoms() != len(EXPECTED) or mol.GetNumConformers() != 1:
            raise ValueError(f"Invalid product ligand source SDF: {source}")
        atommap = mol.GetProp("ATOM_INDEX_TO_NAME") if mol.HasProp("ATOM_INDEX_TO_NAME") else ""
        by_index = {}
        for item in atommap.split(";"):
            match = re.fullmatch(r"(\d+):([A-Za-z0-9]+)", item.strip())
            if not match:
                raise ValueError(f"Invalid ATOM_INDEX_TO_NAME property in {source}: {atommap!r}")
            by_index[int(match.group(1))-1] = match.group(2)
        if [by_index.get(i) for i in range(mol.GetNumAtoms())] != EXPECTED:
            raise ValueError(f"Atom order mismatch in {source}: {by_index}")
        conf = mol.GetConformer()
        max_delta = 0.0
        sum_sq = 0.0
        for idx, name in enumerate(EXPECTED):
            atom = mol.GetAtomWithIdx(idx)
            element = atom.GetSymbol().upper()
            pdb_element, xyz = pdb_atoms[name]
            if element != pdb_element:
                raise ValueError(f"Element mismatch for {name}: SDF={element}, PDB={pdb_element}")
            old = conf.GetAtomPosition(idx)
            d2 = sum((float(a)-b)**2 for a,b in zip(old,xyz))
            sum_sq += d2
            max_delta = max(max_delta, d2**0.5)
            conf.SetAtomPosition(idx, xyz)
            atom.SetProp("_TriposAtomName", name)
        out = PKG / f"p3_TPA_product_{label}_negative_geometry.sdf"
        mol.SetProp("_Name", f"P3_MHETase_TPA_product_{label}_negative")
        mol.SetProp("P3_GEOMETRY_SOURCE", str(PDB))
        mol.SetProp("PARAMETERIZATION_STATUS", "geometry_and_graph_input_only; no FF assignment generated")
        mol.SetProp("ATOM_INDEX_TO_NAME", ";".join(f"{i+1}:{name}" for i,name in enumerate(EXPECTED)))
        writer = Chem.SDWriter(str(out))
        writer.write(mol)
        writer.close()
        check = Chem.SDMolSupplier(str(out), removeHs=False, sanitize=True)[0]
        if check is None or check.GetNumAtoms() != 17 or Chem.GetFormalCharge(check) != -1:
            raise RuntimeError(f"Output SDF readback failed: {out}")
        report["states"][label] = {"input_sdf": str(source), "output_sdf": str(out), "atoms": 17, "formal_charge_e": Chem.GetFormalCharge(check), "source_coordinate_rmsd_angstrom": (sum_sq/17)**0.5, "source_coordinate_max_delta_angstrom": max_delta, "coordinate_replaced_from_p3_endpoint": True}
    report["limitations"] = ["This creates exact P3-frame ligand geometry inputs only.", "No FFLD/GAFF/OpenFF parameters, bonded terms, OpenMM System, EVB fit, or reaction-reference energies are generated.", "O3/O4 labels identify alternative localized carboxylate resonance inputs; compare parameter output and use a documented, validated choice."]
    out_report = PKG / "p3_TPA_product_geometry_handoff_audit.json"
    out_report.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(report, indent=2))

if __name__ == "__main__": main()


