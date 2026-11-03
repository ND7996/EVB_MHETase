from __future__ import annotations
import json
import re
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FILES = {
    "O3_negative": ROOT / "tpa_product_O3_negative_3D.sdf",
    "O4_negative": ROOT / "tpa_product_O4_negative_3D.sdf",
}
EXPECTED_NAMES = ["C1", "O2", "OH", "HH", "C2", "C3", "H3", "C4", "H4", "C5", "C6", "H6", "C7", "H7", "C8", "O3", "O4"]
OBABEL = shutil.which("obabel") or r"D:\MHETase\parameterization_toolchain\.local_tools\envs\mhetase-structure-tools\Library\bin\obabel.exe"

def parse_sdf(path: Path):
    lines = path.read_text(encoding="utf-8").splitlines()
    counts = lines[3]
    n_atoms, n_bonds = int(counts[:3]), int(counts[3:6])
    atoms = []
    for i, line in enumerate(lines[4:4+n_atoms], 1):
        atoms.append({"index": i, "element": line[31:34].strip()})
    bonds = {}
    start = 4 + n_atoms
    for line in lines[start:start+n_bonds]:
        a, b, order = int(line[:3]), int(line[3:6]), int(line[6:9])
        bonds[tuple(sorted((a, b)))] = order
    charges = {}
    names = None
    for i, line in enumerate(lines):
        if line.startswith("M  CHG"):
            parts = line.split(); n = int(parts[2])
            for j in range(n):
                charges[int(parts[3 + 2*j])] = int(parts[4 + 2*j])
        if line.startswith(">  <ATOM_INDEX_TO_NAME>") and i + 1 < len(lines):
            names = {int(pair.split(":", 1)[0]): pair.split(":", 1)[1] for pair in lines[i+1].split(";")}
    return {"counts": {"atoms": n_atoms, "bonds": n_bonds}, "atoms": atoms, "bonds": bonds, "charges": charges, "names": names}

def canonical_smiles(path: Path):
    p = subprocess.run([OBABEL, str(path), "-ocan"], capture_output=True, text=True, check=True)
    row = next((x.strip() for x in p.stdout.splitlines() if x.strip()), "")
    return row.split("\t", 1)[0]

results = {}
for label, path in FILES.items():
    d = parse_sdf(path)
    names = d["names"]
    assert d["counts"] == {"atoms": 17, "bonds": 17}, (label, d["counts"])
    assert [names[i] for i in range(1, 18)] == EXPECTED_NAMES, label
    assert sum(d["charges"].values()) == -1, label
    assert set(d["charges"].values()) == {-1}, label
    order = lambda a, b: d["bonds"].get(tuple(sorted((EXPECTED_NAMES.index(a)+1, EXPECTED_NAMES.index(b)+1))))
    assert order("C1", "O2") == 2 and order("C1", "OH") == 1 and order("OH", "HH") == 1, label
    assert order("C8", "O3") in (1, 2) and order("C8", "O4") in (1, 2), label
    assert {order("C8", "O3"), order("C8", "O4")} == {1, 2}, label
    negative_atoms = [names[i] for i, q in d["charges"].items() if q == -1]
    expected_negative = {"O3_negative": "O3", "O4_negative": "O4"}[label]
    assert negative_atoms == [expected_negative], (label, negative_atoms)
    smiles = canonical_smiles(path)
    results[label] = {"file": path.name, "atom_count": 17, "bond_count": 17, "atom_names_in_order": EXPECTED_NAMES, "explicit_formal_charge_e": -1, "localized_negative_atom": negative_atoms[0], "C1_O2_order": order("C1", "O2"), "C1_OH_order": order("C1", "OH"), "OH_HH_order": order("OH", "HH"), "C8_O3_order": order("C8", "O3"), "C8_O4_order": order("C8", "O4"), "openbabel_canonical_smiles": smiles}
assert results["O3_negative"]["openbabel_canonical_smiles"] == results["O4_negative"]["openbabel_canonical_smiles"]
version = subprocess.run([OBABEL, "-V"], capture_output=True, text=True, check=True)
version_text = (version.stdout + version.stderr).strip()
report = {"schema": "mhetase_p3_tpa_openbabel_independent_structure_audit_v1", "status": "PASS_STRUCTURE_ONLY_NO_PARAMETERIZATION", "openbabel_version": version_text, "scope": "Read SDF V2000 atom/bond/formal-charge records and compare Open Babel canonical SMILES for the O3/O4 localized carboxylate alternatives. No partial charges or force-field values are accepted from Open Babel.", "forms": results, "conclusion": "Both 17-atom/17-bond TPA monoanion representations preserve the same mapped product graph and formal charge -1. The O3/O4 alternatives differ only in the localized formal charge and C8-O3/C8-O4 bond-order representation; Open Babel canonicalizes them to the same molecular graph. This does not determine a partial-charge model or force-field parameters."}
(ROOT / "p3_tpa_openbabel_structure_audit.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
md = ["# Independent Open Babel check of P3 product TPA structures", "", "**Result:** both SDF alternatives pass a structure-only parse and canonical-graph comparison. No partial charges or force-field parameters were generated.", "", f"Open Babel: `{version_text}`", "", "| Input | Atoms / bonds | Formal charge | Localized negative atom | C8–O3 / C8–O4 | Canonical graph |", "|---|---:|---:|---|---|---|"]
for k, x in results.items():
    md.append(f"| `{x['file']}` | {x['atom_count']} / {x['bond_count']} | {x['explicit_formal_charge_e']} | {x['localized_negative_atom']} | {x['C8_O3_order']} / {x['C8_O4_order']} | Same as other input |")
md += ["", "Both retain C1=O2, C1–OH and OH–HH in the mapped product fragment. The O3/O4 alternatives have identical Open Babel canonical SMILES, so they are resonance-localized graph representations of the same monoanion. The audit script checks the SDF atom-name order, explicit formal-charge record, key bond orders and Open Babel canonical output.", "", "**Boundary:** Open Babel canonicalization validates molecular identity only. It does not provide product RESP charges, OPLS/GAFF bonded or Lennard-Jones parameters, or EVB reactive terms. Any atomic charges printed by Open Babel reporting plugins are intentionally excluded from this audit.", ""]
(ROOT / "p3_tpa_openbabel_structure_audit.md").write_text("\n".join(md), encoding="utf-8")
print(json.dumps({"status": report["status"], "openbabel": version_text, "canonical_graphs_equal": True, "files": ["p3_tpa_openbabel_structure_audit.json", "p3_tpa_openbabel_structure_audit.md"]}, indent=2))


