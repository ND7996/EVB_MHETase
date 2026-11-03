from __future__ import annotations
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parent
sys.path.insert(0, r"D:\EVBOpenMM\src")
from openmm import app
from evbopenmm.parameterizer.opls import parse_ffld

PDB_PATH = PROJECT / "P3_MHETase" / "initial_structure.pdb"
FFLD_PATH = PROJECT / "P3_MHETase" / "SMT_param.log"
TPA_SDF = ROOT / "tpa_product_O3_negative_3D.sdf"
SER_JSON = ROOT / "p3_product_ser_same_source_parameter_candidate.json"

def sdf_explicit_formal_charge(path: Path):
    lines = path.read_text(encoding="utf-8").splitlines()
    n_atoms, n_bonds = int(lines[3][:3]), int(lines[3][3:6])
    charges = {}
    start = 4 + n_atoms + n_bonds
    for line in lines[start:]:
        if line.startswith("M  CHG"):
            fields = line.split(); count = int(fields[2])
            for j in range(count):
                charges[int(fields[3+2*j])] = int(fields[4+2*j])
    return n_atoms, sum(charges.values()), charges

pdb = app.PDBFile(str(PDB_PATH))
ff = parse_ffld(FFLD_PATH)
atoms = list(pdb.topology.atoms())
if len(atoms) != len(ff.atoms):
    raise ValueError("PDB/FFLD atom-order map length mismatch")
residue_atoms = {}
for atom in atoms:
    residue_atoms.setdefault((atom.residue.name, atom.residue.id), []).append(atom.index)

def residue_charge(key):
    idx = residue_atoms[key]
    return len(idx), sum(ff.atoms[i].charge for i in idx)

r_smt_n, r_smt_q = residue_charge(("SMT", "183"))
r_wat_n, r_wat_q = residue_charge(("HOH", "616"))
p_tpa_n, p_tpa_q, formal_records = sdf_explicit_formal_charge(TPA_SDF)
ser = json.loads(SER_JSON.read_text(encoding="utf-8"))
p_ser_atoms = ser["candidate_template"]["atoms"]
p_ser_q = sum(x["charge_e"] for x in p_ser_atoms)

assert (r_smt_n, r_wat_n, p_tpa_n, len(p_ser_atoms)) == (25, 3, 17, 11)
assert abs(r_smt_q - (-1.0)) < 1e-6
assert abs(r_wat_q) < 1e-6
assert p_tpa_q == -1
assert abs(p_ser_q) < 1e-9
r_local_q = r_smt_q + r_wat_q
p_local_q = p_tpa_q + p_ser_q
assert abs(r_local_q - p_local_q) < 1e-6

result = {
  "schema": "mhetase_p3_local_endpoint_charge_conservation_audit_v1",
  "status": "PASS_LOCAL_NET_CHARGE_CONSERVATION__PRODUCT_PARTIAL_CHARGES_UNASSIGNED",
  "inputs": {"reactant_pdb": str(PDB_PATH), "reactant_ffld_log": str(FFLD_PATH), "product_tpa_sdf": str(TPA_SDF), "product_ser_candidate": str(SER_JSON)},
  "reactant_local_group": {
    "SMT183_acyl_Ser_TPA": {"atom_count": r_smt_n, "FFLD_partial_charge_sum_e": round(r_smt_q, 8)},
    "HOH616_attacking_water": {"atom_count": r_wat_n, "FFLD_partial_charge_sum_e": round(r_wat_q, 8)},
    "combined_atom_count": r_smt_n + r_wat_n,
    "combined_charge_e": round(r_local_q, 8)
  },
  "product_local_group": {
    "TPA_monoanion": {"atom_count": p_tpa_n, "explicit_SDF_formal_charge_e": p_tpa_q, "partial_charges_assigned": False},
    "regenerated_Ser183": {"atom_count": len(p_ser_atoms), "same_source_candidate_partial_charge_sum_e": round(p_ser_q, 8), "candidate_approved_for_P": False},
    "combined_atom_count": p_tpa_n + len(p_ser_atoms),
    "combined_charge_e": round(p_local_q, 8)
  },
  "atom_count_match": (r_smt_n + r_wat_n) == (p_tpa_n + len(p_ser_atoms)) == 28,
  "local_net_charge_conserved": abs(r_local_q - p_local_q) < 1e-6,
  "limitations": [
    "This is local fragment charge arithmetic only; it does not establish product atom partial charges.",
    "TPA has only an explicit formal charge in the SDF; it has no RESP/OPLS partial-charge set.",
    "The Ser parameters are a same-source standard-residue candidate, not an approved P-site record; peptide-boundary interactions remain unaudited.",
    "The audit does not resolve the whole-system disulfide charge correction or production endpoint System construction."
  ]
}
(ROOT / "p3_local_endpoint_charge_conservation_audit.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
md = [
  "# P3 local endpoint charge-conservation audit", "",
  "**Result:** the mapped 28-atom reactive fragment conserves net charge between R and P, based on the present R FFLD assignment, the TPA SDF formal charge, and the same-source standard Ser candidate. This does not provide product TPA partial charges.", "",
  "| Endpoint component | Atoms | Charge evidence | Charge (e) |",
  "|---|---:|---|---:|",
  f"| R SMT183 acyl-Ser/TPA | {r_smt_n} | P3 FFLD partial-charge sum | {r_smt_q:.6f} |",
  f"| R HOH616 attacking water | {r_wat_n} | P3 FFLD partial-charge sum | {r_wat_q:.6f} |",
  f"| **R local total** | **{r_smt_n+r_wat_n}** | **FFLD sum** | **{r_local_q:.6f}** |",
  f"| P TPA monoanion | {p_tpa_n} | SDF explicit formal charge only | {p_tpa_q:.6f} |",
  f"| P regenerated Ser183 | {len(p_ser_atoms)} | Same-source Ser candidate partial-charge sum | {p_ser_q:.6f} |",
  f"| **P local total** | **{p_tpa_n+len(p_ser_atoms)}** | **formal/candidate sum** | **{p_local_q:.6f}** |",
  "", "Both local fragments contain 28 atoms and total −1 e. This gives a charge-closure target for future P-state parameterization: the TPA plus Ser product partial charges must sum to −1 e in total. The TPA SDF formal charge does not specify the 17 atom partial charges, and the standard Ser extraction remains a candidate pending site-boundary review.",
  "", "The audit covers only SMT183 + HOH616 in R and TPA + SER183 in P. It does not repair the global disulfide charge/term mismatch, approve P parameters, or create an OpenMM System. See the JSON record and `audit_p3_product_local_charge_conservation.py` for reproducibility.", ""
]
(ROOT / "p3_local_endpoint_charge_conservation_audit.md").write_text("\n".join(md), encoding="utf-8")
print(json.dumps({"status": result["status"], "R_local_charge_e": result["reactant_local_group"]["combined_charge_e"], "P_local_charge_e": result["product_local_group"]["combined_charge_e"], "atom_counts_R_P": [r_smt_n+r_wat_n, p_tpa_n+len(p_ser_atoms)]}, indent=2))
