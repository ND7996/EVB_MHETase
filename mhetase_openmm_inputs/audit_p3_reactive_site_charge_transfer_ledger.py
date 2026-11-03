from __future__ import annotations
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parent
sys.path.insert(0, r"D:\EVBOpenMM\src")
from openmm import app
from evbopenmm.parameterizer.opls import parse_ffld

PDB = PROJECT / "P3_MHETase" / "initial_structure.pdb"
FFLD = PROJECT / "P3_MHETase" / "SMT_param.log"
TPA_SOURCE = ROOT / "p3_tpa_parameter_transfer_candidate.json"
SER_SOURCE = ROOT / "p3_product_ser_same_source_parameter_candidate.json"
SDF_O3 = ROOT / "tpa_product_O3_negative_3D.sdf"
SDF_O4 = ROOT / "tpa_product_O4_negative_3D.sdf"

pdb = app.PDBFile(str(PDB))
ff = parse_ffld(FFLD)
atoms = list(pdb.topology.atoms())
if len(atoms) != len(ff.atoms):
    raise ValueError("PDB/FFLD atom order is not one-to-one")
source = {}
for atom in atoms:
    key = (atom.residue.name, atom.residue.id, atom.name)
    source[key] = {"charge_e": ff.atoms[atom.index].charge, "element": atom.element.symbol if atom.element else None,
                   "ffld_type": ff.atoms[atom.index].opls_type}

def charge_records(path: Path):
    lines = path.read_text(encoding="utf-8").splitlines()
    n = int(lines[3][:3]); charges = {}; names = {}
    for i, line in enumerate(lines):
        if line.startswith("M  CHG"):
            fields=line.split(); count=int(fields[2])
            for j in range(count): charges[int(fields[3+2*j])]=int(fields[4+2*j])
        if line.startswith(">  <ATOM_INDEX_TO_NAME>") and i+1 < len(lines):
            names={int(x.split(":",1)[0]):x.split(":",1)[1] for x in lines[i+1].split(";")}
    return n, {names[i]: q for i,q in charges.items()}

tpa_doc=json.loads(TPA_SOURCE.read_text(encoding="utf-8"))
ser_doc=json.loads(SER_SOURCE.read_text(encoding="utf-8"))
tpa_rows=tpa_doc["atom_parameter_transfer_candidates"]
if len(tpa_rows) != 17: raise ValueError("Expected 17 mapped TPA atoms")
ser_rows=ser_doc["candidate_template"]["atoms"]
if len(ser_rows) != 11: raise ValueError("Expected 11 standard Ser atoms")

forms={}
for label,path in (("O3_negative",SDF_O3),("O4_negative",SDF_O4)):
    n, q=charge_records(path)
    if n != 17 or sum(q.values()) != -1: raise ValueError(f"Bad formal-charge input for {label}")
    forms[label]=q

ledger=[]
for row in tpa_rows:
    pstate,pchain,presid,patom=row["P_atom"]
    rstate,rchain,rresid,ratom=row["R_source_atom"]
    pdb_resid = "183" if rresid == "183" else ("616" if rresid == "562" else rresid)
    key=("SMT" if rresid=="183" else "HOH",pdb_resid,ratom)
    src=source[key]
    if abs(src["charge_e"]-row["R_charge_e"])>1e-8: raise ValueError(f"R source mismatch for {patom}")
    ledger.append({
      "fragment":"TPA", "P_reference":row["P_atom"], "atom_name":patom, "element":row["element"],
      "R_source_reference":row["R_source_atom"], "R_FFLD_partial_charge_e":src["charge_e"],
      "R_FFLD_type":src["ffld_type"],
      "P_formal_charge_O3_negative_e":forms["O3_negative"].get(patom,0),
      "P_formal_charge_O4_negative_e":forms["O4_negative"].get(patom,0),
      "P_partial_charge_candidate_e":None,
      "P_partial_charge_status":"missing_product_TPA_charge_fit",
      "P_parameter_approval":"not_assigned",
      "existing_R_atom_parameter_disposition":row["transfer_disposition"]
    })

for row in ser_rows:
    name=row["atom_name"]
    rref_resid,rname=("562","H2") if name=="HG" else ("183","O1" if name=="OG" else name)
    pdb_resid="616" if rref_resid=="562" else rref_resid
    reskey=("HOH" if rref_resid=="562" else "SMT",pdb_resid,rname)
    src=source[reskey]
    p_ref=["P","1","183",name]
    r_ref=["R","1",rref_resid,rname]
    ledger.append({
      "fragment":"SER183", "P_reference":p_ref, "atom_name":name, "element":row["element"],
      "R_source_reference":r_ref, "R_FFLD_partial_charge_e":src["charge_e"],
      "R_FFLD_type":src["ffld_type"],
      "P_formal_charge_O3_negative_e":0,
      "P_formal_charge_O4_negative_e":0,
      "P_partial_charge_candidate_e":row["charge_e"],
      "P_partial_charge_status":"same_source_standard_Ser_candidate",
      "P_parameter_approval":"candidate_only_site_boundary_and_full_system_review_pending",
      "charge_difference_candidate_minus_R_e":round(row["charge_e"]-src["charge_e"],8)
    })

assert len(ledger)==28
assert abs(sum(x["R_FFLD_partial_charge_e"] for x in ledger)+1.0)<1e-6
ser_sum=sum(x["P_partial_charge_candidate_e"] for x in ledger if x["fragment"]=="SER183")
assert abs(ser_sum)<1e-9
assert all(x["P_partial_charge_candidate_e"] is None for x in ledger if x["fragment"]=="TPA")
result={
 "schema":"mhetase_p3_reactive_site_charge_transfer_ledger_v1",
 "status":"R_CHARGES_MAPPED__P_TPA_CHARGES_MISSING__SER_CANDIDATE_ONLY",
 "source_files":{"R_PDB":str(PDB),"R_FFLD":str(FFLD),"TPA_transfer_candidates":str(TPA_SOURCE),"standard_Ser_candidate":str(SER_SOURCE),"TPA_O3_form":str(SDF_O3),"TPA_O4_form":str(SDF_O4)},
 "atom_count":28,
 "R_local_FFLD_charge_sum_e":round(sum(x["R_FFLD_partial_charge_e"] for x in ledger),8),
 "P_TPA_formal_charge_target_e":-1,
 "P_TPA_partial_charge_sum_e":None,
 "P_standard_Ser_candidate_partial_charge_sum_e":round(ser_sum,8),
 "P_local_partial_charge_sum_e":None,
 "P_local_net_charge_target_e":-1,
 "resonance_form_note":"O3- and O4-localized SDF formal-charge assignments are recorded separately; neither is an atom-wise partial-charge model.",
 "atom_records":ledger,
 "required_next_input":"A reviewed 17-value product TPA partial-charge set, atom order C1,O2,OH,HH,C2,C3,H3,C4,H4,C5,C6,H6,C7,H7,C8,O3,O4, summing to -1 e. Then review the 11 same-source Ser candidates and all Cys182-Ser183-Glu184 boundary terms before P System construction.",
 "limitations":["R charges are source FFLD charges, not validated P charges.","All 17 P TPA partial charges are intentionally null; formal charges are kept in separate columns.","P Ser entries are same-source candidates only; they are not approved at this site.","The ledger does not provide bonded/LJ parameters, exceptions, or any EVB reactive parameters."]
}
(ROOT/"p3_reactive_site_charge_transfer_ledger.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
md=["# P3 reactive-site atom charge-transfer ledger","","**Status:** all 28 R source charges are mapped; the 17 product TPA partial charges remain blank; the 11 product Ser values are same-source candidates only.","","The R-to-P local target is −1 e. The two formal-charge resonance representations of TPA are not partial charges.","","| P fragment / atom | R source atom | R FFLD q (e) | P formal q, O3/O4 forms (e) | P partial-charge candidate (e) | Status |","|---|---|---:|---:|---:|---|"]
for x in ledger:
    formal=f"{x['P_formal_charge_O3_negative_e']} / {x['P_formal_charge_O4_negative_e']}"
    q="—" if x["P_partial_charge_candidate_e"] is None else f"{x['P_partial_charge_candidate_e']:.6f}"
    short="missing product fit" if x["fragment"]=="TPA" else "same-source Ser candidate; site review pending"
    r=x["R_source_reference"]
    md.append(f"| {x['fragment']}:{x['atom_name']} | `{r[0]}/{r[1]}/{r[2]}/{r[3]}` | {x['R_FFLD_partial_charge_e']:.6f} | {formal} | {q} | {short} |")
md += ["",f"**R mapped FFLD sum:** {result['R_local_FFLD_charge_sum_e']:.6f} e (28 atoms). **P Ser candidate sum:** {ser_sum:.6f} e (11 atoms). **Required TPA product partial-charge sum:** −1 e; not yet assigned.","","The next needed charge input is a reviewed 17-value TPA partial-charge set in the explicit atom order given in the JSON. Keep all TPA partial charges blank until a documented charge method produces them. The TPA formal charge −1 and O3/O4 localized formal assignments must not be pasted into EVBOpenMM as partial charges.","","Reproduce with `audit_p3_reactive_site_charge_transfer_ledger.py`. No QM, RESP fit, force-field assignment, OpenMM energy, minimization, MD, FEP or EVB calculation is performed by this audit.",""]
(ROOT/"p3_reactive_site_charge_transfer_ledger.md").write_text("\n".join(md),encoding="utf-8")
print(json.dumps({"status":result["status"],"atoms":len(ledger),"R_sum_e":result["R_local_FFLD_charge_sum_e"],"P_TPA_partial_charge_values_assigned":0,"P_Ser_candidate_sum_e":round(ser_sum,8),"outputs":["p3_reactive_site_charge_transfer_ledger.json","p3_reactive_site_charge_transfer_ledger.md"]},indent=2))

