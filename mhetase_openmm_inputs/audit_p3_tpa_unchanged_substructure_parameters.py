from __future__ import annotations
import json
import sys
from collections import defaultdict
from pathlib import Path
ROOT=Path(__file__).resolve().parent
PROJECT=ROOT.parent
sys.path.insert(0,r"D:\EVBOpenMM\src")
from evbopenmm.parameterizer.opls import parse_ffld
FFLD_PATH=PROJECT/"P3_MHETase"/"SMT_param.log"
TRANSFER_PATH=ROOT/"p3_tpa_parameter_transfer_candidate.json"
INV_PATH=ROOT/"TPA_parameterization_P3_geometry"/"p3_product_local_bonded_term_inventory.json"
ff=parse_ffld(FFLD_PATH)
transfer=json.loads(TRANSFER_PATH.read_text(encoding="utf-8"))
inventory=json.loads(INV_PATH.read_text(encoding="utf-8"))["term_inventory"]["TPA"]
rows=transfer["atom_parameter_transfer_candidates"]
unchanged={"C2","C3","H3","C4","H4","C5","C6","H6","C7","H7","C8","O3","O4"}
changed={"C1","O2","OH","HH"}
p_to_type={r["P_atom"][3]:int(r["R_opls_type"]) for r in rows}
p_to_lj={r["P_atom"][3]:(float(r["R_sigma_angstrom"]),float(r["R_epsilon_kcal_mol"])) for r in rows}
p_to_q={r["P_atom"][3]:float(r["R_charge_e"]) for r in rows}
if set(p_to_type)!=set(inventory["atoms"]): raise ValueError("TPA map/inventory atom mismatch")

# Same-source type-signature indices.
name_to_type={a.name:int(a.opls_type) for a in ff.atoms}
def canonical(types):
 t=tuple(types); r=tuple(reversed(t)); return min(t,r)
param_index=defaultdict(list)
for fam,items in (("bonds",ff.stretch),("angles",ff.bending),("proper_torsions",ff.proper)):
 n={"bonds":2,"angles":3,"proper_torsions":4}[fam]
 for i,item in enumerate(items):
  names=item[:n]
  sig=tuple(name_to_type[x] for x in names)
  param_index[(fam,canonical(sig))].append({"record_index0":i,"atom_names":list(names),"type_signature":list(sig),"parameters_ffld_native_units":list(item[n:])})

term_results={}
for fam in ("bonds","angles","proper_torsions"):
 results=[]
 for atoms in inventory[fam]:
  types=[p_to_type[a] for a in atoms]
  if set(atoms).issubset(unchanged):
   hits=param_index.get((fam,canonical(types)),[])
   vectors={tuple(x["parameters_ffld_native_units"]) for x in hits}
   if len(vectors)==1:
    status="same_source_unchanged_substructure_term_candidate"
    params=list(next(iter(vectors)))
   elif not hits:
    status="no_exact_source_type_signature_found"
    params=None
   else:
    status="ambiguous_parameter_vectors_for_type_signature"
    params=None
   match_records=hits
  else:
   status="touches_changed_C1_acid_group__product_parameter_required"
   params=None
   match_records=[]
  results.append({"product_atom_names":atoms,"P3_R_source_type_signature":types,"status":status,"same_source_candidate_parameters_ffld_native_units":params,"matching_FFLD_source_records":match_records})
 term_results[fam]=results

# LJ values are type-level only when all rows with that type have exactly one sigma/epsilon pair.
lj_results={}
for name in sorted(unchanged):
 typ=p_to_type[name]
 class_rows=[a for a in ff.atoms if int(a.opls_type)==typ]
 ljset=sorted({(float(a.sigma),float(a.epsilon)) for a in class_rows})
 qset=sorted({float(a.charge) for a in class_rows})
 lj_results[name]={"R_type":typ,"R_atom_charge_e":p_to_q[name],"R_atom_sigma_angstrom":p_to_lj[name][0],"R_atom_epsilon_kcal_mol":p_to_lj[name][1],"same_type_source_occurrences":len(class_rows),"unique_LJ_pairs_for_type":[list(x) for x in ljset],"unique_partial_charges_for_type":qset,"LJ_disposition":"same-source LJ candidate" if len(ljset)==1 else "type LJ ambiguous","partial_charge_disposition":"do_not_transfer_as_type_charge; same type has multiple source charge values" if len(qset)>1 else "same type has one charge but product charge still requires state-specific review"}

# Improper torsions: use the atom order from the audited R FFLD record where the
# local trigonal center and all four atoms are unchanged; the two C1-area terms
# are regenerated from the mapped P graph but remain unparameterized.
improper_tuples=[
 ["O3","C5","C8","O4"], ["C6","C4","C5","C8"],
 ["H6","C7","C6","C5"], ["H7","C2","C7","C6"],
 ["H4","C3","C4","C5"], ["H3","C2","C3","C4"],
 ["C3","C1","C2","C7"], ["C2","OH","C1","O2"]
]
reactive_terms=json.loads((ROOT/"p3_reactive_region_ffld_term_audit.json").read_text(encoding="utf-8"))["terms"]["impropers"]
source_by_names={tuple(a["R_reference"][3] for a in t["atoms"]):t for t in reactive_terms if t["fragment_scope"]=="internal_to_TPA_plus_SER183"}
improper_results=[]
for atoms in improper_tuples:
    source_term=source_by_names.get(tuple(atoms))
    if set(atoms).issubset(unchanged) and source_term is not None:
        types=[int(ff.atoms[int(a["R_particle_index"])].opls_type) for a in source_term["atoms"]]
        improper_results.append({"product_atom_names":atoms,"P3_R_source_type_signature":types,"status":"same_source_unchanged_substructure_improper_candidate","same_source_candidate_parameters_ffld_native_units":source_term["parameters_ffld_native_units"],"source_row":source_term["source_row"],"approval":"candidate_only"})
    else:
        improper_results.append({"product_atom_names":atoms,"P3_R_source_type_signature":[p_to_type.get(a) for a in atoms],"status":"changed_C1_acid_improper_requires_product_parameter","same_source_candidate_parameters_ffld_native_units":None,"source_row":None,"approval":"not_assigned"})
summary={}
for fam,items in term_results.items():
 summary[fam]={status:sum(x["status"]==status for x in items) for status in sorted({x["status"] for x in items})}
improper_summary={
 "same_source_unchanged_candidate":sum(x["status"]=="same_source_unchanged_substructure_improper_candidate" for x in improper_results),
 "changed_C1_acid_requires_product_parameter":sum(x["status"]=="changed_C1_acid_improper_requires_product_parameter" for x in improper_results)
}
result={
 "schema":"mhetase_p3_tpa_unchanged_substructure_parameter_transfer_audit_v1",
 "status":"UNCHANGED_SUBSTRUCTURE_SAME_SOURCE_CANDIDATES_IDENTIFIED__PRODUCT_CHARGES_UNASSIGNED",
 "source":str(FFLD_PATH),
 "unchanged_TPA_atoms":sorted(unchanged),
 "changed_or_new_TPA_atoms":sorted(changed),
 "unchanged_atom_count":len(unchanged),
 "LJ_candidates_by_atom":lj_results,
 "LJ_same_type_unique_for_all_unchanged_atoms":all(len(x["unique_LJ_pairs_for_type"])==1 for x in lj_results.values()),
 "bonded_term_candidates":term_results,
 "bonded_term_summary":summary,
 "improper_term_candidates":improper_results,
 "improper_term_summary":improper_summary,
 "product_TPA_partial_charges_assigned":False,
 "charge_closure_note":"The 13 unchanged atoms still require a product-state charge review. FFLD types 145, 146 and 271 have multiple charge values in the source log; type identity alone cannot determine P partial charges. Keep every P TPA partial charge null until a selected, reviewed parameter source provides the complete 17-value set summing to -1 e.",
 "limitations":["Exact source type-signature matches on unchanged TPA substructure are candidates only, not validated product terms.","Terms touching C1/O2/OH/HH or the C1-C2 aryl-acid attachment are left unassigned.","Six of eight P impropers map to unchanged same-source FFLD records; the C1/C2 region requires product-specific improper parameters.","This is not a complete TPA parameter set or P OpenMM System."]
}
(ROOT/"p3_tpa_unchanged_substructure_parameter_audit.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
md=["# P3 TPA unchanged-substructure parameter audit","","**Status:** source-matched candidates are identified for the unchanged ring/remote-carboxylate region only. Product TPA partial charges remain unassigned.","", "The 13 atoms are C2–C7, their four ring hydrogens, and C8/O3/O4. The four atoms C1/O2/OH/HH define the changed/new acid group.","", "## Nonbonded classes", "", "Every unchanged atom's FFLD type has one unique sigma/epsilon pair in the P3 FFLD log, so those values are same-source LJ candidates. The same is not true of partial charges: types 145, 146 and 271 appear with multiple charge values in the same log. Thus atom type alone cannot justify copying a product charge; no P charge is assigned here.","", "## Bonded term inventory", "", "| Product term family | Within unchanged substructure | Touches changed acid group |", "|---|---:|---:|"]
for fam,items in term_results.items():
 direct=sum(x["status"]=="same_source_unchanged_substructure_term_candidate" for x in items)
 changed_n=sum(x["status"]=="touches_changed_C1_acid_group__product_parameter_required" for x in items)
 other=len(items)-direct-changed_n
 md.append(f"| {fam} | {direct} exact type-signature candidates | {changed_n} require product terms |"+(f" {other} unmatched/ambiguous" if other else ""))
n_improper_same=improper_summary["same_source_unchanged_candidate"]
md += ["", "The exact candidate vectors and matching FFLD source rows are in the JSON. Bond/angle/proper entries touching C1, O2, OH or HH remain unassigned.","", f"**Improper terms:** {n_improper_same} of {len(improper_results)} have same-source candidates; the C1 acid improper and adjacent C2 improper remain product-specific.","", "## Charge requirement", "", "Keep the P TPA partial-charge array blank until a reviewed, complete 17-value set exists in atom order `C1,O2,OH,HH,C2,C3,H3,C4,H4,C5,C6,H6,C7,H7,C8,O3,O4` and sums to −1 e. The O3/O4 SDF formal-charge records are not partial charges.","", "This audit does not create an OpenMM System or derive any force-field value. It narrows the unchanged source region that can be carried forward after the product atom typing and complete P-state charge model are reviewed.",""]
(ROOT/"p3_tpa_unchanged_substructure_parameter_audit.md").write_text("\n".join(md),encoding="utf-8")
print(json.dumps({"status":result["status"],"unchanged_atoms":len(unchanged),"LJ_unique":result["LJ_same_type_unique_for_all_unchanged_atoms"],"term_summary":summary,"improper_summary":improper_summary,"outputs":["p3_tpa_unchanged_substructure_parameter_audit.json","p3_tpa_unchanged_substructure_parameter_audit.md"]},indent=2))
