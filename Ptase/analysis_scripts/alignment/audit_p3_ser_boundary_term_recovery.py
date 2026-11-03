from __future__ import annotations
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parent
PROJECT=ROOT.parent
sys.path.insert(0,r"D:\EVBOpenMM\src")
from evbopenmm.parameterizer.opls import parse_ffld
FFLD=PROJECT/"P3_MHETase"/"SMT_param.log"
SER=ROOT/"p3_product_ser_same_source_parameter_candidate.json"
CAND=ROOT/"p3_product_ser_same_source_parameter_candidate.json"
source_doc=json.loads(SER.read_text(encoding="utf-8"))
source_terms=source_doc["reactant_site_peptide_boundary_terms_for_transfer_review"]
ser_types={x["atom_name"]:int(x["opls_type"]) for x in source_doc["candidate_template"]["atoms"]}
ff=parse_ffld(FFLD)
ff_index=ff.index_of()
name_to_type={a.name:int(a.opls_type) for a in ff.atoms}

def revkey(types):
    t=tuple(types); r=tuple(reversed(t)); return min(t,r)

# Index every exact OPLS type signature present in the same P3 FFLD source.
param_index=defaultdict(list)
for fam,rows in (("bonds",ff.stretch),("angles",ff.bending),("propers",ff.proper),("impropers",ff.improper)):
    for i,row in enumerate(rows):
        n_atoms={"bonds":2,"angles":3,"propers":4,"impropers":4}[fam]
        names=row[:n_atoms]
        types=tuple(name_to_type[n] for n in names)
        key=revkey(types) if fam!="impropers" else types
        params=list(row[n_atoms:])
        param_index[(fam,key)].append({"record_index0":i,"atom_names":list(names),"type_signature":list(types),"parameters_ffld_native_units":params})

records=[]
for fam,rows in source_terms.items():
    for t in rows:
        atoms=t["atoms"]
        src_types=[]; p_types=[]
        for a in atoms:
            idx=int(a["R_particle_index"])
            src_type=int(ff.atoms[idx].opls_type)
            if ff.atoms[idx].name != a["ffld_atom_name"]:
                raise ValueError(f"FFLD index/name mismatch at {t['source_row']}")
            src_types.append(src_type)
            ref=a["R_reference"]
            if ref[2]=="183":
                pname=ref[3]
                p_types.append(ser_types[pname])
            else:
                p_types.append(src_type)
        n_atoms={"bonds":2,"angles":3,"propers":4,"impropers":4}[fam]
        original=tuple(src_types); target=tuple(p_types)
        key=revkey(target) if fam!="impropers" else target
        direct=(original==target or (fam!="impropers" and tuple(reversed(original))==target))
        matches=param_index.get((fam,key),[])
        match_vectors={tuple(x["parameters_ffld_native_units"]) for x in matches}
        if direct:
            disposition="exact_source_term_signature_unchanged"
            chosen=t["parameters_ffld_native_units"]
            matched_records=[]
        elif len(match_vectors)==1:
            disposition="exact_same_FFLD_product_type_signature_found"
            chosen=list(next(iter(match_vectors)))
            matched_records=[x for x in matches if tuple(x["parameters_ffld_native_units"])==tuple(chosen)]
        else:
            disposition="missing_product_type_signature" if not matches else "ambiguous_same_type_signature_records"
            chosen=None
            matched_records=matches
        records.append({
          "family":fam,
          "R_source_row":t["source_row"],
          "R_references":[a["R_reference"] for a in atoms],
          "atom_names":[a["R_reference"][3] for a in atoms],
          "R_type_signature":list(original),
          "P_Ser_Candidate_type_signature":list(target),
          "R_parameters_ffld_native_units":t["parameters_ffld_native_units"],
          "P_same_source_candidate_parameters_ffld_native_units":chosen,
          "disposition":disposition,
          "matching_FFLD_parameter_records":matched_records,
          "approval":"candidate_only_not_validated_in_a_P_System"
        })

counts=defaultdict(int)
for r in records: counts[r["family"]+":"+r["disposition"]]+=1
n_exact=sum(1 for r in records if r["disposition"] in ("exact_source_term_signature_unchanged","exact_same_FFLD_product_type_signature_found"))
result={
 "schema":"mhetase_p3_product_ser_boundary_term_recovery_audit_v1",
 "status":"SAME_SOURCE_BOUNDARY_CANDIDATES_RECOVERED__NOT_APPROVED_FOR_PRODUCTION",
 "source":str(FFLD),"source_version":source_doc["source"]["ffld_declared_version"],
 "term_count":len(records),"exact_same_source_candidate_count":n_exact,
 "counts_by_family_and_disposition":dict(sorted(counts.items())),
 "summary":"Boundary terms were remapped from the acylated SMT183 site to the standard-Ser type candidate. Terms with unchanged type signatures reuse the exact local R record. Changed signatures are accepted as candidates only when one unique matching type signature exists in the same P3 FFLD dataset. No values are approved for production until the P topology, bonded graph, exceptions, disulfides, and full R/P Systems pass audit.",
 "terms":records,
 "limitations":[
   "The source FFLD dataset has no complete validated P endpoint System.",
   "The 11 Ser atom values remain standard-residue candidates; site electrostatics and product TPA partial charges are unresolved.",
   "Only exact type-signature matches from the same FFLD log are reported; no interpolation or type substitution is performed.",
   "The audit is topology/parameter-record inventory only; no OpenMM energies, forces, QM, minimization, MD, FEP or EVB calculations are run."
 ]
}
(ROOT/"p3_product_ser_boundary_term_recovery_audit.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
md=["# P3 product Ser183 peptide-boundary term recovery audit","",f"**Result:** found {n_exact} exact same-source candidate records out of {len(records)} boundary terms after mapping the R SMT183 site to the standard-Ser OPLS type candidate. These remain candidates, not production-approved P terms.","",f"Source: P3 FFLD {source_doc['source']['ffld_declared_version']} (`SMT_param.log`).","","| Term family | Exact unchanged source signature | Exact product signature found in same FFLD | Missing / ambiguous |","|---|---:|---:|---:|"]
for fam in ("bonds","angles","propers","impropers"):
 direct=sum(1 for r in records if r["family"]==fam and r["disposition"]=="exact_source_term_signature_unchanged")
 mapped=sum(1 for r in records if r["family"]==fam and r["disposition"]=="exact_same_FFLD_product_type_signature_found")
 missing=sum(1 for r in records if r["family"]==fam and r["disposition"] not in ("exact_source_term_signature_unchanged","exact_same_FFLD_product_type_signature_found"))
 md.append(f"| {fam} | {direct} | {mapped} | {missing} |")
md += ["","The changed Ser Cβ type is the main difference affecting boundary torsions. For each term, the JSON records the R and P-candidate OPLS type signature and the matching source-record index/parameter vector when the target signature is unique. The audit does not copy values into a System or approve the whole product residue.","","Boundary interactions near the TPA/Ser transformation, state-specific exclusions, the Cys182 disulfide correction, whole-system charge and R/P force-field consistency still require review. No product TPA partial charges are supplied.","","Reproduce with `audit_p3_ser_boundary_term_recovery.py`. No energy evaluation or simulation is performed.",""]
(ROOT/"p3_product_ser_boundary_term_recovery_audit.md").write_text("\n".join(md),encoding="utf-8")
print(json.dumps({"status":result["status"],"term_count":len(records),"exact_candidate_count":n_exact,"counts":dict(sorted(counts.items())),"outputs":["p3_product_ser_boundary_term_recovery_audit.json","p3_product_ser_boundary_term_recovery_audit.md"]},indent=2))
