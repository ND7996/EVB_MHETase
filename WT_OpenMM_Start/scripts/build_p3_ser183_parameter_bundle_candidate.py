from __future__ import annotations
import json
from pathlib import Path
ROOT=Path(__file__).resolve().parent
ser=json.loads((ROOT/"p3_product_ser_same_source_parameter_candidate.json").read_text(encoding="utf-8"))
boundary=json.loads((ROOT/"p3_product_ser_boundary_term_recovery_audit.json").read_text(encoding="utf-8"))
source_template=ser["candidate_template"]
atom_names=ser["target_product_ser"]["expected_atom_names"]
source_atoms={x["atom_name"]:x for x in source_template["atoms"]}
if list(source_atoms)!=atom_names: raise ValueError("Ser parameter atom order differs from product atom contract")
atoms=[]
for name in atom_names:
    a=source_atoms[name]
    if name=="HG": rref=["R","1","562","H2"]
    else: rref=["R","1","183","O1" if name=="OG" else name]
    atoms.append({
      "P_reference":["P","1","183",name],
      "atom_name":name,
      "element":a["element"],
      "parameter_source":{"source_residue":"standard SER", "source_residue_id":source_template["source_R_residue_id"], "ffld_atom_name":a["ffld_name"], "opls_type":a["opls_type"]},
      "R_reactive_atom_identity":rref,
      "candidate_partial_charge_e":a["charge_e"],
      "candidate_sigma_angstrom":a["sigma_angstrom"],
      "candidate_epsilon_kcal_mol":a["epsilon_kcal_mol"],
      "approval":"candidate_only"
    })
terms=boundary["terms"]
by_family={}
for fam in ("bonds","angles","propers","impropers"):
    by_family[fam]=[]
    for t in terms:
        if t["family"]!=fam: continue
        prefs=[]
        for r in t["R_references"]:
            prefs.append(["P",r[1],r[2],r[3]])
        by_family[fam].append({
          "P_references":prefs,
          "atom_names":t["atom_names"],
          "R_FFLD_type_signature":t["R_type_signature"],
          "P_Ser_candidate_type_signature":t["P_Ser_Candidate_type_signature"],
          "parameters_ffld_native_units":t["P_same_source_candidate_parameters_ffld_native_units"],
          "source_match_disposition":t["disposition"],
          "source_row_R":t["R_source_row"],
          "approval":"candidate_only"
        })
internal=source_template["internal_bonded_terms"]
summary={
 "atom_count":len(atoms),
 "candidate_partial_charge_sum_e":round(sum(a["candidate_partial_charge_e"] for a in atoms),8),
 "internal_bond_count":len(internal["bond"]["internal"]),
 "internal_angle_count":len(internal["angle"]["internal"]),
 "internal_proper_count":len(internal["proper"]["internal"]),
 "internal_improper_count":len(internal["improper"]["internal"]),
 "boundary_bond_count":len(by_family["bonds"]),
 "boundary_angle_count":len(by_family["angles"]),
 "boundary_proper_count":len(by_family["propers"]),
 "boundary_improper_count":len(by_family["impropers"])
}
assert summary["candidate_partial_charge_sum_e"]==0.0
assert [summary[k] for k in ("boundary_bond_count","boundary_angle_count","boundary_proper_count","boundary_improper_count")] == [2,8,20,4]
result={
 "schema":"mhetase_p3_ser183_product_parameter_bundle_candidate_v1",
 "status":"SAME_SOURCE_SER_PARAMETER_BUNDLE_CANDIDATE__NOT_PRODUCTION_SYSTEM",
 "force_field_source":"P3 FFLD 4.1.0 / OPLSAA as declared in SMT_param.log",
 "purpose":"Mapped candidate atom nonbonded values, internal Ser bonded terms, and the 34 Cys182-Ser183-Glu184 boundary term candidates for product-state preparation.",
 "parameter_source_audit":"p3_product_ser_same_source_parameter_candidate.json",
 "boundary_recovery_audit":"p3_product_ser_boundary_term_recovery_audit.json",
 "charge_transfer_ledger":"p3_reactive_site_charge_transfer_ledger.json",
 "summary":summary,
 "atom_order":atom_names,
 "atoms":atoms,
 "internal_bonded_terms_ffld_native_units":internal,
 "CYS182_SER183_GLU184_boundary_terms":by_family,
 "not_included_or_not_resolved":[
  "TPA product parameters and its 17 partial charges",
  "final full-system product force field and OpenMM System XML",
  "new P topology nonbonded exceptions and 1-4 records",
  "global Cys/disulfide source and charge reconciliation",
  "validation of site electrostatics and endpoint relaxation",
  "EVB reactive Morse/soft-pair, state offset, and coupling parameters"
 ],
 "use_rule":"These are source-matched Ser candidates only. They may be considered for P construction after topology and exception audits; do not label the bundle a validated product force field or serialize it as a production System."
}
(ROOT/"p3_ser183_product_parameter_bundle_candidate.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
md=["# P3 product Ser183 parameter bundle candidate","", "**Status:** source-matched candidate bundle only. It is not a complete product force field or an OpenMM System.","", "The bundle maps a standard 11-atom neutral Ser template and Cys182–Ser183–Glu184 boundary terms to P3 product references, all from the P3 FFLD 4.1.0 / OPLSAA dataset. The transferred proton uses the R water-H2 identity at product SER183:HG.","", "## Coverage", "", "| Component | Candidate coverage |", "|---|---:|"]
for label,key in [("Product Ser atoms", "atom_count"),("Internal bonds","internal_bond_count"),("Internal angles","internal_angle_count"),("Internal proper torsions","internal_proper_count"),("Internal impropers","internal_improper_count"),("Cys/Ser/Glu boundary bonds","boundary_bond_count"),("Boundary angles","boundary_angle_count"),("Boundary proper torsions","boundary_proper_count"),("Boundary impropers","boundary_improper_count")]: md.append(f"| {label} | {summary[key]} |")
md += [f"| Standard Ser candidate partial-charge sum | {summary['candidate_partial_charge_sum_e']:.6f} e |", "", "All 34 boundary terms have a same-source candidate: 32 have unchanged type signatures, and 2 Cβ-dependent proper torsions have matching parameter vectors for the product standard-Ser type signature in the same FFLD file. The machine-readable bundle retains the per-term atom references, type signatures, source records, values and approval state.","", "## Still missing before System construction", "", "Product TPA atom-wise parameters and partial charges are absent; the new topology's exclusions/1-4 terms must be rebuilt; global disulfide corrections and source consistency remain unresolved; and this local candidate has not been checked in a complete P-state System. Do not load it as a production force field.","", "The JSON stores FFLD-native bonded values. Use the existing source-specific conversion path only after the full P topology and its force-field route are approved. No QM or OpenMM energy/dynamics calculation was performed.",""]
(ROOT/"p3_ser183_product_parameter_bundle_candidate.md").write_text("\n".join(md),encoding="utf-8")
print(json.dumps({"status":result["status"],"summary":summary,"outputs":["p3_ser183_product_parameter_bundle_candidate.json","p3_ser183_product_parameter_bundle_candidate.md"]},indent=2))

