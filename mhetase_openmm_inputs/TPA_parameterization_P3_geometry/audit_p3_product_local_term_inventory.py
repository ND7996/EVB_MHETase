"""Enumerate mapped P3 product local bonded terms without assigning parameters.

Static topology/inventory audit only: no force field, QM, OpenMM System, or energy.
"""
from __future__ import annotations
import csv, json
from pathlib import Path
from rdkit import Chem

ROOT=Path(r"D:\\MHETase")
WORK=ROOT/"mhetase_openmm_inputs"
OUT=WORK/"TPA_parameterization_P3_geometry"
MAP=OUT/"TPA_product_P3_geometry_atom_map.csv"
SDF=WORK/"p3_TPA_product_O3_negative_geometry.sdf"
SDF_ALT=WORK/"p3_TPA_product_O4_negative_geometry.sdf"
SER=ROOT/"P3_product_ser_same_source_parameter_candidate.json"
OUT_JSON=OUT/"p3_product_local_bonded_term_inventory.json"
OUT_MD=OUT/"p3_product_local_bonded_term_inventory.md"

def canon(path):
    a=tuple(path); b=tuple(reversed(a)); return min(a,b)
def term_records(mol,names):
    adj={names[a.GetIdx()]:sorted(names[n.GetIdx()] for n in a.GetNeighbors()) for a in mol.GetAtoms()}
    bonds=sorted(canon((names[b.GetBeginAtomIdx()],names[b.GetEndAtomIdx()])) for b in mol.GetBonds())
    angles=set(); propers=set(); impropers=set()
    for center,neighbors in adj.items():
        for i in range(len(neighbors)):
            for k in range(i+1,len(neighbors)):
                angles.add(canon((neighbors[i],center,neighbors[k])))
        for i in range(len(neighbors)):
            for k in range(i+1,len(neighbors)):
                for q in range(k+1,len(neighbors)):
                    impropers.add((center,*sorted((neighbors[i],neighbors[k],neighbors[q]))))
        for left in neighbors:
            for right in adj[left]:
                if right==center: continue
                for end in adj[right]:
                    if end in (left,center): continue
                    propers.add(canon((center,left,right,end)))
    return adj,bonds,sorted(angles),sorted(propers),sorted(impropers)

def main():
    with MAP.open(newline="",encoding="utf-8-sig") as f: rows=list(csv.DictReader(f))
    names=[r["atom_name"] for r in rows]
    m1=Chem.SDMolSupplier(str(SDF),removeHs=False,sanitize=True)[0]
    m2=Chem.SDMolSupplier(str(SDF_ALT),removeHs=False,sanitize=True)[0]
    if m1 is None or m2 is None or len(names)!=17 or m1.GetNumAtoms()!=17 or m2.GetNumAtoms()!=17: raise ValueError("TPA input atom inventory mismatch")
    if [a.GetSymbol() for a in m1.GetAtoms()] != [r["element"] for r in rows]: raise ValueError("SDF/map element-order mismatch")
    if Chem.MolToSmiles(m1) != Chem.MolToSmiles(m2): raise ValueError("O3/O4 SDF graph alternatives are not resonance-equivalent")
    adj,bonds,angles,propers,impropers=term_records(m1,names)
    ser=json.loads(SER.read_text(encoding="utf-8"))
    sterm=ser["candidate_template"]["internal_bonded_terms"]
    counts={k:len(sterm[k]["internal"]) for k in ("bond","angle","proper","improper")}
    boundary=ser["reactant_site_peptide_boundary_terms_for_transfer_review"]
    boundary_counts={k:len(v) for k,v in boundary.items()}
    terms={"TPA": {"formal_charge_e":Chem.GetFormalCharge(m1),"atoms":names,"adjacency":adj,"bonds":bonds,"angles":angles,"proper_torsions":propers,"improper_centers":impropers,"counts":{"bonds":len(bonds),"angles":len(angles),"proper_torsions":len(propers),"improper_centers":len(impropers)},"parameter_status":"No product-specific FFLD 4.1.0 parameters approved. Existing R terms are reactant evidence only; GLUP OPLS-AA/M terms are a different source and lack aryl-acid cross terms."},
            "Ser183": {"atoms":ser["target_product_ser"]["expected_atom_names"],"candidate_internal_term_counts":counts,"candidate_internal_terms_status":"Same-source FFLD 4.1.0 standard-Ser transfer candidates; not approved until exact residue/atom mapping and product surroundings are reconciled.","peptide_boundary_candidate_counts_from_R":boundary_counts,"boundary_status":"Candidate terms from acylated R site; review against product topology, CMAP, torsion and changed O1/HG connectivity."}}
    out={"schema":"mhetase_p3_product_local_bonded_term_inventory_v1","status":"TOPOLOGY_TERM_LIST_ENUMERATED__PARAMETERS_UNASSIGNED","method":"Enumerated TPA graph terms from the two mapped SDFs and read Ser/boundary candidate counts from existing FFLD extraction. No parameter values inferred.","inputs":{"TPA_SDF_O3":str(SDF),"TPA_SDF_O4":str(SDF_ALT),"TPA_atom_map":str(MAP),"Ser_candidate":str(SER)},"checks":{"TPA_atom_count":m1.GetNumAtoms(),"map_atom_count":len(names),"formal_charge_e":Chem.GetFormalCharge(m1),"O3_O4_graph_equivalent":True,"elements_match_atom_map":True},"term_inventory":terms,"whole_system_gates":["TPA charges/LJ and every listed TPA bonded term need a validated common force-field source.","Ser183 nonbonded/internal candidates and peptide-boundary, CMAP, exclusions, 1-4 terms need reconciliation.","Other protein, modified-residue, solvent, ion and disulfide terms remain outside this local inventory.","No production P System can be assembled from this inventory alone."],"execution_boundary":"Static topology and record-count audit only; no QM, parameter generation, OpenMM System/Context, energy or simulation."}
    OUT_JSON.write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")
    lines=["# P3 product local bonded-term inventory","","Status: `TOPOLOGY_TERM_LIST_ENUMERATED__PARAMETERS_UNASSIGNED`.","","This is a static topology inventory from the mapped product geometry inputs. It assigns no force-field values and creates no OpenMM System.","","## TPA","",f"- Charge: {out['checks']['formal_charge_e']} e; atoms: {len(names)}.",f"- Bonds: {len(bonds)}; angles: {len(angles)}; proper torsions: {len(propers)}; candidate improper centers: {len(impropers)}.","- Full named lists are in the JSON. These terms still need validated parameters from the selected common R/P force-field lineage.","- The two localized carboxylate SDFs are graph-equivalent; a resonance-equivalent charge/parameter treatment remains necessary.","","## Ser183 and peptide boundary","",f"- Standard Ser same-source candidates: {counts['bond']} bonds, {counts['angle']} angles, {counts['proper']} proper torsions, {counts['improper']} impropers.",f"- R-site boundary records available for review: {boundary_counts['bonds']} bonds, {boundary_counts['angles']} angles, {boundary_counts['propers']} propers, {boundary_counts['impropers']} impropers.","- These are transfer candidates, not validated product terms; reconcile product Ser OG–HG, Cys182/Ser183/Glu184 connections, CMAP and 1-4/exclusion handling.","","## Scope and limitations","","This covers the 17-atom TPA graph and the 11-atom Ser183 candidate inventory only. It does not cover the rest of the enzyme, solvent, ions, disulfide corrections or full endpoint Systems. It does not infer missing parameters. No QM, OpenMM System/Context, energy or simulation was run.","","Reproducible script: `audit_p3_product_local_term_inventory.py`."]
    OUT_MD.write_text("\n".join(lines)+"\n",encoding="utf-8")
    print(json.dumps({"status":out["status"],"TPA_term_counts":terms["TPA"]["counts"],"Ser_candidate_internal_counts":counts,"Ser_boundary_candidate_counts":boundary_counts,"json":str(OUT_JSON),"markdown":str(OUT_MD)},indent=2))
if __name__=="__main__": main()
