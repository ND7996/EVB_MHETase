import json,hashlib
from pathlib import Path
import parmed as pmd
ROOT=Path(r'D:\MHETase'); D=ROOT/'mhetase_openmm_inputs'; TOP=ROOT/'pedro_paper_MD_inputs'/'MD'/'wtstep2.top'
manifest=json.loads((D/'paper_R_to_P_local_patch_manifest.json').read_text(encoding='utf8'))
coverage=json.loads((D/'full_P_local_parameter_coverage_audit.json').read_text(encoding='utf8'))
structure=pmd.load_file(str(TOP))
if len(structure.atoms)!=73608: raise ValueError(f'Unexpected prmtop atom count {len(structure.atoms)}')
rows=[]; tol=2e-7
for item in manifest['P_local_site']['changed_atom_parameter_records']:
 idx=int(item['R_source_provenance']['R_particle_index']); atom=structure.atoms[idx]; rref=item['R_reference'];pref=item['P_reference'];rname=str(rref[3])
 if atom.name.strip()!=rname: raise ValueError(f'Atom order mismatch at {idx}: {atom.name!r} vs {rname!r}')
 if abs(float(atom.mass)-float(item['R_source_provenance']['mass_dalton']))>tol:raise ValueError(f'Mass mismatch {idx}')
 if abs(float(atom.charge)-float(item['R_source_provenance']['charge_e']))>tol:raise ValueError(f'Charge mismatch {idx}')
 sigma_diff=abs(float(atom.sigma)*0.1-float(item['R_source_provenance']['sigma_nm']))
 if float(atom.epsilon)>0 and sigma_diff>tol:raise ValueError(f'Sigma mismatch with nonzero epsilon at {idx}')
 if abs(float(atom.epsilon)*4.184-float(item['R_source_provenance']['epsilon_kj_mol']))>tol:raise ValueError(f'Epsilon mismatch {idx}')
 if pref[1]=='Z':
  if pref[3] in {'C2','C3','H3','C4','H4','C5','C6','H6','C7','H7','C8','O3','O4'}: disposition='unchanged TPA subgraph; R GAFF type/LJ candidate only; recompute TPA RESP charges'
  elif pref[3] in {'C1','O2'}: disposition='C1 carbonyl group; R type/LJ may match GAFF2 carbonyl types but verify from product Antechamber output'
  else: disposition='water-derived TPA OH/HH; new GAFF2 type/connectivity required; do not retain water type/LJ'
 else:
  if pref[3] in {'OG','HG'}: disposition='regenerated Ser hydroxyl; use compatible standard Ser candidate, reassign charges and OG-HG bonded terms'
  else: disposition='standard Ser atom; matching source Ser candidate exists, but audit local boundary/CMAP separately'
 rows.append({'P_reference':pref,'R_reference':rref,'R_particle_index':idx,'R_residue_name':atom.residue.name,'R_atom_type':str(atom.type),'R_mass_dalton':float(atom.mass),'R_charge_e':float(atom.charge),'R_sigma_angstrom_prmtop':float(atom.sigma),'R_sigma_nm_openmm_audit':float(item['R_source_provenance']['sigma_nm']),'sigma_reconciliation':'exact' if float(atom.epsilon)>0 else 'sigma_irrelevant_epsilon_zero','R_epsilon_kcal_mol':float(atom.epsilon),'P_disposition':disposition,'R_charge_is_P_charge':False,'source_topology':str(TOP)})
types={}
for row in rows:types.setdefault(row['R_atom_type'],0);types[row['R_atom_type']]+=1
sha=hashlib.sha256(TOP.read_bytes()).hexdigest()
out={'schema':'mhetase_paper_amber_local_atom_type_audit_v1','status':'PASS_PRMTOP_TO_OPENMM_LOCAL_NONBONDED_RECONCILIATION','scope':'Reads deposited wtstep2.top with ParmEd and cross-checks all 28 mapped local atom mass, charge, sigma and epsilon against the prior serialized-R-System audit. Atom-type names are retained from the prmtop. No values are assigned to P.','source':{'prmtop':str(TOP),'sha256':sha,'atom_count':len(structure.atoms),'residue_count':len(structure.residues),'bond_count':len(structure.bonds),'angle_count':len(structure.angles),'dihedral_count':len(structure.dihedrals)},'local_atom_count':len(rows),'R_atom_type_counts':types,'per_atom_records':rows,'interpretation':['R partial charges are reactant charges and are not transferred to P.','R atom type/LJ values for the unchanged TPA ring/carboxylate are candidate reuse only after the product GAFF2 assignment confirms the same types.','The two water-derived atoms now in TPA require product hydroxyl types; do not carry OW/HW water LJ/types.','Regenerated Ser must use standard Ser parameters rather than acyl-Ser charges; product boundary/CMAP terms remain a separate check.']}
(D/'paper_R_prmtop_local_atom_type_audit.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
lines=['# Deposited Amber prmtop local atom-type audit','','The deposited `wtstep2.top` was parsed with ParmEd. For all 28 mapped R-site particles, atom order/name, mass, partial charge and epsilon reconcile with the prior serialized-R OpenMM audit within 2×10⁻⁷; sigma also matches wherever epsilon is nonzero. For water hydrogens, epsilon is zero, so sigma is physically irrelevant and ParmEd/Amber prmtop and OpenMM may store different arbitrary values. This confirms the atom-type source and local nonbonded provenance; R charges are not P charges.','','| R type | Count in 28-atom patch |','|---|---:|']
for k,v in sorted(types.items()):lines.append(f'| {k} | {v} |')
lines+=['','## Product-side disposition','','- TPA ring and remote carboxylate atoms: R GAFF type/LJ values are candidate transfers only; check the product GAFF2 typing and recompute the full TPA RESP charge vector.','- C1/O2: retain only if product GAFF2 atom typing confirms compatible carbonyl types and bonded terms.','- Former water O/H1 (P TPA OH/HH): new product hydroxyl GAFF2 types and bonded terms are required; do not retain OW/HW water parameters.','- Former Ser O1 and water H2: use the standard Ser template candidates for the hydroxyl, with site-specific charge/bond reassignment.','- Ser peptide-boundary and CMAP terms remain subject to the separate R/P patch audit.','','The JSON gives all 28 mapped atom references, exact R types and source values. These are provenance/candidates only; no product parameter assignment or OpenMM System was created.','']
(D/'paper_R_prmtop_local_atom_type_audit.md').write_text('\n'.join(lines),encoding='utf8')
print(json.dumps({'status':out['status'],'atoms':len(rows),'type_counts':types,'sha256':sha,'outputs':[str(D/'paper_R_prmtop_local_atom_type_audit.json'),str(D/'paper_R_prmtop_local_atom_type_audit.md')]},indent=2))
