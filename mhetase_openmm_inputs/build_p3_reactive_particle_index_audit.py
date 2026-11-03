from __future__ import annotations
import gzip, hashlib, json
from pathlib import Path
ROOT=Path(r'D:\MHETase'); OUT=ROOT/'mhetase_openmm_inputs'
R_PDB=ROOT/'P3_outputs'/'solvation_candidate'/'mhetase_P3_R_solvated_coordinates_candidate.pdb'
P_PDB=ROOT/'P3_outputs'/'solvation_candidate'/'mhetase_P3_P_solvated_coordinates_candidate.pdb'
MAP=ROOT/'P3_outputs'/'solvation_candidate'/'mhetase_P3_R_to_P_solvated_coordinate_map.json.gz'
N_EXPECTED=84699
PAIRS=[
 ('break',('R','1','183','C1'),('R','1','183','O1')),
 ('break',('R','1','562','O'),('R','1','562','H2')),
 ('form',('R','1','183','C1'),('R','1','562','O')),
 ('form',('R','1','183','O1'),('R','1','562','H2')),
]
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
 return h.hexdigest()
def pdb_atoms(path,state):
 d={}; n=0
 with path.open(encoding='ascii',errors='replace') as f:
  for line in f:
   if line[:6].strip() not in {'ATOM','HETATM'}: continue
   n+=1; name=line[12:16].strip(); chain=line[21:22].strip(); resid=line[22:26].strip()
   key=(state,chain,resid,name); element=line[76:78].strip().upper()
   if not element: element=''.join(c for c in name if c.isalpha())[:1].upper()
   if key in d: raise ValueError(f'duplicate PDB atom reference {key}')
   d[key]={'particle_index':n-1,'pdb_serial':int(line[6:11]),'element':element,'residue_name':line[17:20].strip()}
 return d,n
def main():
 r,rn=pdb_atoms(R_PDB,'R'); p,pn=pdb_atoms(P_PDB,'P')
 if (rn,pn)!=(N_EXPECTED,N_EXPECTED): raise ValueError(f'particle count mismatch: R={rn}, P={pn}')
 with gzip.open(MAP,'rt',encoding='utf-8') as f: data=json.load(f)
 rows=data.get('pairs')
 if not isinstance(rows,list) or len(rows)!=N_EXPECTED: raise ValueError(f'expected full {N_EXPECTED}-atom mapping; got {len(rows) if isinstance(rows,list) else None}')
 mapping={tuple(map(str,x[0])):tuple(map(str,x[1])) for x in rows}
 targets=list(mapping.values())
 if len(mapping)!=N_EXPECTED or len(set(targets))!=N_EXPECTED: raise ValueError('atom mapping is not bijective')
 result=[]; used=set()
 for kind,a,b in PAIRS:
  row={'change':kind,'R_atoms':[],'P_atoms':[]}
  for ref in (a,b):
   if ref not in r or ref not in mapping: raise KeyError(f'missing R atom/map {ref}')
   pref=mapping[ref]
   if pref not in p: raise KeyError(f'missing mapped P atom {pref}')
   ra,pa=r[ref],p[pref]
   if ra['element']!=pa['element']: raise ValueError(f'element mismatch {ref}->{pref}')
   used.add(ra['particle_index'])
   row['R_atoms'].append({'reference':list(ref),'particle_index':ra['particle_index'],'element':ra['element'],'pdb_serial':ra['pdb_serial']})
   row['P_atoms'].append({'reference':list(pref),'particle_index':pa['particle_index'],'element':pa['element'],'pdb_serial':pa['pdb_serial']})
  row['R_particle_pair']=[x['particle_index'] for x in row['R_atoms']]
  row['P_particle_pair']=[x['particle_index'] for x in row['P_atoms']]
  row['EVB_canonical_reference_pair']=[x['reference'] for x in row['R_atoms']]
  result.append(row)
 payload={'schema':'mhetase_p3_reactive_particle_index_audit_v1','status':'PASS_STATIC_REFERENCE_AND_INDEX_MAPPING','scope':'PDB-order particle indices and map only; no OpenMM System or molecular calculation was created.','expected_particles_per_endpoint':N_EXPECTED,'observed_particles':{'R':rn,'P':pn},'full_atom_map_bijective':True,'unique_reactive_R_indices':sorted(used),'reactive_pair_count':len(result),'pairs':result,'inputs':{str(x):sha(x) for x in (R_PDB,P_PDB,MAP)}}
 (OUT/'p3_reactive_particle_index_audit.json').write_text(json.dumps(payload,indent=2)+'\n',encoding='utf-8')
 labels={'break':'broken in P','form':'formed in P'}
 def lab(x): return f"{x['reference'][1]}:{x['reference'][2]} {x['reference'][3]}"
 lines=['# P3 reactive particle-index audit','',f"**Status:** `{payload['status']}`",'','This table maps the four R→P reactive bond changes to zero-based particle indices in both shared-solvent endpoint coordinate files. R and P PDB orders differ in the modified-ligand region, so numeric indices do not necessarily match. Cross-state identity is carried by the explicit atom map. PDB order matches the builder’s topology-index convention.','','| EVB bond change | R atom A | R atom B | R indices | P mapped atom A | P mapped atom B | P indices |','|---|---|---|---:|---|---|---:|']
 for x in result:
  a,b=x['R_atoms']; c,d=x['P_atoms']
  lines.append(f"| {labels[x['change']]} | {lab(a)} | {lab(b)} | {x['R_particle_pair'][0]}–{x['R_particle_pair'][1]} | {lab(c)} | {lab(d)} | {x['P_particle_pair'][0]}–{x['P_particle_pair'][1]} |")
 lines += ['',f"R and P each contain {N_EXPECTED:,} coordinate atoms. The full atom map is bijective; all listed reactive atoms exist and mapped elements match. EVB reactive identities are the canonical atom-reference pairs. The adapter uses the R state as the scaffold source and records P indices separately. Full serials, references and SHA-256 hashes are in `p3_reactive_particle_index_audit.json`.",'','The pairs are C1–Ser O1 cleavage; attacking-water O–H2 cleavage; C1–water O formation; and Ser O1–H2 formation. This audit supplies no Morse parameters, product force-field terms, or validation of proton-relay path fidelity. The P3 adapter’s two-state scope still lacks an explicit transient His486–H diabatic state.','','Static file audit only. No OpenMM System was constructed and no energy, minimization, MD, FEP, QC, or EVB calculation was run.']
 (OUT/'P3_REACTIVE_PARTICLE_INDEX_AUDIT.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
 print(json.dumps({'status':payload['status'],'particles':payload['observed_particles'],'pairs':[{'change':x['change'],'R_indices':x['R_particle_pair'],'P_indices':x['P_particle_pair'],'R_refs':[a['reference'] for a in x['R_atoms']],'P_refs':[a['reference'] for a in x['P_atoms']]} for x in result]},indent=2))
if __name__=='__main__': main()
