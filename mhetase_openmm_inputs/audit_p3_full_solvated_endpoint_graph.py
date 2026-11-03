from __future__ import annotations
import gzip, hashlib, json
from collections import defaultdict
from pathlib import Path

ROOT=Path(r'D:\MHETase'); OUT=ROOT/'mhetase_openmm_inputs'
COORD=ROOT/'P3_outputs'/'solvation_candidate'
R_PDB=COORD/'mhetase_P3_R_solvated_coordinates_candidate.pdb'
P_PDB=COORD/'mhetase_P3_P_solvated_coordinates_candidate.pdb'
MAP=COORD/'mhetase_P3_R_to_P_solvated_coordinate_map.json.gz'
DRY_AUDIT=OUT/'p3_endpoint_bond_change_audit.json'
N_EXPECTED=84699
DISULFIDES=[('9','50'),('182','487'),('261','278'),('298','306'),('535','557')]
REACTIVE_R=[('R','1','183','C1'),('R','1','183','O1'),('R','1','562','O'),('R','1','562','H1'),('R','1','562','H2')]

def sha(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
 return h.hexdigest()

def read_records(path,state):
 atoms={}; serial_to_ref={}; residue_atoms=defaultdict(dict); conect=set(); n=0
 with path.open(encoding='ascii',errors='replace') as f:
  for line in f:
   rec=line[:6].strip()
   if rec in {'ATOM','HETATM'}:
    n+=1; serial=int(line[6:11]); name=line[12:16].strip(); resname=line[17:20].strip(); chain=line[21:22].strip(); resid=line[22:26].strip()
    ref=(state,chain,resid,name)
    if serial in serial_to_ref or ref in atoms: raise ValueError(f'duplicate PDB atom serial/reference {serial} {ref}')
    elem=line[76:78].strip().upper() or ''.join(c for c in name if c.isalpha())[:1].upper()
    atoms[ref]={'serial':serial,'element':elem,'resname':resname}; serial_to_ref[serial]=ref; residue_atoms[(chain,resid,resname)][name]=ref
   elif rec=='CONECT':
    s=line[6:11].strip()
    if not s: continue
    src=int(s)
    for i in range(11,len(line),5):
     t=line[i:i+5].strip()
     if t: conect.add(tuple(sorted((src,int(t)))) )
 if n!=N_EXPECTED: raise ValueError(f'{path}: expected {N_EXPECTED} atom records, got {n}')
 explicit=set()
 for a,b in conect:
  if a not in serial_to_ref or b not in serial_to_ref: raise ValueError(f'{path}: CONECT refers to missing atom serial {a}-{b}')
  explicit.add(frozenset((serial_to_ref[a],serial_to_ref[b])))
 waters={}; malformed=[]
 for key,names in residue_atoms.items():
  if key[2]!='HOH': continue
  if set(names)!={'O','H1','H2'}: malformed.append({'residue':list(key),'atom_names':sorted(names)}); continue
  waters[(key[0],key[1])]=names
 if malformed: raise ValueError(f'{path}: malformed TIP3P HOH records {malformed[:3]}')
 return atoms,residue_atoms,explicit,waters

def main():
 r,rres,r_conect,r_waters=read_records(R_PDB,'R'); p,pres,p_conect,p_waters=read_records(P_PDB,'P')
 with gzip.open(MAP,'rt',encoding='utf-8') as f: raw=json.load(f)
 pairs=raw.get('pairs')
 if not isinstance(pairs,list) or len(pairs)!=N_EXPECTED: raise ValueError('Full shared-solvent atom map is absent or has incorrect length')
 r_to_p={}; seen_p=set(); element_mismatch=[]
 for r_raw,p_raw in pairs:
  rr=tuple(str(x) for x in r_raw); pp=tuple(str(x) for x in p_raw)
  if rr not in r or pp not in p: raise ValueError(f'mapped reference absent: {rr}->{pp}')
  if rr in r_to_p or pp in seen_p: raise ValueError('atom map is not bijective')
  if r[rr]['element']!=p[pp]['element']: element_mismatch.append((rr,pp,r[rr]['element'],p[pp]['element']))
  r_to_p[rr]=pp; seen_p.add(pp)
 if set(r)!=set(r_to_p) or set(p)!=seen_p: raise ValueError('map does not cover both full PDB atom-reference sets')
 if element_mismatch: raise ValueError(f'mapped element identity mismatches: {element_mismatch[:5]}')
 def has_edge(edge_set,a,b): return frozenset((a,b)) in edge_set
 expected_p={ref:r_to_p[ref] for ref in REACTIVE_R}
 for ref in REACTIVE_R:
  if ref not in r_to_p: raise KeyError(f'missing reactive map ref {ref}')
 r_break_c1_o1=has_edge(r_conect,REACTIVE_R[0],REACTIVE_R[1])
 # R water O-H2 is represented by the standard HOH residue template; confirm it is the mapped attacking water.
 r_water_key=(REACTIVE_R[2][1],REACTIVE_R[2][2])
 r_water_ok=r_water_key in r_waters and r_waters[r_water_key]['O']==REACTIVE_R[2] and r_waters[r_water_key]['H2']==REACTIVE_R[4]
 p_form_c1_water_o=has_edge(p_conect,expected_p[REACTIVE_R[0]],expected_p[REACTIVE_R[2]])
 # P Ser183 is a standard SER residue; confirm both mapped atoms are in the same SER residue.
 p_ser_og=expected_p[REACTIVE_R[1]]; p_ser_hg=expected_p[REACTIVE_R[4]]
 p_ser_key=(p_ser_og[1],p_ser_og[2],'SER')
 p_ser_pair_ok=p_ser_key in pres and pres[p_ser_key].get('OG')==p_ser_og and pres[p_ser_key].get('HG')==p_ser_hg
 # P product shows the attacking water oxygen as TPA:OH, explicitly connected to C1.
 p_c1_oh_ok=p_form_c1_water_o and p[expected_p[REACTIVE_R[2]]]['resname']=='TPA'
 # R water H2 -> P SER HG is the net water O-H cleavage / Ser O-H formation pair.
 r_h2_is_water=r_water_ok
 reactive_checks={'R_C1_O1_explicitly_connected':r_break_c1_o1,'R_attacking_water_O_H2_same_HOH':r_h2_is_water,'P_C1_attacking_water_O_explicitly_connected':p_c1_oh_ok,'P_regenerated_SER_OG_HG_same_residue':p_ser_pair_ok}
 if not all(reactive_checks.values()): raise ValueError(f'reactive endpoint reference/connectivity check failed: {reactive_checks}')
 # Verify all five disulfide CONECT links remain explicit in both coordinate files.
 disulfides=[]
 for a,b in DISULFIDES:
  ra=('R','1',a,'SG'); rb=('R','1',b,'SG'); pa=r_to_p[ra]; pb=r_to_p[rb]
  present_r=has_edge(r_conect,ra,rb); present_p=has_edge(p_conect,pa,pb)
  disulfides.append({'R_residues':[a,b],'R_refs':[list(ra),list(rb)],'P_refs':[list(pa),list(pb)],'present_in_R_CONECT':present_r,'present_in_P_CONECT':present_p})
 if not all(x['present_in_R_CONECT'] and x['present_in_P_CONECT'] for x in disulfides): raise ValueError('a required disulfide CONECT edge is absent')
 dry=json.loads(DRY_AUDIT.read_text(encoding='utf-8'))
 dry_status=str(dry.get('status',''))
 if 'FOUR_INTENDED_REACTIVE_BONDS' not in dry_status or 'DISULFIDES_PRESERVED' not in dry_status: raise ValueError(f'existing dry endpoint graph audit does not report the expected result: {dry_status}')
 payload={'schema':'mhetase_p3_full_solvated_endpoint_connectivity_audit_v1','status':'PASS_FULL_SOLVATED_REFERENCE_MAP_AND_REACTIVE_LINKS','scope':'Fixed-column parsing of full R/P PDB atom references and CONECT records; standard HOH atom grouping; cross-check against the existing dry OpenMM covalent graph audit. No full-solvent OpenMM topology/System/Context was constructed.','particle_count':{'R':len(r),'P':len(p)},'map_count':len(pairs),'map_bijective_and_element_consistent':True,'water_residue_count':{'R':len(r_waters),'P':len(p_waters)},'explicit_conect_edge_count':{'R':len(r_conect),'P':len(p_conect)},'reactive_reference_mapping':{str(k):list(v) for k,v in expected_p.items()},'reactive_endpoint_checks':reactive_checks,'disulfides':disulfides,'all_five_disulfides_explicit_in_both_PDBs':True,'dry_endpoint_graph_audit_status':dry.get('status'),'dry_graph_audit_file':str(DRY_AUDIT),'inputs':{str(x):sha(x) for x in (R_PDB,P_PDB,MAP,DRY_AUDIT)},'limitations':['This full-solvent record audit does not reconstruct all protein bonds; the dry OpenMM graph audit supplies that evidence.','PDB connectivity does not encode bond orders or force constants.','No product force-field parameters, production endpoint Systems, or EVB mechanism validation are established.']}
 out_json=OUT/'p3_full_solvated_endpoint_connectivity_audit.json'; out_md=OUT/'P3_FULL_SOLVATED_ENDPOINT_CONNECTIVITY_AUDIT.md'
 out_json.write_text(json.dumps(payload,indent=2)+'\n',encoding='utf-8')
 lines=['# P3 full shared-solvent endpoint connectivity audit','',f"**Status:** `{payload['status']}`",'',f"Both coordinate PDBs contain {N_EXPECTED:,} atoms. The full cross-state atom map is bijective and element-consistent. This audit checks the four reactive atom identities across those files, explicit substrate/disulfide CONECT records, standard HOH O/H1/H2 residue grouping, and the existing dry-endpoint OpenMM graph audit ({dry.get('status')}).",'','| Endpoint feature | R/P check |','|---|---|',f"| R acyl C1–Ser O1 CONECT | {'PASS' if r_break_c1_o1 else 'FAIL'} |",f"| R attacking water O/H2 in HOH | {'PASS' if r_water_ok else 'FAIL'} |",f"| P TPA C1–attacking-water-derived OH CONECT | {'PASS' if p_c1_oh_ok else 'FAIL'} |",f"| P regenerated Ser183 OG/HG in same SER | {'PASS' if p_ser_pair_ok else 'FAIL'} |",'','All five mapped disulfide pairs are explicitly present in both full coordinate files. R/P water residue counts are '+str(len(r_waters))+' / '+str(len(p_waters))+'.','',"Cross-checking full-coordinate references against the dry OpenMM graph audit establishes the expected endpoint bond-change pattern. This supplements, but does not replace, the dry graph audit and does not reconstruct every full-solvent protein bond, determine bond orders or force constants, validate parameters, create Systems, or establish proton-transfer timing or EVB path fidelity. No OpenMM System/Context or molecular calculation was performed.",'',f"Machine-readable report with input hashes: `{out_json.name}`."]
 out_md.write_text('\n'.join(lines)+'\n',encoding='utf-8')
 print(json.dumps({'status':payload['status'],'atoms':payload['particle_count'],'map_count':payload['map_count'],'water_residues':payload['water_residue_count'],'explicit_conect':payload['explicit_conect_edge_count'],'reactive_checks':reactive_checks,'disulfides':len(disulfides),'dry_graph_status':dry.get('status'),'outputs':[str(out_json),str(out_md)]},indent=2))
if __name__=='__main__': main()
