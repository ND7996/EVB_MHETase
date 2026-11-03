import json,gzip
from collections import defaultdict
from pathlib import Path
from openmm import app
ROOT=Path(r'D:\MHETase');D=ROOT/'mhetase_openmm_inputs'
def load(path,state):
 p=app.PDBFile(str(path));atoms=list(p.topology.atoms());refs={(state,a.residue.chain.id,int(a.residue.id),a.name.strip()):a.index for a in atoms};edges={frozenset((a.index,b.index)) for a,b in p.topology.bonds()};return atoms,refs,edges
ra,rr,re=load(ROOT/'mhetase_paper_amber_R.pdb','R');pa,pr,pe=load(ROOT/'mhetase_product_geometry_candidate.pdb','P')
mp=json.loads(gzip.open(ROOT/'mhetase_full_atom_mapping.json.gz','rt',encoding='utf8').read())['pairs'];r2p={tuple(r):tuple(p) for r,p in mp};ri2pi={rr[r]:pr[p] for r,p in r2p.items()};pi2ri={v:k for k,v in ri2pi.items()};Pedges={frozenset((pi2ri[a],pi2ri[b])) for e in pe for a,b in [tuple(e)]};Redges=re
patch=json.loads((D/'paper_R_local_site_patch_boundary_audit.json').read_text(encoding='utf8'));local=set(patch['local_R_particle_indices']);typ=json.loads((D/'paper_R_prmtop_local_atom_type_audit.json').read_text(encoding='utf8'));types={r['R_particle_index']:r['R_atom_type'] for r in typ['per_atom_records']};classes=json.loads((D/'paper_R_local_torsion_classification.json').read_text(encoding='utf8'))
def atomref(i):
 a=ra[i];return f'{a.residue.chain.id}:{a.residue.id}:{a.name}'
def haspath(q):return all(frozenset((a,b)) in Pedges for a,b in zip(q,q[1:]))
def hasstar(q):return any(all(frozenset((center,x)) in Pedges for x in q if x!=center) for center in q)
out={'schema':'mhetase_R_local_bonded_term_disposition_audit_v1','status':'TOPOLOGY_DISPOSITION_CLASSIFIED__PARAMETER_TRANSFER_NOT_APPROVED','scope':'Classifies R records touching the 28-atom patch against mapped P PDB connectivity. “Present in P graph” means connectivity is retained only; it does not approve R parameters for P. Product type/force-field comparison remains required.','counts':{},'records':{},'interpretation':['R-only chemical bonds are removed from the regular P harmonic topology and replaced by state-specific EVB Morse terms after P-System construction.','The R-only H1-H2 water-shape harmonic is an auxiliary R-state term and must not be a fifth Morse pair.','R terms whose required P graph edges survive are candidates to retain only after product atom types/source are shown compatible.','P-only endpoint bond terms require product-source harmonic parameters in P and are then converted to EVB Morse terms.','R CMAP entries at Cys182 and Glu184 remain topologically present; standard Ser183 adds a product-side CMAP term from compatible ff19SB source.']}
# Bonds, angles, source term rows
for kind in ('bonds','angles'):
 rows=[]
 for rec in patch['records'][kind]:
  q=list(map(int,rec['particles']))
  if kind=='bonds':
   pair=frozenset(q); auxiliary=set(q)=={68233,68234}; graph=pair in Pedges
   if auxiliary: disposition='R-only auxiliary H1-H2 water geometry harmonic; preserve only in R; exclude from chemical Morse set'
   elif pair not in Pedges: disposition='R-only chemical bond; omit from P harmonic topology and represent as an EVB reactive pair'
   else: disposition='P graph bond retained; R parameter is reuse candidate pending product atom-type/source match'
  else:
   graph=all(frozenset((a,b)) in Pedges for a,b in zip(q,q[1:]))
   disposition='P angle path retained; R parameter is reuse candidate pending product atom-type/source match' if graph else 'P angle path broken; remove/rebuild from product force-field source'
  rows.append({'particles':q,'atoms':[atomref(i) for i in q],'patch_boundary':not all(i in local for i in q),'P_graph_supported':graph,'disposition':disposition,'R_parameters':rec['parameters']})
 out['records'][kind]=rows
# Proper/improper terms from exact prmtop-index classification
rows=[]
for cls,items in classes['records'].items():
 for rec in items:
  q=list(map(int,rec['particles']));graph=haspath(q) if cls=='proper_path' else hasstar(q) if cls=='improper_star' else False
  disposition=('P graph pattern retained; candidate R term only after GAFF/ff19SB type/source match' if graph else 'P graph pattern absent; remove from P and rebuild applicable product terms')
  rows.append({'torsion_index':rec['torsion_index'],'classification':cls,'particles':q,'atoms':rec['atoms'],'patch_boundary':not all(i in local for i in q),'P_graph_supported':graph,'disposition':disposition,'periodicity':rec['periodicity'],'phase_rad':rec['phase_rad'],'k_kj_mol':rec['k_kj_mol']})
out['records']['torsions']=rows
# CMAP records; two backbone residues at patch boundary
cmap=[]
for rec in patch['records']['cmap']:
 q=list(map(int,rec['particles']));groups=(q[:4],q[4:8]);support=[haspath(list(g)) for g in groups]
 cmap.append({'torsion_index':rec['parameters']['torsion_index'],'map_index':rec['parameters']['map_index'],'particles':q,'atoms':rec['atoms'],'two_phi_psi_paths_supported_in_P_graph':support,'disposition':'R Cys182/Glu184 backbone CMAP paths remain; preserve candidate after map/index reconciliation' if all(support) else 'P graph mismatch; rebuild/check CMAP topology'})
out['records']['cmap']=cmap
for kind,rows in out['records'].items():
 counts=defaultdict(int)
 for r in rows:
  if kind=='bonds':key='auxiliary' if 'auxiliary' in r['disposition'] else 'broken_reactive' if 'R-only chemical' in r['disposition'] else 'retained_path_candidate'
  elif kind=='angles':key='retained_path_candidate' if r['P_graph_supported'] else 'broken_path'
  elif kind=='torsions':key=f"{r['classification']}__"+('retained_path_candidate' if r['P_graph_supported'] else 'broken_pattern')
  else:key='retained_R_boundary_CMAP'
  counts[key]+=1
 out['counts'][kind]=dict(counts)
# graph delta and P-only reactive bonds from established audit
graph=json.loads((D/'mapped_RP_covalent_graph_audit.json').read_text(encoding='utf8'));out['reactive_graph_changes']={'R_only':graph['R_only_edges'],'P_only':graph['P_only_edges_mapped_to_R']}
(D/'paper_R_local_bonded_term_disposition.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
lines=['# R-to-P bonded-term disposition audit','','This static audit checks each R force record touching the 28-atom patch against the mapped P coordinate-file graph. A retained graph path is only a parameter reuse candidate; it is not proof that the R atom types or force constants are valid in P.','','## Counts by disposition','', '| R term class | Disposition | Count |','|---|---|---:|']
for kind,cc in out['counts'].items():
 for label,n in cc.items():lines.append(f'| {kind} | {label} | {n} |')
lines += ['', '## Product-side interpretation','',*[f'- {x}' for x in out['interpretation']],'','Exact R source values, mapped references, path support and per-record disposition are in the JSON. No product parameters are invented.','']
(D/'paper_R_local_bonded_term_disposition.md').write_text('\n'.join(lines),encoding='utf8')
print(json.dumps({'counts':out['counts'],'outputs':[str(D/'paper_R_local_bonded_term_disposition.json'),str(D/'paper_R_local_bonded_term_disposition.md')]},indent=2))



