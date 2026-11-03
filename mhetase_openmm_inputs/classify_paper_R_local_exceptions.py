import json,gzip
from collections import deque
from pathlib import Path
import openmm
from openmm import app,unit
root=Path(r'D:\MHETase'); data=root/'mhetase_openmm_inputs'
mp=json.loads(gzip.open(root/'mhetase_full_atom_mapping.json.gz','rt').read())['pairs'];p_to_r={tuple(p):tuple(r) for r,p in mp};loc=json.loads((data/'full_P_local_parameter_coverage_audit.json').read_text());rrefs={p_to_r[tuple(x['P_reference'])] for x in loc['per_atom_provenance_records']}
pdb=app.PDBFile(str(root/'mhetase_paper_amber_R.pdb'));atoms=list(pdb.topology.atoms());byref={('R',a.residue.chain.id,int(a.residue.id),a.name.strip()):a.index for a in atoms};local={byref[r] for r in rrefs}
sys=openmm.XmlSerializer.deserialize((root/'mhetase_paper_amber_R_system.xml').read_text());adj={i:set() for i in range(sys.getNumParticles())};bf=next(f for f in sys.getForces() if isinstance(f,openmm.HarmonicBondForce))
for j in range(bf.getNumBonds()):
 a,b,*_=bf.getBondParameters(j);a=int(a);b=int(b);adj[a].add(b);adj[b].add(a)
def dist3(a,b):
 q=deque([(a,0)]);seen={a}
 while q:
  x,d=q.popleft()
  if x==b:return d
  if d==3:continue
  for y in adj[x]:
   if y not in seen:seen.add(y);q.append((y,d+1))
 return None
atomsname=lambda i:f'{atoms[i].residue.chain.id}:{atoms[i].residue.id}:{atoms[i].name}'
nf=next(f for f in sys.getForces() if isinstance(f,openmm.NonbondedForce));classes={'1-2':[],'1-3':[],'1-4':[],'other_or_unconnected':[]}
for j in range(nf.getNumExceptions()):
 a,b,q,sig,eps=nf.getExceptionParameters(j);a=int(a);b=int(b)
 if a not in local and b not in local:continue
 d=dist3(a,b);key={1:'1-2',2:'1-3',3:'1-4'}.get(d,'other_or_unconnected')
 classes[key].append({'exception_index':j,'particles':[a,b],'atoms':[atomsname(a),atomsname(b)],'crosses_local_patch':not(a in local and b in local),'shortest_bond_path':d,'chargeprod_e2':q.value_in_unit(unit.elementary_charge**2),'sigma_nm':sig.value_in_unit(unit.nanometer),'epsilon_kj_mol':eps.value_in_unit(unit.kilojoule_per_mole)})
summary={k:{'total':len(v),'internal':sum(not x['crosses_local_patch'] for x in v),'cross_boundary':sum(x['crosses_local_patch'] for x in v)} for k,v in classes.items()}
out={'status':'R_EXCEPTION_PATH_CLASSIFICATION','scope':'Exact serialized R exceptions that touch the mapped 28-atom patch, classified by shortest path in the R harmonic-bond graph up to three bonds. R values are provenance; P exceptions must be rebuilt from P connectivity and approved parameters.','counts':summary,'records':classes,'method':'Breadth-first search in harmonic-bond graph; distance 1=1-2, distance 2=1-3, distance 3=1-4. More distant/unconnected exceptions are reported separately.'}
(data/'paper_R_local_exception_path_classification.json').write_text(json.dumps(out,indent=2)+'\n')
lines=['# R local nonbonded-exception path classification','','Static classification of the serialized R exceptions touching the 28 changed-site atoms. The R values and labels establish provenance only; the P exception list must be generated from P connectivity.','','| R exception class | Total | Within local patch | Across patch boundary |','|---|---:|---:|---:|']
for k,v in summary.items():lines.append(f"| {k} | {v['total']} | {v['internal']} | {v['cross_boundary']} |")
lines += ['', 'The detailed JSON lists every pair, R atom reference, exception value and shortest bond-path distance. No OpenMM Context, energy or trajectory was created.','']
(data/'paper_R_local_exception_path_classification.md').write_text('\n'.join(lines),encoding='utf8')
print(json.dumps({'counts':summary,'files':[str(data/'paper_R_local_exception_path_classification.json'),str(data/'paper_R_local_exception_path_classification.md')]},indent=2))
