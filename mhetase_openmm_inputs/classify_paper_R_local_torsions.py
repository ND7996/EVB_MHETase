import json,gzip
from pathlib import Path
import openmm
from openmm import app
root=Path(r'D:\MHETase'); data=root/'mhetase_openmm_inputs'
mp=json.loads(gzip.open(root/'mhetase_full_atom_mapping.json.gz','rt').read())['pairs']; p_to_r={tuple(p):tuple(r) for r,p in mp}
loc=json.loads((data/'full_P_local_parameter_coverage_audit.json').read_text()); rrefs={p_to_r[tuple(x['P_reference'])] for x in loc['per_atom_provenance_records']}
atoms=list(app.PDBFile(str(root/'mhetase_paper_amber_R.pdb')).topology.atoms()); byref={('R',a.residue.chain.id,int(a.residue.id),a.name.strip()):a.index for a in atoms}; local={byref[r] for r in rrefs}
sys=openmm.XmlSerializer.deserialize((root/'mhetase_paper_amber_R_system.xml').read_text()); adj={i:set() for i in range(sys.getNumParticles())}
bf=next(f for f in sys.getForces() if isinstance(f,openmm.HarmonicBondForce))
for j in range(bf.getNumBonds()):
 a,b,*_=bf.getBondParameters(j); a=int(a);b=int(b);adj[a].add(b);adj[b].add(a)
f=next(f for f in sys.getForces() if isinstance(f,openmm.PeriodicTorsionForce)); classes={'proper_path':[],'improper_star':[],'ambiguous_both':[],'other_topology':[]}
def nm(i):
 a=atoms[i];return f'{a.residue.chain.id}:{a.residue.id}:{a.name}'
for j in range(f.getNumTorsions()):
 a,b,c,d,n,phase,k=f.getTorsionParameters(j); q=(int(a),int(b),int(c),int(d))
 if not any(i in local for i in q): continue
 path=all(y in adj[x] for x,y in zip(q,q[1:]));star=any(all(x in adj[center] for x in q if x!=center) for center in q)
 key='ambiguous_both' if path and star else 'proper_path' if path else 'improper_star' if star else 'other_topology'
 classes[key].append({'torsion_index':j,'particles':list(q),'atoms':[nm(i) for i in q],'patch_internal':all(i in local for i in q),'periodicity':int(n),'phase_rad':float(phase.value_in_unit(openmm.unit.radian)),'k_kj_mol':float(k.value_in_unit(openmm.unit.kilojoule_per_mole))})
counts={k:{'touching':len(v),'internal':sum(x['patch_internal'] for x in v),'crossing_boundary':sum(not x['patch_internal'] for x in v)} for k,v in classes.items()}
out={'status':'CLASSIFIED_FROM_R_BONDED_GRAPH','scope':'R periodic torsion records touching the local patch; graph criterion is a four-atom sequential path (proper) or one atom bonded to the other three (improper).','counts':counts,'records':classes,'rule':'If both path and star, ambiguous_both; if neither, other_topology.'}
(data/'paper_R_local_torsion_classification.json').write_text(json.dumps(out,indent=2)+'\n')
patch=json.loads((data/'paper_R_local_site_patch_boundary_audit.json').read_text()); pc=patch['counts']; pc['torsions']={**pc['torsions'],'proper_path':counts['proper_path'],'improper_star':counts['improper_star'],'ambiguous_both':counts['ambiguous_both'],'other_topology':counts['other_topology']}
patch['counts']=pc
(data/'paper_R_local_site_patch_boundary_audit.json').write_text(json.dumps(patch,indent=2)+'\n')
md=data/'paper_R_local_site_patch_boundary_audit.md'; txt=md.read_text(encoding='utf8'); txt=txt.replace('| torsions | 107 | 63 | 44 |','| torsions (97 proper, 10 improper) | 107 | 63 | 44 |');md.write_text(txt,encoding='utf8')
prov=data/'paper_R_local_site_force_provenance.md'; txt=prov.read_text(encoding='utf8'); txt=txt.replace('proper torsions 107','torsion records 107 (97 proper and 10 improper)'); prov.write_text(txt,encoding='utf8')
print(json.dumps({'torsion_class_counts':counts,'updated':[str(data/'paper_R_local_torsion_classification.json'),str(data/'paper_R_local_site_patch_boundary_audit.json'),str(md),str(prov)]},indent=2))

