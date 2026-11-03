import json,gzip
from pathlib import Path
import openmm
from openmm import app
root=Path(r'D:\MHETase'); data=root/'mhetase_openmm_inputs'
mp=json.loads(gzip.open(root/'mhetase_full_atom_mapping.json.gz','rt').read())['pairs']; p_to_r={tuple(p):tuple(r) for r,p in mp}
loc=json.loads((data/'full_P_local_parameter_coverage_audit.json').read_text()); rrefs={p_to_r[tuple(x['P_reference'])] for x in loc['per_atom_provenance_records']}
pdb=app.PDBFile(str(root/'mhetase_paper_amber_R.pdb')); atoms=list(pdb.topology.atoms()); byref={('R',a.residue.chain.id,int(a.residue.id),a.name.strip()):a.index for a in atoms}; local={byref[r] for r in rrefs}
sys=openmm.XmlSerializer.deserialize((root/'mhetase_paper_amber_R_system.xml').read_text())
if sys.getNumParticles()!=len(atoms) or len(local)!=28: raise ValueError('R source or local-site mapping mismatch')
def ref(i):
 a=atoms[i]; return [a.residue.chain.id,str(a.residue.id),a.name]
entries={}
def capture(force_name,iterable,extract):
 rows=[]
 for params in iterable:
  inds,detail=extract(params)
  hit=any(i in local for i in inds)
  if hit: rows.append({'particles':list(inds),'atoms':[ref(i) for i in inds],'patch_internal':all(i in local for i in inds),'parameters':detail})
 if rows: entries[force_name]=rows
for force in sys.getForces():
 if isinstance(force,openmm.HarmonicBondForce):
  def items():
   for j in range(force.getNumBonds()): yield force.getBondParameters(j)
  capture('bonds',items(),lambda x: ((int(x[0]),int(x[1])),{'length_nm':x[2].value_in_unit(openmm.unit.nanometer),'k_kj_mol_nm2':x[3].value_in_unit(openmm.unit.kilojoule_per_mole/openmm.unit.nanometer**2)}))
 elif isinstance(force,openmm.HarmonicAngleForce):
  def items():
   for j in range(force.getNumAngles()): yield force.getAngleParameters(j)
  capture('angles',items(),lambda x: ((int(x[0]),int(x[1]),int(x[2])),{'theta_rad':x[3].value_in_unit(openmm.unit.radian),'k_kj_mol_rad2':x[4].value_in_unit(openmm.unit.kilojoule_per_mole/openmm.unit.radian**2)}))
 elif isinstance(force,openmm.PeriodicTorsionForce):
  def items():
   for j in range(force.getNumTorsions()): yield force.getTorsionParameters(j)
  capture('torsions',items(),lambda x: ((int(x[0]),int(x[1]),int(x[2]),int(x[3])),{'periodicity':int(x[4]),'phase_rad':x[5].value_in_unit(openmm.unit.radian),'k_kj_mol':x[6].value_in_unit(openmm.unit.kilojoule_per_mole)}))
 elif isinstance(force,openmm.CMAPTorsionForce):
  def items():
   for j in range(force.getNumTorsions()): yield force.getTorsionParameters(j)
  capture('cmap',items(),lambda x: (tuple(int(i) for i in x[1:]),{'map_index':int(x[0]),'torsion_index':len([])}))
 elif isinstance(force,openmm.NonbondedForce):
  def items():
   for j in range(force.getNumExceptions()): yield force.getExceptionParameters(j)
  capture('nonbonded_exceptions',items(),lambda x: ((int(x[0]),int(x[1])),{'chargeprod_e2':x[2].value_in_unit(openmm.unit.elementary_charge**2),'sigma_nm':x[3].value_in_unit(openmm.unit.nanometer),'epsilon_kj_mol':x[4].value_in_unit(openmm.unit.kilojoule_per_mole)}))
counts={k:{'touching_site':len(v),'fully_within_site':sum(row['patch_internal'] for row in v),'crosses_patch_boundary':sum(not row['patch_internal'] for row in v)} for k,v in entries.items()}
out={'status':'R_LOCAL_PATCH_BOUNDARY_INVENTORY','scope':'Exact R source force records that touch at least one of the 28 mapped product-site particles. Terms labeled crosses_patch_boundary include at least one particle outside that set. These are source provenance only, not P assignments.','local_R_particle_indices':sorted(local),'counts':counts,'records':entries,'outside_boundary_atoms':sorted({tuple(atom) for rows in entries.values() for row in rows if not row['patch_internal'] for atom,idx in zip(row['atoms'],row['particles']) if idx not in local})}
# correct deterministic CMAP term ordinal labels by re-scan and preserve the R global torsion index
for force in sys.getForces():
 if isinstance(force,openmm.CMAPTorsionForce):
  cm=entries.get('cmap',[]); ri=0
  for j in range(force.getNumTorsions()):
   vals=force.getTorsionParameters(j); inds=list(vals[1:])
   if any(i in local for i in inds): cm[ri]['parameters']['torsion_index']=j; ri+=1
jpath=data/'paper_R_local_site_patch_boundary_audit.json'; mpath=data/'paper_R_local_site_patch_boundary_audit.md'
jpath.write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
lines=['# R local-site patch-boundary audit','','Static inventory of serialized R force records touching the 28 mapped P-site atoms. “Crosses boundary” means at least one term atom lies outside the changed-site atom set. The R values are source provenance only, not P assignments. No context, energy, or dynamics was run.','','| Force records | Touching site | Wholly within site | Crossing boundary |','|---|---:|---:|---:|']
for k,v in counts.items(): lines.append(f"| {k} | {v['touching_site']} | {v['fully_within_site']} | {v['crosses_patch_boundary']} |")
lines += ['', '## Boundary atoms outside the 28-particle site','', 'The following unchanged R atoms participate in force records that cross the local patch boundary:']
for c,r,n in out['outside_boundary_atoms']: lines.append(f'- chain {c}, residue {r}, atom {n}')
lines += ['', '## Assembly implications','', '- Preserve exact deposited R terms wholly outside the changed local site.','- Rebuild every crossing bonded/CMAP term for P using compatible source records; do not infer it from residue name alone.','- Regenerate local and crossing nonbonded exceptions after the product connectivity is established.','- The JSON contains the detailed particle references and original R force values for source traceability.','']
mpath.write_text('\n'.join(lines),encoding='utf8')
print(json.dumps({'files':[str(jpath),str(mpath)],'counts':counts,'outside_boundary_atoms':out['outside_boundary_atoms']},indent=2))
