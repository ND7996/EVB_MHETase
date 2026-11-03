import json,gzip
from pathlib import Path
import openmm
from openmm import app, unit
root=Path(r'D:\MHETase'); data=root/'mhetase_openmm_inputs'
mp=json.loads(gzip.open(root/'mhetase_full_atom_mapping.json.gz','rt').read())['pairs']
p_to_r={tuple(p):tuple(r) for r,p in mp}
loc=json.loads((data/'full_P_local_parameter_coverage_audit.json').read_text())
prefs=[tuple(x['P_reference']) for x in loc['per_atom_provenance_records']]
rrefs={p_to_r[p] for p in prefs}
rpdb=app.PDBFile(str(root/'mhetase_paper_amber_R.pdb'))
atoms=list(rpdb.topology.atoms())
byref={('R',a.residue.chain.id,int(a.residue.id),a.name.strip()):a.index for a in atoms}
if len(byref)!=len(atoms): raise ValueError('R PDB atom reference collision')
local={byref[r] for r in rrefs}
if len(local)!=28: raise ValueError(f'Expected 28 mapped local particle indices, got {len(local)}')
sys=openmm.XmlSerializer.deserialize((root/'mhetase_paper_amber_R_system.xml').read_text())
if sys.getNumParticles()!=len(atoms): raise ValueError('R System/PDB atom count mismatch')
out={'status':'R_LOCAL_INDEX_TRANSLATION_FIXED','site_R_particle_indices':sorted(local),'site_R_references':[list(x) for x in sorted(rrefs)],'forces':{},'notes':['Exact serialized R source records only; no P parameters inferred.','Particle indices resolve against the deposited R PDB topology order.']}
def add(k,rec,inds):
 if any(i in local for i in inds): out['forces'].setdefault(k,[]).append(rec)
for force in sys.getForces():
 if isinstance(force,openmm.HarmonicBondForce):
  for i in range(force.getNumBonds()):
   a,b,l,k=force.getBondParameters(i); add('bonds',{'particles':[a,b],'length_nm':float(l.value_in_unit(unit.nanometer)),'k_kj_mol_nm2':float(k.value_in_unit(unit.kilojoule_per_mole/unit.nanometer**2))},[a,b])
 elif isinstance(force,openmm.HarmonicAngleForce):
  for i in range(force.getNumAngles()):
   a,b,c,t,k=force.getAngleParameters(i); add('angles',{'particles':[a,b,c],'theta_rad':float(t.value_in_unit(unit.radian)),'k_kj_mol_rad2':float(k.value_in_unit(unit.kilojoule_per_mole/unit.radian**2))},[a,b,c])
 elif isinstance(force,openmm.PeriodicTorsionForce):
  for i in range(force.getNumTorsions()):
   a,b,c,d,n,ph,k=force.getTorsionParameters(i); add('torsions',{'particles':[a,b,c,d],'periodicity':n,'phase_rad':float(ph.value_in_unit(unit.radian)),'k_kj_mol':float(k.value_in_unit(unit.kilojoule_per_mole))},[a,b,c,d])
 elif isinstance(force,openmm.CMAPTorsionForce):
  for i in range(force.getNumTorsions()):
   vals=force.getTorsionParameters(i); inds=list(vals[1:]); add('cmap',{'torsion_index':i,'map_index':int(vals[0]),'particles':inds},inds)
 elif isinstance(force,openmm.NonbondedForce):
  for i in range(force.getNumExceptions()):
   a,b,q,sig,eps=force.getExceptionParameters(i); add('nonbonded_exceptions',{'particles':[a,b],'chargeprod_e2':float(q.value_in_unit(unit.elementary_charge**2)),'sigma_nm':float(sig.value_in_unit(unit.nanometer)),'epsilon_kj_mol':float(eps.value_in_unit(unit.kilojoule_per_mole))},[a,b])
refindex={str(a.index):[a.residue.chain.id,str(a.residue.id),a.name] for a in atoms}
out['particle_reference_index']={str(i):refindex[str(i)] for records in out['forces'].values() for rec in records for i in rec['particles']}
out['counts']={k:len(v) for k,v in out['forces'].items()}
out['scope']='R source terms touching mapped local atoms, not transferable product parameters.'
jpath=data/'paper_R_local_site_force_provenance.json'; mpath=data/'paper_R_local_site_force_provenance.md'
jpath.write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
lines=['# R-state local-site force provenance inventory','','**Scope:** exact serialized deposited R-state force records touching the 28 mapped atoms that change chemical identity in P. Source inventory only; no values are assigned to P. No OpenMM Context, energy, minimization, dynamics or EVB calculation was run.','',f"Terms touching the site: {', '.join(f'{k} {v}' for k,v in out['counts'].items())}.",'','The JSON retains exact R parameter values and maps each particle index to its R PDB reference. This inventory is not a set of P parameters.','','## P-state assembly consequences','','- Rebuild product TPA bonded terms and the regenerated Ser183 sidechain terms from reviewed, compatible parameters.','- Rebuild every bond, angle, torsion and improper crossing the Ser183/Cys182/Glu184 boundary; reconcile the backbone CMAP entry.','- Rebuild local 1–2, 1–3 and 1–4 nonbonded exceptions for the changed graph.','- Preserve the exact deposited R records for unchanged atoms outside the patch, after explicit review of the EVB reactive-pair exclusions and state coupling.','- Generate the complete P System only after TPA RESP/GAFF2 and Ser boundary/CMAP terms are approved.','']
mpath.write_text('\n'.join(lines),encoding='utf8')
print(json.dumps({'status':out['status'],'counts':out['counts'],'site_particles':len(local),'files':[str(jpath),str(mpath)]},indent=2))
