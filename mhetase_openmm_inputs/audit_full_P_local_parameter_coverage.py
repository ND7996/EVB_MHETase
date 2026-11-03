"""Static full-system P-site coverage audit; R parameters are provenance only."""
from __future__ import annotations
import gzip, json
from pathlib import Path
import openmm
from openmm import app, unit

ROOT=Path(r'D:\MHETase')
DATA=ROOT/'mhetase_openmm_inputs'
R_PDB=ROOT/'mhetase_paper_amber_R.pdb'
P_PDB=ROOT/'mhetase_product_geometry_candidate.pdb'
R_XML=ROOT/'mhetase_paper_amber_R_system.xml'
MAP=ROOT/'mhetase_full_atom_mapping.json.gz'
TPA_INPUT=DATA/'tpa_product_parameterization_input.json'
OUT_JSON=DATA/'full_P_local_parameter_coverage_audit.json'
OUT_MD=DATA/'full_P_local_parameter_coverage_audit.md'
SER_NAMES=['N','H','CA','HA','CB','HB2','HB3','OG','HG','C','O']
REACTIVE_P=[
 ('C1','OG','break acyl C1-Ser OG'),
 ('OH','HG','break attacking-water O-H2; mapped as product OH-HH and Ser HG'),
 ('C1','OH','form TPA C1-OH'),
 ('OG','HG','form regenerated Ser OG-HG'),
]
def ref(atom,state):
 return (state,str(atom.residue.chain.id),int(atom.residue.id),atom.name.strip())
def read_atoms(path,state):
 pdb=app.PDBFile(str(path)); atoms=list(pdb.topology.atoms()); byref={ref(a,state):a for a in atoms}
 if len(byref)!=len(atoms): raise ValueError(f'Duplicate atom refs in {path}')
 return pdb,atoms,byref
def pdb_serials(path):
 out={}
 for line in path.read_text(encoding='ascii',errors='replace').splitlines():
  if line.startswith(('ATOM  ','HETATM')):
   chain=line[21:22].strip(); name=line[12:16].strip()
   try: resid=int(line[22:26])
   except ValueError: continue  # skip nonstandard solvent residue IDs in this deposited PDB
   out[(chain,resid,name)]=int(line[6:11])
 return out

def main():
 r_pdb,r_atoms,r_byref=read_atoms(R_PDB,'R'); p_pdb,p_atoms,p_byref=read_atoms(P_PDB,'P')
 mapping=json.loads(gzip.open(MAP,'rt',encoding='utf-8').read())['pairs']
 if len(r_atoms)!=73608 or len(p_atoms)!=73608 or len(mapping)!=73608: raise ValueError('Unexpected full endpoint atom/map count')
 p_to_r={}
 for rr,pr in mapping:
  rr=(str(rr[0]),str(rr[1]),int(rr[2]),str(rr[3])); pr=(str(pr[0]),str(pr[1]),int(pr[2]),str(pr[3]))
  if rr not in r_byref or pr not in p_byref or pr in p_to_r: raise ValueError(f'Mapping inconsistency: {rr}/{pr}')
  p_to_r[pr]=rr
 tpa=json.loads(TPA_INPUT.read_text(encoding='utf-8'))
 tpa_names=[a['name'] for a in tpa['atoms']]
 local_refs=[('P','Z',1,n) for n in tpa_names]+[('P','1',183,n) for n in SER_NAMES]
 if len(set(local_refs))!=28 or not set(local_refs)<=set(p_to_r): raise ValueError('Expected 28 unique mapped product-site atoms')
 pserial=pdb_serials(P_PDB)
 system=openmm.XmlSerializer.deserialize(R_XML.read_text(encoding='utf-8'))
 nb=[f for f in system.getForces() if isinstance(f,openmm.NonbondedForce)]
 if len(nb)!=1 or system.getNumParticles()!=73608: raise ValueError('Unexpected R System particle/nonbonded inventory')
 nb=nb[0]
 records=[]
 for pref in local_refs:
  patom=p_byref[pref]; ri=p_to_r[pref]; ratom=r_byref[ri]
  if patom.element.symbol!=ratom.element.symbol: raise ValueError(f'Element mismatch at {pref}')
  rindex=ratom.index
  q,sig,eps=nb.getParticleParameters(rindex)
  if pref[1:3]==('Z',1):
   role='product TPA atom; parameterize as mapped TPA monoanion'
   source='new TPA RESP charges + GAFF2 bonded/LJ parameters; atom-mapped source not generated'
  else:
   role='regenerated Ser183 atom'
   source='standard compatible ff19SB Ser parameters; sourceable candidates need boundary/CMAP reconciliation'
  if pref[3] in ('OH','HH'):
   role='former attacking-water atom, now in product TPA acid'
  if pref[3]=='HG':
   role='former water H2, now bonded to regenerated Ser OG'
  records.append({
   'P_reference':list(pref),'P_PDB_serial':pserial[(pref[1],pref[2],pref[3])],
   'R_reference':list(ri),'element':patom.element.symbol,'R_particle_index':rindex,
   'R_mass_dalton':float(system.getParticleMass(rindex).value_in_unit(unit.dalton)),
   'R_charge_e':float(q.value_in_unit(unit.elementary_charge)),
   'R_sigma_nm':float(sig.value_in_unit(unit.nanometer)),
   'R_epsilon_kj_mol':float(eps.value_in_unit(unit.kilojoule_per_mole)),
   'P_parameter_source_needed':source,'role':role,
   'R_parameters_are_product_assignments':False
  })
 if len(records)!=28: raise ValueError('Local product coverage did not include 28 atoms')
 reactive=[]
 for a,b,meaning in REACTIVE_P:
  pa=('P','1',183,a) if a in SER_NAMES else ('P','Z',1,a)
  pb=('P','1',183,b) if b in SER_NAMES else ('P','Z',1,b)
  reactive.append({'P_pair':[list(pa),list(pb)],'R_pair':[list(p_to_r[pa]),list(p_to_r[pb])],'meaning':meaning})
 payload={
  'schema':'full_mhetase_P_local_parameter_coverage_audit_v1',
  'status':'PASS_MAPPING__P_PARAMETERS_ABSENT',
  'scope':'Static AtomReference/mass/nonbonded provenance audit. R charge/LJ values are recorded only to identify the source reactant values; they are not assigned to P.',
  'inputs':{'R_PDB':str(R_PDB),'P_PDB':str(P_PDB),'R_System_XML':str(R_XML),'full_map':str(MAP),'TPA_input':str(TPA_INPUT)},
  'full_inventory':{'R_atoms':len(r_atoms),'P_atoms':len(p_atoms),'map_pairs':len(mapping),'local_changed_product_atoms':len(records),'mapped_environment_atoms_outside_local_site':len(p_atoms)-len(records)},
  'local_site_contract':{'TPA_P_reference':['P','Z',1],'Ser_P_reference':['P','1',183],'TPA_atoms':len(tpa_names),'Ser_atoms':len(SER_NAMES),'expected_total_charge_TPA_e':-1,'Ser_expected_net_charge_e':0},
  'reactive_pairs':reactive,
  'per_atom_provenance_records':records,
  'product_system_xml_exists':(ROOT/'mhetase_product_geometry_candidate_system.xml').is_file(),
  'remaining_required':[
   'Generate and review 17 TPA RESP partial charges (sum -1 e; O3/O4 equal) and GAFF2 terms.',
   'Assign regenerated Ser183 and review CYS182-SER183-GLU184 peptide boundary and CMAP terms against the exact deposited R force records.',
   'Reassign former water O/H atoms to product TPA/Ser chemistry; remove their TIP3P particle parameters.',
   'Rebuild all affected bond/angle/torsion/CMAP records and 1-2/1-3/1-4 exceptions in P particle order.',
   'Construct and audit the complete 73,608-particle P OpenMM System before EVB assembly.'
  ]
 }
 OUT_JSON.write_text(json.dumps(payload,indent=2)+'\n',encoding='utf-8')
 lines=['# Full-system product-site parameter coverage audit','',f"Status: **{payload['status']}**",'', 'Static audit only. R-state values below establish provenance and are not product-state parameters. No QM, RESP, force-field assignment, OpenMM Context, energy, minimization, FEP, or EVB calculation was run.','',f"Full mapped atoms: {len(mapping):,}; local product atoms: {len(records)}; remaining mapped environment atoms: {len(p_atoms)-len(records):,}.",'','| P atom | P serial | R mapped atom | Element | Product-side source required |','|---|---:|---|---|---|']
 for rec in records:
  pr=rec['P_reference']; rr=rec['R_reference']
  lines.append(f"| {pr[1]}:{pr[2]}:{pr[3]} | {rec['P_PDB_serial']} | {rr[1]}:{rr[2]}:{rr[3]} | {rec['element']} | {rec['P_parameter_source_needed']} |")
 lines += ['', '## Reactive pairs', '', '| P-state pair | R-state mapped pair | Net change |', '|---|---|---|']
 for item in reactive:
  a,b=item['P_pair']; ra,rb=item['R_pair']
  lines.append(f"| {a[1]}:{a[2]}:{a[3]}–{b[1]}:{b[2]}:{b[3]} | {ra[1]}:{ra[2]}:{ra[3]}–{rb[1]}:{rb[2]}:{rb[3]} | {item['meaning']} |")
 lines += ['', '## Still required before the P System exists', '']
 lines += [f'- {item}' for item in payload['remaining_required']]
 lines += ['', 'The JSON report includes the R particle index, mass, charge, sigma and epsilon for every local atom as provenance. Do not transfer these reactant values automatically to P.']
 OUT_MD.write_text('\n'.join(lines)+'\n',encoding='utf-8')
 print(json.dumps({'status':payload['status'],'local_atoms':len(records),'outside_atoms':len(p_atoms)-len(records),'reactive_pairs':len(reactive),'P_system_exists':payload['product_system_xml_exists'],'json':str(OUT_JSON),'markdown':str(OUT_MD)},indent=2))
if __name__=='__main__': main()
