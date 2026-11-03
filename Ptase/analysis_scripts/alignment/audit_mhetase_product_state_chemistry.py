from pathlib import Path
import gzip, json, sys
from collections import Counter
import openmm
from openmm import XmlSerializer, unit
from openmm.app import PDBFile

ROOT=Path(__file__).resolve().parents[1]
PKG=Path(__file__).resolve().parent
R_PDB=ROOT/'mhetase_paper_amber_R.pdb'
P_PDB=ROOT/'mhetase_product_geometry_candidate.pdb'
R_XML=ROOT/'mhetase_paper_amber_R_system.xml'
P_XML=ROOT/'mhetase_product_geometry_candidate_system.xml'
MAP=ROOT/'mhetase_full_atom_mapping.json.gz'
OUT=PKG/'p_state_chemistry_validation.json'
TPA_REF=('P','Z',1)
SER_REF=('P','1',183)
TPA_ATOMS={'C1','O2','C2','C3','H3','C4','H4','C5','C6','H6','C7','H7','C8','O3','O4','OH','HH'}
SER_ATOMS={'N','H','CA','HA','CB','HB2','HB3','OG','HG','C','O'}
CORE_ATOMS={'C2','C3','H3','C4','H4','C5','C6','H6','C7','H7','C8','O3','O4'}
REACTIVE_PAIRS={
 'R_C1_O1':(('R','1',183,'C1'),('R','1',183,'O1')),
 'R_waterO_H2':(('R','1',20616,'O'),('R','1',20616,'H2')),
 'P_C1_OH':(('P','Z',1,'C1'),('P','Z',1,'OH')),
 'P_OG_HG':(('P','1',183,'OG'),('P','1',183,'HG')),
 'broken_C1_OG':(('P','1',183,'OG'),('P','Z',1,'C1')),
 'broken_OH_HG':(('P','Z',1,'OH'),('P','1',183,'HG')),
 'P_OH_HH':(('P','Z',1,'OH'),('P','Z',1,'HH')),
}
TOL=1e-3

def ref(atom,state):
    return (state,str(atom.residue.chain.id),int(atom.residue.id),atom.name.strip())
def pair(a,b): return tuple(sorted((a,b)))
def nonbonded_force(system):
    matches=[system.getForce(i) for i in range(system.getNumForces()) if isinstance(system.getForce(i),openmm.NonbondedForce)]
    if len(matches)!=1: raise ValueError(f'Expected exactly one NonbondedForce, found {len(matches)}')
    return matches[0]
def sum_charge(system,force,indices):
    return sum(force.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge) for i in indices)
def fail(msg): raise ValueError(msg)

def main():
    for p in (R_PDB,P_PDB,R_XML,MAP):
        if not p.is_file(): fail(f'Required audit input missing: {p}')
    rp=PDBFile(str(R_PDB)); pp=PDBFile(str(P_PDB))
    r_atoms=list(rp.topology.atoms()); p_atoms=list(pp.topology.atoms())
    r_refs={ref(a,'R'):a.index for a in r_atoms}; p_refs={ref(a,'P'):a.index for a in p_atoms}
    if len(r_refs)!=len(r_atoms) or len(p_refs)!=len(p_atoms): fail('Duplicate atom references in PDB topology')
    payload=json.loads(gzip.open(MAP,'rt',encoding='utf-8').read())
    mappings=[(tuple(x[0]),tuple(x[1])) for x in payload['pairs']]
    if len(mappings)!=73608: fail(f'Expected 73,608 atom mappings; found {len(mappings)}')
    r_to_p={r:p for r,p in mappings}; p_to_r={p:r for r,p in mappings}
    if len(r_to_p)!=len(mappings) or len(p_to_r)!=len(mappings): fail('Full atom map is not bijective')
    if set(r_to_p)!=set(r_refs) or set(p_to_r)!=set(p_refs): fail('Full atom map does not cover the current state PDBs')
    element_r={ref(a,'R'):a.element.symbol if a.element else None for a in r_atoms}
    element_p={ref(a,'P'):a.element.symbol if a.element else None for a in p_atoms}
    if any(element_r[r]!=element_p[p] for r,p in mappings): fail('Element mismatch across mapped R/P atoms')

    def get_residue(state,chain,resid):
        atoms=r_atoms if state=='R' else p_atoms
        found=[a for a in atoms if str(a.residue.chain.id)==chain and int(a.residue.id)==resid]
        return found
    p_tpa=get_residue('P','Z',1); p_ser=get_residue('P','1',183)
    if len(p_tpa)!=len(TPA_ATOMS) or {a.name for a in p_tpa}!=TPA_ATOMS: fail('P TPA atom inventory mismatch')
    if len(p_ser)!=len(SER_ATOMS) or {a.name for a in p_ser}!=SER_ATOMS: fail('P SER183 atom inventory mismatch')
    if any((str(a.residue.chain.id),int(a.residue.id))==('1',20616) for a in p_atoms): fail('Consumed reactive water residue 20616 remains in P')

    def pdb_edges(topology,state):
        return {pair(ref(b.atom1,state),ref(b.atom2,state)) for b in topology.bonds()}
    r_edges=pdb_edges(rp.topology,'R'); p_edges=pdb_edges(pp.topology,'P')
    p_core={( 'P','Z',1,n) for n in CORE_ATOMS}
    r_core={p_to_r[x] for x in p_core}
    r_core_edges={pair(a,b) for a,b in r_edges if a in r_core and b in r_core}
    p_core_edges={pair(a,b) for a,b in p_edges if a in p_core and b in p_core}
    mapped_r_core_edges={pair(r_to_p[a],r_to_p[b]) for a,b in r_core_edges}
    if mapped_r_core_edges!=p_core_edges: fail(f'Distal TPA-core connectivity differs: R-only={mapped_r_core_edges-p_core_edges}, P-only={p_core_edges-mapped_r_core_edges}')
    reactive_edges={name:(edge in p_edges) for name,edge in {
        'C1_OH':pair(('P','Z',1,'C1'),('P','Z',1,'OH')),
        'OG_HG':pair(('P','1',183,'OG'),('P','1',183,'HG')),
        'OH_HH':pair(('P','Z',1,'OH'),('P','Z',1,'HH')),
        'broken_C1_OG_absent':pair(('P','Z',1,'C1'),('P','1',183,'OG')),
        'broken_OH_HG_absent':pair(('P','Z',1,'OH'),('P','1',183,'HG'))}.items()}
    reactive_edges['broken_C1_OG_absent']=not reactive_edges['broken_C1_OG_absent']
    reactive_edges['broken_OH_HG_absent']=not reactive_edges['broken_OH_HG_absent']
    structural={
      'R_atom_count':len(r_atoms),'P_atom_count':len(p_atoms),'mapping_count':len(mappings),
      'P_TPA_atoms':len(p_tpa),'P_SER183_atoms':len(p_ser),'P_reactive_water_residue_absent':True,
      'distal_TPA_core_R_bonds':len(r_core_edges),'distal_TPA_core_P_bonds':len(p_core_edges),
      'distal_TPA_core_connectivity_matches':True,
      'product_PDB_reactive_edges':reactive_edges
    }
    if not structural['product_PDB_reactive_edges']['C1_OH'] or not structural['product_PDB_reactive_edges']['OG_HG'] or not structural['product_PDB_reactive_edges']['OH_HH']:
        fail('Expected product reactive bonds are absent from P PDB connectivity')
    if not structural['product_PDB_reactive_edges']['broken_C1_OG_absent'] or not structural['product_PDB_reactive_edges']['broken_OH_HG_absent']:
        fail('A broken R reactive bond remains in P PDB connectivity')

    result={'schema':'mhetase_p_state_chemistry_validation_v1','structural_status':'PASS','system_status':'NOT_READY' if not P_XML.is_file() else 'PENDING','sources':{'R_PDB':str(R_PDB),'P_PDB':str(P_PDB),'R_System_XML':str(R_XML),'P_System_XML_expected':str(P_XML),'mapping':str(MAP)},'structural_audit':structural,'system_audit':None,'limits':['PDB connectivity does not encode bond order or validate partial charges.','The R mapped-region net charge check is bookkeeping only; product atom charges must sum to formal fragment charges after parameterization.','This script does not evaluate energy/forces, create a Context, perform minimization, or validate an EVB surface.']}
    if not P_XML.is_file():
        result['system_status']='NOT_READY'
        result['reason']='Product-state OpenMM System XML is absent; no product charge or force-parameter audit can run.'
        OUT.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
        print('PASS: structural product chemistry/map checks',json.dumps(structural,sort_keys=True))
        print('NOT READY: product P System XML absent; saved structural audit to',OUT)
        return 2

    rs=XmlSerializer.deserialize(R_XML.read_text(encoding='utf-8'))
    ps=XmlSerializer.deserialize(P_XML.read_text(encoding='utf-8'))
    if rs.getNumParticles()!=len(r_atoms) or ps.getNumParticles()!=len(p_atoms): fail('System particles do not match their own PDB topology order')
    mass_mismatches=[]
    for pref,pidx in p_refs.items():
        rref=p_to_r[pref]; ridx=r_refs[rref]
        rm=rs.getParticleMass(ridx).value_in_unit(unit.dalton)
        pm=ps.getParticleMass(pidx).value_in_unit(unit.dalton)
        if abs(rm-pm)>1e-6:
            mass_mismatches.append({'P':pref,'R':rref,'R_mass_Da':rm,'P_mass_Da':pm})
    if mass_mismatches: fail(f'{len(mass_mismatches)} mapped System particle masses differ; first entries: {mass_mismatches[:10]}')
    r_nb=nonbonded_force(rs); p_nb=nonbonded_force(ps)
    r_total=sum_charge(rs,r_nb,range(rs.getNumParticles())); p_total=sum_charge(ps,p_nb,range(ps.getNumParticles()))
    tpa_indices=[p_refs[('P','Z',1,a)] for a in TPA_ATOMS]
    ser_indices=[p_refs[('P','1',183,a)] for a in SER_ATOMS]
    tpa_charge=sum_charge(ps,p_nb,tpa_indices); ser_charge=sum_charge(ps,p_nb,ser_indices)
    if abs(tpa_charge+1.0)>TOL: fail(f'P TPA partial-charge sum {tpa_charge:.8f} e does not match formal -1 within {TOL:g} e')
    if abs(ser_charge)>TOL: fail(f'P SER183 partial-charge sum {ser_charge:.8f} e does not match neutral Ser within {TOL:g} e')
    if abs(r_total-p_total)>TOL: fail(f'R/P total system partial charges differ: R={r_total:.8f} e P={p_total:.8f} e')
    # PDB topology indices must be each System's particle order. Check unchanged-region per-particle nonbonded values against R.
    changed={('P','Z',1,a) for a in TPA_ATOMS}|{('P','1',183,a) for a in SER_ATOMS}
    nb_mismatches=[]
    for pref,pidx in p_refs.items():
        if pref in changed: continue
        rref=p_to_r[pref]; ridx=r_refs[rref]
        rq,rsig,rep=r_nb.getParticleParameters(ridx); pq,psig,pep=p_nb.getParticleParameters(pidx)
        vals=(abs(rq.value_in_unit(unit.elementary_charge)-pq.value_in_unit(unit.elementary_charge)),abs(rsig.value_in_unit(unit.nanometer)-psig.value_in_unit(unit.nanometer)),abs(rep.value_in_unit(unit.kilojoule_per_mole)-pep.value_in_unit(unit.kilojoule_per_mole)))
        if vals[0]>TOL or ((rep.value_in_unit(unit.kilojoule_per_mole)>1e-8 or pep.value_in_unit(unit.kilojoule_per_mole)>1e-8) and vals[1]>TOL) or vals[2]>TOL:
            nb_mismatches.append({'P':pref,'R':rref,'delta_q_sigma_epsilon':vals})
    if nb_mismatches: fail(f'{len(nb_mismatches)} unchanged-region nonbonded particles differ from mapped R; first entries: {nb_mismatches[:10]}')
    # Check state-specific harmonic reactive edges are represented exactly in the intended state.
    def harmonic_edges(system,index_to_ref):
        result=set()
        for i in range(system.getNumForces()):
            force=system.getForce(i)
            if isinstance(force,openmm.HarmonicBondForce):
                for j in range(force.getNumBonds()):
                    a,b,_,_=force.getBondParameters(j)
                    result.add(pair(index_to_ref[int(a)],index_to_ref[int(b)]))
        return result
    r_idx_ref={i:r for r,i in r_refs.items()}; p_idx_ref={i:p for p,i in p_refs.items()}
    r_bonds=harmonic_edges(rs,r_idx_ref); p_bonds=harmonic_edges(ps,p_idx_ref)
    must_r={pair(REACTIVE_PAIRS['R_C1_O1']),pair(REACTIVE_PAIRS['R_waterO_H2'])}
    must_p={pair(REACTIVE_PAIRS['P_C1_OH']),pair(REACTIVE_PAIRS['P_OG_HG']),pair(REACTIVE_PAIRS['P_OH_HH'])}
    must_broken={pair(REACTIVE_PAIRS['broken_C1_OG']),pair(REACTIVE_PAIRS['broken_OH_HG'])}
    if not must_r<=r_bonds: fail(f'R System missing expected harmonic reactive bonds: {must_r-r_bonds}')
    if not must_p<=p_bonds: fail(f'P System missing expected harmonic product bonds: {must_p-p_bonds}')
    if must_broken&p_bonds: fail(f'P System retains expected-broken reactive harmonic bonds: {must_broken&p_bonds}')
    result['system_status']='PASS'
    result['system_audit']={'R_total_charge_e':r_total,'P_total_charge_e':p_total,'P_TPA_partial_charge_sum_e':tpa_charge,'P_SER183_partial_charge_sum_e':ser_charge,'mapped_particle_mass_mismatches':0,'unchanged_region_nonbonded_mismatches':0,'R_reactive_bonds_present':len(must_r),'P_reactive_product_bonds_present':len(must_p),'broken_R_bonds_absent_in_P':len(must_broken),'charge_tolerance_e':TOL,'mass_tolerance_Da':1e-6}
    OUT.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print('PASS: structural and product-System chemistry audit',json.dumps(result['system_audit'],sort_keys=True))
    print('Saved audit:',OUT)
    return 0

if __name__=='__main__':
    try: raise SystemExit(main())
    except Exception as error:
        print('FAIL:',error,file=sys.stderr)
        raise SystemExit(1)
