#!/usr/bin/env python3
"""Audit the scoped MHETase two-step inputs; never infer FEP readiness from filenames."""
import gzip
import hashlib
import json
import math
from pathlib import Path
import sys

PROJECT=Path(__file__).resolve().parents[1]
CLASSICAL=PROJECT/'classical'
sys.path.insert(0,str(CLASSICAL/'scripts'))
from lab_gaussian_setup import audit as component_audit
from audit_lab_structures import audit as sequence_audit


def pdb_atoms(path):
    return [{'chain':l[21].strip(),'resid':int(l[22:26]),'resname':l[17:20].strip(),'name':l[12:16].strip(),'element':l[76:78].strip(),'xyz':[float(l[a:a+8]) for a in (30,38,46)]} for l in path.read_text().splitlines() if l.startswith(('ATOM  ','HETATM')) and l[16] in (' ','A')]


def one(atoms,resid,name):
    hits=[a for a in atoms if a['resid']==resid and a['name']==name]
    if len(hits)!=1:raise ValueError(f'Ambiguous/missing atom {resid}:{name}')
    return hits[0]


def distance(a,b):return math.sqrt(sum((x-y)**2 for x,y in zip(a['xyz'],b['xyz'])))


def geometry_audit():
    root=CLASSICAL/'inputs/coordinates'
    paths={'R':root/'mhetase_P3_reactant_endpoint.pdb','path_candidate':root/'relay_path_candidate.pdb','P':root/'mhetase_P3_product_endpoint_candidate.pdb'}
    data={s:pdb_atoms(p) for s,p in paths.items()};report={};ri=[];used=set()
    index={}
    for i,a in enumerate(data['path_candidate']):index.setdefault((a['resid'],a['name']),[]).append(i)
    for n,a in enumerate(data['R']):
        if a['resname'] in ['HOH','WAT']:
            key={'O':(183,'OH'),'H1':(183,'HH'),'H2':(486,'HE2')}[a['name']]
        else:key=(a['resid'],'H1' if a['resid']==1 and a['name']=='H' else a['name'])
        hits=index.get(key,[])
        if len(hits)!=1 or hits[0] in used:raise ValueError('No unique full R/path map; manual mapping review needed.')
        j=hits[0]
        if a['element']!=data['path_candidate'][j]['element']:raise ValueError('Mapped element differs.')
        used.add(j);ri.append([n,j])
    rp_record=json.loads(gzip.decompress((root/'mhetase_P3_R_to_P_mapping.json.gz').read_bytes()))
    indices={s:{(s,a['chain'],a['resid'],a['name']):i for i,a in enumerate(data[s])} for s in ['R','P']}
    rp=[[indices['R'][tuple(a)],indices['P'][tuple(b)]] for a,b in rp_record['pairs']]
    count=len(data['R'])
    if len(ri)!=count or len(used)!=count or len(rp)!=count or len({j for i,j in rp})!=count:raise ValueError('Incomplete R/path/P candidate map.')
    for state,atoms in data.items():
        c=one(atoms,183 if state!='P' else 1,'C1');ser=one(atoms,183,'OG' if state=='P' else 'O1');co=one(atoms,183 if state!='P' else 1,'O2')
        wo=one(atoms,562,'O') if state=='R' else one(atoms,183 if state=='path_candidate' else 1,'OH')
        h=one(atoms,562,'H2') if state=='R' else one(atoms,486,'HE2') if state=='path_candidate' else one(atoms,183,'HG')
        ne=one(atoms,486,'NE2')
        report[state]={'atoms':len(atoms),'source_sha256':hashlib.sha256(paths[state].read_bytes()).hexdigest(),'Cacyl_SerO_angstrom':distance(c,ser),'Cacyl_carbonylO_angstrom':distance(c,co),'Cacyl_waterO_angstrom':distance(c,wo),'waterO_mobileH_angstrom':distance(wo,h),'HisNE2_mobileH_angstrom':distance(ne,h),'SerO_mobileH_angstrom':distance(ser,h)}
    return {'structures':report,'candidate_map_bijective':True,'candidate_map_pairs':count,'path_is_validated_TI2':False,'path_is_validated_TS':False,'map_note':'Atom identity candidate only. Explicit N-terminal H/H1 alias; water O/H1/H2 map to path SMT183 OH/HH and HIP486 HE2. No I topology or stationary-state energy is inferred.','R_to_path_indices':ri,'R_to_P_indices':rp}


def audit():
    components=component_audit(CLASSICAL);geometry=geometry_audit();geometry.pop('R_to_path_indices');geometry.pop('R_to_P_indices')
    libraries=components['states']
    return {'schema':'mhpet_two_step_readiness_v1','mechanism':'Pinto2021 deacylation: AEI -> TS3 -> TI2 -> TS4 -> products; not acylation plus deacylation.','components':components,'sequence_and_ions':sequence_audit(),'geometry':geometry,
        'available':{'provisional_I_builder_available':True,'per_leg_mapping_driver_available':True,'full_R_candidate':True,'full_P_candidate':True,'full_validated_TI2_system':False,'validated_TS3_cartesian_coordinates':False,'validated_TS4_cartesian_coordinates':False,'STP_STM_TPA_internal_classical_terms':True,'documented_RESP_refit_from_these_Gaussian_jobs':False},
        'charge_balance':{'R_local_unit_plus_water_e':round(libraries['STP']['charge_e'],6),'I_local_unit_e':round(libraries['STM']['charge_e'],6),'P_TPA_plus_neutral_SER_e':round(libraries['TPA']['charge_e'],6),'I_requires_environment_charge_increase_e':1,'candidate_HIP_plus_ASP':['STM -2','HIP +1','ASP -1'],'alternative_His_plus_ASH':['STM -2','neutral His 0','ASH 0'],'note':'Both have the same total active-group charge as STP -1 + neutral His + ASP -1; only method-matched path data can select the intermediate proton microstate.'},
        'literature':json.loads((PROJECT/'reference/literature_targets.json').read_text()),
        'missing_for_two_step_fep':[
            'Validate the provisional HIE486/ASH450 intermediate geometry, interfaces and protonation against the chosen reference mechanism.',
            'Review transferred Morse/soft-pair parameters and dispersion-energy convention; their literature provenance does not establish Amber transferability.',
            'Independently verify newly supplied main-text/figure target numbers against the article PDF; choose enzyme-target calibration versus an aqueous reference.',
            'Execute GPU preflight, both-leg smoke tests, meaningful equilibration and >=3 independent replicas per leg; inspect overlap, correlation, hysteresis and stability.',
            'Calibrate alpha/H12 from acceptable data, validate native fitted profiles, and assemble both legs with a documented shared-I energy zero.'
        ],
        'two_step_fep_runner_implemented':True,'leg1_ready_for_fep':False,'leg2_ready_for_fep':False,'physical_barrier_predicted':False,
        'supplied_target_record':'reference/pinto2021_targets.json',
        'note':'Source availability is not run completion. The separate per-leg driver supports diagnostic sampling; the production gate remains closed.'}



if __name__=='__main__':
    print(json.dumps(audit(),indent=2,allow_nan=False))
