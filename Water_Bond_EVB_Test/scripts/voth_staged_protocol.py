"""Staged mapping-FEP for the fixed-O-O, two-state Voth cluster restriction.

This is a conditional classical finite-cluster model, not the complete bulk
MS-EVB Hamiltonian. A far wall keeps the gas cluster in a finite domain and is
included in both sampling and target potentials. Source state-closure checks
flag configurations that would require additional states in native RAPTOR.
"""
from pathlib import Path
import csv,hashlib,json,math,subprocess,sys,webbrowser
import numpy as np
import openmm
from openmm import unit
from run_voth_water import load_calibration
from voth_water_model import ROOT,PARAMS,PARAMETER_FILE,ATOM_NAMES,diagonal_force,coupling_force
from voth_mbar import solve,target_weights
from plot_water_profile import plot

MODEL=PARAMS['model_id']
DEFAULT_CAL=ROOT/'docs/validation/voth_calibration/calibration.json'



def geometry(oo,delta):
    # Native water geometry, with both spectator-H angles to the O-O axis
    # taken from the native hydronium angle. No legacy toy coordinates.
    r=PARAMS['water']['bond_r0']/10
    theta=math.radians(PARAMS['water']['angle_degrees'])
    alpha=math.radians(PARAMS['hydronium']['angle_degrees'])
    a=-r*math.cos(alpha);b=r*math.sin(theta/2)
    c=math.sqrt(max(0.,r*r-a*a-b*b))
    return np.array([[-oo/2,0,0],[-oo/2-a,b,c],[delta/2,0,0],[-oo/2-a,-b,c],
        [oo/2,0,0],[oo/2+a,c,b],[oo/2+a,c,-b]])


def json_scalar(value):
    if isinstance(value,np.generic):return value.item()
    raise TypeError(f'Object of type {type(value).__name__} is not JSON serializable')


def write(path,data):
    # Serialize before touching the destination; replace only a complete file.
    encoded=json.dumps(data,indent=2,allow_nan=False,default=json_scalar)+'\n'
    path.parent.mkdir(parents=True,exist_ok=True)
    temporary=path.with_name(path.name+'.tmp')
    temporary.write_text(encoded)
    temporary.replace(path)


def read(path):return json.loads(path.read_text())


def fingerprint():
    return {'parameters_sha256':hashlib.sha256(PARAMETER_FILE.read_bytes()).hexdigest(),
            'model_driver_sha256':hashlib.sha256((ROOT/'scripts/voth_water_model.py').read_bytes()).hexdigest()}


def config(path=None):
    cfg=read(path or ROOT/'configs/voth_fep.json')
    if cfg.get('status')!='reviewed_ready':raise ValueError('Use a reviewed Voth configuration (status=reviewed_ready).')
    if cfg.get('model_id')!=MODEL:raise ValueError('Use configs/voth_fep.json for Voth; old toy configs are incompatible.')
    for key in ('lambda_windows','equilibration_steps','production_steps','sample_interval','n_gap_bins','min_points_per_bin','minimizer_max_iterations'):
        if type(cfg.get(key)) is not int or cfg[key]<=0:raise ValueError(f'{key} must be a positive integer.')
    if cfg['lambda_windows']<3 or cfg['n_gap_bins']<3:raise ValueError('Need at least three windows and bins.')
    for key in ('temperature_kelvin','timestep_fs','friction_per_ps','cluster_wall_radius_nm','cluster_wall_k_kj_mol_nm2','min_effective_samples_per_bin'):
        if not isinstance(cfg.get(key),(int,float)) or not math.isfinite(cfg[key]) or cfg[key]<=0:raise ValueError(f'{key} must be finite and positive.')
    if not .23<=cfg.get('oo_distance_nm',0)<=.30:raise ValueError('Use O-O within the checked 0.23–0.30 nm cluster region.')
    if not .2<=cfg['cluster_wall_radius_nm']<=.35:raise ValueError('Use a declared finite-cluster wall radius from 0.2 to 0.35 nm.')
    for key in ('equilibration_steps','production_steps'):
        if cfg[key]%cfg['sample_interval']:raise ValueError('Step counts must be multiples of sample_interval.')
    if type(cfg.get('freeze_spectators')) is not bool:raise ValueError('Declare freeze_spectators explicitly for the conditional cluster.')
    if not isinstance(cfg.get('mapping_coupling_bias_scale'),(int,float)) or not math.isfinite(cfg['mapping_coupling_bias_scale']) or cfg['mapping_coupling_bias_scale']<0:raise ValueError('Declare a finite nonnegative mapping_coupling_bias_scale.')
    seeds=cfg.get('replica_seeds')
    if not seeds or any(type(s) is not int or s<=0 for s in seeds) or len(set(seeds))!=len(seeds):raise ValueError('Use unique positive replica seeds.')
    schedule=cfg.get('lambda_schedule')
    if schedule is None:schedule=np.linspace(1.,0.,cfg['lambda_windows']).tolist()
    if len(schedule)<3 or schedule[0]!=1. or schedule[-1]!=0. or any(not math.isfinite(x) or not 0<=x<=1 for x in schedule) or any(a<=b for a,b in zip(schedule,schedule[1:])):
        raise ValueError('lambda_schedule must strictly decrease from 1 to 0.')
    cfg['lambda_schedule']=schedule
    return cfg


def system(cfg,amplitude,adiabatic=False):
    s=openmm.System()
    for i,name in enumerate(ATOM_NAMES):s.addParticle(0. if i in (0,4) or (cfg['freeze_spectators'] and i in (1,3,5,6)) else 1.008)
    expression='(VR+VP-sqrt((VR-VP)^2+4*H^2))/2' if adiabatic else 'map_lambda*VR+(1-map_lambda)*VP-bridge_factor*sqrt(H*H)'
    cv=openmm.CustomCVForce(expression)
    if not adiabatic:
        cv.addGlobalParameter('map_lambda',1.)
        cv.addGlobalParameter('bridge_factor',cfg['mapping_coupling_bias_scale'])
    cv.addCollectiveVariable('VR',diagonal_force())
    cv.addCollectiveVariable('VP',diagonal_force(True))
    cv.addCollectiveVariable('H',coupling_force(amplitude))
    cv.setForceGroup(0);s.addForce(cv)
    wall=openmm.CustomExternalForce('0.5*k*max(0,sqrt(x*x+y*y+z*z)-radius)^2')
    wall.addGlobalParameter('k',cfg['cluster_wall_k_kj_mol_nm2']);wall.addGlobalParameter('radius',cfg['cluster_wall_radius_nm'])
    for i in (1,2,3,5,6):wall.addParticle(i,[])
    wall.setForceGroup(1);s.addForce(wall)
    return s,cv


def xyz(path,positions):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text('7\nVoth two-water restriction; atom order '+','.join(ATOM_NAMES)+'\n'+
        '\n'.join(('O' if name.startswith('O') else 'H')+' '+' '.join(f'{x*10:.10f}' for x in p) for name,p in zip(ATOM_NAMES,positions))+'\n')


def require_run(args):
    if not args.run:raise ValueError('This stage performs calculations; add --run.')


def calibration(args,out):
    path=args.fit or (out/'fit/calibration.json' if (out/'fit/calibration.json').exists() else DEFAULT_CAL)
    return path,load_calibration(path)


def prepare(out,cfg,cal):
    out.mkdir(parents=True,exist_ok=True)
    s,_=system(cfg,cal['fitted_amplitude_kcal_mol'])
    target=out/'prepare';target.mkdir(parents=True,exist_ok=True)
    (target/'mapping_system.xml').write_text(openmm.XmlSerializer.serialize(s))
    xyz(target/'initial.xyz',geometry(cfg['oo_distance_nm'],-.04))
    write(target/'summary.json',{'model_id':MODEL,'fingerprint':fingerprint(),'fixed_oo_nm':cfg['oo_distance_nm'],
        'atom_count':7,'total_charge_e':1.,'relative_state_offset':0.,'settings':cfg,
        'scope':'Conditional two-state finite cluster: fixed oxygens, explicitly selected spectator freezing, and an H far wall. Not full bulk water.'})
    print(f'Prepared Voth model in {target}')


def check_prepared(out,cfg):
    p=read(out/'prepare/summary.json')
    if p['fingerprint']!=fingerprint() or p['model_id']!=MODEL:raise RuntimeError('Prepared model changed; clean results and rerun prepare.')
    for key in ('oo_distance_nm','cluster_wall_radius_nm','cluster_wall_k_kj_mol_nm2','freeze_spectators'):
        if p['settings'][key]!=cfg[key]:raise RuntimeError(f'{key} differs from preparation; use a fresh run.')


def relax(out,cfg,cal):
    check_prepared(out,cfg);reports={}
    for name,lam,delta in [('reactant',1.,-.04),('product',0.,.04)]:
        s,_=system(cfg,cal['fitted_amplitude_kcal_mol']);integrator=openmm.VerletIntegrator(.00025)
        context=openmm.Context(s,integrator,openmm.Platform.getPlatformByName(cfg['platform']))
        context.setPositions(geometry(cfg['oo_distance_nm'],delta)*unit.nanometer);context.setParameter('map_lambda',lam);context.setParameter('bridge_factor',0.)
        before=context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
        openmm.LocalEnergyMinimizer.minimize(context,10.,cfg['minimizer_max_iterations'])
        state=context.getState(getEnergy=True,getPositions=True)
        positions=state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        after=state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
        if not math.isfinite(after) or after>before+1e-6:raise RuntimeError('Endpoint minimization failed.')
        reports[name]={'positions_nm':positions.tolist(),'energy_before_kj_mol':before,'energy_after_kj_mol':after}
        xyz(out/'relax'/f'{name}_relaxed.xyz',positions)
        del context,integrator
    write(out/'relax/relaxation_summary.json',{'fingerprint':fingerprint(),'model_id':MODEL,'settings':cfg,'states':reports})
    print(f'Relaxed Voth diabatic endpoints in {out/"relax"}')



def validate_relaxed(relaxed,cfg):
    if relaxed['fingerprint']!=fingerprint() or relaxed.get('model_id')!=MODEL:
        raise RuntimeError('Relaxed endpoints are incompatible.')
    for key in ('oo_distance_nm','cluster_wall_radius_nm','cluster_wall_k_kj_mol_nm2','freeze_spectators'):
        if relaxed['settings'][key]!=cfg[key]:raise RuntimeError(f'{key} differs from relaxation; rerun prepare/relax in a fresh run.')
    frozen=[0,1,3,4,5,6] if cfg['freeze_spectators'] else [0,4]
    expected=geometry(cfg['oo_distance_nm'],0.)
    for state in relaxed['states'].values():
        positions=np.asarray(state['positions_nm'])
        if positions.shape!=(7,3) or not np.isfinite(positions).all() or not np.allclose(positions[frozen],expected[frozen],atol=1e-9,rtol=0):
            raise RuntimeError('The relaxed frozen framework differs from preparation; rerun relaxation.')


def fep(out,cfg,cal,adiabatic=False):
    check_prepared(out,cfg)
    relaxed=read(out/'relax/relaxation_summary.json')
    validate_relaxed(relaxed,cfg)
    target=out/('adiabatic_production' if adiabatic else 'fep');target.mkdir(parents=True,exist_ok=False)
    write(target/'fep_run_summary.json',{'status':'running','model_id':MODEL,'replica_seeds':cfg['replica_seeds']})
    for seed in cfg['replica_seeds']:
        s,cv=system(cfg,cal['fitted_amplitude_kcal_mol'],adiabatic)
        integrator=openmm.LangevinMiddleIntegrator(cfg['temperature_kelvin']*unit.kelvin,cfg['friction_per_ps']/unit.picosecond,cfg['timestep_fs']*unit.femtosecond)
        integrator.setRandomNumberSeed(seed)
        context=openmm.Context(s,integrator,openmm.Platform.getPlatformByName(cfg['platform']))
        context.setPositions(np.array(relaxed['states']['reactant']['positions_nm'])*unit.nanometer)
        context.setVelocitiesToTemperature(cfg['temperature_kelvin']*unit.kelvin,seed)
        records=[];schedule=[None] if adiabatic else cfg['lambda_schedule']
        for index,lam in enumerate(schedule):
            if lam is not None:context.setParameter('map_lambda',lam)
            integrator.step(cfg['equilibration_steps']);samples=[]
            for step in range(cfg['sample_interval'],cfg['production_steps']+1,cfg['sample_interval']):
                integrator.step(cfg['sample_interval'])
                vr,vp,h=map(float,cv.getCollectiveVariableValues(context))
                positions=context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
                common=context.getState(getEnergy=True,groups={1}).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
                if not np.isfinite([vr,vp,h,common]).all() or max(np.linalg.norm(a-b) for a in positions for b in positions)>=.9:
                    raise RuntimeError('Nonfinite or out-of-domain trajectory; partial run is not complete.')
                closure=(all(np.linalg.norm(positions[i]-positions[j])>.25 for i,j in ((1,4),(3,4),(5,0),(6,0)))
                    and max(np.linalg.norm(positions[2]-positions[o]) for o in (0,4))<.25)
                delta=float(np.linalg.norm(positions[0]-positions[2])-np.linalg.norm(positions[4]-positions[2]))
                samples.append({'md_step':step,'vr_kj_mol':vr,'vp_kj_mol':vp,'h12_kj_mol':h,'common_wall_kj_mol':common,'delta_nm':delta,'native_two_state_closure':bool(closure)})
            records.append({'index':index,'lambda_reactant':lam,'samples':samples})
            print(f'Voth seed {seed}: window {index+1}/{len(schedule)} complete',flush=True)
        write(target/f'replica_{seed}_raw.json',{'schema':'voth_mapping_records_v1','model_id':MODEL,'fingerprint':fingerprint(),
            'seed':seed,'settings':cfg,'amplitude_kcal_mol':cal['fitted_amplitude_kcal_mol'],'windows':records,'adiabatic':adiabatic})
        del context,integrator
    write(target/'fep_run_summary.json',{'status':'raw_records_collected','model_id':MODEL,'replica_seeds':cfg['replica_seeds']})
    print(f'Voth dynamics records saved in {target}')


def records(out):
    summary=read(out/'fep/fep_run_summary.json')
    if summary.get('status')!='raw_records_collected' or summary.get('model_id')!=MODEL:raise RuntimeError('Complete Voth FEP first; old toy records are incompatible.')
    result=[];common_settings=None
    for seed in summary['replica_seeds']:
        path=out/'fep'/f'replica_{seed}_raw.json';payload=read(path)
        if payload.get('schema')!='voth_mapping_records_v1' or payload.get('fingerprint')!=fingerprint() or payload.get('model_id')!=MODEL or payload.get('adiabatic'):raise RuntimeError('FEP model/protocol records are incompatible.')
        if payload.get('seed')!=seed:raise RuntimeError('Replica seed and filename disagree.')
        if common_settings is not None and payload['settings']!=common_settings:raise RuntimeError('Replicas have different physical/sampling settings; analyze them as separate experiments.')
        common_settings=payload['settings']
        result.append((path,payload))
    return result


def analyze(payload,cfg,amplitude):
    settings=payload['settings'];windows=payload['windows'];counts=[len(w['samples']) for w in windows]
    samples=[sample for w in windows for sample in w['samples']]
    vr=np.array([s['vr_kj_mol'] for s in samples]);vp=np.array([s['vp_kj_mol'] for s in samples])
    common=np.array([s['common_wall_kj_mol'] for s in samples])
    h_sampling=np.array([s['h12_kj_mol'] for s in samples])
    h=h_sampling*amplitude/payload['amplitude_kcal_mol']
    kbt=.00831446261815324*settings['temperature_kelvin']
    lam=np.array([w['lambda_reactant'] for w in windows])[:,None]
    mbar=solve((lam*vr+(1-lam)*vp-settings.get('mapping_coupling_bias_scale',0.)*np.abs(h_sampling)+common)/kbt,counts)
    target=((vr+vp-np.sqrt((vr-vp)**2+4*h*h))/2+common)/kbt
    weights=target_weights(target,mbar['log_denominator'])
    gap=(vr-vp)/4.184;nbins=cfg['n_gap_bins'];edges=np.linspace(gap.min(),gap.max(),nbins+1)
    if edges[-1]==edges[0]:raise RuntimeError('No variation in the energy-gap coordinate.')
    indices=np.clip(np.searchsorted(edges,gap,side='right')-1,0,nbins-1)
    raw=np.bincount(indices,minlength=nbins);mass=np.bincount(indices,weights=weights,minlength=nbins)
    square=np.bincount(indices,weights=weights**2,minlength=nbins)
    ess=np.divide(mass**2,square,out=np.zeros(nbins),where=square>0)
    valid=(raw>=cfg['min_points_per_bin'])&(ess>=cfg['min_effective_samples_per_bin'])
    values=np.full(nbins,np.nan)
    values[valid]=-kbt/4.184*np.log(mass[valid]/np.diff(edges)[valid])
    if np.any(valid):values[valid]-=np.nanmin(values)
    centers=(edges[:-1]+edges[1:])/2
    present=np.where(valid)[0];missing=[] if not len(present) else [i for i in range(present[0],present[-1]+1) if not valid[i]]
    closure=sum(not s['native_two_state_closure'] for s in samples)/len(samples)
    minimum_neighbor_overlap=min(min(mbar['overlap'][i,i+1],mbar['overlap'][i+1,i]) for i in range(len(windows)-1))
    checks=bool(mbar['converged'] and len(present)>=3 and not missing and minimum_neighbor_overlap>.001)
    report={'seed':payload['seed'],'window_count':len(windows),'sample_count':len(samples),'resolved_bins':int(valid.sum()),'internal_missing_bins':missing,
        'mbar_converged':mbar['converged'],'mbar_gradient_max':mbar['gradient_max'],'minimum_neighbor_overlap':float(minimum_neighbor_overlap),
        'overlap_matrix':mbar['overlap'].tolist(),'native_state_closure_violation_fraction':closure,'max_wall_energy_kj_mol':float(common.max()),
        'sampling_checks_passed':checks,'reference_two_state_closure_passed':closure==0.,'temperature_kelvin':settings['temperature_kelvin'],
        'freeze_spectators':settings.get('freeze_spectators',False),
        'scope':'Conditional PMF for fixed-OO finite two-state cluster and the recorded spectator constraints; not bulk water. Additional native states are not represented when closure warnings occur.'}
    return report,list(zip(centers,raw,ess,values))


def diagnose(out,cfg,cal,save_profile=False):
    reports=[]
    for path,payload in records(out):
        report,rows=analyze(payload,cfg,cal['fitted_amplitude_kcal_mol'])
        report.update(record=path.name,record_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
        reports.append(report)
        if save_profile:
            target=out/'profile'/f'replica_{payload["seed"]}';target.mkdir(parents=True,exist_ok=True)
            with (target/'evb_profile.csv').open('w',newline='') as handle:
                writer=csv.writer(handle);writer.writerow(['gap_center','n_points','weighted_effective_samples','evb_ground_free_energy'])
                for gap,n,ess,value in rows:writer.writerow([gap,n,ess,float(value) if math.isfinite(value) else ''])
            write(target/'analysis.json',report)
    summary={'model_id':MODEL,'fingerprint':fingerprint(),'replicas':reports,'replica_count':len(reports),'target_amplitude_kcal_mol':cal['fitted_amplitude_kcal_mol'],
        'estimator':'MBAR over the recorded coupling-assisted mapping potentials; per-frame variable-coupling target weights. No missing-bin interpolation.',
        'sampling_checks_passed':all(r['sampling_checks_passed'] for r in reports),
        'independent_repeatability_available':len(reports)>=2,'bulk_or_experimental_validation':False,
        'reference_two_state_closure_passed':all(r['reference_two_state_closure_passed'] for r in reports),
        'note':'Importance-weight ESS does not correct time correlation. Sampling screens are not proof of convergence. Native-reference fitting is separate from this conditional PMF; no barrier target is fitted.'}
    write(out/'diagnostics/sampling.json',summary)
    if save_profile:
        write(out/'profile/profile_summary.json',summary)
        plot(out/'profile',out/'profile/evb_profile.svg',title='Voth two-state cluster — conditional mapping-FEP PMF (diagnostic)',allow_empty=True)
    display={**summary,'replicas':[{k:v for k,v in r.items() if k!='overlap_matrix'} for r in reports]}
    print(json.dumps(display,indent=2))
    print(f'Full diagnostics: {out}/diagnostics/sampling.json')
    return summary


def run(args):
    out=args.output_dir.resolve()
    if args.mode=='fit':
        require_run(args)
        command=[sys.executable,str(ROOT/'scripts/calibrate_voth_water.py'),'--output-dir',str(out/'fit')]
        if args.config:command+=['--fit-config',str(args.config.resolve())]
        if args.tools_dir:command+=['--tools-dir',str(args.tools_dir.resolve())]
        if args.open:command+=['--open']
        result=subprocess.run(command)
        if result.returncode:raise RuntimeError('Native reference fit failed; inspect the preceding native-fit error.')
        return 0
    path,cal=calibration(args,out)
    cfg=config(args.config)
    if args.mode=='prepare':prepare(out,cfg,cal)
    elif args.mode=='relax':require_run(args);relax(out,cfg,cal)
    elif args.mode in ('fep','production'):require_run(args);fep(out,cfg,cal,args.mode=='production')
    elif args.mode=='diagnose':diagnose(out,cfg,cal)
    elif args.mode in ('profile','preview'):
        diagnose(out,cfg,cal,save_profile=True)
        if args.open:
            try:opened=webbrowser.open((out/'profile/evb_profile.svg').as_uri())
            except webbrowser.Error:opened=False
            if not opened:print(f'Open {out}/profile/evb_profile.svg manually.')
    return 0
