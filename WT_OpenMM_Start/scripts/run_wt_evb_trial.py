#!/usr/bin/env python3
"""Explicitly provisional MHETase mapping-FEP execution test, not barrier calibration."""
from pathlib import Path
import argparse
import hashlib
import json
import math
import sys
import time
import numpy as np
import openmm as mm
from openmm import app, unit as u
from run_wt_short import ROOT, read_bytes, write_json, choose_platform


def config(path):
    c = json.loads(path.read_text())
    if c.get('schema') != 'mhetase_exploratory_mapping_fep_v1' or c.get('scientific_status') != 'provisional_unfitted_not_for_barrier_claims':
        raise ValueError('Use the explicitly provisional EVB trial configuration.')
    for key in ('equilibration_steps', 'production_steps', 'sample_interval', 'minimize_iterations', 'cpu_threads', 'seed'):
        if type(c.get(key)) is not int or c[key] <= 0:raise ValueError(f'{key} must be a positive integer.')
    if c['production_steps'] % c['sample_interval']:raise ValueError('production_steps must be divisible by sample_interval.')
    for key in ('temperature_kelvin','timestep_fs','friction_per_ps'):
        if isinstance(c.get(key),bool) or not isinstance(c.get(key),(int,float)) or not math.isfinite(c[key]) or c[key] <= 0:raise ValueError(f'Invalid {key}.')
    if c['timestep_fs'] > .5:raise ValueError('Initial reactive trial timestep must be at most 0.5 fs.')
    schedule=c.get('lambda_schedule',[])
    if len(schedule)<3 or schedule[0]!=1 or schedule[-1]!=0 or any(not isinstance(x,(int,float)) or isinstance(x,bool) or not math.isfinite(x) for x in schedule) or any(a<=b for a,b in zip(schedule,schedule[1:])):
        raise ValueError('Use a strictly decreasing schedule from 1 to 0 with at least three windows.')
    return c


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode',choices=('check','fep'),default='check')
    p.add_argument('--config',type=Path,default=ROOT/'amber_lane/configs/evb_trial.json')
    p.add_argument('--output-dir',type=Path,default=ROOT/'runs/evb_trial')
    p.add_argument('--allow-provisional',action='store_true',help='Explicitly select unfitted default soft pairs/cutoffs for a software trial.')
    p.add_argument('--run',action='store_true')
    a=p.parse_args(argv);c=config(a.config.resolve())
    if not a.allow_provisional:raise ValueError('This is an unfitted model. Pass --allow-provisional for an exploratory execution test only.')
    if a.mode=='fep' and not a.run:raise ValueError('Pass --run to execute exploratory mapping-window dynamics.')
    out=a.output_dir.resolve()
    if out.exists():raise FileExistsError('Choose a new --output-dir; existing runs are preserved.')
    out.mkdir(parents=True);stage=out/'inputs';stage.mkdir()
    inputpaths={}
    sources={
      'r_pdb':ROOT/'amber_lane/inputs/R_start.pdb.gz',
      'p_pdb':ROOT/'amber_lane/inputs/P_start.pdb.gz',
      'r_system':ROOT/'amber_lane/exploratory_inputs/R_system.xml.gz',
      'p_system':ROOT/'amber_lane/exploratory_inputs/P_system.xml.gz',
      'mapping':ROOT/'amber_lane/inputs/R_to_P_atom_map.json.gz',
      'qm_region':ROOT/'mhetase_openmm_inputs/qm_region_P3_candidate.json',
      'parameters':ROOT/'amber_lane/exploratory_inputs/p3_evb_parameter_record_AMBER_candidate.json'}
    hashes={}
    for name,source in sources.items():
        raw=read_bytes(source);suffix='.pdb' if name.endswith('pdb') else '.xml' if name.endswith('system') else '.json'
        target=stage/(name+suffix);target.write_bytes(raw);inputpaths[name]=target
        hashes[name]=hashlib.sha256(raw).hexdigest()
    # The builder's map reader expects gzip, preserving the uploaded schema.
    inputpaths['mapping']=stage/'mapping.json.gz';inputpaths['mapping'].write_bytes(sources['mapping'].read_bytes())
    sys.path.insert(0,str(ROOT/'scripts/amber_lane'))
    from build_amber_evb_scaffold import build
    import evbopenmm
    report={'status':'building','scientific_status':c['scientific_status'],'mode':a.mode,
            'settings':c,'input_sha256_uncompressed':hashes,'openmm_version':mm.__version__,
            'evbopenmm_module':evbopenmm.__file__,'fitted_alpha_H12':False,'validated_reaction_path':False,
            'barrier_result':None,'note':'Raw mapping samples only. No physical barrier, convergence or proton-relay validation is claimed.'}
    write_json(out/'trial_summary.json',report)
    started=time.monotonic()
    try:
        evb=build(argparse.Namespace(**inputpaths,output=out/'scaffold.xml',precalibration=True,provisional_defaults=True))
        platform,properties=choose_platform(c['platform'],c['cpu_threads'])
        integ=mm.LangevinMiddleIntegrator(c['temperature_kelvin']*u.kelvin,c['friction_per_ps']/u.picosecond,c['timestep_fs']*u.femtosecond)
        integ.setConstraintTolerance(1e-6);integ.setRandomNumberSeed(c['seed'])
        sim=app.Simulation(evb.states['R'].topology,evb.evb_scaffold,integ,platform,properties)
        sim.context.setPositions(evb.states['R'].positions)
        report['context_checks']=[]
        for weight in (1.,.5,0.):
            evb.set_state_lambdas(sim,[weight])
            state=sim.context.getState(getEnergy=True,getForces=True)
            energy=float(state.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole))
            f=np.asarray(state.getForces(asNumpy=True).value_in_unit(u.kilojoule_per_mole/u.nanometer))
            if not math.isfinite(energy) or not np.isfinite(f).all():raise RuntimeError('Nonfinite mapping energy/force check.')
            report['context_checks'].append({'lambda_R':weight,'energy_kj_mol':energy,'max_force_kj_mol_nm':float(np.linalg.norm(f,axis=1).max()),'parameters':dict(sim.context.getParameters())})
        report['status']='finite_context_checks_only'
        if a.mode=='fep':
            evb.set_state_lambdas(sim,[1.])
            print(f'Exploratory mapping minimization: {c["minimize_iterations"]} iterations maximum',flush=True)
            sim.minimizeEnergy(tolerance=10*u.kilojoule_per_mole/u.nanometer,maxIterations=c['minimize_iterations'])
            sim.context.setVelocitiesToTemperature(c['temperature_kelvin']*u.kelvin,c['seed']);sim.context.applyVelocityConstraints(1e-6)
            with (out/'topology.pdb').open('w') as h:app.PDBFile.writeFile(sim.topology,sim.context.getState(getPositions=True).getPositions(),h,keepIds=True)
            sim.reporters.append(app.DCDReporter(str(out/'trajectory.dcd'),c['sample_interval']))
            all_windows=[]
            for index,weight in enumerate(c['lambda_schedule']):
                print(f'Exploratory window {index+1}/{len(c["lambda_schedule"])}: lambda_R={weight}',flush=True)
                evb.set_state_lambdas(sim,[weight])
                sim.step(c['equilibration_steps'])
                samples=[]
                for step in range(c['sample_interval'],c['production_steps']+1,c['sample_interval']):
                    sim.step(c['sample_interval'])
                    # Same pinned-library sampler used by collect_mapping_fep_samples;
                    # it toggles indicator lambdas and synchronizes PME charge scales.
                    energies=tuple(float(x) for x in evb._sample_diabatic_state_energies_kj_mol(sim))
                    effective=weight*energies[0]+(1-weight)*energies[1]
                    actual=float(sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(u.kilojoule_per_mole))
                    if not all(math.isfinite(x) for x in (*energies,effective,actual)):
                        raise RuntimeError('Nonfinite raw mapping sample.')
                    if abs(actual-effective)>0.1:
                        raise RuntimeError('Sampled diabatic energies do not reconstruct the integrated mapping energy.')
                    samples.append({'md_step':int(sim.currentStep),'state_energies_kj_mol':list(energies),
                                    'effective_energy_kj_mol':effective,'reaction_coordinate_kj_mol':energies[1]-energies[0],
                                    'mapping_energy_closure_error_kj_mol':actual-effective})
                row={'index':index,'lambda_values':[weight,1-weight],'samples':samples}
                all_windows.append(row)
                write_json(out/'raw_mapping.json',{'schema':'mhetase_provisional_mapping_records_v1','scientific_status':c['scientific_status'],
                    'state_names':['R','P'],'energy_unit':'kJ/mol','settings':c,'windows':all_windows,'complete':index+1==len(c['lambda_schedule'])})
                sim.saveCheckpoint(str(out/'checkpoint.chk'))
                report['completed_windows']=index+1;write_json(out/'trial_summary.json',report)
            final=sim.context.getState(getPositions=True,getVelocities=True)
            xyz=np.asarray(final.getPositions(asNumpy=True).value_in_unit(u.nanometer))
            if not np.isfinite(xyz).all():raise RuntimeError('Nonfinite final coordinates.')
            with (out/'final.pdb').open('w') as h:app.PDBFile.writeFile(sim.topology,final.getPositions(),h,keepIds=True)
            report['status']='completed_exploratory_mapping_smoke_only'
            report['integration_ps']=len(c['lambda_schedule'])*(c['equilibration_steps']+c['production_steps'])*c['timestep_fs']/1000
            report['saved_samples']=sum(len(w['samples']) for w in all_windows)
    except Exception as error:
        report['status']='failed';report['error']=str(error);raise
    finally:
        report['wall_seconds']=time.monotonic()-started;write_json(out/'trial_summary.json',report)
    print(f'{report["status"]}: {out}',flush=True)
    return 0


if __name__=='__main__':
    try:raise SystemExit(main())
    except (ValueError,RuntimeError,FileNotFoundError,FileExistsError,ImportError,mm.OpenMMException) as error:raise SystemExit(f'Error: {error}')
