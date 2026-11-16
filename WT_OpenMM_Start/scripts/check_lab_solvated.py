#!/usr/bin/env python3
"""Run finite-force checks and a bounded classical timing test of new lab endpoints."""
import argparse
import gzip
import json
from pathlib import Path
import time

import numpy as np
import openmm as mm
from openmm import app,unit


def check(folder,state,steps=20,minimize_iterations=20,config=None):
    cfg=config or {}
    dt=float(cfg.get('timestep_fs',.1));threads=int(cfg.get('cpu_threads',1));krest=float(cfg.get('restraint_k_kj_mol_nm2',1000));temperature=float(cfg.get('temperature_kelvin',300));friction=float(cfg.get('friction_per_ps',5));interval=int(cfg.get('report_interval',5));platform=cfg.get('platform','CPU')
    if not all(np.isfinite(v) for v in (dt,krest,temperature,friction)) or not(0<dt<=.25) or threads<1 or krest<=0 or interval<1 or steps<1 or minimize_iterations<1 or temperature<=0 or friction<=0:raise ValueError('Invalid conservative timing settings.')
    seed=int(cfg.get('seed',1101))+(100 if state=='P' else 0)
    parent=folder/state;out=parent/('short_run' if config else 'initial_check')
    if out.exists():raise FileExistsError(f'Keep previous outputs; choose a new prepared folder: {out}')
    out.mkdir()
    pdb=app.PDBFile(str(parent/'start.pdb'));system=mm.XmlSerializer.deserialize(gzip.decompress((parent/'system.xml.gz').read_bytes()).decode())
    if len(pdb.positions)!=system.getNumParticles():raise ValueError('XML/PDB count mismatch.')
    base=np.array(pdb.positions.value_in_unit(unit.nanometer));restrain=mm.CustomExternalForce('0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)');restrain.addGlobalParameter('k',krest)
    for field in ['x0','y0','z0']:restrain.addPerParticleParameter(field)
    for a in pdb.topology.atoms():
        if a.element.atomic_number>1 and a.residue.name not in ['HOH','WAT','NA','Na+','CL','Cl-']:restrain.addParticle(a.index,list(base[a.index]))
    system.addForce(restrain)
    integrator=mm.LangevinMiddleIntegrator(temperature*unit.kelvin,friction/unit.picosecond,dt*unit.femtosecond);integrator.setRandomNumberSeed(seed)
    start=time.monotonic();sim=app.Simulation(pdb.topology,system,integrator,mm.Platform.getPlatformByName(platform),{'Threads':str(threads)} if platform=='CPU' else {});sim.context.setPositions(pdb.positions)
    def finite():
        result=sim.context.getState(getEnergy=True,getForces=True,getPositions=True)
        e=result.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole);f=np.array(result.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer));xyz=np.array(result.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
        if not np.isfinite(e) or not np.isfinite(f).all() or not np.isfinite(xyz).all():raise ValueError('Nonfinite endpoint state; stop before sampling.')
        return float(e),float(np.linalg.norm(f,axis=1).max()),xyz
    e0,f0,_=finite();print(f'{state}: initial E={e0:.3f}kJ/mol, maxforce={f0:.3f}',flush=True)
    begin=time.monotonic();sim.minimizeEnergy(tolerance=float(cfg.get('minimize_tolerance_kj_mol_nm',50))*unit.kilojoule_per_mole/unit.nanometer,maxIterations=minimize_iterations);emin,fmin,xyz=finite();min_seconds=time.monotonic()-begin
    print(f'{state}: bounded minimization E={emin:.3f}, maxforce={fmin:.3f}',flush=True)
    sim.context.setVelocitiesToTemperature(temperature*unit.kelvin,seed)
    sim.reporters.append(app.DCDReporter(str(out/'trajectory.dcd'),interval));sim.reporters.append(app.StateDataReporter(str(out/'energy.csv'),interval,step=True,time=True,potentialEnergy=True,kineticEnergy=True,temperature=True))
    begin=time.monotonic();sim.step(steps);efinal,ffinal,final=finite();md_seconds=time.monotonic()-begin
    with (out/'final.pdb').open('w') as handle:app.PDBFile.writeFile(sim.topology,final*unit.nanometer,handle,keepIds=True)
    sim.saveCheckpoint(str(out/'checkpoint.chk'))
    report={'state':state,'particles':system.getNumParticles(),'source':'New Gaussian/lab Amber endpoint, not the archived Psi4/OPLS Systems.','platform':platform,'threads':threads,'initial_energy_kj_mol':e0,'initial_max_force_kj_mol_nm':f0,'bounded_minimized_energy_kj_mol':emin,'bounded_minimized_max_force_kj_mol_nm':fmin,'minimization_iteration_limit':minimize_iterations,'minimization_convergence_established':False,'minimization_seconds':min_seconds,'steps':steps,'timestep_fs':dt,'elapsed_time_ps':steps*dt/1000,'final_energy_kj_mol':efinal,'final_max_force_kj_mol_nm':ffinal,'md_seconds':md_seconds,'total_seconds':time.monotonic()-start,'finite':True,'seed':seed,'equilibrated':False,'reactive_EVB':False,'restraint_k_kj_mol_nm2':krest,'meaning':'Bounded initial software/timing check; not production or parameter calibration.'}
    (out/'summary.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)
    del sim,integrator
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--folder',type=Path,required=True);p.add_argument('--state',choices=['R','P','both'],default='both');p.add_argument('--steps',type=int,default=20);p.add_argument('--minimize-iterations',type=int,default=20)
    a=p.parse_args()
    if a.steps<5 or a.minimize_iterations<1:raise ValueError('Use positive bounded minimization and at least5 timing steps.')
    for s in (['R','P'] if a.state=='both' else [a.state]):check(a.folder,s,a.steps,a.minimize_iterations)
