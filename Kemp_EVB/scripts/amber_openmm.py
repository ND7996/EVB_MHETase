"""Build published Amber starting complexes and load Amber files into OpenMM.

The compatibility smoke is restrained, nonperiodic and not Q6 EVB reproduction.
"""
from pathlib import Path
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from kemp_inputs import ROOT,read,CASES


def build(case,output):
    if case not in CASES:raise ValueError('Unknown Kemp case.')
    tleap=shutil.which('tleap') or (str(Path(sys.executable).parent/'tleap') if (Path(sys.executable).parent/'tleap').exists() else None)
    if not tleap:raise RuntimeError('Install/activate environment.yml; AmberTools tleap is needed to build prmtop/inpcrd once.')
    output.mkdir(parents=True,exist_ok=False)
    lines=read(ROOT/'inputs/amber/structures'/(case+'.pdb.gz')).splitlines()
    # Preserve explicit histidine tautomer/protonation encoded by its hydrogens.
    by_residue={}
    for line in lines:
        if line.startswith(('ATOM  ','HETATM')):by_residue.setdefault((line[21:22],line[22:27]),[]).append(line)
    rename={};protonation=[]
    for key,atoms in by_residue.items():
        if atoms[0][17:20].strip()!='HIS':continue
        names={line[12:16].strip() for line in atoms};hd='HD1' in names;he='HE2' in names
        if not hd and not he:raise ValueError(f'Histidine {key} has no explicit tautomer hydrogens; choose it before preparation.')
        name='HIP' if hd and he else 'HID' if hd else 'HIE';rename[key]=name
        protonation.append({'chain':key[0],'resid':key[1].strip(),'template':name,'basis':'explicit existing HD1/HE2 hydrogens, not a new pKa prediction'})
    prepared=[]
    for line in lines:
        key=(line[21:22],line[22:27])
        if line.startswith(('ATOM  ','HETATM')) and key in rename:line=line[:17]+rename[key]+line[20:]
        prepared.append(line)
    (output/'input.pdb').write_text('\n'.join(prepared)+'\n')
    for name in ('SUB.lib','SUB.frcmod'):shutil.copyfile(ROOT/'inputs/amber'/name,output/name)
    # Relative files avoid shell expansion and are robust to whitespace in paths.
    leap='''source leaprc.protein.ff19SB
source leaprc.gaff2
loadamberparams SUB.frcmod
loadoff SUB.lib
complex = loadpdb input.pdb
check complex
saveamberparm complex system.prmtop system.inpcrd
savepdb complex topology.pdb
quit
'''
    (output/'build.leap').write_text(leap)
    started=time.monotonic()
    with (output/'tleap.log').open('w') as log:
        result=subprocess.run([tleap,'-f','build.leap'],cwd=output,stdout=log,stderr=subprocess.STDOUT,env={**os.environ,'AMBERHOME':str(Path(tleap).resolve().parents[1])})
    if result.returncode or not (output/'system.prmtop').exists() or not (output/'system.inpcrd').exists():
        raise RuntimeError(f'Amber build failed; inspect {output}/tleap.log. Do not bypass missing atom/type errors.')
    import openmm
    from openmm import app
    top=app.AmberPrmtopFile(str(output/'system.prmtop'));coords=app.AmberInpcrdFile(str(output/'system.inpcrd'))
    if top.topology.getNumAtoms()!=len(coords.positions):raise RuntimeError('Amber topology/coordinate atom counts differ.')
    report={'status':'amber_input_build_completed','case':case,'particles':top.topology.getNumAtoms(),
            'tleap':tleap,'openmm_version':openmm.__version__,'histidine_templates':protonation,
            'leap_warnings_present':'Warning!' in (output/'tleap.log').read_text(),
            'gaff2_source_sha256':hashlib.sha256((Path(tleap).resolve().parents[1]/'dat/leap/parm/gaff2.dat').read_bytes()).hexdigest(),
            'version_note':'Workshop environment uses AmberTools26 and GAFF2 2.2.30; paper used Amber24. This is compatibility, not exact paper-MD reproduction.',
            'forcefield':'Amber ff19SB + GAFF2 + supplied MOL OFF charges and frcmod',
            'scope':'Vacuum pre-minimization input compatibility; not OPC production MD, OPLS EVB, or a reaction profile.',
            'wall_seconds':time.monotonic()-started,
            'hashes':{name:hashlib.sha256((output/name).read_bytes()).hexdigest() for name in ('input.pdb','SUB.lib','SUB.frcmod','system.prmtop','system.inpcrd')}}
    (output/'build_summary.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2));return report


def prepared_inputs(case,destination):
    """Materialize verified Amber inputs, so live users need no AmberTools."""
    source=ROOT/'inputs/amber/prepared_demo'/case
    if not (source/'provenance.json').is_file():
        raise FileNotFoundError('No prepared Amber demo for this case. Run amber-build with AmberTools first.')
    manifest=json.loads((source/'provenance.json').read_text())
    destination.mkdir(parents=True,exist_ok=True)
    for entry in manifest['files']:
        raw=(source/entry['file']).read_bytes()
        if hashlib.sha256(raw).hexdigest()!=entry['sha256_stored']:raise ValueError('Prepared Amber input checksum differs.')
        data=read(source/entry['file']).encode()
        if hashlib.sha256(data).hexdigest()!=entry['sha256_uncompressed']:raise ValueError('Prepared Amber decompression checksum differs.')
        target=destination/entry['file'].removesuffix('.gz')
        if target.exists() and target.read_bytes()!=data:raise FileExistsError('Existing prepared input differs; preserve it and choose a clean staging folder.')
        target.write_bytes(data)
    return destination


def smoke(input_dir,output,cfg):
    import numpy as np
    import openmm as mm
    from openmm import app,unit as u
    for key in ('steps','minimize_iterations','report_interval','cpu_threads','seed'):
        if type(cfg.get(key)) is not int or cfg[key]<=0:raise ValueError(f'{key} must be a positive integer.')
    for key in ('timestep_fs','temperature_K','friction_per_ps','restraint_k_kj_mol_nm2'):
        if isinstance(cfg.get(key),bool) or not isinstance(cfg.get(key),(float,int)) or not np.isfinite(cfg[key]) or cfg[key]<=0:raise ValueError(f'Invalid {key}.')
    if cfg['timestep_fs']>.5:raise ValueError('Keep the compatibility test at <=0.5 fs.')
    top=app.AmberPrmtopFile(str(input_dir/'system.prmtop'))
    coords=app.AmberInpcrdFile(str(input_dir/'system.inpcrd'))
    system=top.createSystem(nonbondedMethod=app.NoCutoff,constraints=app.HBonds,rigidWater=True)
    atoms=list(top.topology.atoms())
    if len(atoms)!=system.getNumParticles() or len(coords.positions)!=len(atoms):raise ValueError('Amber input count mismatch.')
    output.mkdir(parents=True,exist_ok=False)
    rest=mm.CustomExternalForce('0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)');rest.addGlobalParameter('k',cfg['restraint_k_kj_mol_nm2'])
    for name in ('x0','y0','z0'):rest.addPerParticleParameter(name)
    xyz=np.asarray(coords.positions.value_in_unit(u.nanometer))
    for atom in atoms:
        if atom.element.symbol!='H':rest.addParticle(atom.index,xyz[atom.index].tolist())
    system.addForce(rest)
    integ=mm.LangevinMiddleIntegrator(cfg['temperature_K']*u.kelvin,cfg['friction_per_ps']/u.picosecond,cfg['timestep_fs']*u.femtosecond)
    integ.setRandomNumberSeed(cfg['seed']);integ.setConstraintTolerance(1e-6)
    platform=mm.Platform.getPlatformByName(cfg['platform']);props={'Threads':str(cfg['cpu_threads'])} if cfg['platform']=='CPU' else {}
    sim=app.Simulation(top.topology,system,integ,platform,props);sim.context.setPositions(coords.positions)
    def finite():
        state=sim.context.getState(getEnergy=True,getForces=True,getPositions=True)
        energy=float(state.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole))
        forces=np.asarray(state.getForces(asNumpy=True).value_in_unit(u.kilojoule_per_mole/u.nanometer))
        positions=np.asarray(state.getPositions(asNumpy=True).value_in_unit(u.nanometer))
        if not np.isfinite(energy) or not np.isfinite(forces).all() or not np.isfinite(positions).all():raise RuntimeError('Nonfinite compatibility smoke state.')
        return {'potential_kj_mol':energy,'max_force_kj_mol_nm':float(np.linalg.norm(forces,axis=1).max())}
    report={'case':cfg['case'],'status':'running','scope':'Restrained vacuum classical Amber/OpenMM compatibility smoke only, not enzyme EVB/FEP or equilibrated production.',
            'settings':cfg,'particles':len(atoms),'openmm_version':mm.__version__,'before':finite()}
    started=time.monotonic()
    try:
        print('Restrained vacuum minimization',flush=True)
        sim.minimizeEnergy(maxIterations=cfg['minimize_iterations']);report['after_minimization']=finite()
        sim.context.setVelocitiesToTemperature(cfg['temperature_K']*u.kelvin,cfg['seed']);sim.context.applyVelocityConstraints(1e-6)
        with (output/'topology.pdb').open('w') as h:app.PDBFile.writeFile(top.topology,sim.context.getState(getPositions=True).getPositions(),h)
        sim.reporters.append(app.DCDReporter(str(output/'trajectory.dcd'),cfg['report_interval'],enforcePeriodicBox=False))
        sim.reporters.append(app.StateDataReporter(str(output/'trace.csv'),cfg['report_interval'],step=True,time=True,potentialEnergy=True,temperature=True))
        while sim.currentStep<cfg['steps']:
            sim.step(min(cfg['report_interval'],cfg['steps']-sim.currentStep));report['last_check']=finite()
            print(f'OpenMM step {sim.currentStep}/{cfg["steps"]}',flush=True)
        sim.saveCheckpoint(str(output/'checkpoint.chk'))
        with (output/'final.pdb').open('w') as h:app.PDBFile.writeFile(top.topology,sim.context.getState(getPositions=True).getPositions(),h)
        report.update(status='completed_finite_amber_openmm_smoke',duration_ps=cfg['steps']*cfg['timestep_fs']/1000)
    except Exception as error:report.update(status='failed',error=str(error));raise
    finally:
        report['wall_seconds']=time.monotonic()-started
        (output/'run_summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps(report,indent=2));return report
