#!/usr/bin/env python3
"""Mapping-potential FEP sampling for ONE leg (EVBOpenMM collect_mapping_fep_samples), writing the per-window records the alpha/H12 fit needs.
This is the expensive step: ~2 s/MD-step on 1 CPU thread in the supplied report -> use a GPU. Protocol gates (override only with --smoke for plumbing tests):
  * production-length runs must start from an EQUILIBRATED structure (--start-geometry from a GPU NVT/NPT run + --equilibrated-start), not the bounded 0.05 ps relaxation;
  * >= 41 windows (default 51, spacing 0.02) and >= 10 ps production per window; independent replicas are separate invocations with different --seed AND different equilibrated starting structures.
Usage (GPU): EVBOPENMM_SRC=<EVBOpenMM>/src python scripts/run_leg_mapping_fep.py --leg 1 --replica 1 --seed 101 --platform CUDA --start-geometry eq_R_rep1.pdb --equilibrated-start
Output: <out>/records.pkl (FEPWindowRecord tuple) + <out>/run_summary.json. Temperature 303.15 K. Completed records are saved only after all windows; checkpoints are diagnostic, not an automatic resume implementation."""
import argparse, json, pickle, sys, time
from protocol_checks import validate_schedule, validate_start, validate_equilibration, model_fingerprint, sha256, record_diagnostics
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from evb_leg_common import build_leg, default_args, P
from water_restraint import reactive_indices, add_water_restraint, add_orientation_restraint, distances_from_structure
import numpy as np, openmm as mm
from openmm import app, unit

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument('--leg', choices=['1', '2'], required=True); ap.add_argument('--replica', type=int, default=1); ap.add_argument('--seed', type=int, default=1)
ap.add_argument('--lambda-points', type=int, default=51, help='windows from lambda=1 (state 1) to 0 (state 2)'); ap.add_argument('--lambda-schedule', type=str, default=None, help='comma list overrides --lambda-points')
ap.add_argument('--equil-steps', type=int, default=10000); ap.add_argument('--prod-steps', type=int, default=80000); ap.add_argument('--sample-interval', type=int, default=10)
ap.add_argument('--temperature', type=float, default=303.15); ap.add_argument('--friction', type=float, default=1.0); ap.add_argument('--platform', default='CUDA')
ap.add_argument('--start-geometry', type=Path, default=None, help='PDB of the FIRST state of the leg, in that state\'s atom order (leg 1: R; leg 2: I)'); ap.add_argument('--equilibrated-start', action='store_true')
ap.add_argument('--smoke', action='store_true', help='plumbing test only: disables the protocol gates; results are NOT usable'); ap.add_argument('--run-dir', type=Path, default=P / 'runs/classical'); ap.add_argument('--out', type=Path)
ap.add_argument('--timestep-fs', type=float, default=0.25)
ap.add_argument('--no-water-restraint', action='store_true', help='leg 1 only: do NOT restrain the reacting water (not recommended: it leaves the pocket, see water_restraint.py)'); ap.add_argument('--water-r0-a', type=float, default=4.0, help='C1-Ow flat-bottom restraint distance in A (leg 1)')
ap.add_argument('--restrain-orientation', action='store_true', help='leg 1 only: also restrain Hw2-NE2 (zero up to --orientation-r0-a); the R start structure must have been equilibrated with the same restraint (equilibrate_state.py --restrain-orientation)'); ap.add_argument('--orientation-r0-a', type=float, default=2.5, help='Hw2-NE2 flat-bottom restraint distance in A (leg 1)')
a = ap.parse_args()
import os
if a.platform.upper() == 'CPU' and not a.smoke and os.environ.get('MHPET_CPU_PRODUCTION') != '1':
    print('CPU production disabled (about 10 lines/h = 1/4 of the CPU equilibration speed; GPU production takes ~9.4 h). The equilibrated structure is saved: rerun this step on the GPU (PLAT=OpenCL). Set MHPET_CPU_PRODUCTION=1 to override.', flush=True); sys.exit(0)
if a.lambda_schedule is None and a.lambda_points < 2: raise SystemExit('Need at least two lambda points.')
if a.restrain_orientation and a.leg != '1': raise SystemExit('--restrain-orientation applies to leg 1 only.')
if not 0 < a.timestep_fs <= 0.5 or min(a.equil_steps,a.prod_steps,a.sample_interval,a.seed,a.replica,a.temperature,a.friction)<=0: raise SystemExit('Invalid positive simulation settings or timestep >0.5 fs.')
if a.prod_steps%a.sample_interval: raise SystemExit('prod-steps must be divisible by sample-interval.')
sched = [float(x) for x in a.lambda_schedule.split(',')] if a.lambda_schedule else [round(1 - i / (a.lambda_points - 1), 6) for i in range(a.lambda_points)]
validate_schedule(sched)
eq_report = None
if not a.smoke:
    problems = []
    if not a.equilibrated_start or a.start_geometry is None: problems.append('start from an equilibrated structure: pass --start-geometry <equilibrated PDB> and --equilibrated-start')
    if len(sched) < 41: problems.append(f'need >= 41 windows (got {len(sched)}): the mean energy gap shifts ~40 kcal/mol per 0.05 in lambda (stress test), so coarser spacing is unlikely to overlap; verify overlap in the analysis')
    if a.prod_steps*a.timestep_fs < 10000: problems.append('need >= 10 ps (steps x --timestep-fs >= 10,000 fs) production per window')
    if a.leg == '1' and a.start_geometry is not None and a.start_geometry.exists():
        _d = distances_from_structure(a.start_geometry)
        if a.restrain_orientation and _d['Hw2-NE2_A'] > a.orientation_r0_a + 0.5: problems.append(f"Hw2-NE2 is {_d['Hw2-NE2_A']:.1f} A in the start structure (limit {a.orientation_r0_a + 0.5:.1f} A = restraint distance + 0.5 A): re-equilibrate R with scripts/equilibrate_state.py --restrain-water --restrain-orientation")
        if _d['C1-Ow_A'] > a.water_r0_a + 0.25: problems.append(f"the reacting water is {_d['C1-Ow_A']:.2f} A from C1 in the start structure (limit {a.water_r0_a + 0.25:.2f} A = restraint distance + 0.25 A, same as scripts/check_reactive_water.py): re-equilibrate R with scripts/equilibrate_state.py --restrain-water")
    if problems: sys.exit('Refusing to sample:\n- ' + '\n- '.join(problems))
    eq_report = validate_equilibration(a.start_geometry, {'1':'R','2':'I'}[a.leg], a.temperature, a.run_dir/'solvated'/({'1':'R','2':'I'}[a.leg])/'system.xml.gz')
S1, S2 = {'1':('R','I'),'2':('I','P')}[a.leg]
out = a.out or (a.run_dir / f'leg{a.leg}_{S1}_{S2}_fep/replica{a.replica}')
if out.exists(): raise SystemExit(f'Preserving existing output: {out}')
b = build_leg(default_args(a.leg, a.run_dir, write=False)); evb, S1, S2, pdbs = b['evb'], b['S1'], b['S2'], b['pdbs']
scaf_sys = evb.evb_scaffold
default_geom = {'R': 'solvated/R/short_run/final.pdb', 'I': 'solvated/I/short_run/final.pdb'}[S1]
geom = a.start_geometry or (a.run_dir / default_geom)
gpdb = app.PDBxFile(str(geom)) if geom.suffix=='.cif' else app.PDBFile(str(geom)); pos = gpdb.positions
validate_start(gpdb.topology, pdbs[S1].topology, pos.value_in_unit(unit.nanometer))
if gpdb.topology.getPeriodicBoxVectors() is None: raise ValueError('Periodic box is required.')
out.mkdir(parents=True, exist_ok=False)
(out/'run_status.json').write_text(json.dumps({'complete':False,'smoke_only':bool(a.smoke),'note':'Failed/interrupted runs must use a fresh output directory.'}))
bx = gpdb.topology.getPeriodicBoxVectors()
if bx is not None:                                  # an NPT-equilibrated start carries its own box: the EVB scaffold must use it
    evb.evb_scaffold.setDefaultPeriodicBoxVectors(*bx); assert 2 * evb._mm_nonbonded_cutoff_nm < bx[0][0].value_in_unit(unit.nanometer)
water_info = None
if a.leg == '1' and not a.no_water_restraint:
    _ix = reactive_indices(); _f, _grp = add_water_restraint(scaf_sys, _ix['C1'], _ix['Ow'], r0_nm=a.water_r0_a / 10.0)
    water_info = {'pair': 'C1-Ow', 'r0_A': a.water_r0_a, 'k_kJ_mol_nm2': 4184.0, 'force_group': _grp, 'in_state_energies': False}; print('water restraint on C1-Ow:', water_info, flush=True)
orient_info = None
if a.leg == '1' and a.restrain_orientation:
    _ix = reactive_indices(); _f, _grp = add_orientation_restraint(scaf_sys, _ix['Hw2'], _ix['NE2'], r0_nm=a.orientation_r0_a / 10.0)
    orient_info = {'pair': 'Hw2-NE2', 'r0_A': a.orientation_r0_a, 'k_kJ_mol_nm2': 4184.0, 'force_group': _grp, 'in_state_energies': False}; print('orientation restraint on Hw2-NE2:', orient_info, flush=True)
integ = mm.LangevinMiddleIntegrator(a.temperature * unit.kelvin, a.friction / unit.picosecond, a.timestep_fs * unit.femtoseconds); integ.setRandomNumberSeed(a.seed)
plat = mm.Platform.getPlatformByName(a.platform)
props = {'Precision':'mixed'} if a.platform in ('CUDA','OpenCL') else {}
sim = app.Simulation(pdbs[S1].topology, evb.evb_scaffold, integ, plat, props);
sim.reporters.append(app.CheckpointReporter(str(out/'checkpoint.chk'), 10000))
sim.reporters.append(app.StateDataReporter(str(out/'energies.csv'), 1000, step=True, potentialEnergy=True, kineticEnergy=True, temperature=True))
sim.reporters.append(app.DCDReporter(str(out/'trajectory.dcd'), 1000))
sim.context.setPositions(pos); sim.context.setVelocitiesToTemperature(a.temperature * unit.kelvin, a.seed)
t0 = time.time()
records = evb.collect_mapping_fep_samples(simulation=sim, lambda_schedule=sched, equilibration_steps=a.equil_steps, production_steps=a.prod_steps, sample_interval=a.sample_interval,
                                          temperature=a.temperature, timestep=a.timestep_fs, friction=a.friction, random_seed=a.seed, platform=plat)
sim.saveCheckpoint(str(out/'checkpoint.chk'))
(out/'sampling_diagnostics.json').write_text(json.dumps(record_diagnostics(records), indent=2))
(out / 'records.pkl').write_bytes(pickle.dumps(records))
summ = {'complete': True, 'model_fingerprint': model_fingerprint(a.run_dir,P), 'start_geometry_sha256': sha256(geom), 'equilibration_seed': eq_report['seed'] if eq_report else None, 'timestep_fs':a.timestep_fs, 'production_ps_per_window':a.prod_steps*a.timestep_fs/1000, 'leg': a.leg, 'states': [S1, S2], 'replica': a.replica, 'seed': a.seed, 'windows': sched, 'n_records': len(records), 'equil_steps': a.equil_steps, 'prod_steps': a.prod_steps, 'sample_interval': a.sample_interval,
        'temperature_K': a.temperature, 'platform': a.platform, 'start_geometry': str(geom), 'equilibrated_start_declared': bool(a.equilibrated_start), 'smoke_only': bool(a.smoke), 'water_restraint': water_info, 'orientation_restraint': orient_info, 'wall_seconds': round(time.time() - t0, 1),
        'record_type': type(records[0]).__name__ if records else None, 'record_fields': [f for f in dir(records[0]) if not f.startswith('_')][:30] if records else None}
(out/'run_status.json').write_text(json.dumps({'complete':True,'smoke_only':bool(a.smoke)}))
(out / 'run_summary.json').write_text(json.dumps(summ, indent=1)); print(json.dumps(summ, indent=1))
