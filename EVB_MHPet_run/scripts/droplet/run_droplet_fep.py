#!/usr/bin/env python3
"""Mapping-potential FEP sampling of ONE leg in the spherical droplet (EVBOpenMM collect_mapping_fep_samples with the SCAAS boundary attached).
Same protocol as scripts/run_leg_mapping_fep.py (51 windows lambda 1 -> 0, 2,500 equilibration + 40,000 production steps of 0.5 fs per window, 303.15 K, Langevin 1/ps)
but the system is the droplet written by carve_droplet.py and the start structure is the droplet equilibration (equilibrate_droplet.py). Leg 1 keeps the same two flat-bottom
water restraints (C1-Ow <= 4.0 A, Hw2-NE2 <= 2.5 A, unregistered force groups: they change the dynamics, not the state energies).
Output: <out>/records.pkl, run_summary.json, sampling_diagnostics.json  (same format as the periodic runs, so check_windows / eval_fixed_params read it).
Usage: python scripts/droplet/run_droplet_fep.py --leg 1 --run-dir <variant>/classical/droplet25_leg1 --start-geometry <run-dir>/eq/R_rep1/equilibrated.cif --replica 1 --seed 101 --platform OpenCL"""
import argparse, json, os, pickle, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent))
import numpy as np, openmm as mm
from openmm import app, unit
from droplet_common import build_droplet_leg, positions_nm
from protocol_checks import validate_schedule, validate_start, model_fingerprint, sha256, record_diagnostics
from water_restraint import reactive_indices, add_water_restraint, add_orientation_restraint, distances_from_structure
from evb_leg_common import P

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('--leg', choices=['1', '2'], required=True); ap.add_argument('--run-dir', type=Path, required=True); ap.add_argument('--replica', type=int, default=1); ap.add_argument('--seed', type=int, default=101)
ap.add_argument('--lambda-points', type=int, default=51); ap.add_argument('--equil-steps', type=int, default=2500); ap.add_argument('--prod-steps', type=int, default=40000); ap.add_argument('--sample-interval', type=int, default=10)
ap.add_argument('--temperature', type=float, default=303.15); ap.add_argument('--friction', type=float, default=1.0); ap.add_argument('--platform', default='OpenCL'); ap.add_argument('--timestep-fs', type=float, default=0.5)
ap.add_argument('--start-geometry', type=Path, required=True); ap.add_argument('--out', type=Path); ap.add_argument('--smoke', action='store_true', help='plumbing test only: gates off, results unusable')
ap.add_argument('--water-r0-a', type=float, default=4.0); ap.add_argument('--orientation-r0-a', type=float, default=2.5)
a = ap.parse_args()
if not 0 < a.timestep_fs <= 0.5 or min(a.equil_steps, a.prod_steps, a.sample_interval, a.seed, a.replica, a.lambda_points) <= 0: sys.exit('Invalid positive simulation settings or timestep > 0.5 fs.')
if a.prod_steps % a.sample_interval: sys.exit('prod-steps must be divisible by sample-interval.')
sched = [round(1 - i / (a.lambda_points - 1), 6) for i in range(a.lambda_points)]; validate_schedule(sched)
S1, S2 = {'1': ('R', 'I'), '2': ('I', 'P')}[a.leg]
if not a.smoke:
    problems = []
    if len(sched) < 41: problems.append(f'need >= 41 windows (got {len(sched)})')
    if a.prod_steps * a.timestep_fs < 10000: problems.append('need >= 10 ps production per window')
    summ_f = a.start_geometry.parent / 'equilibration_summary.json'
    if not summ_f.exists() or not json.loads(summ_f.read_text()).get('complete') or json.loads(summ_f.read_text()).get('smoke') or json.loads(summ_f.read_text()).get('short_test'): problems.append(f'{a.start_geometry.parent} is not a finished (non-smoke) droplet equilibration')
    elif json.loads(summ_f.read_text()).get('leg') != a.leg: problems.append('the equilibration was made for the other leg')
    if a.leg == '1' and a.start_geometry.exists():
        d = distances_from_structure(a.start_geometry)
        if d['C1-Ow_A'] > a.water_r0_a + 0.25: problems.append(f"reacting water {d['C1-Ow_A']:.2f} A from C1 (limit {a.water_r0_a + 0.25:.2f} A)")
        if d['Hw2-NE2_A'] > a.orientation_r0_a + 0.5: problems.append(f"Hw2-NE2 {d['Hw2-NE2_A']:.2f} A (limit {a.orientation_r0_a + 0.5:.2f} A)")
    if problems: sys.exit('Refusing to sample:\n- ' + '\n- '.join(problems))
out = a.out or (a.run_dir / f'leg{a.leg}_{S1}_{S2}_fep/replica{a.replica}')
if out.exists(): sys.exit(f'Preserving existing output: {out}')
b = build_droplet_leg(a.leg, a.run_dir, temperature=a.temperature); evb = b['evb']; sc = evb.evb_scaffold; pdbs = b['pdbs']
gpdb = app.PDBxFile(str(a.start_geometry)) if a.start_geometry.suffix == '.cif' else app.PDBFile(str(a.start_geometry)); pos = gpdb.positions
validate_start(gpdb.topology, pdbs[S1].topology, pos.value_in_unit(unit.nanometer))
out.mkdir(parents=True, exist_ok=False)
(out / 'run_status.json').write_text(json.dumps({'complete': False, 'smoke_only': bool(a.smoke), 'note': 'Failed/interrupted runs must use a fresh output directory.'}))
water_info = orient_info = None
if a.leg == '1':
    ix = reactive_indices()
    f1, g1 = add_water_restraint(sc, ix['C1'], ix['Ow'], r0_nm=a.water_r0_a / 10.0); f1.setUsesPeriodicBoundaryConditions(False)
    water_info = {'pair': 'C1-Ow', 'r0_A': a.water_r0_a, 'k_kJ_mol_nm2': 4184.0, 'force_group': g1, 'in_state_energies': False}
    f2, g2 = add_orientation_restraint(sc, ix['Hw2'], ix['NE2'], r0_nm=a.orientation_r0_a / 10.0); f2.setUsesPeriodicBoundaryConditions(False)
    orient_info = {'pair': 'Hw2-NE2', 'r0_A': a.orientation_r0_a, 'k_kJ_mol_nm2': 4184.0, 'force_group': g2, 'in_state_energies': False}
    print('restraints:', water_info, orient_info, flush=True)
integ = mm.LangevinMiddleIntegrator(a.temperature * unit.kelvin, a.friction / unit.picosecond, a.timestep_fs * unit.femtoseconds); integ.setRandomNumberSeed(a.seed)
plat = mm.Platform.getPlatformByName(a.platform); props = {'Precision': 'mixed'} if a.platform in ('CUDA', 'OpenCL') else {}
sim = app.Simulation(pdbs[S1].topology, sc, integ, plat, props)
sim.reporters.append(app.StateDataReporter(str(out / 'energies.csv'), 1000, step=True, potentialEnergy=True, kineticEnergy=True, temperature=True))
sim.reporters.append(app.DCDReporter(str(out / 'trajectory.dcd'), 1000))
sim.context.setPositions(pos); sim.context.setVelocitiesToTemperature(a.temperature * unit.kelvin, a.seed)
t0 = time.time()
records = evb.collect_mapping_fep_samples(simulation=sim, lambda_schedule=sched, equilibration_steps=a.equil_steps, production_steps=a.prod_steps, sample_interval=a.sample_interval,
                                          temperature=a.temperature, timestep=a.timestep_fs, friction=a.friction, random_seed=a.seed, platform=plat)
(out / 'sampling_diagnostics.json').write_text(json.dumps(record_diagnostics(records), indent=2))
(out / 'records.pkl').write_bytes(pickle.dumps(records))
summ = {'complete': True, 'boundary': 'spherical droplet (SCAAS)', 'droplet': {k: b['droplet'][k] for k in ('radius_A', 'centre_nm', 'n_waters_kept', 'charge_inside_sphere_e', 'frame')},
        'model_fingerprint': model_fingerprint(a.run_dir, P), 'start_geometry_sha256': sha256(a.start_geometry), 'timestep_fs': a.timestep_fs, 'production_ps_per_window': a.prod_steps * a.timestep_fs / 1000,
        'leg': a.leg, 'states': [S1, S2], 'replica': a.replica, 'seed': a.seed, 'windows': sched, 'n_records': len(records), 'equil_steps': a.equil_steps, 'prod_steps': a.prod_steps,
        'sample_interval': a.sample_interval, 'temperature_K': a.temperature, 'platform': a.platform, 'start_geometry': str(a.start_geometry), 'smoke_only': bool(a.smoke),
        'water_restraint': water_info, 'orientation_restraint': orient_info, 'wall_seconds': round(time.time() - t0, 1)}
(out / 'run_status.json').write_text(json.dumps({'complete': True, 'smoke_only': bool(a.smoke)}))
(out / 'run_summary.json').write_text(json.dumps(summ, indent=1)); print(json.dumps(summ, indent=1))
