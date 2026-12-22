#!/usr/bin/env python3
"""Equilibrate ONE leg's droplet in its first state (leg 1: R, leg 2: I) with the full EVB scaffold at lambda = 1 (pure first state) and the SCAAS boundary on.
Stages: (1) restrained minimisation; (2) NVT heating 50 -> T in 5 stages, heavy solute atoms restrained 1000 -> 100 kJ/mol/nm^2; (3) NVT hold at T, restraints 100 -> 0.
Leg 1 also keeps the reacting water in the pocket exactly as the periodic protocol did: flat-bottom C1-Ow <= 4.0 A and Hw2-NE2 <= 2.5 A (10 kcal/mol/A^2, unregistered force groups).
No barostat: the droplet has no box (the SCAAS wall holds the volume). Output: <out>/equilibrated.pdb/.cif (no box), equilibration_summary.json, energies.csv.
Usage: python scripts/droplet/equilibrate_droplet.py --leg 1 --run-dir <variant>/classical/droplet25_leg1 --seed 11 --platform OpenCL --out <run-dir>/eq/R_rep1"""
import argparse, json, os, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent))
import numpy as np
import openmm as mm, openmm.app as app, openmm.unit as u
from droplet_common import build_droplet_leg, positions_nm, WATER
from water_restraint import reactive_indices, add_water_restraint, add_orientation_restraint
from protocol_checks import sha256

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('--leg', choices=['1', '2'], required=True); ap.add_argument('--run-dir', type=Path, required=True); ap.add_argument('--out', type=Path)
ap.add_argument('--seed', type=int, default=11); ap.add_argument('--platform', default='OpenCL'); ap.add_argument('--temperature', type=float, default=303.15)
ap.add_argument('--timestep-fs', type=float, default=0.5); ap.add_argument('--heat-steps', type=int, default=40000, help='steps per heating stage (default 20 ps at 0.5 fs)')
ap.add_argument('--hold-steps', type=int, default=800000, help='steps of the final hold, split into 4 restraint stages (default 400 ps)'); ap.add_argument('--min-iters', type=int, default=2000)
ap.add_argument('--no-water-restraints', action='store_true', help='leg 1: do not restrain the reacting water (not recommended)')
ap.add_argument('--smoke', action='store_true', help='plumbing test with a handful of steps; the output is not usable')
ap.add_argument('--short-test', action='store_true', help='allow shorter runs than the production gate (timing / stability test); run_droplet_fep.py refuses the structure it writes')
a = ap.parse_args()
if a.smoke: a.heat_steps, a.hold_steps, a.min_iters = 20, 40, 20
elif not a.short_test and (a.hold_steps * a.timestep_fs < 200000 or a.heat_steps * a.timestep_fs < 10000): sys.exit('Refusing: need >= 200 ps hold and >= 10 ps per heating stage (use --smoke for plumbing tests).')
out = a.out or (a.run_dir / f"eq/{ {'1': 'R', '2': 'I'}[a.leg] }_seed{a.seed}")
if out.exists(): sys.exit(f'Preserving existing output: {out}')
b = build_droplet_leg(a.leg, a.run_dir, temperature=a.temperature); evb = b['evb']; sc = evb.evb_scaffold; S1 = b['S1']; top = b['pdbs'][S1].topology
pos0 = positions_nm(b); n = len(pos0); meta = b['droplet']; cen = np.array(meta['centre_nm']); R_nm = meta['radius_A'] / 10.0
names = [at.residue.name.strip().upper() for at in top.atoms()]
heavy = [at.index for at in top.atoms() if at.residue.name.strip().upper() not in WATER | {'NA', 'CL'} and at.element is not None and at.element.atomic_number != 1]
rest = mm.CustomExternalForce('0.5*krest*((x-x0)^2+(y-y0)^2+(z-z0)^2)'); rest.addGlobalParameter('krest', 1000.0)
for p in ('x0', 'y0', 'z0'): rest.addPerParticleParameter(p)
for i in heavy: rest.addParticle(i, pos0[i])
used = {f.getForceGroup() for f in sc.getForces()}; free = [g for g in range(32) if g not in used]; rest.setForceGroup(free[0]); sc.addForce(rest)   # unregistered group: not in the state energies
water_info = {}
if a.leg == '1' and not a.no_water_restraints:
    ix = reactive_indices()
    f1, g1 = add_water_restraint(sc, ix['C1'], ix['Ow'], r0_nm=0.40, group=free[1]); f1.setUsesPeriodicBoundaryConditions(False)
    f2, g2 = add_orientation_restraint(sc, ix['Hw2'], ix['NE2'], r0_nm=0.25, group=free[2]); f2.setUsesPeriodicBoundaryConditions(False)
    water_info = {'C1-Ow_r0_A': 4.0, 'Hw2-NE2_r0_A': 2.5, 'k_kcal_mol_A2': 10.0}
out.mkdir(parents=True)
plat = mm.Platform.getPlatformByName(a.platform); props = {'Precision': 'mixed'} if a.platform in ('CUDA', 'OpenCL') else {}
integ = mm.LangevinMiddleIntegrator(50 * u.kelvin, 1 / u.picosecond, a.timestep_fs * u.femtoseconds); integ.setRandomNumberSeed(a.seed)
sim = app.Simulation(top, sc, integ, plat, props); sim.context.setPositions(pos0 * u.nanometer)
evb.set_state_lambdas(sim, 1.0); evb.attach_scaas(sim, initialize=True)
sim.context.setVelocitiesToTemperature(50 * u.kelvin, a.seed)
sim.reporters.append(app.StateDataReporter(str(out / 'energies.csv'), 1000, step=True, potentialEnergy=True, kineticEnergy=True, temperature=True))
wat_O = [at.index for at in top.atoms() if at.residue.name.strip().upper() in WATER and at.element is not None and at.element.atomic_number == 8]
ix = reactive_indices()
if a.leg == '2':   # the diagnostic atoms are named in R numbering; leg 2 starts in state I, so translate them (dry atoms keep their index block, no restraint uses these)
    import gzip as _gz
    _r2i = {int(i): int(j) for i, j in json.load(_gz.open(a.run_dir / 'solvated/R_to_I_indices.json.gz'))['pairs']}; ix = {k: _r2i[v] for k, v in ix.items()}
log = {'leg': a.leg, 'state': S1, 'seed': a.seed, 'smoke': a.smoke, 'short_test': bool(a.short_test), 'platform': a.platform, 'timestep_fs': a.timestep_fs, 'temperature_K': a.temperature, 'radius_A': meta['radius_A'], 'stages': [], 'complete': False,
       'heat_ps_per_stage': a.heat_steps * a.timestep_fs / 1000, 'hold_ps': a.hold_steps * a.timestep_fs / 1000, 'water_restraints': water_info, 'scaas': {'backend': b['scaas'].get('backend'), 'excluded_atoms': b['scaas_lists']['excluded'], 'shell_atoms': b['scaas_lists']['shell'], 'water_molecules': b['scaas'].get('solvent_molecule_count')}}
t0 = time.time()
def snap(tag):
    st = sim.context.getState(getEnergy=True, getPositions=True); x = np.array(st.getPositions(asNumpy=True).value_in_unit(u.nanometer))
    if not np.isfinite(x).all(): raise ValueError('non-finite coordinates')
    pe = st.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)
    if not np.isfinite(pe): raise ValueError('non-finite energy')
    rw = np.linalg.norm(x[wat_O] - cen, axis=1); d = x[heavy] - pos0[heavy]
    rec = {'stage': tag, 'PE_kJ_mol': pe, 'water_max_radius_A': round(10 * float(rw.max()), 2), 'waters_beyond_R': int((rw > R_nm).sum()), 'waters_beyond_R+2A': int((rw > R_nm + 0.2).sum()),
           'heavy_rms_displacement_A': round(10 * float(np.sqrt((d ** 2).sum(1).mean())), 3), 'C1_Ow_A': round(10 * float(np.linalg.norm(x[ix['C1']] - x[ix['Ow']])), 2), 'Hw2_NE2_A': round(10 * float(np.linalg.norm(x[ix['Hw2']] - x[ix['NE2']])), 2)}
    log['stages'].append(rec); print(json.dumps(rec), flush=True)
snap('start')
for kr in (1000.0, 100.0):
    sim.context.setParameter('krest', kr); sim.minimizeEnergy(tolerance=10 * u.kilojoule_per_mole / u.nanometer, maxIterations=a.min_iters); snap(f'minimise kr={kr:g}')
for T, kr in zip((50, 100, 150, 200, 303.15), (1000, 700, 500, 300, 100)):
    T = T if T != 303.15 else a.temperature; integ.setTemperature(T * u.kelvin); sim.context.setParameter('krest', float(kr)); sim.step(a.heat_steps); snap(f'NVT {T:g} K kr={kr}')
for kr in (100.0, 50.0, 10.0, 0.0):
    sim.context.setParameter('krest', kr); sim.step(max(a.hold_steps // 4, 1)); snap(f'hold kr={kr:g}')
st = sim.context.getState(getPositions=True)
with (out / 'equilibrated.pdb').open('w') as h: app.PDBFile.writeFile(top, st.getPositions(), h, keepIds=True)
with (out / 'equilibrated.cif').open('w') as h: app.PDBxFile.writeFile(top, st.getPositions(), h, keepIds=True)
log['complete'] = True; log['wall_seconds'] = round(time.time() - t0, 1); log['geometry_sha256'] = {k: sha256(out / k) for k in ('equilibrated.pdb', 'equilibrated.cif')}
log['droplet_json_sha256'] = sha256(a.run_dir / 'droplet.json')
(out / 'equilibration_summary.json').write_text(json.dumps(log, indent=1)); print('wrote', out)
