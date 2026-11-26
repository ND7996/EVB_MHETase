#!/usr/bin/env python3
"""Equilibrate ONE classical endpoint (R, I or P) from its relaxed structure, producing the equilibrated PDB (with box) that run_leg_mapping_fep.py needs.
Uses the state's own classical System (runs/classical/solvated/<state>/system.xml.gz: Amber14SB/TIP3P + lab terms, PME 1.0 nm, flexible water, no constraints).
Stages: (1) restrained minimisation; (2) NVT heating 50 -> T in 5 steps, heavy solute atoms restrained 1000 -> 100 kJ/mol/nm^2, dt 0.25 fs by default; (3) NPT (MC barostat, 1 bar), restraints 100 -> 0, dt 0.25 fs by default.
Meant for a GPU. --smoke runs a few steps only (plumbing test; output unusable). Independent replicas: different --seed AND use the replica's own output.
Reports density, heavy-atom RMSD to the start and the reactive-site distances; the PDB carries the final box (the driver copies it into the EVB scaffold).
Usage: python scripts/equilibrate_state.py --state R --seed 11 --platform CUDA --out runs/classical/eq/R_rep1"""
import argparse, gzip, json, time
from protocol_checks import sha256, validate_start
from water_restraint import reactive_indices, add_water_restraint, add_orientation_restraint, min_image_distance
from pathlib import Path
import numpy as np, openmm as mm, openmm.app as app, openmm.unit as u
P = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument('--state', choices=['R', 'I', 'P'], required=True); ap.add_argument('--seed', type=int, default=1); ap.add_argument('--platform', default='CUDA')
ap.add_argument('--temperature', type=float, default=303.15); ap.add_argument('--run-dir', type=Path, default=P / 'runs/classical'); ap.add_argument('--out', type=Path)
ap.add_argument('--heat-steps', type=int, default=80000, help='steps per heating stage at --timestep-fs (default 20 ps each)'); ap.add_argument('--npt-steps', type=int, default=2000000, help='steps at --timestep-fs (default 500 ps)')
ap.add_argument('--min-iters', type=int, default=2000); ap.add_argument('--smoke', action='store_true')
ap.add_argument('--timestep-fs', type=float, default=0.25)
ap.add_argument('--restrain-water', action='store_true', help='state R only: flat-bottom restraint on C1-Ow (zero up to --water-r0-a, harmonic beyond) so the reacting water stays in the pocket (needed for step 1)')
ap.add_argument('--water-r0-a', type=float, default=4.0, help='restraint distance in A')
ap.add_argument('--restrain-orientation', action='store_true', help='state R only: flat-bottom restraint on Hw2-NE2 (zero up to --orientation-r0-a) so the reacting water keeps its hydrogen toward the His NE2 base; it fixes the reactant pose, so state it wherever the profile is reported')
ap.add_argument('--orientation-r0-a', type=float, default=2.5, help='Hw2-NE2 restraint distance in A')
ap.add_argument('--short-test', action='store_true', help='allow a run shorter than the production gate (to test that the restraint holds); the structure it writes is REJECTED by run_leg_mapping_fep.py (npt < 200 ps) and must not be used for sampling')
a = ap.parse_args()
if not 0 < a.timestep_fs <= 0.5: raise SystemExit('Flexible-bond diagnostic timestep must be >0 and <=0.5 fs.')
if a.npt_steps%4: raise SystemExit('npt-steps must be divisible by four restraint stages.')
if a.restrain_water and a.state != 'R': raise SystemExit('--restrain-water applies to state R (the nucleophilic water of step 1).')
if a.restrain_orientation and a.state != 'R': raise SystemExit('--restrain-orientation applies to state R (the nucleophilic water of step 1).')
if a.temperature <= 0 or a.seed <= 0: raise SystemExit('Temperature and seed must be positive.')
out = a.out or (a.run_dir / f'eq/{a.state}_seed{a.seed}')
if out.exists(): raise SystemExit(f'Preserving existing output: {out}')
if a.smoke: a.heat_steps, a.npt_steps, a.min_iters = 4, 8, 5
elif not a.short_test and (a.npt_steps*a.timestep_fs < 200000 or a.heat_steps*a.timestep_fs < 10000): raise SystemExit('Refusing: production equilibration needs >= 200 ps NPT and >= 10 ps per heating stage (use --smoke only for plumbing tests).')
solv = a.run_dir / 'solvated' / a.state
pf = app.PDBFile(str(solv / 'short_run/final.pdb')); top = pf.topology; pos0 = np.array(pf.positions.value_in_unit(u.nanometer))
sy = mm.XmlSerializer.deserialize(gzip.decompress((solv / 'system.xml.gz').read_bytes()).decode())
water = {'HOH', 'WAT', 'NA', 'Na+', 'CL', 'Cl-'}
heavy = [x.index for x in top.atoms() if x.residue.name not in water and x.element is not None and x.element.symbol != 'H']
rest = mm.CustomExternalForce('0.5*kr*periodicdistance(x,y,z,x0,y0,z0)^2'); rest.addGlobalParameter('kr', 1000.0)
for p in ('x0', 'y0', 'z0'): rest.addPerParticleParameter(p)
for i in heavy: rest.addParticle(i, pos0[i])
sy.addForce(rest)
wr = reactive_indices() if a.state == 'R' else None   # C1-Ow is reported for every R equilibration, restrained or not
if a.restrain_water:
    _f, _grp = add_water_restraint(sy, wr['C1'], wr['Ow'], r0_nm=a.water_r0_a / 10.0); print(f'water restraint on C1-Ow: zero up to {a.water_r0_a} A, force group {_grp}', flush=True)
if a.restrain_orientation:
    _f, _grp = add_orientation_restraint(sy, wr['Hw2'], wr['NE2'], r0_nm=a.orientation_r0_a / 10.0); print(f'orientation restraint on Hw2-NE2: zero up to {a.orientation_r0_a} A, force group {_grp}', flush=True)
barostat = mm.MonteCarloBarostat(1.0 * u.bar, a.temperature * u.kelvin, 0); barostat.setRandomNumberSeed(a.seed); barostat.setForceGroup(31); bidx = sy.addForce(barostat)
plat = mm.Platform.getPlatformByName(a.platform); props = {'Precision': 'mixed'} if a.platform in ('CUDA', 'OpenCL') else {}
integ = mm.LangevinMiddleIntegrator(50 * u.kelvin, 1 / u.picosecond, a.timestep_fs * u.femtoseconds); integ.setRandomNumberSeed(a.seed)
expected = app.PDBFile(str(solv/'start.pdb'))
validate_start(top, expected.topology, pos0)
out.mkdir(parents=True, exist_ok=False)
sim = app.Simulation(top, sy, integ, plat, props); sim.context.setPositions(pf.positions)
sim.context.setVelocitiesToTemperature(50*u.kelvin, a.seed)
sim.reporters.append(app.CheckpointReporter(str(out/'checkpoint.chk'), 10000))
sim.reporters.append(app.StateDataReporter(str(out/'energies.csv'), 1000, step=True, potentialEnergy=True, kineticEnergy=True, temperature=True, volume=True))
log = {'state': a.state, 'seed': a.seed, 'smoke': a.smoke, 'platform': a.platform, 'stages': [], 'temperature_K': a.temperature, 'timestep_fs': a.timestep_fs, 'system_sha256': sha256(solv/'system.xml.gz'), 'complete': False, 'heat_ps_per_stage': a.heat_steps*a.timestep_fs/1000, 'npt_ps': a.npt_steps*a.timestep_fs/1000, 'water_restraint_A': a.water_r0_a if a.restrain_water else None, 'orientation_restraint_A': a.orientation_r0_a if a.restrain_orientation else None, 'short_test': bool(a.short_test)}; t0 = time.time()
def snap(tag):
    st = sim.context.getState(getEnergy=True, getPositions=True); x = np.array(st.getPositions(asNumpy=True).value_in_unit(u.nanometer)); d = x[heavy] - pos0[heavy]
    if not np.isfinite(x).all() or not np.isfinite(st.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)): raise ValueError('Non-finite equilibration state.')
    bv = st.getPeriodicBoxVectors(); vol = bv[0][0] * bv[1][1] * bv[2][2]; mass = sum(sy.getParticleMass(i).value_in_unit(u.dalton) for i in range(sy.getNumParticles()))
    dens = mass * 1.66054e-3 / (vol.value_in_unit(u.nanometer ** 3))   # Da/nm^3 -> g/cm^3
    _box = [[c.value_in_unit(u.nanometer) for c in v] for v in bv]
    c1ow = None if wr is None else round(10 * min_image_distance(x[wr['C1']], x[wr['Ow']], _box), 2)
    hwne = None if wr is None else round(10 * min_image_distance(x[wr['Hw2']], x[wr['NE2']], _box), 2)
    log['stages'].append({'stage': tag, 'PE_kJ_mol': st.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole), 'unaligned_heavy_displacement_rms_nm': float(np.sqrt((d ** 2).sum(1).mean())), 'density_g_cm3': round(float(dens), 4),
                          'box_nm': round(float(bv[0][0].value_in_unit(u.nanometer)), 4), **({'C1_Ow_A': c1ow, 'Hw2_NE2_A': hwne} if c1ow is not None else {})}); print(json.dumps(log['stages'][-1]), flush=True)
for kr in (1000.0, 100.0, 0.0):
    sim.context.setParameter('kr', kr); sim.minimizeEnergy(tolerance=10 * u.kilojoule_per_mole / u.nanometer, maxIterations=a.min_iters); snap(f'minimise kr={kr:g}')
for T, kr in zip((50, 100, 150, 200, 303.15), (1000, 700, 500, 300, 100)):
    T = T if T != 303.15 else a.temperature; integ.setTemperature(T * u.kelvin); sim.context.setParameter('kr', float(kr)); sim.step(a.heat_steps); snap(f'NVT {T:g} K kr={kr}')
barostat.setFrequency(25)
sim.context.reinitialize(preserveState=True)  # activate NPT only after fixed-volume heating
sim.context.setParameter(mm.MonteCarloBarostat.Temperature(), a.temperature)
for kr in (100.0, 50.0, 10.0, 0.0):
    sim.context.setParameter('kr', kr); sim.step(max(a.npt_steps // 4, 1)); snap(f'NPT kr={kr:g}')
st = sim.context.getState(getPositions=True, enforcePeriodicBox=False)
top.setPeriodicBoxVectors(st.getPeriodicBoxVectors())
with (out / 'equilibrated.pdb').open('w') as h: app.PDBFile.writeFile(top, st.getPositions(), h, keepIds=True)
with (out / 'equilibrated.cif').open('w') as h: app.PDBxFile.writeFile(top, st.getPositions(), h, keepIds=True)
log['complete'] = True
log['geometry_sha256'] = {name:sha256(out/name) for name in ('equilibrated.pdb','equilibrated.cif')}
sim.saveCheckpoint(str(out/'checkpoint.chk'))
log['wall_seconds'] = round(time.time() - t0, 1); log['note'] = 'smoke run: output unusable' if a.smoke else 'check density (~1.0), unaligned displacement, density and energy time series; align coordinates separately for RMSD and PE drift before use'
(out / 'equilibration_summary.json').write_text(json.dumps(log, indent=1)); print('wrote', out)
