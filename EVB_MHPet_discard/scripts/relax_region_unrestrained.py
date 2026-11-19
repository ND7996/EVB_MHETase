#!/usr/bin/env python3
"""Unrestrained local minimisation of ONE state's reacting region: atoms within --free-nm (default 0.8) of the unit's acyl carbon are free, everything else is held by a stiff restraint (k=1e4 kJ/mol/nm^2).
Purpose: separate what the FORCE FIELD itself prefers for the unit geometry from what the heavy-atom restraints of the bounded relaxation (k=1000) preserved from the starting snapshot.
Writes <out>/region_relaxed.pdb and geometry numbers (acyl-carbon bond lengths and O-C-O angles). Usage: relax_region_unrestrained.py --state I --platform CPU --iters 1500"""
import argparse, gzip, json
from pathlib import Path
import numpy as np, openmm as mm, openmm.app as app, openmm.unit as u
from scipy.spatial import cKDTree
P = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser(); ap.add_argument('--state', choices=['R', 'I', 'P'], default='I'); ap.add_argument('--platform', default='CPU'); ap.add_argument('--iters', type=int, default=1500)
ap.add_argument('--free-nm', type=float, default=0.8); ap.add_argument('--run-dir', type=Path, default=P / 'runs/classical'); ap.add_argument('--out', type=Path); a = ap.parse_args()
sd = a.run_dir / 'solvated' / a.state; pf = app.PDBFile(str(sd / 'short_run/final.pdb')); top = pf.topology; pos = np.array(pf.positions.value_in_unit(u.nanometer))
sy = mm.XmlSerializer.deserialize(gzip.decompress((sd / 'system.xml.gz').read_bytes()).decode()); atoms = list(top.atoms())
cname = {'R': 'C13', 'I': 'C6', 'P': 'C6'}   # acyl carbon label in the lab libraries (STP/STM/TPA); checked below
if a.state!='I':raise SystemExit('This diagnostic is currently supported for I only; R/P atom labels require a separate validated mapping.')
if a.iters<=0 or a.free_nm<=0:raise SystemExit('Positive iterations and radius required.')
out = a.out or (a.run_dir / f'region_relaxed_{a.state}')
if out.exists():raise SystemExit(f'Preserving existing output {out}')
acyl=[x.index for x in atoms if x.residue.id=='183' and x.residue.name=='STM' and x.name=='C6']
if len(acyl)!=1:raise ValueError('Intermediate acyl-carbon identity is ambiguous.')
c=acyl[0]
box = np.array([top.getPeriodicBoxVectors()[i][i].value_in_unit(u.nanometer) for i in range(3)]); tree = cKDTree(pos % box, boxsize=box); free = set(tree.query_ball_point(pos[c] % box, a.free_nm))
rest = mm.CustomExternalForce('0.5*kr*periodicdistance(x,y,z,x0,y0,z0)^2'); rest.addGlobalParameter('kr', 1e4)
for p_ in ('x0', 'y0', 'z0'): rest.addPerParticleParameter(p_)
for i in range(len(pos)):
    if i not in free: rest.addParticle(i, pos[i])
sy.addForce(rest); sim = app.Simulation(top, sy, mm.VerletIntegrator(1e-3), mm.Platform.getPlatformByName(a.platform)); sim.context.setPositions(pf.positions)
e0 = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(u.kilojoule_per_mole); sim.minimizeEnergy(tolerance=2.0 * u.kilojoule_per_mole / u.nanometer, maxIterations=a.iters)
st = sim.context.getState(getEnergy=True, getPositions=True, getForces=True); x = np.array(st.getPositions(asNumpy=True).value_in_unit(u.nanometer)); F = np.linalg.norm(st.getForces(asNumpy=True).value_in_unit(u.kilojoule_per_mole / u.nanometer), axis=1)
nm = {(x_.residue.id, x_.name): x_.index for x_ in atoms if x_.residue.id == '183'}
d = lambda p_, q: round(float(np.linalg.norm(x[nm[('183', p_)]] - x[nm[('183', q)]]) * 10), 3)
ang = lambda p_, q, r: round(float(np.degrees(np.arccos(np.dot(x[nm[('183', p_)]] - x[nm[('183', q)]], x[nm[('183', r)]] - x[nm[('183', q)]]) / np.linalg.norm(x[nm[('183', p_)]] - x[nm[('183', q)]]) / np.linalg.norm(x[nm[('183', r)]] - x[nm[('183', q)]])))), 1)
geo = {'C6-O3 (new hydroxyl) A': d('C6', 'O3'), 'C6-O4 (Ser ester) A': d('C6', 'O4'), 'C6-O5 (oxyanion) A': d('C6', 'O5'), 'O3-C6-O4 deg': ang('O3', 'C6', 'O4'), 'O3-C6-O5 deg': ang('O3', 'C6', 'O5'), 'O4-C6-O5 deg': ang('O4', 'C6', 'O5')} if a.state == 'I' else {}
if not np.isfinite(x).all() or not np.isfinite(F).all():raise ValueError('Non-finite minimization output.')
out.mkdir(parents=True, exist_ok=False)
with (out / 'region_relaxed.pdb').open('w') as h: app.PDBFile.writeFile(top, st.getPositions(), h, keepIds=True)
rep = {'state': a.state, 'free_atoms': len(free), 'iterations_limit': a.iters, 'E_before': e0, 'E_after': st.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole), 'max_force_free_atoms_kj_mol_nm': float(max(F[list(free)])), 'geometry': geo}
(out / 'region_relaxed_summary.json').write_text(json.dumps(rep, indent=1)); print(json.dumps(rep, indent=1))
