#!/usr/bin/env python3
"""No-sampling sanity probe of a leg scaffold: diabatic energies V_1, V_2 and gap (V_2 - V_1) at each endpoint geometry (state-1 geometry, state-2 geometry mapped into scaffold order).
alpha (state shift) and H12 are NOT included, so the absolute gap is not a reaction energy; the check is the SIGN: V_1 < V_2 at the state-1 geometry, V_2 < V_1 at the state-2 geometry.
Geometries are the bounded-relaxation structures (not equilibrated), so values are qualitative. Usage: scaffold_gap_probe.py scaffold.xml S1 S2 geom1.pdb geom2.pdb --map NAME"""
import argparse, gzip, json
from pathlib import Path
import numpy as np, openmm as mm, openmm.app as app, openmm.unit as u
ap = argparse.ArgumentParser()
for x in ('scaffold', 's1', 's2', 'geom1', 'geom2'): ap.add_argument(x)
ap.add_argument('--map', required=True); ap.add_argument('--run-dir', type=Path, default=Path('runs/classical')); ap.add_argument('--out'); a = ap.parse_args()
sc = mm.XmlSerializer.deserialize(Path(a.scaffold).read_text()); N = sc.getNumParticles()
f12 = {int(i): int(j) for i, j in json.load(gzip.open(a.run_dir / 'solvated' / a.map))['pairs']}; perm = np.array([f12[i] for i in range(N)])
ctx = mm.Context(sc, mm.VerletIntegrator(1e-3), mm.Platform.getPlatformByName('CPU'))
def V(state, other, pos):
    for k, v in {f'lambda_{state}': 1.0, f'lambda_{other}': 0.0, f'evb_pme_g_{state}': 1.0, f'evb_pme_g_{other}': 0.0}.items(): ctx.setParameter(k, v)
    ctx.setPositions(pos * u.nanometer); return ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)
res = {}
for lab, geom, second in ((a.s1, a.geom1, False), (a.s2, a.geom2, True)):
    pos = np.array(app.PDBFile(geom).positions.value_in_unit(u.nanometer)); pos = pos[perm] if second else pos
    v1, v2 = V(a.s1, a.s2, pos), V(a.s2, a.s1, pos)
    res[f'at_{lab}_geometry'] = {f'V_{a.s1}': v1, f'V_{a.s2}': v2, f'gap_V{a.s2}_minus_V{a.s1}_kJ_mol': v2 - v1, 'gap_kcal_mol': (v2 - v1) / 4.184}
    print(lab, json.dumps(res[f'at_{lab}_geometry']), flush=True)
g1 = res[f'at_{a.s1}_geometry'][f'gap_V{a.s2}_minus_V{a.s1}_kJ_mol']; g2 = res[f'at_{a.s2}_geometry'][f'gap_V{a.s2}_minus_V{a.s1}_kJ_mol']
res['sign_check_passed'] = bool(g1 > 0 > g2); res['note'] = 'alpha/H12 not included; geometries not equilibrated; qualitative only'
Path(a.out or Path(a.scaffold).with_suffix('.gap_probe.json')).write_text(json.dumps(res, indent=1)); print('sign check (V1<V2 at geom1 and V2<V1 at geom2):', res['sign_check_passed'])
