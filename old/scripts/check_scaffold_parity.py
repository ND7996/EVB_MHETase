#!/usr/bin/env python3
"""Parity check for a leg scaffold: with the mapping parameters set to a pure state (lambda_state=1, other 0) the scaffold energy must equal that state's
original System energy at the same geometry, except for the intentionally replaced reactive terms (Morse vs harmonic, soft-pair vs LJ/Coulomb on the 3 reactive pairs).
A large difference would mean bonded/lab/nonbonded terms were dropped or duplicated. Usage: check_scaffold_parity.py leg_scaffold.xml STATE1 STATE2 geom1.pdb geom2.pdb [--run-dir runs/classical]"""
import argparse, gzip, json, sys
from pathlib import Path
import numpy as np, openmm as mm, openmm.app as app, openmm.unit as u
ap = argparse.ArgumentParser(); ap.add_argument('scaffold', type=Path); ap.add_argument('s1'); ap.add_argument('s2'); ap.add_argument('geom1', type=Path); ap.add_argument('geom2', type=Path)
ap.add_argument('--run-dir', type=Path, default=Path('runs/classical')); ap.add_argument('--map', required=True, help='index map file (solvated/<name>.json.gz) from state1 indices to state2 indices (R_to_I_indices.json.gz or I_to_P_indices.json.gz)'); ap.add_argument('--out', type=Path); a = ap.parse_args()
sc = mm.XmlSerializer.deserialize(a.scaffold.read_text())
gp = sorted({f.getGlobalParameterName(i) for f in sc.getForces() if hasattr(f, 'getNumGlobalParameters') for i in range(f.getNumGlobalParameters())})
print('scaffold global parameters:', gp, flush=True)
plat = mm.Platform.getPlatformByName('CPU')
def evaluate(system, pos, params=None):
    ctx = mm.Context(system, mm.VerletIntegrator(1e-3), plat)
    for k, v in (params or {}).items(): ctx.setParameter(k, v)
    ctx.setPositions(pos); s = ctx.getState(getEnergy=True, getForces=True)
    return s.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole), s.getForces(asNumpy=True).value_in_unit(u.kilojoule_per_mole / u.nanometer)
rep = {'scaffold': str(a.scaffold), 'global_parameters': gp, 'cases': []}
f12 = {int(i): int(j) for i, j in json.load(gzip.open(a.run_dir / 'solvated' / a.map))['pairs']}
N = sc.getNumParticles(); perm = np.array([f12[i] for i in range(N)])        # scaffold particle i (state-1 order) == state-2 particle perm[i]
for state, other, geom, second in ((a.s1, a.s2, a.geom1, False), (a.s2, a.s1, a.geom2, True)):
    pos = np.array(app.PDBFile(str(geom)).positions.value_in_unit(u.nanometer))
    system = mm.XmlSerializer.deserialize(gzip.decompress((a.run_dir / 'solvated' / state / 'system.xml.gz').read_bytes()).decode())
    pm = {f'lambda_{state}': 1.0, f'lambda_{other}': 0.0, f'evb_pme_g_{state}': 1.0, f'evb_pme_g_{other}': 0.0}   # periodic PME: g_state = sqrt(lambda_state)
    pos_sc = pos[perm] if second else pos                                     # the scaffold is indexed in state-1 order
    es, fs = evaluate(sc, pos_sc * u.nanometer, pm); e0, f0 = evaluate(system, pos * u.nanometer)
    f_sys_in_sc_order = f0[perm] if second else f0
    dF = np.linalg.norm(fs - f_sys_in_sc_order, axis=1)
    c = {'state': state, 'geometry': str(geom), 'E_scaffold': es, 'E_state_System': e0, 'dE_kJ_mol': es - e0, 'rel_dE': abs(es - e0) / abs(e0), 'max_abs_dF_kJ_mol_nm': float(dF.max()),
         'atoms_with_dF>10': int((dF > 10).sum()), 'top_dF_atoms': [int(i) for i in np.argsort(-dF)[:6]], 'rms_F_state': float(np.sqrt((np.linalg.norm(f0, axis=1) ** 2).mean()))}
    rep['cases'].append(c); print(json.dumps(c), flush=True)
(a.out or a.scaffold.with_suffix('.parity.json')).write_text(json.dumps(rep, indent=1))
