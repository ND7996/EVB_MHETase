#!/usr/bin/env python3
"""Optimise the active-site QM region of one state (R, I or P) in the frozen MM field of its relaxed classical structure.
Two stages: 1 = B3LYP/3-21G (loose criteria), 2 = B3LYP/6-31G(d) (GAU criteria), both with density fitting and electrostatic embedding (Gaussian-blurred charges).
The three cut side-chain atoms and their hydrogen link atoms are frozen. The MM environment is frozen at its classical relaxed positions.
Usage: python qm/qmmm_opt.py --state I --run-dir runs/classical --out qm/results/I [--stages 1 2]"""
import argparse, json, os, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import qmmm_region, qmmm_engine
import geometric.engine, geometric.molecule, geometric.optimize
from pyscf.data.nist import BOHR

ap = argparse.ArgumentParser(); ap.add_argument('--state', choices=list('RIP'), required=True); ap.add_argument('--run-dir', type=Path, default=Path('runs/classical')); ap.add_argument('--out', type=Path, required=True)
ap.add_argument('--stages', type=int, nargs='+', default=[1, 2]); ap.add_argument('--maxiter1', type=int, default=60); ap.add_argument('--maxiter2', type=int, default=25); ap.add_argument('--charge', type=int, default=-2)
a = ap.parse_args()
d = qmmm_region.build(a.state, a.run_dir)
a.out.mkdir(parents=True, exist_ok=True)
names = [f'{r}{i}:{n}' for r, i, n in d['qm_names']] + [f'link{l["residue"]}' for l in d['links']]
qm_pos = {idx: k for k, idx in enumerate(d['qm_indices'])}
frozen = [qm_pos[l['qm_atom']] + 1 for l in d['links']] + [len(d['qm_indices']) + k + 1 for k in range(len(d['links']))]
(a.out / 'region.json').write_text(json.dumps({'state': a.state, 'atoms': names, 'elems': d['elems'], 'start_xyz': d['qm_xyz'].tolist(), 'frozen_1based': frozen, 'charge': a.charge, 'n_mm_charges': len(d['mm_idx']),
                                               'mm_cutoff_A': d['cutoff']}, indent=1))
(a.out / 'constraints.txt').write_text('$freeze\nxyz ' + ','.join(map(str, frozen)) + '\n')
xyz = d['qm_xyz'].copy()
summary = {'state': a.state, 'charge': a.charge, 'stages': []}
CONF = {1: dict(basis='3-21g', conv='GAU_LOOSE', maxiter=a.maxiter1), 2: dict(basis='6-31g*', conv='GAU', maxiter=a.maxiter2)}
prev = a.out / 'stage1_final.xyz'
for st in a.stages:
    cfg = CONF[st]
    if st == 2 and 1 not in a.stages and prev.exists():
        xyz = np.array([[float(x) for x in l.split()[1:4]] for l in prev.read_text().splitlines()[2:]])
    eng = qmmm_engine.Engine(d, basis=cfg['basis'], charge=a.charge, grid_level=1 if st == 1 else 2, conv_tol=1e-6 if st == 1 else 1e-7)
    mol = geometric.molecule.Molecule(); mol.elem = list(d['elems']); mol.xyzs = [xyz.copy()]
    class GEng(geometric.engine.Engine):
        def __init__(self, m): super().__init__(m); self.cyc = 0; self.t0 = time.time()
        def calc_new(self, coords, dirname):
            self.cyc += 1; x = np.asarray(coords).reshape(-1, 3) * BOHR
            e, g, info = eng.energy_grad(x)
            print(f'[stage {st}] cycle {self.cyc}: E={e:.8f} Eh  max|g|={np.abs(g).max():.5f}  rms|g|={np.sqrt((g**2).mean()):.5f}  ({time.time()-self.t0:.0f} s)', flush=True)
            (a.out / f'stage{st}_last.xyz').write_text(f'{len(x)}\ncycle {self.cyc} E={e:.8f}\n' + ''.join(f'{el} {v[0]:.6f} {v[1]:.6f} {v[2]:.6f}\n' for el, v in zip(d['elems'], x)))
            return {'energy': e, 'gradient': g.ravel()}
    ge = GEng(mol); t0 = time.time(); converged = True
    try:
        geometric.optimize.run_optimizer(customengine=ge, input=str(a.out / f'stage{st}'), constraints=str(a.out / 'constraints.txt'), convergence_set=cfg['conv'], maxiter=cfg['maxiter'], coordsys='tric', qdata=False)
    except Exception as ex:
        converged = False; print('optimiser stopped:', type(ex).__name__, ex, flush=True)
    last = a.out / f'stage{st}_last.xyz'
    xyz = np.array([[float(x) for x in l.split()[1:4]] for l in last.read_text().splitlines()[2:]])
    (a.out / f'stage{st}_final.xyz').write_text(f'{len(xyz)}\nstate {a.state} stage {st} {cfg["basis"]} converged={converged}\n' + ''.join(f'{el} {v[0]:.6f} {v[1]:.6f} {v[2]:.6f}\n' for el, v in zip(d['elems'], xyz)))
    summary['stages'].append({'stage': st, 'basis': cfg['basis'], 'criteria': cfg['conv'], 'converged': converged, 'cycles': ge.cyc, 'wall_s': round(time.time() - t0)})
    (a.out / 'summary.json').write_text(json.dumps(summary, indent=1))
print('done', json.dumps(summary))
