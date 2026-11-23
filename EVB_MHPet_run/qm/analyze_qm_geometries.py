#!/usr/bin/env python3
"""Key active-site geometry of the classical start and the QM-optimised structure, against Pinto et al. 2021 (Fig. 8 / SI Fig. S26).
Usage: python qm/analyze_qm_geometries.py --run-dir runs/classical --results qm/results [--stage 2]"""
import argparse, json
from pathlib import Path
import numpy as np
import openmm.app as app
ap = argparse.ArgumentParser(); ap.add_argument('--run-dir', type=Path, default=Path('runs/classical')); ap.add_argument('--results', type=Path, default=Path('qm/results')); ap.add_argument('--stage', type=int, default=2)
a = ap.parse_args()
def read_xyz(f): return np.array([[float(x) for x in l.split()[1:4]] for l in Path(f).read_text().splitlines()[2:]])
def angle(p, q, r): u, v = p - q, r - q; return float(np.degrees(np.arccos(u @ v / np.linalg.norm(u) / np.linalg.norm(v))))
out = {}
for S in 'RIP':
    rj = a.results / S / 'region.json'
    if not rj.exists(): continue
    reg = json.loads(rj.read_text()); el = reg['elems']; names = reg['atoms']; start = np.array(reg['start_xyz'])
    f = a.results / S / f'stage{a.stage}_final.xyz'
    if not f.exists(): f = a.results / S / f'stage{a.stage}_last.xyz'
    if not f.exists(): continue
    opt = read_xyz(f)
    pdb = app.PDBFile(str(a.run_dir / 'solvated' / S / 'short_run/final.pdb'))
    mmpos = {(r.id, at.name): np.array(pdb.positions[at.index].value_in_unit(app.element.angstrom if False else __import__('openmm.unit', fromlist=['x']).angstrom)) for r in pdb.topology.residues() if r.chain.id == '1' and r.id in ('90', '184') for at in r.atoms()}
    nm = {n: i for i, n in enumerate(names)}
    heavy = [i for i, e in enumerate(el) if e != 'H']
    def nbrs(X, i, cut=1.75): return [j for j in range(len(el)) if j != i and np.linalg.norm(X[i] - X[j]) < cut and not names[j].startswith('link')]
    cb = [i for i, n in enumerate(names) if n.split(':')[0].startswith(('STM183', 'STP183', 'SER183')) and n.split(':')[1] in ('CB', 'C5')][0]
    og = [j for j in nbrs(start, cb) if el[j] == 'O'][0]
    row = {}
    for label, X in (('classical_start', start), ('QM_optimised', opt)):
        r = {}
        if S in 'RI':
            acyl = [j for j in nbrs(X, og, 1.9) if el[j] == 'C' and j != cb][0]
            r['C-O(Ser) [A]'] = float(np.linalg.norm(X[acyl] - X[og]))
            os_ = [j for j in nbrs(X, acyl, 1.9) if el[j] == 'O' and j != og]
            if S == 'R':
                ow = [i for i, n in enumerate(names) if n == 'HOH562:O'][0]
                r['C...Owater [A] (Pinto AEI 3.25+-0.18)'] = float(np.linalg.norm(X[acyl] - X[ow]))
                hw = [i for i, n in enumerate(names) if n.startswith('HOH562:H')]
                ne2 = [i for i, n in enumerate(names) if n.endswith(':NE2')][0]
                r['Hwater...NE2 [A] (1.96+-0.17)'] = float(min(np.linalg.norm(X[h] - X[ne2]) for h in hw))
                r['C=O [A]'] = float(np.linalg.norm(X[acyl] - X[os_[0]]))
            else:
                hyd = [j for j in os_ if any(el[k] == 'H' and np.linalg.norm(X[k] - X[j]) < 1.2 for k in range(len(el)))]
                oxy = [j for j in os_ if j not in hyd]
                if hyd and oxy:
                    r['new C-O [A] (Pinto 1.47+-0.04; ONIOM 1.47)'] = float(np.linalg.norm(X[acyl] - X[hyd[0]]))
                    r['C-O(Ser) [A] (1.54+-0.07; ONIOM 1.48)'] = r.pop('C-O(Ser) [A]')
                    r['C-O(oxyanion) [A] (1.31+-0.03; ONIOM 1.33)'] = float(np.linalg.norm(X[acyl] - X[oxy[0]]))
                    r['angles O(new)-C-O(oxy) / O(new)-C-O(Ser) / O(Ser)-C-O(oxy) [deg] (Pinto 113/106/112)'] = [angle(X[hyd[0]], X[acyl], X[oxy[0]]), angle(X[hyd[0]], X[acyl], X[og]), angle(X[og], X[acyl], X[oxy[0]])]
                    for lab, key in (('Gly90 H...O(oxy) [A] (2.11+-0.22)', ('90', 'H')), ('Glu184 H...O(oxy) [A] (1.77+-0.14)', ('184', 'H'))):
                        r[lab] = float(np.linalg.norm(mmpos[key] - X[oxy[0]]))
                    hd2 = [i for i, n in enumerate(names) if n.endswith('450:HD2') or n == 'ASP450:HD2']
                    nd1 = [i for i, n in enumerate(names) if n.endswith(':ND1')]
                    if hd2 and nd1: r['His ND1...H(Asp) [A] (1.89+-0.18)'] = float(np.linalg.norm(X[hd2[0]] - X[nd1[0]]))
        row[label] = r
    out[S] = {'file': str(f), 'geometry': row}
(a.results / 'geometry_comparison.json').write_text(json.dumps(out, indent=1))
for S, v in out.items():
    print('==', S, v['file'])
    for k in v['geometry']['classical_start']:
        c, q = v['geometry']['classical_start'][k], v['geometry']['QM_optimised'].get(k)
        fmt = lambda x: ' / '.join(f'{y:.0f}' for y in x) if isinstance(x, list) else f'{x:.2f}'
        print(f'  {k:<85} classical {fmt(c):>14}   QM {fmt(q) if q is not None else "-":>14}')
