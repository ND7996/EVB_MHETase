#!/usr/bin/env python3
"""Pick one structure for the reactant (RS), transition-state (TS) and product (PS) points of a free-energy profile.

The profile x axis is the EVB energy gap (E2 - E1, kcal/mol) shifted so that the TS bin is 0. Every trajectory frame has the gap of the
sample taken at the same step, so a frame belongs to a profile point when its gap lies in that point's gap bin. For each of RS, TS and PS
the frame closest to the centre of the bin is taken, and the active site (the substrate residue, the catalytic residues and every residue
within --shell A of the reactive atoms, the reacting water, no other water) is written as a PDB, unwrapped around NE2 so that residues are not
split by the periodic box. Needs only numpy (reads records.pkl with the restricted reader of check_windows.py and trajectory.dcd with the reader of diagnose_flip.py).

Steps (from EVB_MHPet_run, after fit_alpha_h12_grid.py, which writes <out>_profile.csv):
  python scripts/fit_alpha_h12_grid.py --leg 1 runs/classical/leg1_R_I_fep/replica1 --out plots/leg1_orient_grid
  python scripts/pick_structures.py runs/classical/leg1_R_I_fep/replica1 --profile plots/leg1_orient_grid_profile.csv --out plots/structures_leg1
  python scripts/plot_profile_structures.py --profile plots/leg1_orient_grid_profile.csv --structures plots/structures_leg1 --out plots/leg1_orient_structures.png
Step 2: the same with --leg 2 and runs/classical/leg2_I_P_fep/replica1 (the leg is guessed from the folder name).

Atoms: the labels C1, O1, Ow, Hw2, NE2, ND1, HD1, OD2 are looked up by (residue, name) in the dry reactant PDB classical/inputs/coordinates/mhetase_P3_reactant_endpoint.pdb,
as diagnose_flip.py and evb_leg_common.py do (the solvated files name the substrate atoms differently). Step 1 uses those indices as they are (state R);
step 2 maps them to state I with runs/classical/solvated/R_to_I_indices.json.gz.
Defaults: the topology is runs/classical/eq/R_rep<N>/equilibrated.pdb (step 1) or eq/I_rep<N>/equilibrated.pdb (step 2), the start of replica N; the trajectory has the atom order of that file.
RS = the first point of the profile (reactant minimum), TS = the highest point, PS = the last point; override with --rs-x/--ts-x/--ps-x (plotted x values).
"""
import argparse, csv, gzip, json, mmap, re, struct, sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_windows import load            # (lambda per window, gap per sample per window in kcal/mol), numpy only
from diagnose_flip import read_dcd

WATER = {'HOH', 'WAT', 'TIP3', 'SOL', 'T3P', 'SPC', 'TP3'}
# R-state labels: (residue number, atom name) in the dry reactant PDB (the same names as evb_leg_common.py)
LABELS = {'C1': (183, 'C1'), 'O1': (183, 'O1'), 'Ow': (562, 'O'), 'Hw2': (562, 'H2'), 'NE2': (486, 'NE2'), 'ND1': (486, 'ND1'), 'HD1': (486, 'HD1'), 'OD2': (450, 'OD2')}
CORE = list(LABELS)
PAIRS = {1: [('C1', 'Ow'), ('Ow', 'Hw2'), ('Hw2', 'NE2'), ('ND1', 'HD1'), ('HD1', 'OD2')], 2: [('C1', 'O1'), ('O1', 'Hw2'), ('Hw2', 'NE2'), ('C1', 'Ow'), ('ND1', 'HD1'), ('HD1', 'OD2')]}
HIGHLIGHT = {1: [('C1', 'Ow'), ('Hw2', 'NE2')], 2: [('C1', 'O1'), ('O1', 'Hw2'), ('Hw2', 'NE2')]}


def read_pdb(path):
    """Atoms of a PDB in file order: lists of name, resname, chain, resid, element and the residue index of each atom."""
    at = []; res_of = []; keys = []
    for ln in Path(path).read_text().splitlines():
        if not ln.startswith(('ATOM', 'HETATM')): continue
        name = ln[12:16].strip(); rn = ln[17:21].strip(); ch = ln[21].strip()
        try: rid = int(ln[22:26])
        except ValueError: rid = 0
        el = ln[76:78].strip() if len(ln) >= 78 else ''
        if not el:
            n = re.sub(r'^[0-9]+', '', name); el = 'H' if n.startswith('H') else (n[:1] if n else 'C')
        key = (ch, rid, rn)
        if not keys or keys[-1] != key: keys.append(key)
        res_of.append(len(keys) - 1); at.append((name, rn, ch, rid, el.capitalize()))
    return at, np.array(res_of), keys


def read_dcd_frames(path, wanted):
    """Full coordinates (A) and cell of the frames in `wanted` only (the DCD of a solvated system is too big to hold whole)."""
    f = open(path, 'rb'); buf = mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ); pos = 0
    def rec():
        nonlocal pos
        n = struct.unpack_from('<i', buf, pos)[0]; data = buf[pos + 4: pos + 4 + n]; pos += 8 + n; return data
    h = rec(); has_cell = struct.unpack_from('<20i', h, 4)[10] == 1
    rec(); natoms = struct.unpack('<i', rec())[0]; out = {}; i = 0; wanted = set(wanted)
    while pos < len(buf) and len(out) < len(wanted):
        cell = None
        if has_cell: c = np.frombuffer(rec(), '<f8'); cell = np.array([c[0], c[2], c[5]])
        cols = [np.frombuffer(rec(), '<f4') for _ in range(3)]
        if i in wanted: out[i] = (np.stack(cols, 1).astype(float), cell)
        i += 1
    buf.close(); f.close()
    return out, natoms


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('replica_dir', type=Path)
    ap.add_argument('--profile', type=Path, required=True, help='<out>_profile.csv written by fit_alpha_h12_grid.py')
    ap.add_argument('--out', type=Path, required=True, help='output folder (RS.pdb, TS.pdb, PS.pdb, structures.json)')
    ap.add_argument('--topology', type=Path, default=None)
    ap.add_argument('--leg', type=int, choices=[1, 2], default=None, help='1 = R->I (step 1), 2 = I->P (step 2); default: guessed from the replica folder path')
    ap.add_argument('--index-pdb', type=Path, default=Path(__file__).resolve().parents[1] / 'classical/inputs/coordinates/mhetase_P3_reactant_endpoint.pdb', help='dry reactant PDB with the atom labels C1, O1, ...')
    ap.add_argument('--r2i', type=Path, default=Path(__file__).resolve().parents[1] / 'runs/classical/solvated/R_to_I_indices.json.gz', help='R -> I atom index map (step 2 only)')
    ap.add_argument('--replica-name', default=None, help='replica column of the profile CSV (default: name of the replica folder)')
    ap.add_argument('--rs-x', type=float, default=None); ap.add_argument('--ts-x', type=float, default=None); ap.add_argument('--ps-x', type=float, default=None)
    ap.add_argument('--rank', type=int, nargs=3, default=[0, 0, 0], metavar=('RS', 'TS', 'PS'), help='take the n-th best candidate instead of the best (0 = best)')
    ap.add_argument('--shell', type=float, default=4.5, help='residues with an atom this close (A) to a reactive atom are drawn')
    ap.add_argument('--gap-sign', type=float, choices=[-1, 1], default=-1, help='profile gap = gap-sign x (E2 - E1 of the samples). The fit/analysis uses E1 - E2 (reactant side negative), so -1 (default)')
    ap.add_argument('--bin-halfwidth', type=float, default=None, help='kcal/mol; default half the spacing of the profile points')
    a = ap.parse_args()
    d = a.replica_dir
    # ---- profile points ----
    name = a.replica_name or d.name
    rows = [r for r in csv.DictReader(open(a.profile)) if r['replica'] == name]
    if not rows: sys.exit(f"no rows for replica '{name}' in {a.profile} (replicas there: {sorted({r['replica'] for r in csv.DictReader(open(a.profile))})})")
    gc = np.array([float(r['gap_center_kcal_mol']) for r in rows]); xp = np.array([float(r['x_plot']) for r in rows]); yp = np.array([float(r['y_plot_kcal_mol']) for r in rows])
    hw = a.bin_halfwidth or float(np.median(np.abs(np.diff(gc)))) / 2
    tgt = a.gap_sign * gc   # the same gap points in the sign of the sample gaps E2 - E1
    def point(x, default_i):
        i = default_i if x is None else int(np.argmin(abs(xp - x))); return i
    sel = {'RS': point(a.rs_x, 0), 'TS': point(a.ts_x, int(np.argmax(yp))), 'PS': point(a.ps_x, len(xp) - 1)}
    print(f'profile {name}: {len(xp)} points, gap spacing about {2 * hw:.1f} kcal/mol, bin half-width {hw:.1f}')
    for k, i in sel.items(): print(f'  {k}: x = {xp[i]:.1f}, free energy {yp[i]:.2f} kcal/mol, profile gap {gc[i]:.1f} = sample gap E2-E1 of {tgt[i]:.1f}')

    # ---- gap of every frame ----
    lam, gaps = load(d)
    sm = {}
    for js in sorted(d.glob('*.json')):
        try: j = json.loads(js.read_text())
        except Exception: continue
        if 'windows' in j and 'prod_steps' in j: sm = j; break
    if not sm: sys.exit('could not read equil_steps/prod_steps from the replica summary JSON')
    equil, prod = int(sm['equil_steps']), int(sm['prod_steps']); spw = equil + prod
    n = len(gaps[0]); interval = prod / n
    print(f'{len(lam)} windows, {equil}+{prod} steps each, {n} samples per window every {interval:g} steps')

    leg = a.leg or (2 if 'leg2' in str(d.resolve()) else 1); state = 'R' if leg == 1 else 'I'
    print(f'leg {leg} (state {state} atom order)')
    top = a.topology or (d.resolve().parents[1] / 'eq' / (f'{state}_rep' + re.sub(r'\D', '', d.name)) / 'equilibrated.pdb')
    if not Path(top).exists(): sys.exit(f'topology {top} not found; pass --topology <equilibrated.pdb of this replica>')
    atoms, res_of, keys = read_pdb(top)
    # reactive atoms: labels from the dry R PDB, then to the state of this leg
    dry, _, _ = read_pdb(a.index_pdb); first = {}
    for i, (nm, rn, ch, rid, el) in enumerate(dry):
        if ch in ('1', ''): first.setdefault((rid, nm), i)
    for i, (nm, rn, ch, rid, el) in enumerate(dry): first.setdefault((rid, nm), i)
    core = {}
    r2i = dict(map(tuple, json.load(gzip.open(a.r2i))['pairs'])) if leg == 2 else None
    for k in CORE:
        if LABELS[k] not in first: sys.exit(f'atom {k} {LABELS[k]} not in {a.index_pdb}; edit LABELS at the top of this script')
        core[k] = first[LABELS[k]] if leg == 1 else int(r2i[first[LABELS[k]]])
    print('reactive atoms (index in the trajectory: name in the solvated file): ' + ', '.join(f'{k} {v}: {atoms[v][3]}/{atoms[v][0]}' for k, v in core.items()))
    need = sorted(set(core.values())); pos = {v: i for i, v in enumerate(need)}
    xyz, cells, natoms = read_dcd(d / 'trajectory.dcd', need)
    if natoms != len(atoms): sys.exit(f'the DCD has {natoms} atoms but {top} has {len(atoms)}: wrong topology')
    nfr = len(xyz); step = (np.arange(nfr) + 1) * 1000
    win = (step - 1) // spw; local = step - win * spw
    m = np.rint((local - equil) / interval).astype(int) - 1
    ok = (win < len(lam)) & (m >= 0) & (m < n)
    fgap = np.full(nfr, np.nan)
    for f in np.where(ok)[0]: fgap[f] = gaps[win[f]][m[f]]
    print(f'{nfr} frames, {int(ok.sum())} fall in a production part of a window; frame gaps {np.nanmin(fgap):.0f} .. {np.nanmax(fgap):.0f} kcal/mol')

    def dist(f, p, q):
        v = xyz[f, pos[core[p]]] - xyz[f, pos[core[q]]]
        if cells is not None: v = v - cells[f] * np.round(v / cells[f])
        d = np.linalg.norm(v, axis=-1)
        return float(d) if np.ndim(d) == 0 else d
    # ---- candidates ----
    chosen = {}
    for k, i in sel.items():
        diff = np.abs(fgap - tgt[i]); cand = np.where(np.isfinite(diff) & (diff <= hw))[0]
        if len(cand) == 0:
            print(f'WARN {k}: no frame has a gap within {hw:.1f} of {tgt[i]:.1f}; taking the nearest frames instead (the trajectory holds only one frame per 1000 steps)')
            cand = np.argsort(np.where(np.isfinite(diff), diff, 1e9))[:5]
        cand = cand[np.argsort(diff[cand])]
        print(f'\n{k}: {len(cand)} frames in the bin; best candidates   frame  lambda    gap   ' + '  '.join(f'{p}-{q}' for p, q in HIGHLIGHT[leg]))
        for r, f in enumerate(cand[:5]): print(f'   rank {r}:                       {f:5d}  {lam[win[f]]:.4f}  {fgap[f]:6.1f}  ' + '  '.join(f'{dist(f, p, q):{len(p) + len(q) + 1}.2f}' for p, q in HIGHLIGHT[leg]))
        allf = np.where(np.isfinite(diff) & (diff <= hw))[0]
        if len(allf) > 1: print('   all %d frames of the bin, mean +- SD (A): ' % len(allf) + '   '.join(f'{p}-{q} {dist(allf, p, q).mean():.2f} +- {dist(allf, p, q).std():.2f}' for p, q in PAIRS[leg]))
        rk = a.rank[['RS', 'TS', 'PS'].index(k)]; chosen[k] = int(cand[min(rk, len(cand) - 1)])

    if lam[win[chosen['RS']]] < lam[win[chosen['PS']]]:
        print('\nWARN: the RS frame comes from a lower lambda than the PS frame. Lambda = 1 is the first state of the leg, so RS should have the larger lambda. The gap sign is probably wrong: try --gap-sign 1.')
    # ---- full frames, residue selection (on RS), PDBs ----
    full, _ = read_dcd_frames(d / 'trajectory.dcd', list(chosen.values()))
    x0, c0 = full[chosen['RS']]
    cn = np.array(list(core.values()))
    def mi(x, ref, cell): return x - cell * np.round((x - ref) / cell)
    near = np.zeros(len(atoms), bool)
    for ci in cn:
        dv = x0 - x0[ci]; dv -= c0 * np.round(dv / c0); near |= np.linalg.norm(dv, axis=1) <= a.shell
    resname = [k[2] for k in keys]
    keep_res = set(res_of[np.where(near)[0]].tolist()) | {res_of[core[k]] for k in CORE}
    keep_res = {r for r in keep_res if (keys[r][2] not in WATER) or r in {res_of[core[k]] for k in CORE}}
    keep_res = {r for r in keep_res if not (len(np.where(res_of == r)[0]) <= 1)}   # drop single-atom ions
    idx = np.where(np.isin(res_of, list(keep_res)))[0]
    print(f'\ndrawn: {len(keep_res)} residues, {len(idx)} atoms: ' + ' '.join(f'{keys[r][2]}{keys[r][1]}' for r in sorted(keep_res)))
    a.out.mkdir(parents=True, exist_ok=True)
    pos_in_file = {int(i): j for j, i in enumerate(idx)}
    meta = {'replica': name, 'leg': leg, 'bin_halfwidth_kcal_mol': hw, 'core_atoms': {k: pos_in_file[int(v)] for k, v in core.items()}, 'highlight_pairs': [list(x) for x in HIGHLIGHT[leg]], 'structures': {}}
    for k, f in chosen.items():
        x, cell = full[f]; c = x[core['NE2']]
        xs = mi(x[idx], c, cell)
        lines = []
        for j, (i, p) in enumerate(zip(idx, xs)):
            nm, rn, ch, rid, el = atoms[i]
            lines.append('ATOM  %5d %-4s %-3s %1s%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s' % (j + 1, nm if len(nm) > 3 else ' ' + nm, rn[:3], ch or 'A', rid % 10000, p[0], p[1], p[2], el.upper()))
        (a.out / f'{k}.pdb').write_text('\n'.join(lines) + '\nEND\n')
        dd = {f'{p}-{q}': round(dist(f, p, q), 3) for p, q in PAIRS[leg]}
        meta['structures'][k] = {'frame': int(f), 'window': int(win[f]), 'lambda': float(lam[win[f]]), 'gap_kcal_mol': float(fgap[f]), 'profile_x': float(xp[sel[k]]), 'profile_y': float(yp[sel[k]]),
                                 'profile_gap_center': float(gc[sel[k]]), 'sample_gap_E2_minus_E1': float(tgt[sel[k]]), 'distances_A': dd, 'pdb': f'{k}.pdb'}
    (a.out / 'structures.json').write_text(json.dumps(meta, indent=1))
    print('\nwrote', ', '.join(str(a.out / f'{k}.pdb') for k in chosen), 'and', a.out / 'structures.json')
    for k, v in meta['structures'].items(): print(f"  {k}: frame {v['frame']} (lambda {v['lambda']:.4f}), gap {v['gap_kcal_mol']:.1f}, " + ', '.join(f'{p} {q:.2f}' for p, q in v['distances_A'].items() if tuple(p.split('-')) in HIGHLIGHT[leg]))


if __name__ == '__main__':
    main()
