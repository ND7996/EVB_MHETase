#!/usr/bin/env python3
"""Draw the free-energy profile with the RS, TS and PS structures on it.

Input: <out>_profile.csv (fit_alpha_h12_grid.py) and the folder written by pick_structures.py (RS.pdb, TS.pdb, PS.pdb, structures.json).
Needs only numpy and matplotlib, so it runs on a laptop after copying the two inputs.

  python scripts/plot_profile_structures.py --profile plots/leg1_orient_grid_profile.csv --structures plots/structures_leg1 --out plots/leg1_orient_structures.png

The three active sites are superposed on the protein atoms of the RS and drawn from the same viewpoint (ball and stick, non-polar hydrogens hidden;
substrate carbons orange, water oxygen red, nitrogen blue, protein carbons grey). Dashed lines are the two reactive contacts, C1-Ow (the attack) and Hw2-NE2 (the proton transfer), with
their distances. A bond is drawn when two atoms are closer than 1.25 x the sum of their covalent radii, so the forming and breaking bonds appear only as the dashed lines.
Turn the view with --rot X Y Z (degrees), flip it with --flip, pick the panel size with --panel-width.
For a photo-quality rendering open RS.pdb, TS.pdb and PS.pdb in PyMOL or VMD instead and place the images on the plot by hand.
"""
import argparse, csv, json
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

RAD = {'H': 0.31, 'C': 0.76, 'N': 0.71, 'O': 0.66, 'S': 1.05, 'P': 1.07}
COL = {'H': '#f2f2f2', 'C': '#8a8a8a', 'N': '#2f5fd0', 'O': '#d62f2f', 'S': '#e0c030', 'P': '#e08a30'}
SIZE = {'H': 34, 'C': 95, 'N': 105, 'O': 110, 'S': 160, 'P': 160}


def read_pdb(path):
    at = []
    for ln in Path(path).read_text().splitlines():
        if ln.startswith(('ATOM', 'HETATM')):
            at.append(dict(name=ln[12:16].strip(), res=ln[17:20].strip(), resid=int(ln[22:26]), x=np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]), el=ln[76:78].strip().capitalize() or ln[12:16].strip()[:1]))
    return at


def kabsch(P, Q):
    """Rotation R and shift so that P @ R.T + t best fits Q (both [n,3])."""
    pc, qc = P.mean(0), Q.mean(0); H = (P - pc).T @ (Q - qc); U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T)); R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, qc - pc @ R.T


def rotmat(rx, ry, rz):
    rx, ry, rz = np.radians([rx, ry, rz])
    X = np.array([[1, 0, 0], [0, np.cos(rx), -np.sin(rx)], [0, np.sin(rx), np.cos(rx)]]); Y = np.array([[np.cos(ry), 0, np.sin(ry)], [0, 1, 0], [-np.sin(ry), 0, np.cos(ry)]])
    Z = np.array([[np.cos(rz), -np.sin(rz), 0], [np.sin(rz), np.cos(rz), 0], [0, 0, 1]]); return Z @ Y @ X


def draw_structure(ax, at, X, hide, sub_res, sub_carbon='#e8902a'):
    """X: [n,3] already rotated for the view (x right, y up, z towards the viewer)."""
    n = len(at); el = [a['el'] for a in at]
    for i, j in [(i, j) for i in range(n) for j in range(i + 1, n)]:
        if hide[i] or hide[j]: continue
        dd = np.linalg.norm(X[i] - X[j])
        if dd < 1.25 * (RAD.get(el[i], .75) + RAD.get(el[j], .75)):
            m = (X[i] + X[j]) / 2
            for a_, b_ in ((i, m), (j, m)):
                c = COL.get(el[a_], '#999'); c = sub_carbon if (el[a_] == 'C' and at[a_]['resid'] in sub_res) else c
                ax.plot([X[a_][0], b_[0]], [X[a_][1], b_[1]], color=c, lw=2.6, solid_capstyle='round', zorder=1 + 0.01 * (X[a_][2] + 20))
    order = np.argsort(X[:, 2])
    for i in order:
        if hide[i]: continue
        c = COL.get(el[i], '#999')
        if el[i] == 'C' and at[i]['resid'] in sub_res: c = sub_carbon
        ax.scatter([X[i][0]], [X[i][1]], s=SIZE.get(el[i], 40), c=c, edgecolors='0.15', linewidths=0.5, zorder=2 + 0.01 * (X[i][2] + 20))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--profile', type=Path, required=True); ap.add_argument('--structures', type=Path, required=True); ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--replica', default=None); ap.add_argument('--rot', type=float, nargs=3, default=[0, 0, 0], metavar=('X', 'Y', 'Z')); ap.add_argument('--flip', action='store_true')
    ap.add_argument('--panel-width', type=float, default=0.30, help='width of each structure panel as a fraction of the plot'); ap.add_argument('--title', default=None)
    ap.add_argument('--targets', type=float, nargs=2, default=None, metavar=('BARRIER', 'REACTION'), help='dotted reference lines')
    ap.add_argument('--depth', type=int, default=2, help='draw the reactive atoms and everything within this many bonds of them (default 2); --all-atoms draws the whole pocket')
    ap.add_argument('--labels', nargs=3, default=None, metavar=('RS', 'TS', 'PS'), help="panel names; default RS, TS1 (step 1) or TS2 (step 2), PS")
    ap.add_argument('--all-atoms', action='store_true'); ap.add_argument('--no-labels', action='store_true')
    ap.add_argument('--dpi', type=int, default=200)
    a = ap.parse_args()
    meta = json.loads((a.structures / 'structures.json').read_text()); name = a.replica or meta['replica']
    rows = [r for r in csv.DictReader(open(a.profile)) if r['replica'] == name]
    xp = np.array([float(r['x_plot']) for r in rows]); yp = np.array([float(r['y_plot_kcal_mol']) for r in rows])
    S = {k: read_pdb(a.structures / v['pdb']) for k, v in meta['structures'].items()}
    ref = S['RS']; core = meta['core_atoms']; leg = meta.get('leg', 1)
    for k in S: assert len(S[k]) == len(ref), 'the three PDBs must hold the same atoms'
    sub_res = {ref[core['C1']]['resid']}; skip_res = sub_res | {ref[core['Ow']]['resid']}   # substrate (acyl) residue and the attacking water
    # superpose on the protein heavy atoms of RS (not the substrate, not the attacking water)
    fit = [i for i, t_ in enumerate(ref) if t_['resid'] not in skip_res and t_['el'] != 'H']
    if len(fit) < 3: fit = list(range(len(ref)))
    P0 = np.array([t_['x'] for t_ in ref]); ctr = P0[[core[k] for k in ('C1', 'Ow', 'Hw2', 'NE2')]].mean(0)
    X = {}
    for k in S:
        P = np.array([t_['x'] for t_ in S[k]]); R, t0 = kabsch(P[fit], P0[fit]); X[k] = P @ R.T + t0 - ctr
    # view: principal plane of the reactive atoms of the three structures
    idx = [core[k] for k in ('C1', 'O1', 'Ow', 'Hw2', 'NE2', 'ND1')]
    cloud = np.vstack([X[k][idx] for k in X]); cloud = cloud - cloud.mean(0)
    _, _, Vt = np.linalg.svd(cloud, full_matrices=False); V = Vt.copy()
    if np.linalg.det(V) < 0: V[2] *= -1
    Rv = rotmat(*a.rot) @ V
    if a.flip: Rv = np.diag([-1, 1, -1]) @ Rv
    hide = [False] * len(ref)   # hydrogens bonded to carbon are not drawn (RS geometry decides)
    for i, t in enumerate(ref):
        if t['el'] == 'H':
            near = [j for j, u in enumerate(ref) if u['el'] != 'H' and np.linalg.norm(X['RS'][i] - X['RS'][j]) < 1.25]
            hide[i] = bool(near) and all(ref[j]['el'] == 'C' for j in near)
    if not a.all_atoms:   # keep the reactive atoms and what is within --depth bonds of them (bonds from the RS geometry)
        n_ = len(ref); el_ = [t_['el'] for t_ in ref]; Pr = X['RS']
        nb = [[] for _ in range(n_)]
        for i in range(n_):
            for j in range(i + 1, n_):
                if np.linalg.norm(Pr[i] - Pr[j]) < 1.25 * (RAD.get(el_[i], .75) + RAD.get(el_[j], .75)): nb[i].append(j); nb[j].append(i)
        seen = set(core.values()); front = set(seen)
        for _ in range(a.depth):
            front = {j for i in front for j in nb[i]} - seen; seen |= front
        for i in range(n_):
            if i not in seen: hide[i] = True
    Xv = {k: X[k] @ Rv.T for k in X}
    allp = np.vstack([Xv[k][[i for i in range(len(ref)) if not hide[i]]] for k in Xv])
    cx, cy = (allp[:, 0].max() + allp[:, 0].min()) / 2, (allp[:, 1].max() + allp[:, 1].min()) / 2
    hx, hy = (np.ptp(allp[:, 0]) / 2) * 1.12 + 0.5, (np.ptp(allp[:, 1]) / 2) * 1.12 + 0.5

    fig, ax = plt.subplots(figsize=(10, 7))   # FW, FH below must match
    ax.plot(xp, yp, 'o-', ms=3.5, lw=1.8, color='#1f77b4', zorder=3)
    if a.targets:
        for v in a.targets: ax.axhline(v, color='0.55', ls=':', lw=1.2)
    FW, FH = 10, 7; pw = a.panel_width; gap = (1 - 3 * pw) / 4
    ph = float(np.clip(pw * FW / FH * hy * 1.15 / hx, 0.27, 0.42)); y0 = 0.985 - ph
    ymax = float(np.nanmax(yp)); ylo = min(-3.0, float(np.nanmin(yp)) - 3); ytop = ylo + (ymax - ylo) / (y0 - 0.06)
    ax.set_ylim(ylo, ytop); ax.set_xlim(xp.min() - 0.08 * np.ptp(xp), xp.max() + 0.08 * np.ptp(xp))
    ax.set_xlabel('reaction coordinate'); ax.set_ylabel('free energy (kcal/mol)')
    if a.title: ax.set_title(a.title, fontsize=11)
    pos = {'RS': gap, 'TS': 2 * gap + pw, 'PS': 3 * gap + 2 * pw}
    lab = dict(zip(('RS', 'TS', 'PS'), a.labels or ('RS', 'TS1' if leg == 1 else 'TS2', 'PS')))
    for k in ('RS', 'TS', 'PS'):
        m = meta['structures'][k]
        half_x, half_y = hx, hy
        ia = ax.inset_axes([pos[k], y0, pw, ph]); ia.set_xlim(cx - hx, cx + hx); ia.set_ylim(cy - hy * 1.3, cy + hy); ia.set_aspect('auto'); ia.set_xticks([]); ia.set_yticks([])
        for s in ia.spines.values(): s.set_color('0.6')
        draw_structure(ia, S[k], Xv[k], hide, sub_res)
        for l1, l2 in meta['highlight_pairs']:
            key = f'{l1}-{l2}'; p, q = Xv[k][core[l1]], Xv[k][core[l2]]
            ia.plot([p[0], q[0]], [p[1], q[1]], color='#222', ls=(0, (3, 2)), lw=1.6, zorder=50)
            pass
        cap = '   '.join(f"{l1}–{l2} {m['distances_A'][f'{l1}-{l2}']:.2f} Å" for l1, l2 in meta['highlight_pairs'])
        ia.text(0.5, 0.03, cap, transform=ia.transAxes, fontsize=8.2, ha='center', va='bottom', zorder=70, bbox=dict(fc='white', ec='none', alpha=.9, pad=1.5))
        if not a.no_labels:
            for lb, fx in (('C1', (0, 1)), ('O1', (0, 1)), ('Ow', (0, -1)), ('Hw2', (1, 0)), ('NE2', (0, -1)), ('OD2', (0, -1))):
                if lb == 'O1' and leg == 1: continue
                q = Xv[k][core[lb]]; ia.text(q[0] + fx[0] * 0.14 * half_x, q[1] + fx[1] * 0.16 * half_y, lb, fontsize=8, ha='center', va='center', color='#222', zorder=65, style='italic', bbox=dict(fc='white', ec='none', alpha=.75, pad=.3))
        ia.text(0.03, 0.96, lab[k], transform=ia.transAxes, fontsize=8.5, fontweight='bold', va='top', ha='left', zorder=70, bbox=dict(fc='white', ec='none', alpha=.8, pad=1.2))
        ax.annotate('', xy=(m['profile_x'], m['profile_y']), xytext=(pos[k] + pw / 2, y0), textcoords=ax.transAxes, arrowprops=dict(arrowstyle='-|>', color='0.35', lw=0.9, shrinkA=0, shrinkB=4), zorder=1)
        ax.plot([m['profile_x']], [m['profile_y']], 'o', ms=9, mfc='none', mec='#d62728', mew=1.5, zorder=4)
    fig.tight_layout(); a.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.out, dpi=a.dpi); fig.savefig(a.out.with_suffix('.svg')); print('wrote', a.out, 'and', a.out.with_suffix('.svg'))


if __name__ == '__main__':
    main()
