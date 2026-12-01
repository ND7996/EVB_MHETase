#!/usr/bin/env python3
"""Free-energy profile with the RS, TS and PS drawn as mechanism schematics (the style of the Pedro et al. scheme).

Forming bonds are blue dotted lines, breaking bonds red lines (dashed at the transition state), the enzyme residues are grey.
Each panel is a drawing, not a structure from the trajectory; if pick_structures.py was run, the measured reactive distances of the picked frames
are written on the bonds they belong to, so the schematic carries the simulation numbers. Needs only numpy and matplotlib.

  python scripts/plot_profile_schematic.py --profile plots/leg1_orient_grid_profile.csv --structures plots/structures_leg1 \
      --out plots/leg1_orient_schematic.png --targets 19.35 11.36
  python scripts/plot_profile_schematic.py --profile plots/leg2_grid_profile.csv --structures plots/structures_leg2 --out plots/leg2_schematic.png --targets 1.86 -21.82

Without --structures give --leg 1 or 2 (no distances are drawn, and RS = first point, TS = highest point, PS = last point of the profile).
Panels: step 1 = acyl-enzyme + water (RS), TS1, tetrahedral intermediate (PS); step 2 = tetrahedral intermediate (RS), TS2, TPA + Ser (PS).
Names: --labels RS TS1 PS (default RS, TS1 or TS2, PS). --no-distances leaves the numbers out.
"""
import argparse, csv, json
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle

plt.rcParams['font.family'] = 'DejaVu Sans'
INK, RED, BLU, GRY = '#222222', '#C0392B', '#1F6FB2', '#808080'
DOT = (0, (2.5, 2)); DASH = (0, (4.5, 2.2))


class Panel:
    def __init__(self, ax, fig, fs):
        self.ax, self.fig, self.fs = ax, fig, fs

    def T(self, x, y, s, c=INK, fs=None, ha='center', bold=False, italic=False, box=False):
        self.ax.text(x, y, s, color=c, fontsize=fs or self.fs, ha=ha, va='center', fontweight='bold' if bold else 'normal', style='italic' if italic else 'normal', zorder=8 if box else 5,
                     bbox=dict(fc='white', ec='none', alpha=0.85, pad=0.5) if box else None)

    def bond(self, p, q, c=INK, ls='-', lw=1.6, dbl=False, trim=0.09):
        ax = self.ax; p = np.array(p, float); q = np.array(q, float)
        if trim:
            tr = ax.transData; pd, qd = tr.transform(p), tr.transform(q); v = qd - pd; L = np.linalg.norm(v); k = trim * self.fig.dpi
            if L > 2.2 * k:
                u = v / L; p = tr.inverted().transform(pd + u * k); q = tr.inverted().transform(qd - u * k)
        if dbl:
            n = np.array([-(q - p)[1], (q - p)[0]]); n = n / np.linalg.norm(n) * 0.17
            for s in (1, -1): ax.plot(*zip(p + s * n, q + s * n), color=c, ls=ls, lw=lw, zorder=2)
        else: ax.plot(*zip(p, q), color=c, ls=ls, lw=lw, zorder=2)


def draw(pn, st, dist):
    """st: 'R', 'TS1', 'I', 'TS2' or 'P'. dist: {'C1-Ow': 3.2, ...} measured distances (A) or {}."""
    ax, T, bond = pn.ax, pn.T, pn.bond
    P = lambda x, y: (x, y)
    cen = P(6.0, 7.6); r = 1.4
    hv = [(cen[0] + r * np.cos(np.radians(90 + 60 * k)), cen[1] + r * np.sin(np.radians(90 + 60 * k))) for k in range(6)]
    ax.add_patch(Polygon(hv, closed=True, fill=False, ec=INK, lw=1.5, zorder=2)); ax.add_patch(Circle(cen, 0.78, fill=False, ec=INK, lw=1.2, zorder=2))
    top, bot = hv[0], hv[3]
    Cc, Oa, Ob = P(6.0, 10.5), P(4.5, 11.5), P(7.5, 11.5)
    bond(top, Cc, trim=0); bond(Cc, Oa); bond(Cc, Ob, dbl=True)
    T(*Cc, 'C'); T(*Oa, 'O⁻'); T(*Ob, 'O')
    T(1.9, 10.2, 'Arg411', c=GRY); T(9.6, 10.2, 'Ser416', c=GRY)
    ax.plot([Oa[0] - 0.5, 3.0], [Oa[1] - 0.3, 10.35], color=GRY, ls=':', lw=1.2); ax.plot([Ob[0] + 0.5, 8.6], [Ob[1] - 0.3, 10.35], color=GRY, ls=':', lw=1.2)
    C1, O2, O1, CB, Ow, Hw1 = P(6.0, 4.8), P(3.2, 4.8), P(6.0, 2.6), P(6.0, 0.6), P(9.7, 4.8), P(9.7, 6.5)
    tet = st in ('I', 'TS2')   # tetrahedral side of the mechanism: C1-O2 is no longer a full double bond
    bond(bot, C1, trim=0.02); bond(C1, O2, dbl=not tet); bond(Ow, Hw1)
    T(*C1, 'C1', bold=True); T(*O2, 'O2' + ('⁻' if st in ('I', 'TS2') else '')); T(*O1, 'O1', bold=True); T(*CB, 'Cβ'); T(*Ow, 'Ow', bold=True); T(*Hw1, 'Hw1')
    T(7.0, 0.6, 'Ser225', c=GRY, ha='left')
    ax.plot([O2[0] - 0.5, 1.8], [O2[1] - 0.3, 3.1], color=GRY, ls=':', lw=1.2)
    T(0.1, 2.4, 'oxyanion hole', c=GRY, ha='left'); T(0.1, 1.6, 'Gly132, Glu226', c=GRY, ha='left', fs=pn.fs * 0.9)
    c = (13.6, 3.0); rr = 1.2
    ang = lambda a: (c[0] + rr * np.cos(np.radians(a)), c[1] + rr * np.sin(np.radians(a)))
    NE2, CE1, ND1, CG, CD2 = ang(126), ang(54), ang(342), ang(270), ang(198)
    ax.add_patch(Polygon([NE2, CE1, ND1, CG, CD2], closed=True, fill=False, ec=INK, lw=1.5, zorder=2))
    NEl = (NE2[0] - 0.1, NE2[1] + 0.9); NDl = (ND1[0] + 0.95, ND1[1] - 0.1)
    T(*NEl, 'NE2', bold=True); T(*NDl, 'ND1'); T(11.7, 1.2, 'His528', c=GRY)
    HD, OD2 = P(15.9, 0.9), P(15.9, -0.7)
    T(*OD2, 'OD2', bold=True); T(14.5, -0.7, 'Asp492', c=GRY, ha='right'); T(12.8, 7.2, 'Ser131 O–H', c=GRY)
    ax.plot([11.5, Ow[0] + 0.45], [6.8, 5.1], color=GRY, ls=':', lw=1.2)
    FORM = dict(c=BLU, ls=DOT, lw=1.9); BREAK = dict(c=RED, lw=1.9); BREAKD = dict(c=RED, ls=DASH, lw=1.9)
    pos = {}   # where the distance numbers go: key -> (x, y)
    if st == 'R':
        bond(C1, O1); bond(O1, CB); bond(C1, Ow, **FORM); Hw2 = P(11.0, 3.5); bond(Ow, Hw2, **BREAK); T(*Hw2, 'Hw2'); bond(Hw2, NEl, **FORM)
        bond(NDl, HD, **BREAK); T(*HD, 'HD1'); bond(HD, OD2, **FORM)
        pos = {'C1-Ow': (7.85, 4.05, 'center'), 'Hw2-NE2': (10.2, 2.25, 'center')}
    elif st == 'TS1':
        bond(C1, O1); bond(O1, CB); bond(C1, Ow, **FORM); Hw2 = P(10.6, 3.8); bond(Ow, Hw2, **BREAKD); T(*Hw2, 'Hw2'); bond(Hw2, NEl, **FORM)
        bond(NDl, HD, **BREAKD); T(*HD, 'HD1'); bond(HD, OD2, **FORM)
        pos = {'C1-Ow': (7.85, 4.05, 'center'), 'Hw2-NE2': (11.0, 2.55, 'center')}
    elif st == 'I':
        bond(C1, Ow); bond(C1, O1, **BREAK); bond(O1, CB); H2 = P(11.2, 5.4); T(*H2, 'Hw2'); bond(H2, NEl, **BREAK); T(NEl[0] + 1.3, NEl[1] + 0.1, '+', fs=pn.fs * 1.25)
        bond(H2, O1, **FORM); T(*HD, 'HD1'); bond(HD, OD2, **BREAK); bond(NDl, HD, **FORM)
        pos = {'C1-Ow': (7.85, 5.6, 'center'), 'C1-O1': (5.6, 3.7, 'right'), 'O1-Hw2': (9.0, 3.2, 'center'), 'Hw2-NE2': (13.7, 6.2, 'center')}
    elif st == 'TS2':
        bond(C1, Ow); bond(C1, O1, **BREAKD); bond(O1, CB); H2 = P(10.0, 4.3); T(*H2, 'Hw2'); bond(H2, NEl, **BREAKD)
        bond(H2, O1, **FORM); T(*HD, 'HD1'); bond(HD, OD2, **BREAKD); bond(NDl, HD, **FORM)
        pos = {'C1-O1': (5.6, 3.7, 'right'), 'O1-Hw2': (8.6, 2.6, 'center'), 'Hw2-NE2': (13.7, 6.2, 'center')}
    elif st == 'P':
        bond(C1, Ow); bond(O1, CB); H2 = P(8.2, 3.2); T(*H2, 'Hw2'); bond(O1, H2); bond(H2, NEl, c=GRY, ls=':', lw=1.2)
        bond(NDl, HD); T(*HD, 'H'); bond(HD, OD2, c=GRY, ls=':', lw=1.2)
        pos = {'C1-O1': (5.6, 3.7, 'right'), 'O1-Hw2': (8.2, 2.2, 'center'), 'Hw2-NE2': (11.1, 3.3, 'center')}
    if st in ('TS1', 'TS2'): T(15.2, 11.6, '‡', fs=pn.fs * 1.9, bold=True)
    for k, v in dist.items():
        if k in pos:
            x_, y_, ha_ = pos[k]; T(x_, y_, f'{v:.2f} Å', c='#111111', fs=pn.fs * 0.95, italic=True, bold=True, ha=ha_, box=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--profile', type=Path, required=True); ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--structures', type=Path, default=None); ap.add_argument('--leg', type=int, choices=[1, 2], default=None)
    ap.add_argument('--replica', default=None); ap.add_argument('--labels', nargs=3, default=None, metavar=('RS', 'TS', 'PS'))
    ap.add_argument('--targets', type=float, nargs=2, default=None, metavar=('BARRIER', 'REACTION'))
    ap.add_argument('--no-distances', action='store_true'); ap.add_argument('--panel-width', type=float, default=0.315); ap.add_argument('--dpi', type=int, default=220)
    ap.add_argument('--title', default=None)
    a = ap.parse_args()
    meta = json.loads((a.structures / 'structures.json').read_text()) if a.structures else None
    leg = a.leg or (meta or {}).get('leg') or 1
    name = a.replica or (meta['replica'] if meta else None)
    allrows = list(csv.DictReader(open(a.profile))); rows = [r for r in allrows if name is None or r['replica'] == name] or allrows
    xp = np.array([float(r['x_plot']) for r in rows]); yp = np.array([float(r['y_plot_kcal_mol']) for r in rows])
    if meta: pts = {k: (meta['structures'][k]['profile_x'], meta['structures'][k]['profile_y']) for k in ('RS', 'TS', 'PS')}
    else: pts = {'RS': (xp[0], yp[0]), 'TS': (xp[int(np.argmax(yp))], float(yp.max())), 'PS': (xp[-1], yp[-1])}
    states = {1: ('R', 'TS1', 'I'), 2: ('I', 'TS2', 'P')}[leg]
    lab = dict(zip(('RS', 'TS', 'PS'), a.labels or ('RS', 'TS1' if leg == 1 else 'TS2', 'PS')))
    fig, ax = plt.subplots(figsize=(10.5, 7.6)); fig.subplots_adjust(left=0.08, right=0.98, bottom=0.09, top=0.985)
    ax.plot(xp, yp, 'o-', ms=3.5, lw=1.9, color=BLU, zorder=3)
    if a.targets:
        for v in a.targets: ax.axhline(v, color='0.6', ls=':', lw=1.2)
    FW, FH = 10.5, 7.6; pw = a.panel_width; gap = (1 - 3 * pw) / 4
    ux, uy = 18.6, 14.9                       # drawing area (data units) of one panel: x -0.9 .. 17.7, y -2.3 .. 12.6
    ph = pw * (FW * 0.90) / (FH * 0.885) * uy / ux * 1.0
    y0 = 0.985 - ph
    ymax = float(yp.max()); ylo = min(-3.0, float(yp.min()) - 3); ytop = ylo + (ymax - ylo) / (y0 - 0.06)
    ax.set_ylim(ylo, ytop); ax.set_xlim(xp.min() - 0.08 * np.ptp(xp), xp.max() + 0.08 * np.ptp(xp))
    ax.set_xlabel('reaction coordinate'); ax.set_ylabel('free energy (kcal/mol)')
    if a.title: ax.set_title(a.title, fontsize=11)
    xs = {'RS': gap, 'TS': 2 * gap + pw, 'PS': 3 * gap + 2 * pw}
    fig.canvas.draw()
    for k, st in zip(('RS', 'TS', 'PS'), states):
        ia = ax.inset_axes([xs[k], y0, pw, ph]); ia.set_xlim(-0.9, 17.7); ia.set_ylim(-2.3, 12.6); ia.set_aspect('equal', adjustable='box'); ia.set_xticks([]); ia.set_yticks([])
        for s in ia.spines.values(): s.set_color('0.65')
        fig.canvas.draw()
        pn = Panel(ia, fig, fs=8.2)
        dist = {} if (a.no_distances or not meta) else {f'{l1}-{l2}': meta['structures'][k]['distances_A'][f'{l1}-{l2}'] for l1, l2 in meta['highlight_pairs']}
        draw(pn, st, dist)
        ia.text(0.02, 0.97, lab[k], transform=ia.transAxes, fontsize=11, fontweight='bold', va='top', ha='left', zorder=70)
        px, py = pts[k]
        ax.annotate('', xy=(px, py), xytext=(xs[k] + pw / 2, y0), textcoords=ax.transAxes, arrowprops=dict(arrowstyle='-|>', color='0.35', lw=0.9, shrinkA=0, shrinkB=4), zorder=1)
        ax.plot([px], [py], 'o', ms=9, mfc='none', mec='#d62728', mew=1.5, zorder=4)
    # legend for the line styles
    ax.plot([], [], color=BLU, ls=DOT, lw=1.9, label='forming bond'); ax.plot([], [], color=RED, lw=1.9, label='breaking bond'); ax.legend(loc='lower right', frameon=False, fontsize=9)
    a.out.parent.mkdir(parents=True, exist_ok=True); fig.savefig(a.out, dpi=a.dpi); fig.savefig(a.out.with_suffix('.svg')); print('wrote', a.out, 'and', a.out.with_suffix('.svg'))


if __name__ == '__main__':
    main()
