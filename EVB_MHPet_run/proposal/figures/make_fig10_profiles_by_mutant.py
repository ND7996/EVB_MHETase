#!/usr/bin/env python3
"""One panel per mutant: its free-energy profile (orange) on top of the wild type (blue), with the barrier dG‡ of each and the difference marked.
Reads ../profile_data/pedro_<variant>_leg<L>_profile.csv (fixed alpha/H12, one replica, zero = reactant minimum). x = raw energy gap, comparable between structures
because alpha and H12 are the same. Writes fig10_step1_by_mutant.png and fig11_step2_by_mutant.png (step 2 zoomed on the barrier region)."""
import re, math
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

HELD_OUT = {'F495A'}   # both steps run, but the step 2 window check reports a hole (see mutant_results_notes.md)
here = Path(__file__).resolve().parent; data = here.parent / 'profile_data'
BLUE, ORANGE, RED, INK, GREY = '#1f6fb2', '#d9822b', '#b03a2e', '#222222', '#777777'
plt.rcParams.update({'font.size': 9.5, 'axes.spines.top': False, 'axes.spines.right': False})

def load(v, leg):
    f = data / f'pedro_{v}_leg{leg}_profile.csv'
    if not f.exists(): return None
    L = f.read_text().splitlines(); m = re.search(r'barrier (\S+) reaction (\S+)', L[0])
    r = np.array([[float(t) for t in l.split(',')] for l in L[2:] if l.strip()])
    return dict(gap=r[:, 0], x=r[:, 1], y=r[:, 2], bar=float(m.group(1)), rxn=float(m.group(2)), ts=float(r[np.argmin(np.abs(r[:, 1])), 0]))

def figure(leg, name, title, zoom, legloc):
    wt = load('wildtype', leg)
    muts = sorted(v for v in {re.match(r'pedro_(.+)_leg\d', p.name).group(1) for p in data.glob(f'pedro_*_leg{leg}_profile.csv')} if v != 'wildtype' and v not in HELD_OUT and (data / f'pedro_{v}_leg1_profile.csv').exists() and (data / f'pedro_{v}_leg2_profile.csv').exists())
    n = len(muts); nc = 3 if n <= 6 else 4; nr = math.ceil(n / nc)
    fig, axs = plt.subplots(nr, nc, figsize=(3.6 * nc, 3.3 * nr + 0.6), squeeze=False, sharey=True, sharex=True)
    for ax in axs.flat: ax.set_visible(False)
    for ax, v in zip(axs.flat, muts):
        ax.set_visible(True); d = load(v, leg)
        ax.plot(wt['gap'], wt['y'], '-', lw=2.4, color=BLUE, label='wild type', zorder=2)
        ax.plot(d['gap'], d['y'], '-', lw=2.0, color=ORANGE, label='mutant', zorder=3)
        for c, q in ((BLUE, wt), (ORANGE, d)):
            ax.plot([q['ts'], q['ts']], [0, q['bar']], ':', lw=1, color=c, zorder=1)
            ax.plot([q['ts']], [q['bar']], 'o', ms=4, color=c, zorder=4)
        ax.axhline(0, color='#cccccc', lw=0.8, zorder=0)
        dd = d['bar'] - wt['bar']
        ax.set_title(f"{v}", fontsize=10.5, fontweight='bold', color=INK, loc='left')
        ax.text(0.97, 0.96, f"ΔG‡  WT {wt['bar']:.1f}  →  {v} {d['bar']:.1f}\nΔΔG‡ = {dd:+.1f} kcal/mol".replace('-', '−') + "", transform=ax.transAxes, ha='right', va='top', fontsize=8.8, color=RED, linespacing=1.4)
        if zoom: ax.set_xlim(min(wt['ts'], d['ts']) - 170, max(wt['ts'], d['ts']) + 170)
    if zoom: axs.flat[0].set_ylim(-5, 5.8)
    else: axs.flat[0].set_ylim(-1, wt['bar'] + 8.5)
    for ax in axs[-1]: ax.set_xlabel('energy gap (kcal/mol)')
    for ax in axs[:, 0]: ax.set_ylabel('ΔG relative to reactant (kcal/mol)')
    axs.flat[0].legend(frameon=False, loc=legloc, fontsize=8.5, handlelength=1.4)
    fig.suptitle(title, fontsize=11, x=0.01, ha='left', fontweight='bold')
    fig.text(0.01, 0.005, 'Blue = wild type (same curve in every panel); orange = mutant. One replica each, same α and H12; dots mark the transition state. Differences of a few kcal/mol are unresolved.', fontsize=7.8, color=GREY)
    fig.tight_layout(rect=(0, 0.03, 1, 0.96)); fig.savefig(here / name, dpi=200); plt.close(fig); print('wrote', name, muts)

figure(1, 'fig10_step1_by_mutant.png', 'Step 1 (water attack): activation barrier of each mutant against the wild type', False, 'upper left')
figure(2, 'fig11_step2_by_mutant.png', 'Step 2 (TPA release): activation barrier of each mutant against the wild type (zoom on the barrier region)', True, 'lower left')
