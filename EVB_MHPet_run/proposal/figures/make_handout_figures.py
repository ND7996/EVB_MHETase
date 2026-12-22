#!/usr/bin/env python3
"""Compact versions of Figures 6-9 for the 2-page group-meeting handout (landscape, figures at about 13.5 cm wide).
Same data as the proposal figures: mutant_results.csv (only structures with both steps finished) and ../profile_data/*.csv.
Writes h_barriers.png, h_reaction.png, h_profiles_step1.png, h_profiles_step2.png."""
import csv, math, re
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

HELD_OUT = {'F495A'}   # both steps run but step 2 window check says WARN (hole); see mutant_results_notes.md
here = Path(__file__).resolve().parent; data = here.parent / 'profile_data'
BLUE, ORANGE, RED, INK, GREY = '#1f6fb2', '#d9822b', '#b03a2e', '#222222', '#777777'
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False})
rows = [r for r in csv.DictReader(open(here / 'mutant_results.csv')) if all(r[k] != '' for k in ('step1_barrier', 'step1_reaction', 'step2_barrier', 'step2_reaction'))]

def bars(keys, titles, ylab, out, note):
    fig, axs = plt.subplots(1, 2, figsize=(6.2, 2.9), dpi=250)
    for ax, k, t, tag in zip(axs, keys, titles, 'ab'):
        names = [r['variant'] for r in rows]; vals = [float(r[k]) for r in rows]; wt = vals[0]
        lo, hi = min(min(vals), 0), max(max(vals), 0); pad = (hi - lo) * 0.16
        ax.set_ylim(lo - (pad if lo < 0 else 0), hi + pad)
        for i, v in enumerate(vals):
            ax.bar(i, v, 0.72, color=BLUE if i == 0 else ORANGE, ec=INK, lw=0.6)
            d = 0.02 * (hi - lo); ax.text(i, v + (d if v >= 0 else -d), f'{v:.1f}', ha='center', va='bottom' if v >= 0 else 'top', fontsize=6.8 if len(vals) <= 9 else 5.6)
        ax.axhline(wt, color=BLUE, ls=':', lw=1.1); ax.axhline(0, color=INK, lw=0.8)
        ax.set_xticks(range(len(names))); ax.set_xticklabels(names, rotation=45, ha='right', fontsize=7)
        ax.set_title(t, fontsize=8.5, loc='left', fontweight='bold'); ax.set_ylabel(ylab, fontsize=7.5); ax.tick_params(axis='y', labelsize=7)
    fig.tight_layout(); fig.savefig(here / out); plt.close(fig); print('wrote', out)

bars(['step1_barrier', 'step2_barrier'], ['Step 1: barrier', 'Step 2: barrier'], 'ΔG‡ (kcal/mol)', 'h_barriers.png', '')
bars(['step1_reaction', 'step2_reaction'], ['Step 1: reaction free energy', 'Step 2: reaction free energy'], 'ΔG (kcal/mol)', 'h_reaction.png', '')

def load(v, leg):
    f = data / f'pedro_{v}_leg{leg}_profile.csv'
    if not f.exists(): return None
    L = f.read_text().splitlines(); m = re.search(r'barrier (\S+) reaction (\S+)', L[0])
    r = np.array([[float(t) for t in l.split(',')] for l in L[2:] if l.strip()])
    return dict(gap=r[:, 0], y=r[:, 2], bar=float(m.group(1)), ts=float(r[np.argmin(np.abs(r[:, 1])), 0]))

def profiles(leg, out, zoom):
    wt = load('wildtype', leg)
    muts = sorted(v for v in {re.match(r'pedro_(.+)_leg\d', p.name).group(1) for p in data.glob(f'pedro_*_leg{leg}_profile.csv')} if v != 'wildtype' and v not in HELD_OUT and (data / f'pedro_{v}_leg1_profile.csv').exists() and (data / f'pedro_{v}_leg2_profile.csv').exists())
    nc = 2 if len(muts) <= 6 else (3 if len(muts) <= 9 else 4); nr = math.ceil(len(muts) / nc)   # more mutants -> more columns (keeps the figure short enough for one page)
    fig, axs = plt.subplots(nr, nc, figsize=({2: 6.2, 3: 6.2, 4: 11.0}[nc], {2: 2.15, 3: 1.85, 4: 1.9}[nc] * nr + 0.5), squeeze=False, sharey=True, sharex=True, dpi=250)
    for ax in axs.flat[len(muts):]: ax.set_visible(False)
    for c in range(nc - (nr * nc - len(muts)), nc):   # panels above an empty slot keep their own x axis
        if nr > 1: axs[nr - 2, c].tick_params(labelbottom=True); axs[nr - 2, c].set_xlabel('energy gap (kcal/mol)', fontsize=7)
    for ax, v in zip(axs.flat, muts):
        d = load(v, leg)
        ax.plot(wt['gap'], wt['y'], '-', lw=1.8, color=BLUE, zorder=2); ax.plot(d['gap'], d['y'], '-', lw=1.5, color=ORANGE, zorder=3)
        for c, q in ((BLUE, wt), (ORANGE, d)):
            ax.plot([q['ts'], q['ts']], [0, q['bar']], ':', lw=0.8, color=c); ax.plot([q['ts']], [q['bar']], 'o', ms=2.8, color=c, zorder=4)
        ax.axhline(0, color='#cccccc', lw=0.6)
        ax.set_title(v, fontsize=8.5, loc='left', fontweight='bold')
        ax.text(0.97, 0.95, f"ΔG‡ {wt['bar']:.1f} → {d['bar']:.1f}\nΔΔG‡ {d['bar'] - wt['bar']:+.1f}".replace('-', '−'), transform=ax.transAxes, ha='right', va='top', fontsize=6.8, color=RED, linespacing=1.3)
        ax.tick_params(labelsize=6.5)
        if zoom: ax.set_xlim(min(wt['ts'], d['ts']) - 170, max(wt['ts'], d['ts']) + 170)
    if zoom: axs.flat[0].set_ylim(-5, 6.5)
    else: axs.flat[0].set_ylim(-1, wt['bar'] + 9)
    for ax in axs[-1]:
        if ax.get_visible(): ax.set_xlabel('energy gap (kcal/mol)', fontsize=7)
    for ax in axs[:, 0]: ax.set_ylabel('ΔG vs reactant (kcal/mol)', fontsize=7)
    axs.flat[0].plot([], [], color=BLUE, lw=1.8, label='wild type'); axs.flat[0].plot([], [], color=ORANGE, lw=1.5, label='mutant'); axs.flat[0].legend(frameon=False, fontsize=6.5, loc='lower left' if zoom else 'upper left', handlelength=1.2)
    fig.tight_layout(); fig.savefig(here / out); plt.close(fig); print('wrote', out, muts)
profiles(1, 'h_profiles_step1.png', False)
profiles(2, 'h_profiles_step2.png', True)

# free-energy relation: barrier against reaction free energy, one point per finished structure (descriptive, one replica)
OFFS = {('S419G', 'step2_reaction'): (4, -9), ('F495I', 'step1_reaction'): (-4, 3), ('S419G', 'step1_reaction'): (-4, 3), ('F424Q', 'step1_reaction'): (4, -9), ('S131G', 'step2_reaction'): (3, -9), ('F415H', 'step2_reaction'): (-4, -8), ('F424N', 'step2_reaction'): (4, 3), ('E226T', 'step2_reaction'): (4, 2), ('S131G', 'step1_reaction'): (3, -9)}
fig, axs = plt.subplots(1, 2, figsize=(6.2, 2.7), dpi=250)
for ax, (kx, ky, t) in zip(axs, (('step1_reaction', 'step1_barrier', 'Step 1'), ('step2_reaction', 'step2_barrier', 'Step 2'))):
    x = np.array([float(r[kx]) for r in rows]); y = np.array([float(r[ky]) for r in rows]); names = [r['variant'] for r in rows]
    for i, (a, b, n) in enumerate(zip(x, y, names)):
        ax.plot(a, b, 'o', ms=5, color=BLUE if i == 0 else ORANGE, mec=INK, mew=0.5, zorder=3); ax.annotate(n, (a, b), xytext=OFFS.get((n, kx), (3, 3)), textcoords='offset points', fontsize=6.2, ha=('right' if OFFS.get((n, kx), (3, 3))[0] < 0 else 'left'))
    ax.margins(y=0.12); m, c = np.polyfit(x, y, 1); xs = np.linspace(x.min(), x.max(), 20); ax.plot(xs, m * xs + c, '-', color=GREY, lw=0.9, zorder=1)
    ax.set_title(f'line fit: slope {m:+.2f} ({len(x)} points)', fontsize=6.5, loc='right', color=GREY)
    ax.set_title(t, fontsize=8.5, loc='left', fontweight='bold'); ax.set_xlabel('ΔG of reaction (kcal/mol)', fontsize=7); ax.set_ylabel('ΔG‡ (kcal/mol)', fontsize=7); ax.tick_params(labelsize=6.5)
fig.tight_layout(); fig.savefig(here / 'h_relation.png'); plt.close(fig); print('wrote h_relation.png')
