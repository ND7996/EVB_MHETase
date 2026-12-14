#!/usr/bin/env python3
"""EVB free-energy profiles of step 1 and step 2: wild type (blue) and finished mutants (orange), from ../profile_data/pedro_<variant>_leg<L>_profile.csv
(written on the cluster by cluster/export_profiles.sbatch; fixed alpha / H12; one replica; zero = reactant minimum; x = energy gap with the transition state at 0).
Writes fig8_profiles_wildtype.png (wild type only, barrier and reaction energy marked) and fig8_profiles_all.png (all finished structures overlaid)."""
import csv, glob, re, sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

here = Path(__file__).resolve().parent; data = here.parent / 'profile_data'
BLUE, ORANGE, INK, GREY = '#1f6fb2', '#d9822b', '#222222', '#777777'
plt.rcParams.update({'font.size': 9.5, 'axes.spines.top': False, 'axes.spines.right': False, 'figure.dpi': 100})
STEP = {1: 'Step 1 (water attack, R → I)', 2: 'Step 2 (TPA release, I → P)'}

def load(variant, leg):
    f = data / f'pedro_{variant}_leg{leg}_profile.csv'
    if not f.exists(): return None
    head = f.read_text().splitlines()[0]
    m = re.search(r'barrier (\S+) reaction (\S+)', head)
    lines = [l for l in f.read_text().splitlines() if not l.startswith('#')][1:]
    x, y = zip(*[(float(l.split(',')[1]), float(l.split(',')[2])) for l in lines])
    return np.array(x), np.array(y), float(m.group(1)), float(m.group(2))

variants = sorted({re.match(r'pedro_(.+)_leg\d_profile', Path(p).name).group(1) for p in glob.glob(str(data / 'pedro_*_leg*_profile.csv'))})
if 'wildtype' not in variants: sys.exit('wild-type profile CSVs missing in ' + str(data))
muts = [v for v in variants if v != 'wildtype']

def panel(ax, leg, show_muts, annotate):
    if show_muts:
        for v in muts:
            d = load(v, leg)
            if d is None: continue
            ax.plot(d[0], d[1], '-', lw=1.2, color=ORANGE, alpha=0.85, zorder=2)
    w = load('wildtype', leg)
    ax.plot(w[0], w[1], '-', lw=2.6, color=BLUE, zorder=3, label='wild type')
    ax.axhline(0, color='#cccccc', lw=0.8, zorder=0); ax.axvline(0, color='#dddddd', lw=0.8, ls=':', zorder=0)
    if annotate:
        j = int(np.argmin(np.abs(w[0]))); ax.annotate('', xy=(w[0][j], w[1][j]), xytext=(w[0][j], 0), arrowprops=dict(arrowstyle='<->', color='#b03a2e', lw=1.4))
        ax.text(w[0][j], max(w[1][j], 0) + 0.05 * np.ptp(w[1]), f'ΔG‡ = {w[2]:.1f}', color='#b03a2e', va='bottom', ha='center')
        ax.annotate('', xy=(w[0][-1], w[1][-1]), xytext=(w[0][-1], 0), arrowprops=dict(arrowstyle='<->', color=GREY, lw=1.2))
        ax.text(w[0][-1] - 0.03 * np.ptp(w[0]), w[1][-1] / 2, f'ΔG° = {w[3]:+.1f}', color=GREY, va='center', ha='right')
    lo, hi = ax.get_ylim(); ax.set_ylim(lo, hi + 0.12 * (hi - lo))
    ax.set_title(STEP[leg], fontsize=10); ax.set_xlabel('energy-gap reaction coordinate (kcal/mol, TS at 0)'); ax.set_ylabel('ΔG relative to reactant (kcal/mol)')

for name, show_muts, annot, sub in [('fig8_profiles_wildtype.png', False, True, 'Wild type, one replica, fixed α and H12. Zero = reactant minimum.'),
                                    ('fig8_profiles_all.png', True, False, f'Blue = wild type; orange = {len(muts)} finished mutants ({", ".join(muts)}). One replica each, same α and H12; zero = reactant minimum.')]:
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.4)); 
    for ax, leg, lab in zip(axs, (1, 2), 'ab'):
        panel(ax, leg, show_muts, annot); ax.text(-0.02, 1.06, lab, transform=ax.transAxes, fontsize=13, fontweight='bold', va='bottom')
    fig.text(0.5, 0.005, sub, ha='center', fontsize=8, color=GREY, wrap=True)
    fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(here / name, dpi=200); plt.close(fig); print('wrote', name)
