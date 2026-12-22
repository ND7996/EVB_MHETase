#!/usr/bin/env python3
"""Step 1 ddG-double-dagger against the distance of the mutated position to the acyl carbon C1 (wild-type snapshot, see pymol/). Reads mutant_results.csv."""
import csv
from pathlib import Path
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
here = Path(__file__).resolve().parent
DIST = {'E226':4.0,'F495':4.5,'S131':4.9,'W397':5.5,'R411':7.5,'S416':9.0,'F424':9.3,'H488':9.7,'F415':10.1,'S419':10.4}
rows = [r for r in csv.DictReader(open(here / 'mutant_results.csv')) if all(r[k] != '' for k in ('step1_barrier','step1_reaction','step2_barrier','step2_reaction'))]
wt = float(rows[0]['step1_barrier']); pts = [(r['variant'], DIST[r['variant'][:-1]] if r['variant'][:-1] in DIST else DIST[r['variant'][:4]], float(r['step1_barrier']) - wt) for r in rows[1:]]
OFF = {'F415A':(-6,-3,'right'),'H488A':(-6,4,'right'),'F424N':(-6,-9,'right'),'S416G':(-6,-9,'right')}
fig, ax = plt.subplots(figsize=(6.2, 3.0), dpi=250); ax.axhline(0, color='#bbbbbb', lw=0.8)
for n, x, y in pts:
    ax.plot(x, y, 'o', color='#d9822b', ms=6, mec='white', mew=0.8, zorder=3)
    dx, dy, ha = OFF.get(n, (6, 2, 'left'))
    ax.annotate(n, (x, y), xytext=(dx, dy), textcoords='offset points', ha=ha, fontsize=8, color='#333333')
ax.set_xlabel('distance of the mutated position to the acyl carbon C1 (Å)', fontsize=8.5); ax.set_ylabel('ΔΔG‡ step 1 (kcal/mol)', fontsize=8.5)
ax.set_xlim(3.5, 11); ax.tick_params(labelsize=8)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig(here / 'h_distance.png'); print('wrote h_distance.png', pts)
