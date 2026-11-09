#!/usr/bin/env python3
"""Plot recorded toy profiles without OpenMM; requires only Matplotlib.
Missing bin indices remain disconnected. No synthetic samples or interpolation.
"""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[1]

def read_profile(path):
    rows=[]
    with path.open() as handle:
        for row in csv.DictReader(handle):
            try:
                rows.append((int(row['bin_index']), float(row['gap_center']), float(row['evb_ground_free_energy'])))
            except (ValueError, TypeError):
                continue
    shift=min(y for _,x,y in rows if x<0)
    return [(i,x,y-shift) for i,x,y in rows]

def draw(ax):
    for name,label,color in [('pilot_11_windows.csv','11 windows · 4,400 frames','#147d92'),('longer_21_windows.csv','21 windows · 16,800 frames','#c67c18')]:
        points=read_profile(ROOT/'data'/name)
        groups=[]
        for point in points:
            if not groups or point[0] != groups[-1][-1][0]+1:
                groups.append([])
            groups[-1].append(point)
        for j,g in enumerate(groups):
            ax.plot([p[1] for p in g],[p[2] for p in g],'-o',ms=3.2,lw=2,color=color,label=label if j==0 else None)
    ax.set(xlabel='Recorded energy-gap coordinate (kcal/mol)',ylabel='G − reactant-basin minimum (kcal/mol)')
    ax.legend(frameon=False,fontsize=10)
    ax.grid(alpha=.18)
    ax.spines[['top','right']].set_visible(False)

if __name__=='__main__':
    fig,ax=plt.subplots(figsize=(9,5),layout='constrained')
    draw(ax)
    ax.set_title('UNFITTED H₅O₂⁺ software test — not a physical water barrier',fontsize=13)
    out=ROOT/'assets'/'recorded_profiles.png'
    fig.savefig(out,dpi=180)
    fig.savefig(out.with_suffix('.svg'))
    print(out)
