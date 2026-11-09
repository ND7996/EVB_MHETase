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
    radius=max(abs(v) for line in ax.lines for v in line.get_xdata())
    ax.set_xlim(-radius,radius)
    ax.set_xticks([-radius,-radius/2,0,radius/2,radius])
    ax.axvline(0,color='#666',ls='--',lw=1)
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
    svg_path=out.with_suffix('.svg')
    fig.savefig(svg_path)
    svg_path.write_text('\n'.join(line.rstrip() for line in svg_path.read_text().splitlines())+'\n')
    print(out)

    fig,ax=plt.subplots(figsize=(9,5),layout='constrained')
    summary=list(csv.DictReader((ROOT/'data/coupling_scan/summary.csv').open()))
    selected=[summary[i] for i in (0,4,8,10)]
    radius=1.
    for row,color in zip(selected,('#147d92','#c67c18','#7862a3','#238054')):
        points=read_profile(ROOT/'data/coupling_scan'/row['profile_directory']/'evb_profile.csv')
        radius=max(radius,max(abs(x) for _,x,_ in points))
        groups=[]
        for point in points:
            if not groups or point[0] != groups[-1][-1][0]+1: groups.append([])
            groups[-1].append(point)
        h=float(row['coupling_kcal_mol'])
        for j,g in enumerate(groups):
            ax.plot([p[1] for p in g],[p[2] for p in g],'-o',ms=2.5,lw=1.8,color=color,label=f'H₁₂ = {h:.3g} kcal/mol' if j==0 else None)
    ax.set_xlim(-radius,radius)
    ax.set_xticks([-radius,-radius/2,0,radius/2,radius])
    ax.axvline(0,color='#666',ls='--',lw=1)
    ax.set(xlabel='Recorded energy-gap coordinate (kcal/mol)',ylabel='G − reactant-basin minimum (kcal/mol)',title='Coupling sensitivity — fixed α = 0; not physical calibration')
    ax.legend(frameon=False,fontsize=10);ax.grid(alpha=.18);ax.spines[['top','right']].set_visible(False)
    fig.savefig(ROOT/'assets/coupling_sensitivity.png',dpi=180)
    print(ROOT/'assets/coupling_sensitivity.png')
