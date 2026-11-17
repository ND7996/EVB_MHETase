#!/usr/bin/env python3
"""Read the WHAM free-energy curves of Pinto et al. (ACS Catal. 2021) SI Figs. S8-S11 from the vector graphics of the SI PDF (figure-derived coordinates, not the authors' numerical WHAM data).
Axis calibration: every printed y tick label inside the plot's own axis span (a robust fit; an earlier version that picked too few labels shifted xi4 by 0.4 kcal/mol).
S8/S9 = xi3 (AEI -> TI2), S10/S11 = xi4 (TI2 -> P). Top plots vary the WHAM tolerance (main text: 0.0001 kcal/mol), bottom plots the data block (main text: 4-10 ps).
Per curve: xi3 -> TS3 apex and TI2 level vs AEI; xi4 -> TI2 minimum, TS4 apex, product end (SI xi4 curves are zeroed near the product end). Combined per setting:
dG1 = TI2 - AEI (xi3), barrier2 = apex - TI2 minimum (xi4), dG2 = P - TI2 minimum (xi4), overall = dG1 + dG2 (text: -10.46 +/- 0.04).
Usage: extract_pinto_si_curves.py si.pdf [out.json]"""
import json, sys, hashlib
from pathlib import Path
import numpy as np, pymupdf
pdf = sys.argv[1]; out = sys.argv[2] if len(sys.argv) > 2 else 'pinto2021_si_curves.json'; d = pymupdf.open(pdf)
COL = {'purple': (0.44, 0.19, 0.63), 'navy': (0.0, 0.12, 0.38), 'cyan': (0.0, 0.69, 0.94), 'green': (0.57, 0.82, 0.31), 'yellow': (1.0, 1.0, 0.0), 'orange': (1.0, 0.75, 0.0), 'red': (0.75, 0.0, 0.0)}
ORDER = list(COL); TOL = ['0.01', '0.005', '0.001', '0.0005', '0.0001', '0.00005', '0.00001']; BLK = ['4-10', '5-10', '6-10', '7-10', '8-10', '9-10']
cname = lambda c: next((k for k, v in COL.items() if len(c) == 3 and all(abs(a - b) < 0.02 for a, b in zip(c, v))), None)
def plots(pidx):
    p = d[pidx]; dr = p.get_drawings()
    axes = sorted([x['rect'] for x in dr if x.get('color') == (0.0, 0.0, 0.0) and abs(x['rect'].x1 - x['rect'].x0) < 1e-6 and x['rect'].height > 100], key=lambda r: r.y0)   # the two vertical y-axes (top plot, bottom plot)
    res = []
    for ax in axes:
        lab = [(((w[1] + w[3]) / 2), float(w[4])) for w in p.get_text('words') if w[0] < ax.x0 - 2 and w[4].replace('.', '').replace('-', '').isdigit() and '.' in w[4] and ax.y0 - 8 <= (w[1] + w[3]) / 2 <= ax.y1 + 8]
        ys = np.array([a for a, b in lab]); vs = np.array([b for a, b in lab]); A = np.polyfit(ys, vs, 1)
        cs = {}
        for x in dr:
            c = cname(x.get('color') or ()); r = x['rect']
            if c and len(x['items']) >= 20 and ax.y0 - 5 <= r.y0 <= ax.y1 and r.y1 <= ax.y1 + 5:
                pts = []
                for it in x['items']:
                    if it[0] == 'l': pts += [(it[1].x, it[1].y), (it[2].x, it[2].y)]
                    elif it[0] == 'c': pts += [(it[1].x, it[1].y), (it[4].x, it[4].y)]
                seen = []; [seen.append(q) for q in pts if not seen or abs(q[0] - seen[-1][0]) > 1e-6 or abs(q[1] - seen[-1][1]) > 1e-6]
                seen = sorted(seen); cs[c] = np.polyval(A, np.array([q[1] for q in seen]))     # energies ordered by x ascending (xi3 axis runs 5.0 -> 2.5, so ascending x = AEI -> TI2)
        res.append((cs, float(np.abs(np.polyval(A, ys) - vs).max()), len(lab)))
    return res
R = {'source': 'Pinto et al., ACS Catal. 2021, SI Figs. S8-S11, vector graphics of the uploaded SI PDF', 'source_sha256':hashlib.sha256(Path(pdf).read_bytes()).hexdigest(),'limitations':'Axis calibration, path selection and curve extrema require visual checking. Cubic Bezier control points/interior extrema are not evaluated here. Overlapping time-block variability is sensitivity, not independent-replica uncertainty.','settings': {}}
(xi3_top, xi3_bot), (xi4_top, xi4_bot) = plots(13), plots(14)
for plot, names, a3, a4 in (('tolerance', TOL, xi3_top, xi4_top), ('time_block', BLK, xi3_bot, xi4_bot)):
    for i, nm in enumerate(names):
        E3 = a3[0][ORDER[i]]; E4 = a4[0][ORDER[i]]
        ap3 = int(np.argmax(E3)); ap4 = int(np.argmax(E4)); i_min = int(np.argmin(E4[:ap4])); tmin = float(E4[i_min])
        s = {'xi3_AEI': float(E3[0]), 'TS3_apex_vs_AEI': float(E3[ap3] - E3[0]), 'dG1_TI2_vs_AEI': float(E3[-1] - E3[0]), 'xi4_TI2_min_level': tmin, 'xi4_apex': float(E4[ap4]), 'xi4_P_end': float(E4[-1]),
             'barrier2_apex_minus_TI2min': float(E4[ap4] - tmin), 'dG2_P_minus_TI2min': float(E4[-1] - tmin)}
        s['overall_dG1_plus_dG2'] = s['dG1_TI2_vs_AEI'] + s['dG2_P_minus_TI2min']; R['settings'][f'{plot}={nm}'] = {k: round(v, 3) for k, v in s.items()}
R['calibration'] = {'xi3_top': [xi3_top[1], xi3_top[2]], 'xi3_bottom': [xi3_bot[1], xi3_bot[2]], 'xi4_top': [xi4_top[1], xi4_top[2]], 'xi4_bottom': [xi4_bot[1], xi4_bot[2]], 'note': '[max residual kcal/mol, number of tick labels]'}
blocks = [v for k, v in R['settings'].items() if k.startswith('time_block')]
R['main_text_setting'] = R['settings']['tolerance=0.0001']
R['sensitivity_to_data_block'] = {k: {'mean': round(float(np.mean([b[k] for b in blocks])), 3), 'std': round(float(np.std([b[k] for b in blocks], ddof=1)), 3), 'min': round(min(b[k] for b in blocks), 3), 'max': round(max(b[k] for b in blocks), 3)}
                                   for k in ('TS3_apex_vs_AEI', 'dG1_TI2_vs_AEI', 'barrier2_apex_minus_TI2min', 'dG2_P_minus_TI2min', 'overall_dG1_plus_dG2')}
json.dump(R, open(out, 'w'), indent=1)
print('calibration', R['calibration']); print('main-text setting (tol 1e-4, 4-10 ps):'); [print(f'  {k:28s} {v:8.2f}') for k, v in R['main_text_setting'].items()]
print('sensitivity to data block (4-10 ... 9-10 ps):'); [print(f"  {k:28s} mean {v['mean']:7.2f} std {v['std']:5.2f} range [{v['min']:.2f}, {v['max']:.2f}]") for k, v in R['sensitivity_to_data_block'].items()]
