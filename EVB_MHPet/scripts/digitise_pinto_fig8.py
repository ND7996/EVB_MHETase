#!/usr/bin/env python3
"""Digitise Fig. 8 (deacylation free-energy curves, xi3 and xi4) of Pinto et al., ACS Catal. 2021, 11, 10416 from the article PDF (page 8).
Needed because the paper/SI give no numeric PMF table and the AEI->TI2 level is not stated in the text. The figure is a raster; y is calibrated on the nine axis labels
(20 ... -12 kcal/mol) and the red markers are found by connected components. Cross-checks against numbers in the text are printed (they agree to 0.0-0.2 kcal/mol).
The pixel windows below are specific to this figure. Usage: digitise_pinto_fig8.py article.pdf [out.json]"""
import json, sys
import numpy as np
from scipy import ndimage as ndi
import pymupdf, io
from PIL import Image
pdf = sys.argv[1]; out = sys.argv[2] if len(sys.argv) > 2 else 'pinto2021_fig8_digitised.json'
d = pymupdf.open(pdf); page = d[7]
img = max(page.get_images(full=True), key=lambda i: i[2] * i[3])
a = np.array(Image.open(io.BytesIO(d.extract_image(img[0])['image'])).convert('RGB')).astype(int)
dark = a.sum(axis=2) < 300
rows = dark[780:1900, 95:200].sum(axis=1) > 0
lab, n = ndi.label(ndi.binary_dilation(rows, structure=np.ones(9)))
cen = [((np.nonzero((lab == i) & rows)[0]).min() + (np.nonzero((lab == i) & rows)[0]).max()) / 2 + 780 for i in range(1, n + 1) if ((lab == i) & rows).sum() > 5]
assert len(cen) == 9, f'expected 9 y-axis labels, found {len(cen)}'
vals = [20, 16, 12, 8, 4, 0, -4, -8, -12]; A = np.polyfit(cen, vals, 1); resid = float(np.abs(np.polyval(A, cen) - vals).max())
red = (a[:, :, 0] > 200) & (a[:, :, 1] < 80) & (a[:, :, 2] < 80); red[:790, :] = False
lb, m = ndi.label(red); idx = range(1, m + 1); cs = ndi.center_of_mass(red, lb, idx); sz = np.array(ndi.sum(red, lb, idx)); med = np.median(sz)
pts = sorted((c[1], c[0]) for c, s in zip(cs, sz) if 0.5 * med < s < 2 * med)
xs = np.array([p[0] for p in pts]); E = np.polyval(A, np.array([p[1] for p in pts])); g = int(np.argmax(np.diff(xs))); L = slice(0, g + 1); R = slice(g + 1, len(xs))
r = lambda v: round(float(v), 2); ti2 = (E[L][-1] + E[R][0]) / 2
res = {'source': 'Pinto et al., ACS Catal. 2021, 11, 10416-10428, Fig. 8 (raster digitisation; not numbers given by the authors)', 'calibration_max_residual_kcal_mol': round(resid, 3), 'n_points': len(pts),
       'xi3': {'AEI_start': r(E[L][0]), 'TS3_max': r(E[L].max()), 'TI2_end': r(E[L][-1])}, 'xi4': {'TI2_start': r(E[R][0]), 'TS4_max': r(E[R].max()), 'P_end': r(E[R][-1])},
       'TI2_level_vs_AEI_mean_of_curve_ends': r(ti2), 'TI2_level_range': [r(min(E[L][-1], E[R][0])), r(max(E[L][-1], E[R][0]))],
       'cross_checks_vs_text': {'TS3-AEI digitised/text': [r(E[L].max() - E[L][0]), 19.35], 'P-AEI digitised/text': [r(E[R][-1] - E[L][0]), -10.46], 'TS4-TI2 digitised/text': [r(E[R].max() - min(E[L][-1], E[R][0])), 1.86], 'TS4-P digitised (handoff: 23-24)': r(E[R].max() - E[R][-1])}}
open(out, 'w').write(json.dumps(res, indent=1)); print(json.dumps(res, indent=1))
