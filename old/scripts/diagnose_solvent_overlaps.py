#!/usr/bin/env python3
"""Count periodic non-bonded contacts < cutoff in a start.pdb and test whether they cluster at cell faces (tile-seam signature of the OpenMM tiled water box).
Usage: diagnose_solvent_overlaps.py runs/classical/solvated/R/start.pdb [--cutoff-nm 0.16] -> docs/solvent_overlap_diagnosis.json"""
import argparse, json
from pathlib import Path
import numpy as np, openmm.app as app, openmm.unit as u
from scipy.spatial import cKDTree
ap = argparse.ArgumentParser(); ap.add_argument('pdb', type=Path); ap.add_argument('--cutoff-nm', type=float, default=0.16); a = ap.parse_args()
pf = app.PDBFile(str(a.pdb)); top = pf.topology; pos = np.array(pf.positions.value_in_unit(u.nanometer)); bv = top.getPeriodicBoxVectors()
box = np.array([bv[i][i].value_in_unit(u.nanometer) for i in range(3)]); at = list(top.atoms()); w = pos % box
bonded = {frozenset((b[0].index, b[1].index)) for b in top.bonds()}
rows = [(i, j) for i, j in cKDTree(w, boxsize=box).query_pairs(a.cutoff_nm, output_type='ndarray') if frozenset((i, j)) not in bonded and at[i].residue is not at[j].residue]
face = np.array([float(np.minimum((w[i] + w[j]) / 2 % box, box - (w[i] + w[j]) / 2 % box).min()) for i, j in rows])
exp_frac = 1 - (1 - 2 * 0.3 / box[0]) ** 3
res = dict(pdb=str(a.pdb), box_nm=box.tolist(), contacts=len(rows), water_water=sum(1 for i, j in rows if at[i].residue.name == at[j].residue.name == 'HOH'),
           within_0p3nm_of_cell_face=int((face < 0.3).sum()), expected_fraction_if_uniform=round(exp_frac, 3), observed_fraction=round(float((face < 0.3).mean()), 3),
           interpretation='Excess at cell faces (and the remainder at interior tile seams) indicates tiled-water-box seam overlaps from Modeller.addSolvent, not a solute problem. A restrained minimization removes them; check forces after it.')
Path(__file__).resolve().parents[1].joinpath('docs/solvent_overlap_diagnosis.json').write_text(json.dumps(res, indent=1)); print(json.dumps(res, indent=1))
