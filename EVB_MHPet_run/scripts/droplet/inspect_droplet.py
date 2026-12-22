#!/usr/bin/env python3
"""What would a spherical droplet around the reaction centre contain?  READ-ONLY: only counts, nothing is written except an optional json.

Reads the solvated, relaxed state (default R) of one Pedro structure, takes the reaction centre (the substrate carbon C1, optionally the midpoint C1/Ow) and, for several
sphere radii, counts waters, ions and dry (protein + substrate) atoms inside, the protein residues cut by the sphere, and the size of the part of the protein outside.
Distances use the minimum image of the periodic box (the structure is wrapped).  Use it to choose the radius before carving anything (scripts/droplet/ will get the carving script).

Usage (from EVB_MHPet_run, env mhpet-two-step):
  export MHPET_INPUT_DIR=$PWD/runs/pedro/wildtype/inputs
  python scripts/droplet/inspect_droplet.py --run-dir runs/pedro/wildtype/classical [--state R] [--radii 20 25 30 35] [--center-index N] [--json out.json]
"""
import argparse, json, sys
from pathlib import Path
import numpy as np
import openmm.app as app, openmm.unit as u
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('--run-dir', type=Path, required=True); ap.add_argument('--state', default='R', choices=['R', 'I', 'P'])
ap.add_argument('--radii', type=float, nargs='+', default=[20, 25, 30, 35, 40], help='sphere radii in A')
ap.add_argument('--center-index', type=int, default=None, help='atom index of the centre (default: C1 of the acyl-Ser, from water_restraint.reactive_indices)')
ap.add_argument('--json', type=Path)
a = ap.parse_args()
pdb = a.run_dir / 'solvated' / a.state / 'short_run/final.pdb'
pf = app.PDBFile(str(pdb)); top = pf.topology; x = np.array(pf.positions.value_in_unit(u.angstrom))
box = np.array([[c for c in v.value_in_unit(u.angstrom)] for v in top.getPeriodicBoxVectors()])
L = np.diag(box)
if np.abs(box - np.diag(L)).max() > 1e-6: raise SystemExit('non-orthorhombic box: not handled here')
ci = a.center_index
if ci is None:
    from water_restraint import reactive_indices
    ci = reactive_indices()['C1']
c = x[ci]
d = x - c; d -= L * np.round(d / L); r = np.linalg.norm(d, axis=1)
atoms = list(top.atoms()); n = len(atoms)
ions = {'NA', 'Na+', 'CL', 'Cl-'}; wat = {'HOH', 'WAT'}
kind = np.array(['water' if at.residue.name in wat else 'ion' if at.residue.name in ions else 'dry' for at in atoms])
res_of = np.array([at.residue.index for at in atoms])
print(f'{pdb}\n  particles {n}   dry {int((kind=="dry").sum())}   water atoms {int((kind=="water").sum())} ({int((kind=="water").sum())//3} waters)   ions {int((kind=="ion").sum())}   box {L[0]:.2f} x {L[1]:.2f} x {L[2]:.2f} A')
print(f'  centre atom {ci}: {atoms[ci].residue.name}{atoms[ci].residue.id} {atoms[ci].name}   at {c.round(2)} A')
rd = r[kind == 'dry']; print(f'  dry atoms: nearest {rd.min():.1f} A, median {np.median(rd):.1f} A, farthest {rd.max():.1f} A from the centre')
res = {}
for R in a.radii:
    inside = r <= R
    wi = int(((kind == 'water') & inside & np.array([at.name == 'O' for at in atoms])).sum())
    di = int(((kind == 'dry') & inside).sum()); do = int(((kind == 'dry') & ~inside).sum())
    drs = set(res_of[(kind == 'dry') & inside]); dro = set(res_of[(kind == 'dry') & ~inside]); cut = len(drs & dro)
    ni = int(((kind == 'ion') & inside).sum())
    # solvent-exposed fraction proxy: waters in the shell R-5 .. R
    shell = int(((kind == 'water') & (r > R - 5) & (r <= R) & np.array([at.name == 'O' for at in atoms])).sum())
    res[R] = dict(waters=wi, dry_inside=di, dry_outside=do, residues_cut=cut, ions_inside=ni, waters_in_outer_5A=shell, total_atoms_in_droplet=int(wi * 3 + di + ni))
    print(f'  R = {R:4.0f} A: waters {wi:5d}   ions {ni:2d}   dry atoms inside {di:5d} / outside {do:5d}   residues cut by the sphere {cut:4d}   waters in outer 5 A {shell:4d}   droplet atoms about {wi*3+di+ni:6d}')
if a.json: a.json.write_text(json.dumps(dict(pdb=str(pdb), centre_index=int(ci), centre_A=c.tolist(), box_A=L.tolist(), radii=res), indent=1)); print('wrote', a.json)
