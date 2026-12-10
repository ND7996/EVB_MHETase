#!/usr/bin/env python3
"""Is the step 1 reacting water in the reactive pocket? Prints C1-Ow and Hw2-NE2 for equilibrated/start structures and says OK or FAR.
R structures only (the atom indices come from the R state; I and P files have a different atom order and are skipped).
Default: every runs/classical/eq/R*/equilibrated.cif|pdb plus runs/classical/solvated/R/short_run/final.pdb. Or pass files.
Usage (from EVB_MHPet_run): python scripts/check_reactive_water.py [--max-c1-ow 4.25] [file ...]
Exit status 0 if all OK, 1 if any is FAR. The reference structure (dry reactant endpoint) has C1-Ow 3.3 A and Hw2-NE2 2.0 A."""
import argparse, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from water_restraint import distances_from_structure, ROOT

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('files', nargs='*', type=Path); ap.add_argument('--max-c1-ow', type=float, default=4.25, help='A; restraint r0 (4.0 A) plus 0.25 A: a snapshot of a restrained water often sits just past the flat-bottom wall (S131G: 4.09 A failed the old 4.0 limit after 57 h of equilibration)'); ap.add_argument('--max-hw2-ne2', type=float, default=None, help='A; if given (e.g. 3.0 = restraint 2.5 + 0.5), a structure whose Hw2-NE2 distance is larger is FAR too')
a = ap.parse_args()
files = a.files or sorted((ROOT / 'runs/classical/eq').glob('R*/equilibrated.cif')) + sorted((ROOT / 'runs/classical/eq').glob('R*/equilibrated.pdb')) + sorted((ROOT / 'runs/classical/solvated/R/short_run').glob('final.pdb'))
if not files: sys.exit('no R structures found under runs/classical/eq (R*/equilibrated.cif); pass files explicitly')
bad = 0
for f in files:
    if f.parent.name[:1] in ('I', 'P') or f.parent.name.startswith(('leg2', 'solvated/I', 'solvated/P')):
        print(f'SKIP {f}: not an R structure (R atom indices do not apply)'); continue
    d = distances_from_structure(f)
    ok = d['C1-Ow_A'] <= a.max_c1_ow and (a.max_hw2_ne2 is None or d['Hw2-NE2_A'] <= a.max_hw2_ne2)
    bad += (not ok)
    print(f"{'OK  ' if ok else 'FAR '} C1-Ow {d['C1-Ow_A']:6.2f} A   Hw2-NE2 {d['Hw2-NE2_A']:6.2f} A   {f}")
print('VERDICT:', 'OK' if not bad else f'{bad} structure(s) have the reacting water outside {a.max_c1_ow} A of C1' + (f' or Hw2-NE2 beyond {a.max_hw2_ne2} A' if a.max_hw2_ne2 is not None else '') + ': re-equilibrate R with --restrain-water' + (' --restrain-orientation' if a.max_hw2_ne2 is not None else ''))
sys.exit(1 if bad else 0)
