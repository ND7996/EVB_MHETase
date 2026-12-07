#!/usr/bin/env python3
"""Bounded classical relaxation (restrained minimisation + a few 0.25 fs steps) of ONE prepared endpoint: R, I or P. Produces <folder>/<state>/short_run/final.pdb,
which equilibrate_state.py, the scaffold parity/gap checks and the sampling driver use as the relaxed structure. Wraps the project's own check_lab_solvated.check()
(same protocol that produced the numbers in the docs) with a selectable platform. It is a software check, NOT an equilibration.
Order on a fresh checkout: two_step_protocol.py --mode prepare --run ; relax_state.py --state R ; relax_state.py --state P ; build_provisional_I.py ; relax_state.py --state I
Usage: python scripts/relax_state.py --state I --platform CUDA"""
import argparse, json, os, sys
from pathlib import Path
P = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(P / 'classical/scripts'))
from check_lab_solvated import check
ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument('--state', choices=['R', 'I', 'P'], required=True); ap.add_argument('--platform', default='CPU'); ap.add_argument('--folder', type=Path, default=(Path(os.environ['MHPET_RUN_DIR']) if os.environ.get('MHPET_RUN_DIR') else P / 'runs/classical') / 'solvated')
ap.add_argument('--steps', type=int, default=200); ap.add_argument('--min-iters', type=int, default=500); ap.add_argument('--config', type=Path, default=P / 'classical/templates/lab_amber_short.json')
a = ap.parse_args()
cfg = json.loads(a.config.read_text()); cfg['platform'] = a.platform
if not (a.folder / a.state / 'system.xml.gz').exists(): sys.exit(f'{a.folder / a.state}: not prepared yet (prepare / build_provisional_I first).')
rep = check(a.folder, a.state, a.steps, a.min_iters, cfg)
print(f"{a.state}: finite={rep['finite']} max force after minimisation {rep['bounded_minimized_max_force_kj_mol_nm']:.0f} kJ/mol/nm; wrote {a.folder / a.state / 'short_run/final.pdb'}")
