#!/usr/bin/env python3
"""Bounded classical relaxation of the provisional intermediate I (same protocol and config as `two_step_protocol.py --mode relax` uses for R and P):
200 minimiser iterations + 0.05 ps, heavy-solute restraints. Writes runs/classical/solvated/I/short_run/{final.pdb,summary.json,...}, which equilibrate_state.py and
run_leg_mapping_fep.py use as the starting structure. Run after build_provisional_I.py. Not an equilibration."""
import json, sys
from pathlib import Path
P = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(P / 'classical/scripts'))
from check_lab_solvated import check
cfg = json.loads((P / 'classical/templates/lab_amber_short.json').read_text())
folder = P / 'runs/classical/solvated'
if (folder / 'I/short_run').exists(): sys.exit('runs/classical/solvated/I/short_run exists; remove it to repeat.')
check(folder, 'I', int(cfg['steps']), int(cfg['minimize_max_iterations']), cfg)
