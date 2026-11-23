#!/usr/bin/env python3
"""Build ONE two-state EVB force scaffold per leg (leg 1: R->I, leg 2: I->P) with EVBOpenMM at the pinned revision, using the LITERATURE-sourced Morse and soft-pair
values in configs/reactive_parameters_literature_v1.json (5 reactive pairs per leg: 3 chemical + the His486/Asp450 relay of the Pinto-matched option-B intermediate).
STATUS: provisional; alpha and H12 are NOT set (a scaffold is the force field of the two diabats + reactive terms). No sampling is run here.
Run: EVBOPENMM_SRC=<EVBOpenMM>/src python scripts/build_two_leg_scaffolds.py --leg 1  (needs runs/classical from prepare + build_provisional_I).
Amber settings: lj_combining='lorentz-berthelot'; periodic/PME mode set explicitly; EVBOpenMM's 2.0 nm default box replaced by the real box (assert 2*cutoff < box)."""
import argparse, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from evb_leg_common import build_leg, default_args, P

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument('--leg', choices=['1', '2'], required=True); ap.add_argument('--run-dir', type=Path, default=P / 'runs/classical')
ap.add_argument('--params', type=Path, default=P / 'configs/reactive_parameters_literature_v1.json'); ap.add_argument('--qm-region', type=Path, default=P / 'configs/qm_region_P3_candidate.json')
ap.add_argument('--cutoff-nm', type=float, default=1.0); ap.add_argument('--output', type=Path)
a = ap.parse_args(); a.write = True
build_leg(a)
