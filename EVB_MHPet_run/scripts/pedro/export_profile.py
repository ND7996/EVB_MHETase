#!/usr/bin/env python3
"""Export the EVB ground-state free-energy profile of ONE structure and ONE leg at FIXED alpha / H12 (no fitting) to a small CSV.

Same analysis as scripts/eval_fixed_params.py (so barrier and reaction energy here equal the numbers in the results table), but it keeps the profile.
Columns: gap_center_kcal_mol (raw energy-gap bin centre), x_ts (gap shifted so the rate-limiting transition state is 0), dG_kcal_mol (free energy relative to the
reactant minimum, trimmed to the path reactant -> product; unresolved bins are left out, never interpolated). The header comment lines carry barrier and reaction.
Run it through cluster/export_profiles.sbatch, which sets the per-structure environment exactly as cluster/analyze_pedro.sbatch does.
Records are Python pickles: load only records produced by your own sampler."""
import argparse, csv, json, pickle, sys
from pathlib import Path
import numpy as np

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('replica_dir', type=Path); ap.add_argument('--leg', choices=['1', '2'], required=True)
ap.add_argument('--alpha', type=float, required=True); ap.add_argument('--h12', type=float, required=True)
ap.add_argument('--run-dir', type=Path, required=True); ap.add_argument('--out', type=Path, required=True)
ap.add_argument('--n-gap-bins', type=int, default=40); ap.add_argument('--min-points-per-bin', type=int, default=20); ap.add_argument('--temperature', type=float, default=303.15)
a = ap.parse_args()
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from evb_leg_common import build_leg, default_args, P
from protocol_checks import model_fingerprint, validate_replicas
from evbopenmm.analysis.profile import build_diabatic_profile, analyze_evb_ground
from fit_alpha_h12_grid import evaluate_pair, trim_to_path

d = a.replica_dir
recs = pickle.loads((d / 'records.pkl').read_bytes()); summ = json.loads((d / 'run_summary.json').read_text())
validate_replicas([(d, recs, summ)], a.leg, a.temperature, model_fingerprint(a.run_dir, P), True)
b = build_leg(default_args(a.leg, a.run_dir, write=False)); evb, S2 = b['evb'], b['S2']
base = evb.analyze_mapping_fep_umbrella(recs, temperature=a.temperature, skip_samples=0, n_gap_bins=a.n_gap_bins, min_points_per_bin=a.min_points_per_bin,
                                        input_energy_unit='kJ/mol', gap_range=None, gap_percentile_range=None)
raw = build_diabatic_profile(recs, state_names=evb.state_names, base_analysis=base, reaction_coordinate_states=(0, len(evb.state_names) - 1), skip_samples=0,
                             n_gap_bins=a.n_gap_bins, min_points_per_bin=a.min_points_per_bin, input_energy_unit='kJ/mol')
g, why = evaluate_pair(raw, evb.state_names, S2, a.alpha, a.h12, analyze_evb_ground)
if g is None: raise SystemExit(f'no continuous profile from reactant to product at alpha {a.alpha}, H12 {a.h12}: {why}')
y = np.array([np.nan if v is None else v for v in g['evb_ground_kcal_mol']], float); x = np.array(raw['gap_centers_kcal_mol'], float)
i, k = int(g['reactant']['index']), int(g['product']['index']); gaps = x[min(i, k):max(i, k) + 1].copy()
xt, yt = trim_to_path(g, x, y, 'ts')
a.out.parent.mkdir(parents=True, exist_ok=True)
with open(a.out, 'w', newline='') as fh:
    fh.write(f"# leg {a.leg} alpha {a.alpha:g} H12 {a.h12:g} barrier {g['dg_dagger_kcal_mol']:.3f} reaction {g['dg0_kcal_mol']:.3f} kcal/mol, replica {d}\n")
    w = csv.writer(fh); w.writerow(['gap_center_kcal_mol', 'x_ts', 'dG_kcal_mol'])
    w.writerows((float(p), float(q), float(r)) for p, q, r in zip(gaps, xt, yt) if np.isfinite(r))
print(f"wrote {a.out}   barrier {g['dg_dagger_kcal_mol']:.2f}   reaction {g['dg0_kcal_mol']:.2f}")
