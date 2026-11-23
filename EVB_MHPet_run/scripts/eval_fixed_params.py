#!/usr/bin/env python3
"""Evaluate FIXED (alpha, H12) on one or more replicas: no fitting, no scanning. Use it for wild type replicas and for mutants.

Why: alpha and H12 are fitted ONCE on wild type (scan_alpha_h12.py / fit_leg_alpha_h12.py) and then held fixed. If you refit them
for every mutant you simply re-match the same targets and erase the mutation effect. Here the mutant's own sampling decides the barrier.

The raw diabatic curves are built once per replica; the EVB ground state at your (alpha, H12) is a cheap eigenvalue.
Prints barrier and reaction energy per replica and mean +/- SD (SD needs >= 2 replicas). With --reference <json from an earlier run>
it also prints ddG_barrier and ddG_reaction (this run minus the reference), with the combined standard error.

Usage (project environment):
  python scripts/eval_fixed_params.py --leg 1 --alpha 113 --h12 293 runs/classical/leg1_R_I_fep/replica1 runs/classical/leg1_R_I_fep/replica3 --out runs/classical/wt_leg1_eval.json
  python scripts/eval_fixed_params.py --leg 1 --alpha 113 --h12 293 --run-dir runs/mutantX/classical runs/mutantX/classical/leg1_R_I_fep/replica1 --reference runs/classical/wt_leg1_eval.json --out runs/mutantX/leg1_eval.json
Run scripts/check_windows.py on each replica first: a replica with a gap hole gives a meaningless barrier.
Records are Python pickles: load only records produced by your own sampler."""
import argparse, json, pickle, sys
from pathlib import Path
import numpy as np


def evaluate(raw, state_names, offset_state, alpha, h12, analyze_evb_ground):
    n = len(state_names); off = [0.0] * n; off[list(state_names).index(offset_state)] = float(alpha)
    M = [[0.0] * n for _ in range(n)]; M[0][1] = M[1][0] = float(h12)
    g = analyze_evb_ground(raw, diabatic_offsets_kcal_mol=tuple(off), coupling_matrix_kcal_mol=tuple(tuple(r) for r in M))
    return g


def summarise(vals):
    v = np.array([x for x in vals if x is not None and np.isfinite(x)], float)
    if len(v) == 0: return None, None, None
    sd = float(v.std(ddof=1)) if len(v) > 1 else None
    return float(v.mean()), sd, (sd / np.sqrt(len(v)) if sd is not None else None)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('replica_dirs', type=Path, nargs='+'); ap.add_argument('--leg', choices=['1', '2'], required=True)
    ap.add_argument('--alpha', type=float, required=True, help='offset on the second state (kcal/mol), from the wild-type fit')
    ap.add_argument('--h12', type=float, required=True, help='coupling (kcal/mol), from the wild-type fit')
    ap.add_argument('--run-dir', type=Path, default=None, help='classical run folder holding this system\'s prepared states (default: <project>/runs/classical); use the mutant\'s own folder for mutants')
    ap.add_argument('--reference', type=Path, help='eval json from the wild type; adds ddG lines')
    ap.add_argument('--n-gap-bins', type=int, default=40); ap.add_argument('--min-points-per-bin', type=int, default=20)
    ap.add_argument('--temperature', type=float, default=303.15); ap.add_argument('--out', type=Path)
    a = ap.parse_args()
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from evb_leg_common import build_leg, default_args, P
    from protocol_checks import model_fingerprint, validate_replicas
    from evbopenmm.analysis.profile import build_diabatic_profile, analyze_evb_ground
    run_dir = a.run_dir or (P / 'runs/classical')
    per = []; evb = S1 = S2 = None
    for d in a.replica_dirs:
        recs = pickle.loads((d / 'records.pkl').read_bytes()); summ = json.loads((d / 'run_summary.json').read_text())
        validate_replicas([(d, recs, summ)], a.leg, a.temperature, model_fingerprint(run_dir, P), True)
        if evb is None:
            b = build_leg(default_args(a.leg, run_dir, write=False)); evb, S1, S2 = b['evb'], b['S1'], b['S2']
        print(f'{d}: building diabatic curves ({len(recs)} windows x {len(recs[0].samples)} samples) ...', flush=True)
        base = evb.analyze_mapping_fep_umbrella(recs, temperature=a.temperature, skip_samples=0, n_gap_bins=a.n_gap_bins, min_points_per_bin=a.min_points_per_bin,
                                                input_energy_unit='kJ/mol', gap_range=None, gap_percentile_range=None)
        raw = build_diabatic_profile(recs, state_names=evb.state_names, base_analysis=base, reaction_coordinate_states=(0, len(evb.state_names) - 1), skip_samples=0,
                                     n_gap_bins=a.n_gap_bins, min_points_per_bin=a.min_points_per_bin, input_energy_unit='kJ/mol')
        try:
            g = evaluate(raw, evb.state_names, S2, a.alpha, a.h12, analyze_evb_ground); bar, rxn = g['dg_dagger_kcal_mol'], g['dg0_kcal_mol']
            ok = bar is not None and rxn is not None and np.isfinite(bar) and np.isfinite(rxn)
        except Exception as e:
            print(f'  could not evaluate: {e}'); ok = False
        if not ok:
            print('  no measurable barrier / reaction energy at these parameters (the sampled gap range does not cover both basins and the crossing)'); bar = rxn = None
        else: print(f'  barrier {bar:.2f}   reaction {rxn:.2f}   kcal/mol')
        per.append({'replica_dir': str(d), 'barrier': None if bar is None else float(bar), 'reaction': None if rxn is None else float(rxn)})
    bm, bs, bse = summarise([p['barrier'] for p in per]); rm, rs, rse = summarise([p['reaction'] for p in per])
    nok = sum(p['barrier'] is not None for p in per)
    print(f'\nleg {a.leg}, alpha={a.alpha:g}, H12={a.h12:g}, {nok} of {len(per)} replicas evaluated')
    if bm is None: raise SystemExit('nothing evaluated')
    fmt = lambda m, s: f'{m:.2f}' + (f' +/- {s:.2f} (SD)' if s is not None else '  (one replica: no SD)')
    print(f'  barrier  {fmt(bm, bs)}\n  reaction {fmt(rm, rs)}')
    rep = {'leg': a.leg, 'alpha': a.alpha, 'H12': a.h12, 'run_dir': str(run_dir), 'replicas': per, 'barrier_mean': bm, 'barrier_sd': bs, 'barrier_sem': bse, 'reaction_mean': rm, 'reaction_sd': rs, 'reaction_sem': rse, 'n_replicas': nok}
    if a.reference:
        ref = json.loads(a.reference.read_text())
        if (ref['alpha'], ref['H12'], ref['leg']) != (a.alpha, a.h12, a.leg): print('WARNING: the reference used different leg/alpha/H12; the differences below are not meaningful.')
        comb = lambda x, y: None if x is None or y is None else float(np.sqrt(x ** 2 + y ** 2))
        ddb, ddr = bm - ref['barrier_mean'], rm - ref['reaction_mean']; eb, er = comb(bse, ref.get('barrier_sem')), comb(rse, ref.get('reaction_sem'))
        s = lambda e: f' +/- {e:.2f} (SEM)' if e is not None else '  (error needs >= 2 replicas in each set)'
        print(f'  ddG barrier  (this - reference) {ddb:+.2f}{s(eb)}\n  ddG reaction (this - reference) {ddr:+.2f}{s(er)}')
        rep.update({'reference': str(a.reference), 'ddG_barrier': ddb, 'ddG_barrier_sem': eb, 'ddG_reaction': ddr, 'ddG_reaction_sem': er})
    if nok < 2: print('Note: one replica gives no error bar; treat ddG smaller than a few kcal/mol as unresolved.')
    if a.out: a.out.parent.mkdir(parents=True, exist_ok=True); a.out.write_text(json.dumps(rep, indent=2) + '\n'); print('wrote', a.out)

if __name__ == '__main__': main()
