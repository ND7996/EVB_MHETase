#!/usr/bin/env python3
"""Scan many (alpha, H12) pairs for one replica WITHOUT refitting each time.

The expensive part (binning every sample into the alpha/H12-independent diabatic free-energy curves) is done ONCE.
The EVB ground-state curve for any (alpha, H12) is then a cheap pointwise eigenvalue, so thousands of pairs take seconds.
Outputs (next to --out): <out>_grid.csv (every pair), <out>.json (best pair, all pairs within tolerance, settings), <out>.png (maps + profile).
This is an enzyme-target match, not a prediction. Where H12 is large or the acceptable region is a long ridge, many pairs match equally well:
read the ridge, do not just take the single minimum.

Usage (project environment):
  python scripts/scan_alpha_h12.py --leg 1 runs/classical/leg1_R_I_fep/replica1 --out runs/classical/plots/leg1_scan
Records are Python pickles: load only records produced by your own sampler."""
import argparse, csv, json, pickle, sys
from pathlib import Path
import numpy as np


def scan_core(raw, state_names, offset_state, alphas, h12s, dg_dag, dg0, analyze_evb_ground):
    n = len(state_names); k = list(state_names).index(offset_state)
    rows = []
    for al in alphas:
        off = [0.0] * n; off[k] = float(al)
        for h in h12s:
            M = [[0.0] * n for _ in range(n)]; M[0][1] = M[1][0] = float(h)
            try:
                g = analyze_evb_ground(raw, diabatic_offsets_kcal_mol=tuple(off), coupling_matrix_kcal_mol=tuple(tuple(r) for r in M))
                b, r = g['dg_dagger_kcal_mol'], g['dg0_kcal_mol']
            except Exception:
                b = r = None
            ok = b is not None and r is not None and np.isfinite(b) and np.isfinite(r)
            res = float((b - dg_dag) ** 2 + (r - dg0) ** 2) if ok else float('inf')
            rows.append({'alpha': float(al), 'H12': float(h), 'barrier': float(b) if ok else None, 'reaction': float(r) if ok else None, 'residual': res})
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('replica_dir', type=Path); ap.add_argument('--leg', choices=['1', '2'], required=True)
    ap.add_argument('--alpha-range', type=float, nargs=3, default=None, metavar=('MIN', 'MAX', 'STEP'), help='default: every alpha that puts the diabatic crossing inside the sampled raw-gap range, step 5')
    ap.add_argument('--h12-range', type=float, nargs=3, default=[0, 300, 5], metavar=('MIN', 'MAX', 'STEP'))
    ap.add_argument('--tol', type=float, default=0.5, help='kcal/mol: a pair is acceptable if both barrier and reaction energy are within tol of the targets')
    ap.add_argument('--n-gap-bins', type=int, default=40); ap.add_argument('--min-points-per-bin', type=int, default=20)
    ap.add_argument('--temperature', type=float, default=303.15)
    ap.add_argument('--targets', type=Path); ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from evb_leg_common import build_leg, default_args, P
    from protocol_checks import model_fingerprint, validate_replicas, fitted_profile_issues
    from evbopenmm.analysis.profile import build_diabatic_profile, analyze_evb_ground
    targets = json.loads((a.targets or P / 'reference/pinto2021_targets.json').read_text())
    leg = targets['deacylation'][{'1': 'leg1_AEI_to_TI2', '2': 'leg2_TI2_to_P'}[a.leg]]
    dg_dag, dg0 = leg['dG_barrier_kcal_mol']['value'], leg['dG_reaction_kcal_mol']['value']
    d = a.replica_dir; recs = pickle.loads((d / 'records.pkl').read_bytes()); summ = json.loads((d / 'run_summary.json').read_text())
    run_dir = P / 'runs/classical'
    validate_replicas([(d, recs, summ)], a.leg, a.temperature, model_fingerprint(run_dir, P), True)
    b = build_leg(default_args(a.leg, run_dir, write=False)); evb, S1, S2 = b['evb'], b['S1'], b['S2']
    print(f'building the diabatic free-energy curves once ({len(recs)} windows x {len(recs[0].samples)} samples) ...', flush=True)
    base = evb.analyze_mapping_fep_umbrella(recs, temperature=a.temperature, skip_samples=0, n_gap_bins=a.n_gap_bins, min_points_per_bin=a.min_points_per_bin,
                                            input_energy_unit='kJ/mol', gap_range=None, gap_percentile_range=None)
    raw = build_diabatic_profile(recs, state_names=evb.state_names, base_analysis=base, reaction_coordinate_states=(0, len(evb.state_names) - 1), skip_samples=0,
                                 n_gap_bins=a.n_gap_bins, min_points_per_bin=a.min_points_per_bin, input_energy_unit='kJ/mol')
    if a.alpha_range is None:
        gc = np.array(raw['gap_centers_kcal_mol'], float); a.alpha_range = [float(np.floor(-gc.max())), float(np.ceil(-gc.min())), 5.0]
        print(f'sampled raw gap {gc.min():.0f} .. {gc.max():.0f} kcal/mol -> scanning alpha {a.alpha_range[0]:.0f} .. {a.alpha_range[1]:.0f}', flush=True)
    alphas = np.arange(a.alpha_range[0], a.alpha_range[1] + 1e-9, a.alpha_range[2]); h12s = np.arange(a.h12_range[0], a.h12_range[1] + 1e-9, a.h12_range[2])
    print(f'scanning {len(alphas)} x {len(h12s)} = {len(alphas) * len(h12s)} (alpha, H12) pairs ...', flush=True)
    rows = scan_core(raw, evb.state_names, S2, alphas, h12s, dg_dag, dg0, analyze_evb_ground)
    fin = [r for r in rows if np.isfinite(r['residual'])]
    print(f'{len(fin)} of {len(rows)} pairs give a measurable barrier and reaction energy', flush=True)
    if not fin: raise SystemExit('No (alpha, H12) pair produced a measurable barrier and reaction energy: the sampled gap range does not cover both basins and the crossing.')
    best = min(fin, key=lambda r: r['residual'])
    # fine pass around the best pair
    fa = np.arange(best['alpha'] - a.alpha_range[2], best['alpha'] + a.alpha_range[2] + 1e-9, a.alpha_range[2] / 10)
    fh = np.arange(max(0, best['H12'] - a.h12_range[2]), best['H12'] + a.h12_range[2] + 1e-9, a.h12_range[2] / 10)
    fine = [r for r in scan_core(raw, evb.state_names, S2, fa, fh, dg_dag, dg0, analyze_evb_ground) if np.isfinite(r['residual'])]
    best = min(fin + fine, key=lambda r: r['residual'])
    acc = [r for r in fin + fine if abs(r['barrier'] - dg_dag) <= a.tol and abs(r['reaction'] - dg0) <= a.tol]
    off = [0.0] * len(evb.state_names); off[list(evb.state_names).index(S2)] = best['alpha']
    M = [[0, best['H12']], [best['H12'], 0]]
    g = analyze_evb_ground(raw, diabatic_offsets_kcal_mol=tuple(off), coupling_matrix_kcal_mol=tuple(tuple(r) for r in M))
    issues = fitted_profile_issues({'profile': {'state_free_energies_kcal_mol': {'evb_ground': list(g['evb_ground_kcal_mol'])}}, 'gap_coverage': g.get('gap_coverage')})
    out = a.out; out.parent.mkdir(parents=True, exist_ok=True)
    with open(out.with_name(out.name + '_grid.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=['alpha', 'H12', 'barrier', 'reaction', 'residual']); w.writeheader(); w.writerows(rows)
    h_acc = [r['H12'] for r in acc]; al_acc = [r['alpha'] for r in acc]
    report = {'leg': a.leg, 'replica_dir': str(d), 'targets': {'barrier': dg_dag, 'reaction': dg0}, 'best': best, 'n_acceptable_pairs': len(acc), 'tolerance_kcal_mol': a.tol,
              'acceptable_alpha_range': [min(al_acc), max(al_acc)] if acc else None, 'acceptable_H12_range': [min(h_acc), max(h_acc)] if acc else None,
              'best_profile_issues': issues, 'h12_at_scan_edge': bool(best['H12'] >= a.h12_range[1] - 1e-9), 'alpha_at_scan_edge': bool(abs(best['alpha']) >= a.alpha_range[1] - 1e-9 or best['alpha'] <= a.alpha_range[0] + 1e-9),
              'note': 'Enzyme-target match, not a prediction. Diagnostic: single replica.'}
    out.with_name(out.name + '.json').write_text(json.dumps(report, indent=2) + '\n')
    print(f"best: alpha={best['alpha']:.2f} H12={best['H12']:.2f}  barrier={best['barrier']:.2f} (target {dg_dag})  reaction={best['reaction']:.2f} (target {dg0})")
    print(f'{len(acc)} pairs within +/-{a.tol} kcal/mol of both targets' + (f"; alpha {min(al_acc):.0f}..{max(al_acc):.0f}, H12 {min(h_acc):.0f}..{max(h_acc):.0f}" if acc else ''))
    if issues: print('profile issues at best pair:', issues)
    if report['h12_at_scan_edge'] or report['alpha_at_scan_edge']: print('WARNING: best pair sits at the edge of the scan range; widen --alpha-range / --h12-range.')
    # ---- plot ----
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    A = len(alphas); H = len(h12s)
    Bm = np.array([np.nan if r['barrier'] is None else r['barrier'] for r in rows]).reshape(A, H); Rm = np.array([np.nan if r['reaction'] is None else r['reaction'] for r in rows]).reshape(A, H)
    ext = [h12s[0], h12s[-1], alphas[0], alphas[-1]]
    fig, ax = plt.subplots(2, 2, figsize=(12, 9))
    for axx, M_, t, tgt, nm in ((ax[0, 0], Bm, 'Barrier (kcal/mol)', dg_dag, 'barrier'), (ax[0, 1], Rm, 'Reaction energy (kcal/mol)', dg0, 'reaction')):
        im = axx.imshow(M_, origin='lower', aspect='auto', extent=ext, cmap='viridis', vmin=np.nanpercentile(M_, 2), vmax=np.nanpercentile(M_, 98)); fig.colorbar(im, ax=axx)
        try: axx.contour(h12s, alphas, M_, levels=[tgt], colors='w', linewidths=2)
        except Exception: pass
        axx.plot(best['H12'], best['alpha'], 'r*', ms=14); axx.set_xlabel('H12 (kcal/mol)'); axx.set_ylabel('alpha (kcal/mol)'); axx.set_title(f'{t}; white line = target {tgt}')
    Res = np.sqrt(np.array([np.inf if r['residual'] is None else r['residual'] for r in rows], float)).reshape(A, H); Res[~np.isfinite(Res)] = np.nan
    im = ax[1, 0].imshow(Res, origin='lower', aspect='auto', extent=ext, cmap='magma_r', vmin=0, vmax=min(40, np.nanpercentile(Res, 90))); fig.colorbar(im, ax=ax[1, 0])
    ax[1, 0].plot([x['H12'] for x in acc], [x['alpha'] for x in acc], 'c.', ms=3); ax[1, 0].plot(best['H12'], best['alpha'], 'g*', ms=14)
    ax[1, 0].set_xlabel('H12 (kcal/mol)'); ax[1, 0].set_ylabel('alpha (kcal/mol)'); ax[1, 0].set_title(f'Distance from both targets (kcal/mol); cyan = within tol ({len(acc)})', fontsize=9)
    x = np.array(raw['gap_centers_kcal_mol'], float); y = np.array([np.nan if v is None else v for v in g['evb_ground_kcal_mol']], float); ax[1, 1].plot(x, y, 'o-', ms=3, color='#2a6fbb')
    ax[1, 1].set_xlabel('raw gap coordinate (kcal/mol)'); ax[1, 1].set_ylabel('free energy (kcal/mol)'); ax[1, 1].set_title(f"EVB ground state at alpha={best['alpha']:.1f}, H12={best['H12']:.1f}")
    fig.suptitle(f'Leg {a.leg}: (alpha, H12) scan, single replica (diagnostic). Barrier {best["barrier"]:.2f}, reaction {best["reaction"]:.2f}', fontsize=11); fig.tight_layout()
    fig.savefig(out.with_suffix('.png'), dpi=140); print('wrote', out.with_suffix('.png'), 'and', out.with_name(out.name + '.json'), 'and', out.with_name(out.name + '_grid.csv'))

if __name__ == '__main__': main()
