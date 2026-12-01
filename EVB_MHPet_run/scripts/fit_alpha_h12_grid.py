#!/usr/bin/env python3
"""Grid-fit alpha and H12 to the paper barrier and reaction energy, over one or several replicas, and plot the result the paper's way.

What it does
  1. Builds the alpha/H12-independent diabatic curves ONCE per replica (the slow part).
  2. Scans a grid of (alpha, H12) pairs; each pair is only an eigenvalue per gap bin, so thousands of pairs take seconds.
  3. A pair is VALID for a replica only if its EVB ground-state profile is continuous from the reactant basin over the barrier to the product
     basin (no unresolved bin in between), has a positive barrier, and the transition state lies between reactant and product.
     Pairs whose profile has a hole are NEVER selected, however well their numbers match: a number across a gap is not a barrier.
  4. The score is the squared distance of the replica-MEAN barrier and reaction energy from the targets. Best pair, the ridge of acceptable pairs
     (within --tol of both targets) and per-replica values at the best pair are reported.
  5. Plot: free energy RELATIVE TO THE REACTANT (reactant minimum = 0, barrier positive above it, an exergonic product below it),
     x axis = gap coordinate shifted so the diabatic crossing is 0, paper targets as dotted lines. Free energy has no absolute zero:
     only differences matter, so a product below the reactant is a negative reaction energy, not a negative barrier.
It is an enzyme-target match, not a prediction. A long ridge of acceptable pairs means the data do not fix alpha and H12 uniquely.

Usage (project environment):
  python scripts/fit_alpha_h12_grid.py --leg 2 runs/classical/leg2_I_P_fep/replica1 runs/classical/leg2_I_P_fep/replica2 --out plots/leg2_grid
  python scripts/fit_alpha_h12_grid.py --leg 1 runs/classical/leg1_R_I_fep/replica3 --out plots/leg1_grid --reaction-target 11.58
Records are Python pickles: load only records produced by your own sampler. Exit code 0 = valid pair found, 3 = none (see the printed reasons)."""
import argparse, csv, json, pickle, sys
from pathlib import Path
import numpy as np


def evaluate_pair(raw, names, offset_state, alpha, h12, analyze):
    """-> (ground dict or None, reason). reason is None when the profile is valid."""
    n = len(names); off = [0.0] * n; off[list(names).index(offset_state)] = float(alpha)
    M = [[0.0] * n for _ in range(n)]; M[0][1] = M[1][0] = float(h12)
    try: g = analyze(raw, diabatic_offsets_kcal_mol=tuple(off), coupling_matrix_kcal_mol=tuple(tuple(r) for r in M))
    except Exception as e: return None, f'analysis failed: {e}'
    b, r = g.get('dg_dagger_kcal_mol'), g.get('dg0_kcal_mol')
    if b is None or r is None or not np.isfinite(b) or not np.isfinite(r): return None, 'no barrier or reaction energy found'
    react, prod, ts = g.get('reactant'), g.get('product'), g.get('rate_limiting_transition_state')
    if react is None or prod is None or ts is None: return None, 'reactant, product or transition state missing'
    y = [np.nan if v is None else float(v) for v in g['evb_ground_kcal_mol']]
    i, j, k = int(react['index']), int(ts['index']), int(prod['index'])
    if not (min(i, k) < j < max(i, k)): return None, 'transition state not between reactant and product'
    seg = np.array(y[min(i, k):max(i, k) + 1])
    if not np.isfinite(seg).all(): return None, 'unresolved bins between reactant and product (profile has a hole)'
    if b <= 0: return None, 'barrier not positive'
    return g, None


def trim_to_path(g, x, y, xzero):
    """Keep only the part of the profile from the reactant minimum to the product minimum, so the curve starts at the reactant (free energy 0)
    and ends at the product; the rising walls outside the two basins are dropped. y is referenced to the reactant; x is shifted so that
    xzero='ts' puts the transition state at 0 and xzero='reactant' puts the reactant at 0."""
    i, k, j = int(g['reactant']['index']), int(g['product']['index']), int(g['rate_limiting_transition_state']['index'])
    y = y - y[i]; x = x - (x[j] if xzero == 'ts' else x[i]); lo, hi = min(i, k), max(i, k)
    return x[lo:hi + 1], y[lo:hi + 1]


def scan(raws, names, offset_state, alphas, h12s, analyze, tb, tr, min_valid):
    rows = []
    for al in alphas:
        for h in h12s:
            bs, rs, why = [], [], []
            for raw in raws:
                g, reason = evaluate_pair(raw, names, offset_state, al, h, analyze)
                if g is None: why.append(reason); bs.append(np.nan); rs.append(np.nan)
                else: bs.append(float(g['dg_dagger_kcal_mol'])); rs.append(float(g['dg0_kcal_mol']))
            ok = np.isfinite(bs)
            valid = int(ok.sum()) >= min_valid
            mb = float(np.nanmean(bs)) if ok.any() else None; mr = float(np.nanmean(rs)) if ok.any() else None
            rows.append({'alpha': float(al), 'H12': float(h), 'valid': bool(valid), 'barrier': mb, 'reaction': mr, 'n_valid_replicas': int(ok.sum()),
                         'barrier_per_replica': [None if not np.isfinite(x) else x for x in bs], 'reaction_per_replica': [None if not np.isfinite(x) else x for x in rs],
                         'residual': float((mb - tb) ** 2 + (mr - tr) ** 2) if valid else float('inf'), 'reasons': sorted(set(why))})
    return rows


def crossing(raw, s1, s2, alpha):
    """Gap value where the diabatic curves F_s1(g) and F_s2(g)+alpha cross; None if they do not cross inside the sampled range."""
    x = np.array(raw['gap_centers_kcal_mol'], float); f = raw['state_free_energies_kcal_mol']
    a = np.array([np.nan if v is None else v for v in f[s1]], float); b = np.array([np.nan if v is None else v for v in f[s2]], float)
    d = a - (b + alpha); ok = np.isfinite(d)
    for i in range(len(x) - 1):
        if ok[i] and ok[i + 1] and d[i] == 0: return float(x[i])
        if ok[i] and ok[i + 1] and d[i] * d[i + 1] < 0: return float(x[i] - d[i] * (x[i + 1] - x[i]) / (d[i + 1] - d[i]))
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('replica_dirs', type=Path, nargs='+'); ap.add_argument('--leg', choices=['1', '2'], required=True)
    ap.add_argument('--alpha-range', type=float, nargs=3, metavar=('MIN', 'MAX', 'STEP')); ap.add_argument('--h12-range', type=float, nargs=3, default=[0, 400, 5], metavar=('MIN', 'MAX', 'STEP'))
    ap.add_argument('--tol', type=float, default=0.5, help='kcal/mol: acceptable if mean barrier and mean reaction are both within tol of the targets')
    ap.add_argument('--barrier-target', type=float); ap.add_argument('--reaction-target', type=float, help='override the target file (e.g. 11.58 or -22.04, the other reading of the paper figure)')
    ap.add_argument('--min-valid', type=int, default=None, help='replicas that must give a valid profile for a pair to count (default: all)')
    ap.add_argument('--n-gap-bins', type=int, default=40); ap.add_argument('--min-points-per-bin', type=int, default=20); ap.add_argument('--temperature', type=float, default=303.15)
    ap.add_argument('--zero', choices=['reactant', 'lowest'], default='reactant', help="energy zero of the plot: 'reactant' (paper convention; an exergonic product is below 0) or 'lowest' (the deepest minimum is 0, so no value is negative)")
    ap.add_argument('--xzero', choices=['ts', 'reactant'], default='ts', help="x axis zero: the transition state (default) or the reactant")
    ap.add_argument('--run-dir', type=Path); ap.add_argument('--targets', type=Path); ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from evb_leg_common import build_leg, default_args, P
    from protocol_checks import model_fingerprint, validate_replicas
    from evbopenmm.analysis.profile import build_diabatic_profile, analyze_evb_ground
    targets = json.loads((a.targets or P / 'reference/pinto2021_targets.json').read_text())
    leg = targets['deacylation'][{'1': 'leg1_AEI_to_TI2', '2': 'leg2_TI2_to_P'}[a.leg]]
    tb = a.barrier_target if a.barrier_target is not None else leg['dG_barrier_kcal_mol']['value']
    tr = a.reaction_target if a.reaction_target is not None else leg['dG_reaction_kcal_mol']['value']
    run_dir = a.run_dir or (P / 'runs/classical'); fp = model_fingerprint(run_dir, P)
    raws, bld = [], None
    for d in a.replica_dirs:
        recs = pickle.loads((d / 'records.pkl').read_bytes()); summ = json.loads((d / 'run_summary.json').read_text())
        validate_replicas([(d, recs, summ)], a.leg, a.temperature, fp, True)
        if bld is None: bld = build_leg(default_args(a.leg, run_dir, write=False))
        evb = bld['evb']
        print(f'{d}: building diabatic curves ({len(recs)} windows x {len(recs[0].samples)} samples) ...', flush=True)
        base = evb.analyze_mapping_fep_umbrella(recs, temperature=a.temperature, skip_samples=0, n_gap_bins=a.n_gap_bins, min_points_per_bin=a.min_points_per_bin,
                                                input_energy_unit='kJ/mol', gap_range=None, gap_percentile_range=None)
        raws.append(build_diabatic_profile(recs, state_names=evb.state_names, base_analysis=base, reaction_coordinate_states=(0, len(evb.state_names) - 1), skip_samples=0,
                                           n_gap_bins=a.n_gap_bins, min_points_per_bin=a.min_points_per_bin, input_energy_unit='kJ/mol'))
    names, S1, S2 = evb.state_names, bld['S1'], bld['S2']
    min_valid = a.min_valid or len(raws)
    if a.alpha_range is None:
        gc = np.concatenate([np.array(r['gap_centers_kcal_mol'], float) for r in raws]); a.alpha_range = [float(np.floor(-gc.max())), float(np.ceil(-gc.min())), 5.0]
    alphas = np.arange(a.alpha_range[0], a.alpha_range[1] + 1e-9, a.alpha_range[2]); h12s = np.arange(a.h12_range[0], a.h12_range[1] + 1e-9, a.h12_range[2])
    print(f'targets: barrier {tb}, reaction {tr}; scanning {len(alphas)} x {len(h12s)} = {len(alphas) * len(h12s)} pairs on {len(raws)} replica(s) ...', flush=True)
    rows = scan(raws, names, S2, alphas, h12s, analyze_evb_ground, tb, tr, min_valid)
    valid = [r for r in rows if r['valid']]
    reasons = {}
    for r in rows:
        for w in r['reasons']: reasons[w] = reasons.get(w, 0) + 1
    out = a.out; out.parent.mkdir(parents=True, exist_ok=True)
    def write_grid():
        with open(out.with_name(out.name + '_grid.csv'), 'w', newline='') as f:
            w = csv.writer(f); w.writerow(['alpha', 'H12', 'valid', 'barrier_mean', 'reaction_mean', 'residual'])
            for r in rows: w.writerow([r['alpha'], r['H12'], r['valid'], r['barrier'], r['reaction'], r['residual'] if np.isfinite(r['residual']) else ''])
    write_grid()
    print(f'{len(valid)} of {len(rows)} pairs give a continuous profile on at least {min_valid} replica(s)')
    if not valid:
        print('NO VALID PAIR. Reasons seen (pair-replica counts): ' + '; '.join(f'{k}: {v}' for k, v in sorted(reasons.items(), key=lambda kv: -kv[1])))
        print('Matching the numbers is not enough: the profile must be continuous from reactant over the barrier to product. Check the windows (check_windows.py) and add windows where flagged.')
        out.with_name(out.name + '.json').write_text(json.dumps({'leg': a.leg, 'targets': {'barrier': tb, 'reaction': tr}, 'valid_pair_found': False, 'reasons': reasons}, indent=2) + '\n')
        raise SystemExit(3)
    best = min(valid, key=lambda r: r['residual'])
    fa = np.arange(best['alpha'] - a.alpha_range[2], best['alpha'] + a.alpha_range[2] + 1e-9, a.alpha_range[2] / 10)
    fh = np.arange(max(0, best['H12'] - a.h12_range[2]), best['H12'] + a.h12_range[2] + 1e-9, a.h12_range[2] / 10)
    fine = [r for r in scan(raws, names, S2, fa, fh, analyze_evb_ground, tb, tr, min_valid) if r['valid']]
    allv = valid + fine; best = min(allv, key=lambda r: r['residual'])
    acc = [r for r in allv if abs(r['barrier'] - tb) <= a.tol and abs(r['reaction'] - tr) <= a.tol]
    sd = lambda v: (float(np.std([x for x in v if x is not None], ddof=1)) if len([x for x in v if x is not None]) > 1 else None)
    edge = {'H12_at_scan_edge': bool(best['H12'] >= a.h12_range[1] - 1e-9), 'alpha_at_scan_edge': bool(best['alpha'] <= a.alpha_range[0] + 1e-9 or best['alpha'] >= a.alpha_range[1] - 1e-9)}
    rep = {'leg': a.leg, 'replica_dirs': [str(d) for d in a.replica_dirs], 'targets': {'barrier': tb, 'reaction': tr}, 'valid_pair_found': True,
           'best': {k: best[k] for k in ('alpha', 'H12', 'barrier', 'reaction', 'residual', 'barrier_per_replica', 'reaction_per_replica', 'n_valid_replicas')},
           'barrier_sd_over_replicas': sd(best['barrier_per_replica']), 'reaction_sd_over_replicas': sd(best['reaction_per_replica']),
           'n_acceptable_pairs': len(acc), 'tolerance_kcal_mol': a.tol,
           'acceptable_alpha_range': [min(r['alpha'] for r in acc), max(r['alpha'] for r in acc)] if acc else None,
           'acceptable_H12_range': [min(r['H12'] for r in acc), max(r['H12'] for r in acc)] if acc else None, **edge,
           'note': 'Enzyme-target match, not a prediction. A long ridge of acceptable pairs means the data do not fix alpha and H12 uniquely.'}
    out.with_name(out.name + '.json').write_text(json.dumps(rep, indent=2) + '\n')
    print(f"best: alpha={best['alpha']:.2f}  H12={best['H12']:.2f}  mean barrier {best['barrier']:.2f} (target {tb})  mean reaction {best['reaction']:.2f} (target {tr})")
    for d, b, r in zip(a.replica_dirs, best['barrier_per_replica'], best['reaction_per_replica']): print(f'   {d.name}: barrier {b if b is None else round(b, 2)}  reaction {r if r is None else round(r, 2)}')
    print(f'{len(acc)} pairs within +/-{a.tol} of both targets' + (f"; alpha {rep['acceptable_alpha_range'][0]:.0f}..{rep['acceptable_alpha_range'][1]:.0f}, H12 {rep['acceptable_H12_range'][0]:.0f}..{rep['acceptable_H12_range'][1]:.0f}" if acc else ''))
    if edge['H12_at_scan_edge'] or edge['alpha_at_scan_edge']: print('WARNING: best pair at the edge of the scan range; widen --alpha-range / --h12-range.')
    # ---- plots ----
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(13, 5.2), gridspec_kw={'width_ratios': [1, 1.15]})
    A, H = len(alphas), len(h12s)
    Res = np.sqrt(np.array([r['residual'] for r in rows], float)).reshape(A, H); Res[~np.isfinite(Res)] = np.nan
    im = ax[0].imshow(Res, origin='lower', aspect='auto', extent=[h12s[0], h12s[-1], alphas[0], alphas[-1]], cmap='magma_r', vmin=0, vmax=min(40, np.nanpercentile(Res, 90)))
    fig.colorbar(im, ax=ax[0], label='distance from targets (kcal/mol)')
    ax[0].plot([r['H12'] for r in acc], [r['alpha'] for r in acc], 'c.', ms=3, label=f'within {a.tol} ({len(acc)})'); ax[0].plot(best['H12'], best['alpha'], 'g*', ms=14, label='best')
    ax[0].set_xlabel('H12 (kcal/mol)'); ax[0].set_ylabel('alpha (kcal/mol)'); ax[0].set_title('alpha / H12 scan', fontsize=10); ax[0].legend(fontsize=8, loc='upper right')
    prof_rows = []   # (replica, raw gap centre, plotted x, plotted y) of every point of the profile, for scripts/pick_structures.py
    def draw(axx):
        cols = plt.cm.tab10(np.arange(len(raws)))
        ymax = 0; ymin = 0; curves = []
        for raw, d, c in zip(raws, a.replica_dirs, cols):
            g, why = evaluate_pair(raw, names, S2, best['alpha'], best['H12'], analyze_evb_ground)
            if g is None: continue
            y = np.array([np.nan if v is None else v for v in g['evb_ground_kcal_mol']], float); x = np.array(raw['gap_centers_kcal_mol'], float)
            i_, k_ = int(g['reactant']['index']), int(g['product']['index']); gaps_kept = x[min(i_, k_):max(i_, k_) + 1].copy()   # raw gap centres of the plotted points
            x, y = trim_to_path(g, x, y, a.xzero)
            curves.append((x, y, c, d.name, 0))
            prof_rows.extend((d.name, float(gc), float(xx), float(yy)) for gc, xx, yy in zip(gaps_kept, x, y) if np.isfinite(yy))
        shift = 0.0
        if a.zero == 'lowest' and curves: shift = float(np.mean([-np.nanmin(y) for _, y, _, _, _ in curves]))   # all values >= 0 (mean shift; per-replica minima differ slightly)
        for x, y, c, name, j in curves:
            y = y + shift if a.zero == 'reactant' else y - np.nanmin(y)
            axx.plot(x, y, 'o-', ms=3, lw=1.6, color=c, label=name); ymax = max(ymax, np.nanmax(y)); ymin = min(ymin, np.nanmin(y))
        lines = (tb, tr) if a.zero == 'reactant' else (tb + shift, tr + shift)
        axx.axhline(lines[0], color='0.55', ls=':', lw=1.2, label='reference'); axx.axhline(lines[1], color='0.55', ls=':', lw=1.2)
        lo = min(ymin, lines[1]); axx.set_ylim(lo - 0.15 * (abs(tb) + abs(tr) + 5) if a.zero == 'reactant' else 0, min(ymax, 3 * max(abs(tb), abs(tr)) + 10 + (shift if a.zero == 'lowest' else 0)) + 0.1 * (abs(tb) + 5))
        axx.set_xlabel('reaction coordinate'); axx.set_ylabel('free energy (kcal/mol)')
        axx.legend(frameon=False, fontsize=8)
    draw(ax[1]); fig.tight_layout()
    with open(out.with_name(out.name + '_profile.csv'), 'w', newline='') as fh:
        wr = csv.writer(fh); wr.writerow(['replica', 'gap_center_kcal_mol', 'x_plot', 'y_plot_kcal_mol']); wr.writerows(prof_rows)
    fig.savefig(out.with_name(out.name + '.png'), dpi=150); plt.close(fig)
    f2, a2 = plt.subplots(figsize=(7.5, 5)); draw(a2); f2.tight_layout(); f2.savefig(out.with_name(out.name + '_profile.png'), dpi=180); f2.savefig(out.with_name(out.name + '_profile.svg')); plt.close(f2)
    print('wrote', out.with_name(out.name + '.png'), out.with_name(out.name + '_profile.png'), out.with_name(out.name + '_profile.csv'), out.with_name(out.name + '.json'), out.with_name(out.name + '_grid.csv'))

if __name__ == '__main__': main()
