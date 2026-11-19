#!/usr/bin/env python3
"""Sampling-quality diagnostics for the mapping-FEP windows of ONE leg (all replicas), from the records written by run_leg_mapping_fep.py.
The mapping potentials are linear in the two diabatic energies, V_k = l1_k*e1 + l2_k*e2, so the energy of every sample in EVERY window follows from its two stored diabatic energies:
a full MBAR is possible. Reports, per window: samples, statistical inefficiency/effective samples of the energy gap, mean/sd of the gap; per adjacent pair: MBAR overlap, forward and backward
exponential-average (Zwanzig) free energies and their disagreement, BAR; and overall: MBAR free energy of the whole mapping path with uncertainty, replica-to-replica spread, and flags:
  overlap < 0.03, effective samples < 50, |forward - backward| > 1 kcal/mol (adjacent windows), replica spread of the total > 1 kcal/mol.
The pass/fail thresholds are common rules of thumb, not validated criteria. It does NOT compute the EVB profile (that needs alpha/H12). Usage: analyze_mapping_sampling.py replica1 replica2 ... [--out x.json]"""
import argparse, json, pickle, sys
from dataclasses import dataclass
from pathlib import Path
import numpy as np
from pymbar import MBAR, timeseries
from scipy.special import logsumexp
from protocol_checks import json_safe, validate_schedule
from pymbar.other_estimators import bar as pymbar_bar
KB = 0.0083144626; KCAL = 4.184

@dataclass
class Window:
    lam: tuple; eps: np.ndarray        # (n_samples, 2) diabatic energies in kJ/mol

def load(dirs):
    sys.path.insert(0, str(Path(__file__).resolve().parent)); from evbopenmm_locator import locate; locate(required=False)
    paths=[Path(x).resolve() for x in dirs]
    if len(set(paths))!=len(paths): raise ValueError('Duplicate replica directories.')
    summaries=[json.loads((p/'run_summary.json').read_text()) for p in paths]
    if any(s.get('smoke_only') or not s.get('complete') for s in summaries):raise ValueError('Incomplete/smoke records are not meaningful sampling diagnostics.')
    if len({(s.get('leg'),s.get('model_fingerprint'),s.get('temperature_K')) for s in summaries})!=1:raise ValueError('Mixed leg/model/temperature records.')
    if any(not s.get('model_fingerprint') for s in summaries):raise ValueError('Missing model fingerprint.')
    if len({s.get('seed') for s in summaries})!=len(summaries):raise ValueError('Duplicate sampling seeds.')
    reps = []
    for d in dirs:
        recs = pickle.loads((Path(d) / 'records.pkl').read_bytes()); reps.append([Window(tuple(r.lambda_values), np.array([s.state_energies_kj_mol for s in r.samples], float)) for r in recs])
    return reps

def analyse(windows, T=303.15, min_overlap=0.03, min_ess=50, max_hyst=1.0):
    if not np.isfinite(T) or T<=0 or len(windows)<2:raise ValueError('Need positive finite temperature and at least two windows.')
    for w in windows:
        if w.eps.ndim!=2 or w.eps.shape[1]!=2 or len(w.eps)<21 or not np.isfinite(w.eps).all():raise ValueError('Need >=21 finite two-state samples/window; shorter records cannot estimate decorrelation.')
        if len(w.lam)!=2 or not np.isfinite(w.lam).all() or min(w.lam)<0 or max(w.lam)>1 or abs(sum(w.lam)-1)>1e-8:raise ValueError('Invalid mapping coefficients.')
    first=[w.lam[0] for w in windows]
    validate_schedule(first if first[0]>first[-1] else list(reversed(first)))
    kT = KB * T; K = len(windows); L = np.array([w.lam for w in windows])          # (K,2)
    gap = [w.eps[:, 1] - w.eps[:, 0] for w in windows]; g = [max(1.0, (timeseries.statistical_inefficiency(x, fft=False) if np.var(x)>1e-20 else float(len(x)))) if len(x) > 20 else float(len(x)) for x in gap]
    idx = [timeseries.subsample_correlated_data(x, g=gg) if len(x) > 20 else np.arange(len(x)) for x, gg in zip(gap, g)]
    N_k = np.array([len(i) for i in idx]); pool = np.vstack([w.eps[i] for w, i in zip(windows, idx)])      # uncorrelated samples of all windows
    u_kn = (L @ pool.T) / kT; mbar = MBAR(u_kn, N_k, verbose=False)
    res = mbar.compute_free_energy_differences(); F = res['Delta_f'][0] * kT / KCAL; dF = res['dDelta_f'][0] * kT / KCAL    # kcal/mol relative to window 0
    ov = mbar.compute_overlap()['matrix']; per = []
    for k in range(K):
        row = {'lambda': [round(float(x), 4) for x in L[k]], 'samples': int(len(gap[k])), 'statistical_inefficiency': round(float(g[k]), 2), 'effective_samples': round(len(gap[k]) / g[k], 1),
               'gap_mean_kcal': round(float(gap[k].mean() / KCAL), 2), 'gap_sd_kcal': round(float(gap[k].std() / KCAL), 2), 'F_vs_window0_kcal': round(float(F[k]), 3), 'F_err': round(float(dF[k]), 3)}
        if k < K - 1:
            dl = L[k + 1] - L[k]; dv_f = (windows[k].eps[idx[k]] @ dl) / kT; dv_r = (windows[k + 1].eps[idx[k + 1]] @ dl) / kT         # reduced dV = V_{k+1} - V_k
            fwd = -(logsumexp(-dv_f)-np.log(len(dv_f))); bwd = logsumexp(dv_r)-np.log(len(dv_r))   # both give F_{k+1}-F_k in kT
            try: bb = pymbar_bar(dv_f, -dv_r)['Delta_f'] * kT / KCAL
            except Exception: bb = float('nan')
            row.update({'overlap_with_next': round(float(min(ov[k, k + 1],ov[k+1,k])), 4), 'dF_forward_kcal': round(float(fwd * kT / KCAL), 3), 'dF_backward_kcal': round(float(bwd * kT / KCAL), 3), 'dF_BAR_kcal': round(float(bb), 3),
                        'forward_minus_backward_kcal': round(float((fwd - bwd) * kT / KCAL), 3)})
        per.append(row)
    flags = []
    if not np.isfinite(F).all() or not np.isfinite(dF).all(): flags.append('MBAR returned non-finite estimates/uncertainties.')
    for k, r in enumerate(per):
        if r['effective_samples'] < min_ess: flags.append(f"window {k} (lambda {r['lambda']}): effective samples {r['effective_samples']} < {min_ess}")
        if 'overlap_with_next' in r:
            if not np.isfinite(r['dF_BAR_kcal']): flags.append(f'windows {k}-{k+1}: BAR estimation failed')
            if r['overlap_with_next'] < min_overlap: flags.append(f"windows {k}-{k+1}: MBAR overlap {r['overlap_with_next']} < {min_overlap} (add windows)")
            if abs(r['forward_minus_backward_kcal']) > max_hyst: flags.append(f"windows {k}-{k+1}: forward/backward disagree by {r['forward_minus_backward_kcal']} kcal/mol")
    return {'n_windows': K, 'total_F_last_vs_first_kcal': round(float(F[-1]), 3), 'total_F_err_kcal': round(float(dF[-1]), 3), 'windows': per, 'flags': flags}

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__); ap.add_argument('replicas', nargs='+', type=Path); ap.add_argument('--temperature', type=float, default=303.15); ap.add_argument('--out', type=Path, default=Path('mapping_sampling_diagnostics.json'))
    a = ap.parse_args()
    if a.out.exists(): raise SystemExit(f'Preserving existing output: {a.out}')
    for d in a.replicas:
        summary=json.loads((d/'run_summary.json').read_text())
        if abs(summary.get('temperature_K',-1)-a.temperature)>1e-6:raise SystemExit('Requested temperature differs from recorded sampling temperature.')
    reps = load(a.replicas); out = {'replicas': {}}
    for d, w in zip(a.replicas, reps): out['replicas'][str(d)] = analyse(w, a.temperature)
    tot = [v['total_F_last_vs_first_kcal'] for v in out['replicas'].values()]
    out['replica_spread_total_kcal'] = {'values': tot, 'std': round(float(np.std(tot, ddof=1)), 3) if len(tot) > 1 else None}
    out['flags_all'] = [f'{d}: {f}' for d, v in out['replicas'].items() for f in v['flags']] + ([f'replica spread of the total {out["replica_spread_total_kcal"]["std"]} kcal/mol > 1'] if len(tot) > 1 and np.std(tot, ddof=1) > 1 else [])
    out['convergence_established']=False
    out['note']='Gap-based decorrelation and overlap are necessary checks; slow orthogonal modes and target/model uncertainties are not covered.'
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(json_safe(out), indent=1,allow_nan=False)); print(json.dumps({k: v for k, v in out.items() if k != 'replicas'}, indent=1)[:3000]); sys.exit(0 if not out['flags_all'] else 3)
