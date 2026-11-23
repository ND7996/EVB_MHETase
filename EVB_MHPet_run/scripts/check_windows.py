#!/usr/bin/env python3
"""Pre-check a mapping-FEP replica BEFORE fitting or scanning: are the lambda windows a continuous path?
Needs only numpy (reads records.pkl with a restricted unpickler that executes nothing). Run it on every new replica.

Checks, all on the diabatic gap (E2 - E1, kcal/mol):
  JUMP     mean gap changes between two neighbouring windows by far more than elsewhere (the path switches basin)
  HOLE     a stretch of the pooled gap range that no window sampled (the transition region would be missing from the profile)
  OVERLAP  neighbouring windows whose gap histograms barely overlap (<0.03, the project's gate)
  DRIFT    the first and second half of a window differ by more than one SD (the window did not settle)
Verdict: OK / WARN. With --suggest it prints a new --lambda-schedule that inserts extra windows inside every flagged interval.
Exit code 0 = OK, 1 = WARN, so it can sit in a shell script.

Usage: python scripts/check_windows.py runs/classical/leg1_R_I_fep/replica1 [--suggest] [--json out.json]
Records are Python pickles: only check records produced by your own sampler."""
import argparse, json, pickle, sys
from pathlib import Path
import numpy as np

KCAL = 4.184
SAFE = ('numpy', 'builtins', 'collections', '_codecs', 'copyreg')

class Stub:
    def __init__(self, *a, **k): self._args = a
    def __setstate__(self, s):
        if isinstance(s, dict): self.__dict__.update(s)
        elif isinstance(s, tuple):
            for part in s:
                if isinstance(part, dict): self.__dict__.update(part)

class SafeUnpickler(pickle.Unpickler):
    def find_class(self, module, name):
        if module.split('.')[0] in SAFE: return super().find_class(module, name)
        return type(name, (Stub,), {})

def num(x):
    for attr in ('_value', 'value'):
        if hasattr(x, attr) and not callable(getattr(x, attr)): return float(getattr(x, attr))
    return float(x)

def load(d):
    with open(Path(d) / 'records.pkl', 'rb') as f: recs = SafeUnpickler(f).load()
    lam = np.array([float(np.asarray(w.lambda_values, float)[0]) for w in recs])
    gaps = []
    for w in recs:
        a = np.array([[num(v) for v in s.state_energies_kj_mol] for s in w.samples], float)
        gaps.append((a[:, 1] - a[:, 0]) / KCAL)
    return lam, gaps

def check(lam, gaps, jump_factor=5.0, min_points=20, overlap_gate=0.03):
    K = len(lam); m = np.array([g.mean() for g in gaps]); sd = np.array([g.std() for g in gaps])
    out = {'windows': K, 'gap_range_kcal': [float(min(g.min() for g in gaps)), float(max(g.max() for g in gaps))], 'jumps': [], 'holes': [], 'low_overlap': [], 'drift': []}
    d = np.abs(np.diff(m)); med = float(np.median(d)) if len(d) else 0.0
    for k in range(K - 1):
        if d[k] > jump_factor * max(med, 1e-9) and d[k] > 2 * (sd[k] + sd[k + 1]):
            out['jumps'].append({'lambda_from': float(lam[k]), 'lambda_to': float(lam[k + 1]), 'mean_gap_from': float(m[k]), 'mean_gap_to': float(m[k + 1]), 'change': float(m[k + 1] - m[k]), 'median_step_change': med})
    allg = np.concatenate(gaps); lo, hi = allg.min(), allg.max(); nb = 80
    edges = np.linspace(lo, hi, nb + 1); cnt = np.histogram(allg, edges)[0]; nz = np.nonzero(cnt >= min_points)[0]
    if len(nz):
        first, last = nz[0], nz[-1]; k = first
        while k <= last:
            if cnt[k] < min_points:
                j = k
                while j <= last and cnt[j] < min_points: j += 1
                out['holes'].append({'gap_from': float(edges[k]), 'gap_to': float(edges[j]), 'samples_in_hole': int(cnt[k:j].sum())}); k = j
            else: k += 1
    ed = np.linspace(lo, hi + 1e-9, 41); hs = [np.histogram(g, ed)[0] for g in gaps]
    for k in range(K - 1):
        ov = float(np.minimum(hs[k] / hs[k].sum(), hs[k + 1] / hs[k + 1].sum()).sum())
        if ov < overlap_gate: out['low_overlap'].append({'lambda_from': float(lam[k]), 'lambda_to': float(lam[k + 1]), 'overlap': ov})
    for k, g in enumerate(gaps):
        h = len(g) // 2
        if h >= 10 and abs(g[:h].mean() - g[h:].mean()) > max(sd[k], 1e-9): out['drift'].append({'lambda': float(lam[k]), 'first_half': float(g[:h].mean()), 'second_half': float(g[h:].mean()), 'sd': float(sd[k])})
    out['verdict'] = 'OK' if not (out['jumps'] or out['holes'] or out['low_overlap']) else 'WARN'
    return out

def suggest(lam, res, n_extra=9):
    pts = set(round(float(x), 6) for x in lam)
    ivs = [(j['lambda_from'], j['lambda_to']) for j in res['jumps']] + [(o['lambda_from'], o['lambda_to']) for o in res['low_overlap']]
    for a, b in ivs:
        for i in range(1, n_extra + 1): pts.add(round(a - i * (a - b) / (n_extra + 1), 6))
    return sorted(pts, reverse=True)

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('replica_dir', type=Path); ap.add_argument('--suggest', action='store_true'); ap.add_argument('--json', type=Path)
    ap.add_argument('--jump-factor', type=float, default=5.0)
    a = ap.parse_args()
    lam, gaps = load(a.replica_dir); res = check(lam, gaps, a.jump_factor)
    print(f"{a.replica_dir}: {res['windows']} windows, sampled gap {res['gap_range_kcal'][0]:.0f} .. {res['gap_range_kcal'][1]:.0f} kcal/mol")
    for j in res['jumps']: print(f"  JUMP     between lambda {j['lambda_from']:.4f} and {j['lambda_to']:.4f}: mean gap {j['mean_gap_from']:.0f} -> {j['mean_gap_to']:.0f} (change {j['change']:+.0f}; typical step {j['median_step_change']:.0f})")
    for h in res['holes']: print(f"  HOLE     no window sampled gap {h['gap_from']:.0f} .. {h['gap_to']:.0f} kcal/mol ({h['samples_in_hole']} samples): the profile cannot be built across it")
    for o in res['low_overlap']: print(f"  OVERLAP  lambda {o['lambda_from']:.4f} -> {o['lambda_to']:.4f}: histogram overlap {o['overlap']:.3f} (< 0.03)")
    for dr in res['drift']: print(f"  DRIFT    lambda {dr['lambda']:.4f}: first half {dr['first_half']:.0f}, second half {dr['second_half']:.0f}, SD {dr['sd']:.0f}")
    print(f"VERDICT: {res['verdict']}" + ('  (drift flags alone are informational)' if res['verdict'] == 'OK' and res['drift'] else ''))
    if res['verdict'] != 'OK': print('  Fitting or scanning this replica will not give a valid profile. Add windows where flagged (see --suggest) before fitting.')
    if a.suggest and res['verdict'] != 'OK':
        s = suggest(lam, res); print(f'\nsuggested --lambda-schedule ({len(s)} windows):\n' + ','.join('%g' % x for x in s))
    if a.json: a.json.write_text(json.dumps(res, indent=2) + '\n')
    sys.exit(0 if res['verdict'] == 'OK' else 1)

if __name__ == '__main__': main()
