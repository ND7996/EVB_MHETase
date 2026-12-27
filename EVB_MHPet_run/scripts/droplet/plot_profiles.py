#!/usr/bin/env python3
"""Free-energy profiles of the spherical-droplet runs at FIXED alpha / H12 (no fitting).

  one      one structure, one step: builds the EVB ground-state profile from records.pkl, writes <out>.csv (+ a single-structure PNG).
  combine  overlays the CSVs of several structures (no OpenMM needed, runs on the login node).

  python scripts/droplet/plot_profiles.py one --leg 1 --alpha 108.5 --h12 72.5 --run-dir runs/spherical/E226T/droplet25_leg1 \
         runs/spherical/E226T/droplet25_leg1/leg1_R_I_fep/replica1 --label E226T --out plots/droplet_profiles/E226T_leg1
  python scripts/droplet/plot_profiles.py combine --leg 1 --out plots/droplet_profiles/step1_overlay plots/droplet_profiles/*_leg1.csv

The curve is the EVB ground state referenced to the reactant minimum (0). x is the energy-gap coordinate shifted so the transition state sits at 0.
A profile with a hole (a gap bin nobody sampled between reactant and product) is drawn dashed and labelled: its barrier is not trustworthy.
Records are Python pickles: load only records produced by your own sampler."""
import argparse, csv, json, pickle, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))


def one(a):
    from fit_alpha_h12_grid import evaluate_pair, trim_to_path
    from evb_leg_common import build_leg, default_args, P
    from protocol_checks import model_fingerprint, validate_replicas
    from evbopenmm.analysis.profile import build_diabatic_profile, analyze_evb_ground
    d = a.replica_dir
    recs = pickle.loads((d / 'records.pkl').read_bytes()); summ = json.loads((d / 'run_summary.json').read_text())
    validate_replicas([(d, recs, summ)], a.leg, a.temperature, model_fingerprint(a.run_dir, P), True)
    b = build_leg(default_args(a.leg, a.run_dir, write=False)); evb, S2 = b['evb'], b['S2']
    base = evb.analyze_mapping_fep_umbrella(recs, temperature=a.temperature, skip_samples=0, n_gap_bins=40, min_points_per_bin=20, input_energy_unit='kJ/mol', gap_range=None, gap_percentile_range=None)
    raw = build_diabatic_profile(recs, state_names=evb.state_names, base_analysis=base, reaction_coordinate_states=(0, len(evb.state_names) - 1), skip_samples=0,
                                 n_gap_bins=40, min_points_per_bin=20, input_energy_unit='kJ/mol')
    g, why = evaluate_pair(raw, evb.state_names, S2, a.alpha, a.h12, analyze_evb_ground)
    rows = []; info = {'label': a.label, 'leg': a.leg, 'alpha': a.alpha, 'H12': a.h12, 'valid': g is not None, 'reason': why}
    if g is not None:
        x = np.array(raw['gap_centers_kcal_mol'], float); y = np.array([np.nan if v is None else v for v in g['evb_ground_kcal_mol']], float)
        xt, yt = trim_to_path(g, x, y, 'ts'); rows = [(float(u), float(v), 1) for u, v in zip(xt, yt) if np.isfinite(v)]
        info.update(barrier=float(g['dg_dagger_kcal_mol']), reaction=float(g['dg0_kcal_mol']))
    else:   # still show what was sampled: whole curve vs the first finite point
        n = len(evb.state_names); M = [[0.0] * n for _ in range(n)]; M[0][1] = M[1][0] = float(a.h12)
        try:
            gg = analyze_evb_ground(raw, diabatic_offsets_kcal_mol=tuple(a.alpha if nm == S2 else 0.0 for nm in evb.state_names), coupling_matrix_kcal_mol=tuple(tuple(r) for r in M))
        except Exception:
            gg = None
        if gg is not None:
            x = np.array(raw['gap_centers_kcal_mol'], float); y = np.array([np.nan if v is None else v for v in gg['evb_ground_kcal_mol']], float)
            ok = np.isfinite(y)
            if ok.any(): rows = [(float(u), float(v - y[ok][0]), 0) for u, v in zip(x, y) if np.isfinite(v)]
    out = a.out; out.parent.mkdir(parents=True, exist_ok=True)
    with open(out.with_suffix('.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['label', 'x_gap_ts0_kcal_mol', 'y_kcal_mol', 'continuous']); [w.writerow([a.label, *r]) for r in rows]
    out.with_suffix('.json').write_text(json.dumps(info, indent=2) + '\n')
    print('wrote', out.with_suffix('.csv'), '| valid:', info['valid'], info.get('barrier'), info.get('reaction'), why or '')


def combine(a):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8, 5.2)); cols = plt.cm.tab10(np.arange(10))
    n = 0
    for p in sorted(a.csvs):
        p = Path(p); rows = list(csv.DictReader(open(p)))
        if not rows: continue
        lab = rows[0]['label']; x = np.array([float(r['x_gap_ts0_kcal_mol']) for r in rows]); y = np.array([float(r['y_kcal_mol']) for r in rows]); cont = rows[0]['continuous'] == '1'
        info = json.loads(p.with_suffix('.json').read_text()) if p.with_suffix('.json').exists() else {}
        txt = lab + (f"  ({info['barrier']:.1f} / {info['reaction']:+.1f})" if info.get('barrier') is not None else '  (hole: not trusted)')
        wt = lab.lower() in ('wildtype', 'wt'); c = 'black' if wt else cols[n % 10]; n += 1
        ax.plot(x, y, '-' if cont else '--', lw=2.4 if wt else 1.5, color=c, label=txt)
    ax.axhline(0, color='0.7', lw=0.8); ax.axvline(0, color='0.85', lw=0.8)
    ax.set_xlabel('reaction coordinate (energy gap, transition state = 0), kcal/mol'); ax.set_ylabel('free energy relative to reactant (kcal/mol)')
    ax.set_title(f'Spherical droplet (R = 25 A), step {a.leg}, one replica, alpha/H12 fitted on wild type\nlegend: barrier / reaction energy (kcal/mol)', fontsize=9)
    ax.grid(alpha=0.25); ax.spines[['top', 'right']].set_visible(False); ax.legend(frameon=False, fontsize=8)
    a.out.parent.mkdir(parents=True, exist_ok=True); fig.tight_layout(); fig.savefig(a.out.with_suffix('.png'), dpi=170); fig.savefig(a.out.with_suffix('.svg')); print('wrote', a.out.with_suffix('.png'))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); sub = ap.add_subparsers(dest='cmd', required=True)
    o = sub.add_parser('one'); o.add_argument('replica_dir', type=Path); o.add_argument('--leg', choices=['1', '2'], required=True); o.add_argument('--alpha', type=float, required=True)
    o.add_argument('--h12', type=float, required=True); o.add_argument('--run-dir', type=Path, required=True); o.add_argument('--label', required=True); o.add_argument('--out', type=Path, required=True)
    o.add_argument('--temperature', type=float, default=303.15)
    c = sub.add_parser('combine'); c.add_argument('csvs', nargs='+'); c.add_argument('--leg', required=True); c.add_argument('--out', type=Path, required=True)
    a = ap.parse_args(); {'one': one, 'combine': combine}[a.cmd](a)


if __name__ == '__main__': main()
