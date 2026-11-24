#!/usr/bin/env python3
"""Try alpha / H12 values FAST. Loads the replicas once (the slow part), then each (alpha, H12) takes a fraction of a second.

One-shot:     python scripts/tune_alpha_h12.py --leg 2 runs/classical/leg2_I_P_fep/replica1 --pair -77.5 102 --pair -70 110
Interactive:  python scripts/tune_alpha_h12.py --leg 2 runs/classical/leg2_I_P_fep/replica1 --interactive
              then type:  -77.5 102     (alpha H12)     q = quit
Each try prints barrier, reaction energy (kcal/mol, reactant = 0) and whether the profile is continuous, and rewrites the plot
plots/tune_latest.png (keep it open in an image viewer, it refreshes) and plots/tune_<alpha>_<H12>.png. Several replicas can be given: the mean is shown.
Options: --reaction-target / --barrier-target to compare with other readings of the paper, --zero lowest for a plot with no negative values."""
import argparse, json, pickle, sys
from pathlib import Path
import numpy as np


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('replica_dirs', type=Path, nargs='+'); ap.add_argument('--leg', choices=['1', '2'], required=True)
    ap.add_argument('--pair', type=float, nargs=2, action='append', metavar=('ALPHA', 'H12')); ap.add_argument('--interactive', action='store_true')
    ap.add_argument('--zero', choices=['reactant', 'lowest'], default='reactant'); ap.add_argument('--xzero', choices=['ts', 'reactant'], default='ts'); ap.add_argument('--barrier-target', type=float); ap.add_argument('--reaction-target', type=float)
    ap.add_argument('--n-gap-bins', type=int, default=40); ap.add_argument('--min-points-per-bin', type=int, default=20); ap.add_argument('--temperature', type=float, default=303.15)
    ap.add_argument('--run-dir', type=Path); ap.add_argument('--targets', type=Path); ap.add_argument('--plots', type=Path, default=None)
    a = ap.parse_args()
    if not a.pair and not a.interactive: ap.error('give --pair ALPHA H12 (repeatable) and/or --interactive')
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from evb_leg_common import build_leg, default_args, P
    from protocol_checks import model_fingerprint, validate_replicas
    from evbopenmm.analysis.profile import build_diabatic_profile, analyze_evb_ground
    from fit_alpha_h12_grid import evaluate_pair, crossing, trim_to_path
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    targets = json.loads((a.targets or P / 'reference/pinto2021_targets.json').read_text())
    leg = targets['deacylation'][{'1': 'leg1_AEI_to_TI2', '2': 'leg2_TI2_to_P'}[a.leg]]
    tb = a.barrier_target if a.barrier_target is not None else leg['dG_barrier_kcal_mol']['value']
    tr = a.reaction_target if a.reaction_target is not None else leg['dG_reaction_kcal_mol']['value']
    run_dir = a.run_dir or (P / 'runs/classical'); fp = model_fingerprint(run_dir, P); plots = a.plots or (P / 'plots'); plots.mkdir(parents=True, exist_ok=True)
    raws, bld = [], None
    for d in a.replica_dirs:
        recs = pickle.loads((d / 'records.pkl').read_bytes()); summ = json.loads((d / 'run_summary.json').read_text())
        validate_replicas([(d, recs, summ)], a.leg, a.temperature, fp, True)
        if bld is None: bld = build_leg(default_args(a.leg, run_dir, write=False))
        evb = bld['evb']; print(f'{d}: loading ({len(recs)} windows) ...', flush=True)
        base = evb.analyze_mapping_fep_umbrella(recs, temperature=a.temperature, skip_samples=0, n_gap_bins=a.n_gap_bins, min_points_per_bin=a.min_points_per_bin,
                                                input_energy_unit='kJ/mol', gap_range=None, gap_percentile_range=None)
        raws.append(build_diabatic_profile(recs, state_names=evb.state_names, base_analysis=base, reaction_coordinate_states=(0, len(evb.state_names) - 1), skip_samples=0,
                                           n_gap_bins=a.n_gap_bins, min_points_per_bin=a.min_points_per_bin, input_energy_unit='kJ/mol'))
    names, S1, S2 = evb.state_names, bld['S1'], bld['S2']
    print(f'ready. paper targets: barrier {tb}, reaction {tr}')

    def try_pair(al, h):
        res = [evaluate_pair(r, names, S2, al, h, analyze_evb_ground) for r in raws]
        okc = [(g, r, d) for (g, why), r, d in zip(res, raws, a.replica_dirs) if g is not None]
        for (g, why), d in zip(res, a.replica_dirs):
            print(f"   {d.name}: " + (f"barrier {g['dg_dagger_kcal_mol']:.2f}  reaction {g['dg0_kcal_mol']:+.2f}" if g is not None else f'NOT VALID ({why})'))
        if not okc: print('   -> no valid profile for these values'); return
        mb = np.mean([g['dg_dagger_kcal_mol'] for g, _, _ in okc]); mr = np.mean([g['dg0_kcal_mol'] for g, _, _ in okc])
        print(f'   alpha {al:g}  H12 {h:g}:  mean barrier {mb:.2f} ({mb - tb:+.2f} from paper)   mean reaction {mr:+.2f} ({mr - tr:+.2f} from paper)')
        fig, ax = plt.subplots(figsize=(7.5, 5)); cols = plt.cm.tab10(np.arange(len(okc))); curves = []
        for (g, raw, d), c in zip(okc, cols):
            y = np.array([np.nan if v is None else v for v in g['evb_ground_kcal_mol']], float); x = np.array(raw['gap_centers_kcal_mol'], float)
            x, y = trim_to_path(g, x, y, a.xzero); curves.append((x, y, d.name))
        shift = float(np.mean([-np.nanmin(y) for _, y, _ in curves])) if a.zero == 'lowest' else 0.0
        for (x, y, nm), c in zip(curves, cols): ax.plot(x, y + shift if a.zero == 'reactant' else y - np.nanmin(y), 'o-', ms=3, lw=1.6, color=c, label=nm)
        ax.axhline(tb + shift, color='0.55', ls=':', lw=1.2, label='reference'); ax.axhline(tr + shift, color='0.55', ls=':', lw=1.2)
        ax.set_xlabel('reaction coordinate'); ax.set_ylabel('free energy (kcal/mol)')
        ax.legend(frameon=False, fontsize=8); fig.tight_layout()
        fig.savefig(plots / 'tune_latest.png', dpi=150); fig.savefig(plots / f'tune_{al:g}_{h:g}.png', dpi=150); plt.close(fig)
        print(f'   plot: {plots / "tune_latest.png"}')

    for al, h in (a.pair or []): try_pair(al, h)
    if a.interactive:
        print('type "alpha H12" (e.g. -77.5 102), or q to quit')
        while True:
            try: line = input('alpha H12> ').strip()
            except EOFError: break
            if line.lower() in ('q', 'quit', 'exit'): break
            try: al, h = [float(v) for v in line.replace(',', ' ').split()]
            except ValueError: print('  need two numbers: alpha H12'); continue
            try_pair(al, h)

if __name__ == '__main__': main()
