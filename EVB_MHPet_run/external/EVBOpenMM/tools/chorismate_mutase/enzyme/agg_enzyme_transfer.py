"""NO-REFIT enzyme transfer: evaluate the enzyme SCAAS-droplet EVB profiles AT the
water-calibrated (alpha, H12) -- do NOT re-fit -- and report per-seed + mean +/- sd
dG-double-dagger / dG0. Decisive question: enzyme catalytic (exp dG! ~15.4, dG0 ~-13.2)
or anti-catalytic?

TWO provenance knobs that MUST be set from the actual run, not copied blindly:
  * ALPHA_RUN = the alpha BAKED INTO the mapping potential during sampling. It is a property
    of the DATA, read it from that run's evb_thermochemistry.txt line
    "diabatic offsets (kcal/mol): ... product=<ALPHA_RUN>". load_profile_raw de-bakes it so
    any transfer (ALPHA, H12) can be applied post-hoc. Wrong ALPHA_RUN => wrong barrier.
  * ALPHA, H12 = the WATER-calibrated transfer pair (from aq3nm_agg.py). Current: 118 / 75.

WARNING -- the local ./enzyme_pull data is the STALE 2026-07-09 PRE-COMPARABILITY run
(2 fs + HMR, 2 nm cutoff, sampled at ALPHA_RUN=112/H12=42; gives dG!~70). It is NOT the
source of the comparable OPLS 41.3 / Amber 27.5 numbers. For a current result, re-pull the
3 nm / 1 fs / no-HMR enzyme mapping-FEP into ./enzyme_pull and set ALPHA_RUN to THAT run's
baked-in alpha (check its evb_thermochemistry.txt). See docs/bscm_evb_protocol.md Sec 1.5.
"""
import sys, copy
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "src"))
from evbopenmm.analysis import load_profile_raw, analyze_evb_ground

ROOT = Path("enzyme_pull")
ALPHA_RUN = 112.0          # DATA property: the alpha baked into ./enzyme_pull (STALE Jul-9 run)
ALPHA, H12 = 118.0, 75.0   # current water-calibrated transfer (aq3nm_agg.py); NO refit
EXP_DG, EXP_D0 = 15.4, -13.2
KCAL = 1.0 / 4.184
SEEDS = list(range(1, 11))


def ground(rawobj, alpha, h12):
    res = analyze_evb_ground(rawobj, diabatic_offsets_kcal_mol=(0.0, alpha),
                             coupling_matrix_kcal_mol=((0.0, h12), (h12, 0.0)), reference="raw")
    return np.asarray(res["evb_ground_referenced_kcal_mol"], float)


def dgs(rawobj, alpha, h12):
    """(dG!, dG0) from the LIBRARY extractor -- robust rate-limiting TS + flat/multi-max flags
    (analyze_evb_ground, commit d4df1de). Do NOT hand-roll max-minus-quartile; see the protocol."""
    res = analyze_evb_ground(rawobj, diabatic_offsets_kcal_mol=(0.0, alpha),
                             coupling_matrix_kcal_mol=((0.0, h12), (h12, 0.0)), reference="raw")
    dg, d0 = res.get("dg_dagger_kcal_mol"), res.get("dg0_kcal_mol")
    return None if (dg is None or d0 is None) else (float(dg), float(d0))


# ---- per-seed barriers AT the transferred (ALPHA, H12) ----
rows = []
curves = []
for s in SEEDS:
    raw = load_profile_raw(str(ROOT / f"seed_{s}" / "evb_profile.csv"), alpha_run=ALPHA_RUN)
    g = ground(raw, ALPHA, H12)
    X = np.asarray(raw["gap_centers_kcal_mol"], float)
    b = dgs(raw, ALPHA, H12)
    if b is None:
        print(f"  seed {s}: too few bins"); continue
    rows.append((s, b[0], b[1]))
    curves.append((s, X, g))
    print(f"  seed {s:2d}: dG! = {b[0]:5.1f}  dG0 = {b[1]:+6.1f}")

dg = np.array([r[1] for r in rows]); d0 = np.array([r[2] for r in rows])
print("=" * 60)
print(f"ENZYME transfer (NO refit) @ alpha={ALPHA:.0f}, H12={H12:.0f}   n={len(rows)} seeds")
print(f"  dG! = {dg.mean():.1f} +/- {dg.std(ddof=1):.1f}  (exp {EXP_DG})")
print(f"  dG0 = {d0.mean():+.1f} +/- {d0.std(ddof=1):.1f}  (exp {EXP_D0})")
print(f"  vs periodic RESP dG!~34 (anti) ; Q6 dG0 +19 (anti)")
verdict = ("CATALYTIC-range" if dg.mean() < 22 else
           "ANTI-CATALYTIC (barrier too high)" if dg.mean() > 28 else "INTERMEDIATE")
print(f"  => {verdict}")
print("=" * 60)

# ---- figure: 10 reactive profiles at the single transferred calibration ----
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=(7.4, 5.2))
# align each seed's reactant basin to 0 for display
disp = []
for (s, X, g) in curves:
    order = np.argsort(X); Xo = X[order]; go = g[order]
    gi = go[np.isfinite(go)]
    react = gi[:max(2, len(gi) // 4)].min()
    ax.plot(Xo, go - react, color="0.6", lw=0.9, alpha=0.8)
    disp.append((Xo, go - react))
# mean curve on a common grid
lo = max(d[0][np.isfinite(d[1])].min() for d in disp); hi = min(d[0][np.isfinite(d[1])].max() for d in disp)
Xc = np.linspace(lo, hi, 240)
G = np.full((len(disp), Xc.size), np.nan)
for i, (Xo, go) in enumerate(disp):
    m = np.isfinite(go); G[i] = np.interp(Xc, Xo[m], go[m])
gmean = np.nanmean(G, 0)
ax.plot(Xc, gmean, color="#C1121F", lw=2.6, label="mean (10 seeds)", zorder=5)
ax.plot([], [], color="0.6", lw=0.9, label="10 seeds")
ax.axhline(0, color="k", lw=0.5, ls=":")
ax.axhline(EXP_DG, color="#2A9D8F", lw=1.2, ls="--", label=f"exp dG! = {EXP_DG}")
ax.annotate(f"dG! = {dg.mean():.1f} +/- {dg.std(ddof=1):.1f}\n"
            f"dG0 = {d0.mean():+.1f} +/- {d0.std(ddof=1):.1f}",
            xy=(0.03, 0.82), xycoords="axes fraction", fontsize=11,
            bbox=dict(boxstyle="round", fc="white", ec="0.7"))
ax.set_xlabel(r"energy gap  $\Delta\varepsilon$  (kcal/mol)")
ax.set_ylabel("EVB ground-state free energy (kcal/mol)")
ax.set_title(f"BsCM enzyme SCAAS droplet -- NO-refit transfer (alpha={ALPHA:.0f}, H12={H12:.0f})\n"
             f"water-calibrated; exp enzyme dG!=15.4 / dG0=-13.2")
ax.legend(fontsize=9, loc="upper right")
fig.tight_layout(); Path("../figures").mkdir(exist_ok=True)
out = Path("../figures/enzyme_transfer_profiles.png")
fig.savefig(out, dpi=150)
print(f"  figure -> {out}")
