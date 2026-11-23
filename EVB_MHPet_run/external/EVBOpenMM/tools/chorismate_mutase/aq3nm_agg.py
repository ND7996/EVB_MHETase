"""Aqvist-protocol calibration of the aqueous 30A SCAAS droplet: AVERAGE the 10 replica
diabatic free-energy profiles, fit a SINGLE (alpha, H12) to the averaged profile to
reproduce exp water (dG!=24.5, dG0=-13.2), and plot every replica's EVB ground-state
profile at that one calibration (+ the averaged profile bold).

Averaging: each replica's diabatic curves carry an arbitrary additive offset, so align by
setting the reactant diabat minimum to 0 (shift BOTH diabats equally -> preserves dG0),
interpolate onto a common gap grid, then mean across replicas.
"""
import sys, copy
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from evbopenmm.analysis import load_profile_raw, analyze_evb_ground

ROOT = Path("aq3nm_pull")
ALPHA_RUN, EXP_DG, EXP_D0 = 100.0, 24.5, -13.2
KCAL = 1.0 / 4.184
SEEDS = list(range(1, 11))

def seed_raw(s):
    return load_profile_raw(str(ROOT / f"seed_{s}" / "evb_profile.csv"), alpha_run=ALPHA_RUN)

# ---- collect aligned diabatic curves (kcal/mol) on each seed's own grid ----
curves = []
for s in SEEDS:
    raw = seed_raw(s)
    X = np.asarray(raw["gap_centers_kcal_mol"], float)
    g1 = np.asarray(raw["state_free_energies_kj_mol"][0], float) * KCAL
    g2 = np.asarray(raw["state_free_energies_kj_mol"][1], float) * KCAL
    m = np.isfinite(X) & np.isfinite(g1) & np.isfinite(g2)
    if m.sum() < 8:
        print(f"  seed {s}: too few bins, skipped"); continue
    off = np.nanmin(g1[m])            # reactant-diabat minimum -> 0 (shift both equally)
    curves.append((s, X[m], g1[m] - off, g2[m] - off))

# ---- common grid over the overlap; interpolate + average ----
lo = max(c[1].min() for c in curves); hi = min(c[1].max() for c in curves)
Xc = np.linspace(lo, hi, 240)
G1 = np.full((len(curves), Xc.size), np.nan); G2 = np.full_like(G1, np.nan)
for i, (s, X, g1, g2) in enumerate(curves):
    order = np.argsort(X)
    G1[i] = np.interp(Xc, X[order], g1[order])
    G2[i] = np.interp(Xc, X[order], g2[order])
g1_avg = np.nanmean(G1, 0); g2_avg = np.nanmean(G2, 0)

# ---- averaged "raw" dict for analyze_evb_ground ----
base = seed_raw(SEEDS[0])
def make_raw(Xgrid, ga, gb):
    r = copy.deepcopy(base)
    r["gap_centers_kcal_mol"] = list(Xgrid)
    r["state_free_energies_kj_mol"] = [list(np.asarray(ga) / KCAL), list(np.asarray(gb) / KCAL)]
    r["n_gap_bins"] = len(Xgrid)
    return r

def ground(rawobj, alpha, h12):
    res = analyze_evb_ground(rawobj, diabatic_offsets_kcal_mol=(0.0, alpha),
                             coupling_matrix_kcal_mol=((0.0, h12), (h12, 0.0)), reference="raw")
    g = np.asarray(res["evb_ground_referenced_kcal_mol"], float)
    return g

def dgs(rawobj, alpha, h12):
    """(dG!, dG0) from the LIBRARY extractor -- robust rate-limiting TS + flat/multi-max flags
    (analyze_evb_ground, commit d4df1de). Do NOT hand-roll max-minus-quartile; see the protocol."""
    res = analyze_evb_ground(rawobj, diabatic_offsets_kcal_mol=(0.0, alpha),
                             coupling_matrix_kcal_mol=((0.0, h12), (h12, 0.0)), reference="raw")
    dg, d0 = res.get("dg_dagger_kcal_mol"), res.get("dg0_kcal_mol")
    return None if (dg is None or d0 is None) else (float(dg), float(d0))

avg_raw = make_raw(Xc, g1_avg, g2_avg)

# ---- fit ONE (alpha, H12) to the AVERAGED profile ----
best = None
for a in np.arange(40, 160.1, 1.0):
    for h in np.arange(30, 80.1, 1.0):
        b = dgs(avg_raw, a, h)
        if b is None:
            continue
        cost = (b[0] - EXP_DG) ** 2 + (b[1] - EXP_D0) ** 2
        if best is None or cost < best[0]:
            best = (cost, a, h, b[0], b[1])
_, A, H, DG, D0 = best
print("=" * 62)
print("AQVIST-PROTOCOL calibration on the AVERAGED 10-replica profile")
print(f"  fitted alpha = {A:.0f}   H12 = {H:.0f}")
print(f"  averaged profile: dG! = {DG:.1f}  dG0 = {D0:+.1f}   (exp 24.5 / -13.2)")
print(f"  OPLS aqueous reference (full OPLS-AA/M, genuine ffld LJ)")
print("=" * 62)

# ---- per-seed barriers AT THE SINGLE (A,H) calibration (spread at fixed calib) ----
seed_dg = []
for (s, X, g1, g2) in curves:
    b = dgs(make_raw(X, g1, g2), A, H)
    if b:
        seed_dg.append((s, *b))
        print(f"  seed {s:2d} @ (a={A:.0f},H={H:.0f}): dG!={b[0]:5.1f}  dG0={b[1]:+6.1f}")
dg_arr = np.array([r[1] for r in seed_dg]); d0s = np.array([r[2] for r in seed_dg])
print(f"  spread @ fixed calib: dG! = {dg_arr.mean():.1f} +/- {dg_arr.std(ddof=1):.1f}   "
      f"dG0 = {d0s.mean():+.1f} +/- {d0s.std(ddof=1):.1f}")

# ---- figure: reactive (ground-state) profiles at the single calibration ----
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=(7.2, 5.0))
for (s, X, g1, g2) in curves:
    g = ground(make_raw(X, g1, g2), A, H)
    order = np.argsort(X)
    ax.plot(X[order], g[order], color="0.6", lw=0.9, alpha=0.75)
gavg = ground(avg_raw, A, H)
ax.plot(Xc, gavg, color="#C1121F", lw=2.6, label="averaged (Aqvist)", zorder=5)
ax.plot([], [], color="0.6", lw=0.9, label="10 replicas")
gi = gavg[np.isfinite(gavg)]; react = gi[:max(2, len(gi)//4)].min()
ax.axhline(react, color="k", lw=0.5, ls=":")
ax.annotate(f"dG! = {DG:.1f}", xy=(0.5, 0.92), xycoords="axes fraction", ha="center", fontsize=11)
ax.annotate(f"dG0 = {D0:+.1f}", xy=(0.82, 0.35), xycoords="axes fraction", ha="center", fontsize=11)
ax.set_xlabel("energy gap  $\\Delta\\varepsilon$  (kcal/mol)")
ax.set_ylabel("EVB ground-state free energy (kcal/mol)")
ax.set_title(f"Aqueous 30A SCAAS droplet — reaction curves (full OPLS, 3nm cutoff, 1fs)\n"
             f"single Aqvist calibration: alpha={A:.0f}, H12={H:.0f}  (exp 24.5/-13.2)")
ax.legend(fontsize=9)
fig.tight_layout(); Path("figures").mkdir(exist_ok=True)
fig.savefig("figures/opls_aqueous_reaction_curves_3nm.png", dpi=150)
print("  figure -> figures/opls_aqueous_reaction_curves_3nm.png")
