"""Post-hoc 2D (alpha, H12) calibration of the AQUEOUS 30A SCAAS-droplet EVB profile
(RESP charges) to the experimental water reference (dG! = 24.5, dG0 = -13.2 kcal/mol).

alpha/H12 are ANALYSIS parameters (applied to the sampled diabatic free-energy curves),
so this needs no new dynamics -- it reuses the profile already on disk. The question:
does the DROPLET require a different alpha than the periodic-PME run (RESP wanted ~104)?
If alpha moves a lot, the boundary changes the -2 water reference (PBC hypothesis alive).
If alpha stays ~104, the boundary does not change the reference (hypothesis dead)."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from evbopenmm.analysis import load_profile_raw, analyze_evb_ground

CSV = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("dfep_cmp30_pull/baseline_ww2.0/evb_profile.csv")
ALPHA_RUN = 104.0          # alpha baked into the mapping potential during sampling
EXP_DG_DAGGER, EXP_DG0 = 24.5, -13.2
PBC_RESP_ALPHA = 104.0     # what RESP wanted under periodic PME (memory)

def profile(alpha, h12):
    raw = load_profile_raw(str(CSV), alpha_run=ALPHA_RUN)
    # LIBRARY extractor -- robust rate-limiting TS + flat/multi-max flags (analyze_evb_ground,
    # commit d4df1de). Do NOT hand-roll max-minus-quartile; see the protocol.
    r = analyze_evb_ground(raw, diabatic_offsets_kcal_mol=(0.0, alpha),
                           coupling_matrix_kcal_mol=((0.0, h12), (h12, 0.0)), reference="raw")
    dg, d0 = r.get("dg_dagger_kcal_mol"), r.get("dg0_kcal_mol")
    return None if (dg is None or d0 is None) else (float(dg), float(d0))

# 2D grid search for the (alpha, H12) closest to the experimental target
alphas = np.arange(40.0, 160.1, 2.0)
h12s = np.arange(30.0, 80.1, 1.0)
best = None
for a in alphas:
    for h in h12s:
        pr = profile(a, h)
        if pr is None:
            continue
        dg, d0 = pr
        cost = (dg - EXP_DG_DAGGER) ** 2 + (d0 - EXP_DG0) ** 2
        if best is None or cost < best[0]:
            best = (cost, a, h, dg, d0)

print("=" * 68)
print("AQUEOUS 30A SCAAS-DROPLET EVB calibration (RESP charges)")
print(f"  target (exp water): dG! = {EXP_DG_DAGGER}, dG0 = {EXP_DG0} kcal/mol")
print("=" * 68)
if best is None:
    print("  no valid profile in grid -- sampling may not cover the target gap region")
else:
    _, a, h, dg, d0 = best
    print(f"  best-fit droplet:   alpha = {a:.0f}, H12 = {h:.0f}  ->  dG! = {dg:.1f}, dG0 = {d0:+.1f}")
    print(f"  periodic-PME RESP:  alpha = {PBC_RESP_ALPHA:.0f}")
    print(f"  --> alpha shift (droplet - PBC) = {a - PBC_RESP_ALPHA:+.0f} kcal/mol")
    print()
    # also report the barrier at the *frozen* PBC calibration, to see the raw BC effect
    pr_pbc = profile(PBC_RESP_ALPHA, 52.0)
    if pr_pbc:
        print(f"  droplet at PBC calib (alpha=104,H12=52): dG! = {pr_pbc[0]:.1f}, dG0 = {pr_pbc[1]:+.1f}")
    print()
    if abs(a - PBC_RESP_ALPHA) < 8:
        print("  VERDICT: alpha ~ unchanged -> boundary does NOT change the -2 water reference")
        print("           -> PBC-of-a-dianion is UNLIKELY to be the enzyme-anti-catalysis culprit")
    else:
        print("  VERDICT: alpha MOVES -> boundary DOES change the -2 water reference")
        print("           -> PBC hypothesis alive; enzyme droplet transfer worth running")

    # ---- figure: (alpha, H12) barrier-error surface with exp target + PBC/best points
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        DG = np.full((len(h12s), len(alphas)), np.nan)
        for ia, aa in enumerate(alphas):
            for ih, hh in enumerate(h12s):
                pr = profile(aa, hh)
                if pr:
                    DG[ih, ia] = pr[0]
        fig, ax = plt.subplots(figsize=(6.4, 4.6))
        im = ax.pcolormesh(alphas, h12s, DG, cmap="viridis", shading="auto")
        cs = ax.contour(alphas, h12s, DG, levels=[EXP_DG_DAGGER], colors="white", linewidths=2)
        ax.clabel(cs, fmt=f"exp dG!={EXP_DG_DAGGER}")
        ax.plot(a, h, "r*", ms=16, label=f"droplet best (alpha={a:.0f},H12={h:.0f})")
        ax.plot(PBC_RESP_ALPHA, 52.0, "wo", ms=9, mec="k", label="PBC-PME RESP (alpha=104,H12=52)")
        ax.set_xlabel("alpha / gas shift (kcal/mol)"); ax.set_ylabel("H12 (kcal/mol)")
        ax.set_title("Aqueous 30A SCAAS droplet: EVB barrier vs (alpha,H12)\nRESP charges; white=exp target")
        ax.legend(fontsize=7, loc="upper left"); fig.colorbar(im, ax=ax, label="dG! (kcal/mol)")
        fig.tight_layout(); Path("figures").mkdir(exist_ok=True)
        fig.savefig("figures/droplet_aqueous_calib.png", dpi=140)
        print("\n  figure -> figures/droplet_aqueous_calib.png")
    except Exception as e:
        print(f"  (figure skipped: {e})")
