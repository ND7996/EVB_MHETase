"""Figures 6-7: barriers and reaction free energies of the wild type and the Pedro mutants (one replica each, no error bars).
Reads mutant_results.csv next to this script (kcal/mol; empty cell = not finished yet). Same alpha/H12 for every structure (fitted on the wild type).
Writes fig6_mutant_barplots.png (all four panels, for slides) and, for the proposal, fig6_barriers.png (a step 1, b step 2) and fig7_reaction_energies.png. Re-run after adding rows."""
import csv, pathlib, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
here = pathlib.Path(__file__).resolve().parent
rows = [r for r in csv.DictReader(open(here / "mutant_results.csv")) if all(r[k] != "" for k in ("step1_barrier", "step1_reaction", "step2_barrier", "step2_reaction"))]  # only structures with BOTH steps finished and usable
BLUE, ORANGE, GREY, INK = "#1f6fb2", "#d9822b", "#7a7a7a", "#222222"
P = {"b1": ("step1_barrier", "Step 1 (water attack): barrier", "ΔG‡ (kcal/mol)"), "b2": ("step2_barrier", "Step 2 (TPA release): barrier", "ΔG‡ (kcal/mol)"),
     "r1": ("step1_reaction", "Step 1: reaction free energy (R → I)", "ΔG (kcal/mol)"), "r2": ("step2_reaction", "Step 2: reaction free energy (I → P)", "ΔG (kcal/mol)")}
NOTE = ("One replica per bar, no error bars: differences of a few kcal/mol are unresolved. Same α and H12 for every structure (fitted on the wild type).\n"
        "Blue = wild type (dotted line); orange = mutants. Only structures with both steps finished are shown.")
def draw(ax, key, title, ylab, tag, fs):
    names = [r["variant"] for r in rows]; vals = [float(r[key]) if r[key] != "" else None for r in rows]
    wt = vals[0]; fin = [v for v in vals if v is not None]; lo, hi = min(min(fin), 0), max(max(fin), 0); pad = (hi - lo) * 0.14
    ax.set_ylim(lo - (pad if lo < 0 else 0), hi + pad)
    for i, v in enumerate(vals):
        if v is None:
            h = (hi if wt > 0 else lo) * 0.42
            ax.add_patch(Rectangle((i - 0.35, 0), 0.7, h, fill=False, ec=GREY, ls="--", lw=1.2))
            ax.text(i, h / 2, "pending", rotation=90, ha="center", va="center", fontsize=fs - 1, color=GREY)
        else:
            ax.bar(i, v, 0.7, color=BLUE if i == 0 else ORANGE, ec=INK, lw=0.8)
            d = 0.015 * (hi - lo)
            ax.text(i, v + (d if v >= 0 else -d), f"{v:.1f}", ha="center", va="bottom" if v >= 0 else "top", fontsize=fs)
    ax.axhline(wt, color=BLUE, ls=":", lw=1.3); ax.axhline(0, color=INK, lw=1)
    ax.set_xticks(range(len(names))); ax.set_xticklabels(names, rotation=45, ha="right", fontsize=fs)
    ax.set_ylabel(ylab, fontsize=fs + 1); ax.set_title(title, fontsize=fs + 2)
    ax.text(-0.09, 1.04, tag, transform=ax.transAxes, fontsize=fs + 5, fontweight="bold")
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", labelsize=fs)
def make(keys, size, fs, out, cols):
    fig, axs = plt.subplots(*cols, figsize=size, dpi=200)
    for ax, k, tag in zip(list(axs.flat) if hasattr(axs, "flat") else list(axs), keys, "abcd"): draw(ax, *P[k], tag, fs)
    fig.text(0.5, 0.004, NOTE, ha="center", fontsize=fs - 1, color=GREY, va="bottom")
    fig.tight_layout(rect=(0, 0.05 if size[0] < 12 else 0.035, 1, 1)); fig.savefig(here / out); plt.close(fig)
make(["b1", "b2", "r1", "r2"], (14, 9), 9.5, "fig6_mutant_barplots.png", (2, 2))
make(["b1", "b2"], (9, 6.8), 9.5, "fig6_barriers.png", (2, 1))
make(["r1", "r2"], (9, 6.8), 9.5, "fig7_reaction_energies.png", (2, 1))
