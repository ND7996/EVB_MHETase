"""Build script for ``sn2_analysis_walkthrough.ipynb``.

Run this to regenerate the notebook from the structured cell definitions
below. The notebook itself is the canonical committed artifact — this
script is just the maintainable source for it.

Usage::

    python docs/tutorials/build_walkthrough.py
"""
from __future__ import annotations

from pathlib import Path

import nbformat as nbf


NOTEBOOK_PATH = Path(__file__).with_name("sn2_analysis_walkthrough.ipynb")


def _md(source: str) -> nbf.NotebookNode:
    return nbf.v4.new_markdown_cell(source.strip() + "\n")


def _code(source: str) -> nbf.NotebookNode:
    return nbf.v4.new_code_cell(source.strip() + "\n")


def build_notebook() -> nbf.NotebookNode:
    nb = nbf.v4.new_notebook()
    nb.metadata = {
        "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
        "language_info": {"name": "python"},
    }
    nb.cells = [
        _md(
            """
# SN2 transferability walkthrough

This walkthrough exercises every analysis helper in
`evbopenmm.analysis` against a *synthetic* 2-environment × 2-parameter-lane
campaign for the identity SN2 reaction `Cl⁻ + CH₃Cl → ClCH₃ + Cl⁻`. It
is a notebook-template: once you have real Phase-0 and production runs
in hand, replace `build_synthetic_sn2_campaign(...)` with a loader for
your actual campaign outputs and every section below renders against
those numbers instead.

Reference barriers we target (canonical literature values):

| Environment | ΔG‡ (kcal/mol) | ΔG₀ (kcal/mol) |
|---|---|---|
| Gas phase (Cl⁻ + CH₃Cl) | 13.9 | 0.0 (symmetric) |
| Aqueous solution | 26.6 | 0.0 |

Two parameter lanes are compared: **`q6_legacy`** (OPLS-AA + Morse +
softpair, inherited from the C29 validation campaign) and **`openff`**
(the same solute re-parameterised from OpenFF). The same EVB engine
(EVBOpenMM on OpenMM) drives both; Q6 is not involved in the runs.
"""
        ),
        _md("## 1 — Build the campaign"),
        _code(
            """
import sys
from pathlib import Path

# Make the synthetic-data helper importable when running from a cloned
# repository without installing the tutorials as a package.
sys.path.insert(0, str(Path.cwd() / "docs" / "tutorials"))

from _sample_campaign import build_synthetic_sn2_campaign

from evbopenmm.analysis import CampaignAnalyzer

cells = build_synthetic_sn2_campaign(n_replicas=12)
campaign = CampaignAnalyzer(cells)
print("environments   :", campaign.environments)
print("parameter_lanes:", campaign.parameter_lanes)
print("cells          :", campaign.cells)
"""
        ),
        _md("## 2 — Per-cell free-energy profile overlays"),
        _md(
            """
Each cell's 12 replicas are overlaid; the black line is the mean and
the shaded band is ±1σ across replicas. Watch for:

- **Tight band** → good convergence. The EVB literature rule of thumb
  is σ(ΔG‡) < 1 kcal/mol.
- **Asymmetric left/right basins** → the reaction is being pushed
  off the symmetric SN2 trajectory — a sampling red flag.
"""
        ),
        _code(
            """
import matplotlib.pyplot as plt

fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True, sharey=True)
for (env, lane), ax in zip(campaign.cells, axes.flat):
    campaign.plot_replica_overlay(env, lane, ax=ax)
fig.tight_layout()
"""
        ),
        _md("## 3 — Thermochemistry summary across cells"),
        _md(
            """
`campaign.cell_statistics` reports the mean and SEM of ΔG‡ and ΔG₀
across each cell's replicas. This is the headline table for the study.
"""
        ),
        _code(
            """
print(f"{'env':>10s} {'lane':>12s}  {'N':>3s}  {'dG^ ± SEM':>18s}   {'dG0 ± SEM':>18s}")
for env, lane in campaign.cells:
    s = campaign.cell_statistics(env, lane)
    print(
        f"{env:>10s} {lane:>12s}  {s.n_replicas:>3d}  "
        f"{s.dg_dagger_mean_kcal_mol:>+9.2f} ± {s.dg_dagger_sem_kcal_mol:<.2f}   "
        f"{s.dg0_mean_kcal_mol:>+9.2f} ± {s.dg0_sem_kcal_mol:<.2f}"
    )
"""
        ),
        _md("## 4 — Per-replica diagnostic grid (Fig-10-style)"),
        _md(
            """
For every replica you can render the five-panel health check: free-
energy profile, gap histogram, per-window mean gap (binning overlap),
forward/reverse FEP residual, and per-state mean energy across the λ
ladder. Here we pick one replica from the aqueous / q6_legacy cell.
"""
        ),
        _code(
            """
fig = campaign.plot_diagnostic_grid("aqueous", "q6_legacy", replica_index=0)
fig.set_size_inches(12, 9)
"""
        ),
        _md("## 5 — Convergence sweep (Fig-9-style)"),
        _md(
            """
Here we simulate the effect of increasing sampling time per λ window
on the measured ΔG‡. In a real study this comes from running the engine
at several production lengths; here the sweep function is given a
deterministic fake that returns values asymptoting toward 14 kcal/mol.
"""
        ),
        _code(
            """
import numpy as np

from evbopenmm.analysis import (
    run_convergence_sweep,
    plot_convergence_sweep,
    sem_vs_replicate_count,
    plot_sem_vs_replicate_count,
)

rng = np.random.default_rng(7)
asymptote = 14.0
def fake_analyze(t_ps: float) -> list[float]:
    # Mocks dG^ converging as asymptote + decaying_noise(t_ps).
    scale = 6.0 / max(t_ps, 1.0)
    return [asymptote + rng.normal(0.0, scale) for _ in range(5)]

sweep = run_convergence_sweep(
    [1.0, 10.0, 50.0, 100.0, 300.0],
    fake_analyze,
    x_label="Sampling time per λ window (ps)",
    observable_label=r"$\\Delta G^\\ddagger$ (kcal/mol)",
)
ax = plot_convergence_sweep(sweep)
ax.axhline(asymptote, color="0.5", linestyle="--", linewidth=0.5)
"""
        ),
        _md("## 6 — SEM scaling with N replicates (Fig-9 panel D)"),
        _md(
            """
For a fixed simulation protocol, the SEM of ΔG‡ falls as ``c/√N``. This
curve tells you how many replicas to run for your target precision.
"""
        ),
        _code(
            """
# Take one cell's dG^ values as the replica pool.
per_replica_dg = [
    a["thermochemistry"]["dg_dagger_kcal_mol"]
    for a in cells[("gas", "q6_legacy")]
]
sem_record = sem_vs_replicate_count(
    per_replica_dg,
    random_seed=0,
    n_bootstrap=500,
    observable_label=r"$\\Delta G^\\ddagger$",
)
plot_sem_vs_replicate_count(sem_record);
"""
        ),
        _md("## 7 — What's next"),
        _md(
            """
When you run real simulations, replace the `build_synthetic_sn2_campaign`
call in Section 1 with a loader that constructs the same
`{(env, lane): [analysis_dict, ...]}` dictionary from your Phase 0 /
production outputs. Every subsequent section renders unchanged.

The main remaining analysis we haven't wired to a convenience method is
**transferability prediction**: fit H₁₂ and α on the gas lane, then
re-analyze the aqueous lane *without refitting* using those parameters
to get the predicted aqueous ΔG‡. That requires the window-record
serialisation story to be settled; `fit_evb_parameters_nstate` already
does the fit, and `analyze_evb_profile_records` already does the
constrained re-analysis. Stitch them via the existing functional API
for now.
"""
        ),
    ]
    return nb


def main() -> None:
    nb = build_notebook()
    NOTEBOOK_PATH.write_text(nbf.writes(nb))
    print(f"wrote {NOTEBOOK_PATH}")


if __name__ == "__main__":
    main()
