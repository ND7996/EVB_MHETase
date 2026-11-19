"""Smoke tests for the SN2 walkthrough fixture and notebook.

Goals:
- The synthetic sample-campaign helper must produce analysis dicts that
  ``CampaignAnalyzer`` accepts without error.
- Every plot helper exercised in the notebook must render end-to-end on
  that synthetic data (no silent NaN-only panels).
- The committed ``.ipynb`` must parse as valid nbformat.

We don't execute the notebook in CI — ``jupyter nbconvert --execute`` is
used locally for that. These tests just guarantee the underlying data
paths are sound, which is what would break the notebook cells anyway.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pytest  # noqa: E402

from evbopenmm.analysis import (  # noqa: E402
    CampaignAnalyzer,
    plot_convergence_sweep,
    plot_sem_vs_replicate_count,
    run_convergence_sweep,
    sem_vs_replicate_count,
)

TUTORIALS_DIR = Path(__file__).resolve().parents[1] / "docs" / "tutorials"

# Make the private fixture helper importable without installing docs/ as
# a package.
if str(TUTORIALS_DIR) not in sys.path:
    sys.path.insert(0, str(TUTORIALS_DIR))

from _sample_campaign import build_synthetic_sn2_campaign  # noqa: E402


@pytest.fixture(autouse=True)
def _close_figs_between_tests():
    yield
    plt.close("all")


def test_sample_campaign_builds_two_by_two_matrix():
    cells = build_synthetic_sn2_campaign(n_replicas=3)
    assert set(cells) == {
        ("gas", "q6_legacy"),
        ("gas", "openff"),
        ("aqueous", "q6_legacy"),
        ("aqueous", "openff"),
    }
    for key, replicas in cells.items():
        assert len(replicas) == 3, f"{key!r} has wrong replica count"


def test_sample_campaign_cells_are_accepted_by_campaign_analyzer():
    cells = build_synthetic_sn2_campaign(n_replicas=4)
    campaign = CampaignAnalyzer(cells)
    assert campaign.environments == ("gas", "aqueous")
    assert campaign.parameter_lanes == ("q6_legacy", "openff")
    # Each cell: statistics, profile extraction, diagnostic extraction all work.
    for env, lane in campaign.cells:
        stats = campaign.cell_statistics(env, lane)
        assert stats.n_replicas == 4
        profiles = campaign.replica_profiles(env, lane)
        assert len(profiles) == 4
        diagnostics = campaign.replica_diagnostics(env, lane)
        assert len(diagnostics) == 4


def test_sample_campaign_dg_dagger_means_ranked_correctly_by_environment():
    """Aqueous cells must have a larger dG_dagger than gas cells, and both
    lanes within each environment must be near each other. Absolute values
    in the synthetic data are systematically under-estimated by a few
    kcal/mol (the gap grid doesn't land on the Marcus curve's exact TS
    point), so we check *ordering* rather than absolute magnitude."""
    cells = build_synthetic_sn2_campaign(n_replicas=16)
    campaign = CampaignAnalyzer(cells)
    gas_q6 = campaign.cell_statistics("gas", "q6_legacy").dg_dagger_mean_kcal_mol
    gas_off = campaign.cell_statistics("gas", "openff").dg_dagger_mean_kcal_mol
    aq_q6 = campaign.cell_statistics("aqueous", "q6_legacy").dg_dagger_mean_kcal_mol
    aq_off = campaign.cell_statistics("aqueous", "openff").dg_dagger_mean_kcal_mol
    # Each aqueous > each gas
    assert aq_q6 > gas_q6 + 8.0
    assert aq_off > gas_off + 8.0
    # Lanes within each environment close to each other (< 3 kcal/mol apart)
    assert abs(gas_q6 - gas_off) < 3.0
    assert abs(aq_q6 - aq_off) < 3.0


def test_sample_campaign_plot_overlay_and_grid_render():
    cells = build_synthetic_sn2_campaign(n_replicas=5)
    campaign = CampaignAnalyzer(cells)
    ax = campaign.plot_replica_overlay("gas", "q6_legacy")
    # 5 replica lines + 1 mean = 6
    assert len(ax.lines) == 6
    fig = campaign.plot_diagnostic_grid("aqueous", "openff", replica_index=0)
    assert len(fig.axes) == 5


def test_sample_campaign_feeds_convergence_sweep_and_sem_helpers():
    cells = build_synthetic_sn2_campaign(n_replicas=10)
    per_replica_dg = [
        a["thermochemistry"]["dg_dagger_kcal_mol"]
        for a in cells[("gas", "q6_legacy")]
    ]
    sem_record = sem_vs_replicate_count(
        per_replica_dg, random_seed=0, n_bootstrap=200
    )
    ax = plot_sem_vs_replicate_count(sem_record)
    assert len(ax.lines) >= 1

    def analyze(t: float):
        return per_replica_dg[:3]

    sweep = run_convergence_sweep(
        [1.0, 10.0, 100.0], analyze,
        x_label="t (ps)", observable_label="dG",
    )
    ax = plot_convergence_sweep(sweep)
    assert len(ax.containers) == 1


def test_notebook_file_parses_as_nbformat():
    nb_path = TUTORIALS_DIR / "sn2_analysis_walkthrough.ipynb"
    assert nb_path.exists(), "walkthrough notebook missing; run build_walkthrough.py"
    raw = json.loads(nb_path.read_text())
    assert raw.get("nbformat") == 4
    cells = raw.get("cells", [])
    assert len(cells) >= 6, "expected at least six cells in the walkthrough"
    # Must contain at least one code cell that builds the campaign.
    assert any(
        c["cell_type"] == "code" and "CampaignAnalyzer" in "".join(c.get("source", []))
        for c in cells
    )
