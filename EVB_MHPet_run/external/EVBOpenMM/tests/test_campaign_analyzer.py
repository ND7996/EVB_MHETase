"""Regression tests for the CampaignAnalyzer class.

Tests use a minimal synthetic matrix of analysis dicts (2 environments × 2
parameter lanes × 3 replicas) to verify extraction, aggregation, caching,
and error paths. No simulations, no filesystem.
"""
from __future__ import annotations

import copy
import math

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pytest  # noqa: E402

from evbopenmm.analysis.campaign import (  # noqa: E402
    CampaignAnalyzer,
    CellStatistics,
    ReplicaDiagnostics,
)
from evbopenmm.analysis.diagnostic_records import (  # noqa: E402
    ForwardReverseResidual,
    ProfileCurve,
    StateEnergyVsLambda,
    WindowOverlap,
)
from evbopenmm.models import FEPSampleRecord, FEPWindowRecord  # noqa: E402


@pytest.fixture(autouse=True)
def _close_figs_between_tests():
    yield
    plt.close("all")


def _sample(energies):
    return FEPSampleRecord(
        md_step=0,
        effective_energy_kj_mol=0.0,
        reaction_coordinate_kj_mol=0.0,
        state_energies_kj_mol=tuple(energies),
    )


def _synthetic_analysis(*, dg_dagger, dg0):
    """One replica's worth of analysis-dict shape."""
    windows = (
        FEPWindowRecord(index=0, lambda_values=(1.0, 0.0),
                        samples=(_sample([-10.0, 0.0]), _sample([-8.0, 2.0]))),
        FEPWindowRecord(index=1, lambda_values=(0.5, 0.5),
                        samples=(_sample([-4.0, -4.0]), _sample([-2.0, -6.0]))),
        FEPWindowRecord(index=2, lambda_values=(0.0, 1.0),
                        samples=(_sample([2.0, -8.0]), _sample([0.0, -10.0]))),
    )
    summaries = tuple(
        {
            "index": i,
            "lambda_values": {"reactant": lr, "product": lp},
            "n_samples": 2,
            "mean_reaction_coordinate_kcal_mol": mrc,
            "cumulative_forward_kcal_mol": 0.0,
            "cumulative_reverse_kcal_mol": 0.0,
            "cumulative_average_kcal_mol": 0.0,
        }
        for i, (lr, lp, mrc) in enumerate(
            [(1.0, 0.0, -5.0), (0.5, 0.5, 0.0), (0.0, 1.0, 5.0)]
        )
    )
    return {
        "state_names": ("reactant", "product"),
        "energy_unit": "kcal/mol",
        "kT_kcal_mol": 0.592,
        "skip_samples": 0,
        "windows": windows,
        "window_summaries": summaries,
        "fep": {
            "forward_edge_dg_kcal_mol": (0.4, 0.3),
            "reverse_edge_dg_kcal_mol": (0.5, 0.3),
        },
        "profile": {
            "gap_edges_kcal_mol": (-6.0, -3.0, 0.0, 3.0, 6.0),
            "gap_centers_kcal_mol": (-4.5, -1.5, 1.5, 4.5),
            "bin_counts": (1, 2, 2, 1),
            "state_free_energies_kcal_mol": {
                "reactant": (-1.0, -2.0, -3.0, -2.5),
                "product": (1.0, 0.5, 0.0, -0.5),
                "evb_ground": (-1.5, -2.5, -3.5, -3.0),
            },
            "state_free_energies_min_normalized_kcal_mol": {
                "reactant": (2.0, 1.0, 0.0, 0.5),
                "product": (1.5, 1.0, 0.5, 0.0),
                "evb_ground": (2.0, 1.0, 0.0, 0.5),
            },
            "state_free_energies_referenced_kcal_mol": {
                "reactant": (1.0, 0.0, -1.0, -0.5),
                "product": (1.5, 1.0, 0.5, 0.0),
                "evb_ground": (2.0, 1.0, 0.0, 0.5),
            },
        },
        "thermochemistry": {
            "reactant": None,
            "product": None,
            "transition_states": (),
            "dg_dagger_kcal_mol": dg_dagger,
            "dg0_kcal_mol": dg0,
            "warnings": (),
        },
    }


def _cell_replicas(dg_dagger_values, dg0_values):
    return tuple(
        _synthetic_analysis(dg_dagger=dg, dg0=dg0)
        for dg, dg0 in zip(dg_dagger_values, dg0_values)
    )


def _build_campaign():
    cells = {
        ("gas", "q6_legacy"): _cell_replicas([13.8, 14.0, 14.2], [0.0, 0.0, 0.1]),
        ("gas", "openff"): _cell_replicas([12.5, 13.0, 13.5], [0.0, 0.1, -0.1]),
        ("aqueous", "q6_legacy"): _cell_replicas([26.0, 26.5, 27.0], [-0.1, 0.0, 0.1]),
        ("aqueous", "openff"): _cell_replicas([24.0, 25.0, 26.0], [0.0, -0.1, 0.1]),
    }
    return CampaignAnalyzer(cells)


# --------------------------------------------------------------------- construction

def test_campaign_infers_environments_and_parameter_lanes_in_insertion_order():
    camp = _build_campaign()
    assert camp.environments == ("gas", "aqueous")
    assert camp.parameter_lanes == ("q6_legacy", "openff")
    assert camp.cells == (
        ("gas", "q6_legacy"),
        ("gas", "openff"),
        ("aqueous", "q6_legacy"),
        ("aqueous", "openff"),
    )
    assert camp.n_replicas("gas", "q6_legacy") == 3


def test_campaign_rejects_empty_construction():
    with pytest.raises(ValueError, match="at least one"):
        CampaignAnalyzer({})


def test_campaign_rejects_empty_cell():
    with pytest.raises(ValueError, match="no replica analyses"):
        CampaignAnalyzer({("gas", "q6"): []})


def test_campaign_rejects_malformed_key():
    with pytest.raises(ValueError, match="2-tuple"):
        CampaignAnalyzer({"gas": [_synthetic_analysis(dg_dagger=10.0, dg0=0.0)]})  # type: ignore[dict-item]


# --------------------------------------------------------------------- extraction

def test_replica_profiles_returns_one_record_per_replica():
    camp = _build_campaign()
    profiles = camp.replica_profiles("gas", "q6_legacy")
    assert len(profiles) == 3
    for rec in profiles:
        assert isinstance(rec, ProfileCurve)
        assert rec.state_name == "evb_ground"
        assert rec.normalization == "raw"


def test_replica_profiles_honors_state_name_and_normalization_kwargs():
    camp = _build_campaign()
    profiles = camp.replica_profiles(
        "gas", "openff", state_name="reactant", normalization="referenced"
    )
    assert all(rec.state_name == "reactant" for rec in profiles)
    assert all(rec.normalization == "referenced" for rec in profiles)


def test_replica_diagnostics_bundles_all_four_record_types():
    camp = _build_campaign()
    bundles = camp.replica_diagnostics("aqueous", "openff")
    assert len(bundles) == 3
    for bundle in bundles:
        assert isinstance(bundle, ReplicaDiagnostics)
        assert isinstance(bundle.profile, ProfileCurve)
        assert isinstance(bundle.window_overlap, WindowOverlap)
        assert isinstance(bundle.forward_reverse, ForwardReverseResidual)
        assert isinstance(bundle.state_energy, StateEnergyVsLambda)


def test_cell_statistics_reports_mean_and_sem():
    camp = _build_campaign()
    stats = camp.cell_statistics("gas", "q6_legacy")
    assert isinstance(stats, CellStatistics)
    assert stats.n_replicas == 3
    # dg_dagger values are 13.8, 14.0, 14.2 → mean 14.0, std 0.2
    assert stats.dg_dagger_mean_kcal_mol == pytest.approx(14.0, abs=1e-12)
    assert stats.dg_dagger_sem_kcal_mol == pytest.approx(
        0.2 / math.sqrt(3), rel=1e-12
    )


def test_cell_statistics_with_missing_dg_dagger_returns_nan():
    """If a replica's dg_dagger is None, it's excluded from stats."""
    analyses = [
        _synthetic_analysis(dg_dagger=None, dg0=None),
        _synthetic_analysis(dg_dagger=None, dg0=None),
    ]
    camp = CampaignAnalyzer({("gas", "q6"): analyses})
    stats = camp.cell_statistics("gas", "q6")
    assert math.isnan(stats.dg_dagger_mean_kcal_mol)
    assert math.isnan(stats.dg_dagger_sem_kcal_mol)


# --------------------------------------------------------------------- caching

def test_repeated_calls_return_cached_tuples():
    camp = _build_campaign()
    a = camp.replica_profiles("gas", "q6_legacy")
    b = camp.replica_profiles("gas", "q6_legacy")
    assert a is b  # identical tuple returned, not recomputed
    c = camp.replica_diagnostics("gas", "q6_legacy")
    d = camp.replica_diagnostics("gas", "q6_legacy")
    assert c is d


def test_different_state_name_yields_distinct_cached_result():
    camp = _build_campaign()
    ground = camp.replica_profiles("gas", "q6_legacy", state_name="evb_ground")
    reactant = camp.replica_profiles("gas", "q6_legacy", state_name="reactant")
    assert ground is not reactant
    assert ground[0].state_name != reactant[0].state_name


# --------------------------------------------------------------------- plot helpers

def test_plot_replica_overlay_returns_axis_with_traces_and_mean():
    camp = _build_campaign()
    ax = camp.plot_replica_overlay("gas", "q6_legacy")
    # 3 replica traces + 1 mean = 4 lines
    assert len(ax.lines) == 4
    assert "gas" in ax.get_title() and "q6_legacy" in ax.get_title()


def test_plot_diagnostic_grid_builds_five_axes_for_chosen_replica():
    camp = _build_campaign()
    fig = camp.plot_diagnostic_grid("aqueous", "openff", replica_index=1)
    assert len(fig.axes) == 5


def test_plot_diagnostic_grid_rejects_out_of_range_replica_index():
    camp = _build_campaign()
    with pytest.raises(ValueError, match="out of range"):
        camp.plot_diagnostic_grid("gas", "q6_legacy", replica_index=99)


def test_unknown_cell_raises_key_error():
    camp = _build_campaign()
    with pytest.raises(KeyError, match="No cell"):
        camp.replica_profiles("gas", "bogus_lane")
    with pytest.raises(KeyError, match="No cell"):
        camp.cell_statistics("vacuum", "q6_legacy")
