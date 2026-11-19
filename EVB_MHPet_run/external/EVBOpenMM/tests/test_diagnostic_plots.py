"""Regression tests for EVB diagnostic-plot helpers.

Axis-level assertions only — we check that each helper plots the correct
data onto the expected number of lines/bars, sets sensible labels and
titles, and rejects invalid inputs. No image diffing.
"""
from __future__ import annotations

import math

import matplotlib

matplotlib.use("Agg")  # headless-friendly; must happen before pyplot import
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

from evbopenmm.analysis.diagnostic_plots import (  # noqa: E402
    plot_forward_reverse_residual,
    plot_gap_histogram,
    plot_profile_curve,
    plot_replica_profile_overlay,
    plot_state_energy_vs_lambda,
    plot_window_overlap,
    render_diagnostic_grid,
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
    """Keep matplotlib's global state from leaking across tests."""
    yield
    plt.close("all")


# --------------------------------------------------------------------- fixtures

def _profile_record(state_name="evb_ground", bin_counts=(1, 2, 3, 2)):
    return ProfileCurve(
        gap_centers_kcal_mol=(-4.5, -1.5, 1.5, 4.5),
        free_energy_kcal_mol=(2.0, 1.0, 0.0, 0.5),
        bin_counts=bin_counts,
        state_name=state_name,
        normalization="rs",
    )


def _overlap_record():
    return WindowOverlap(
        lambda_values=(1.0, 0.5, 0.0),
        mean_gap_kcal_mol=(-5.0, 0.0, 5.0),
        reference_state_name="reactant",
    )


def _fwd_rev_record():
    return ForwardReverseResidual(
        window_index=(0, 1, 2),
        forward_edge_dg_kcal_mol=(0.4, 0.3, 0.5),
        reverse_edge_dg_kcal_mol=(0.5, 0.3, 0.6),
        residual_kcal_mol=(-0.1, 0.0, -0.1),
    )


def _state_energy_record():
    return StateEnergyVsLambda(
        lambda_values=(1.0, 0.5, 0.0),
        state_names=("reactant", "product"),
        mean_energies_kcal_mol={
            "reactant": (-9.0, -3.0, 1.0),
            "product": (1.0, -5.0, -9.0),
        },
        reference_state_name="reactant",
    )


def _synthetic_analysis_dict():
    """Minimal analysis-dict shape for render_diagnostic_grid."""
    def _sample(energies):
        return FEPSampleRecord(
            md_step=0,
            effective_energy_kj_mol=0.0,
            reaction_coordinate_kj_mol=0.0,
            state_energies_kj_mol=tuple(energies),
        )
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
        for i, (lr, lp, mrc) in enumerate([(1.0, 0.0, -5.0), (0.5, 0.5, 0.0), (0.0, 1.0, 5.0)])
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
            "state_free_energies_rs_normalized_kcal_mol": {
                "reactant": (1.0, 0.0, -1.0, -0.5),
                "product": (1.5, 1.0, 0.5, 0.0),
                "evb_ground": (2.0, 1.0, 0.0, 0.5),
            },
        },
    }


# --------------------------------------------------------------------- profile

def test_plot_profile_curve_draws_one_line_with_record_data():
    ax = plot_profile_curve(_profile_record())
    assert len(ax.lines) == 1
    x, y = ax.lines[0].get_data()
    np.testing.assert_allclose(x, (-4.5, -1.5, 1.5, 4.5))
    np.testing.assert_allclose(y, (2.0, 1.0, 0.0, 0.5))
    assert "evb_ground" in ax.get_title()


def test_plot_profile_curve_accepts_none_values_as_nan():
    rec = ProfileCurve(
        gap_centers_kcal_mol=(-1.0, 0.0, 1.0),
        free_energy_kcal_mol=(None, 0.0, 0.5),
        bin_counts=(0, 5, 5),
        state_name="x",
        normalization="min",
    )
    ax = plot_profile_curve(rec)
    _, y = ax.lines[0].get_data()
    assert math.isnan(y[0])
    np.testing.assert_allclose(y[1:], (0.0, 0.5))


def test_plot_profile_curve_uses_provided_axis():
    fig, ax = plt.subplots()
    returned = plot_profile_curve(_profile_record(), ax=ax)
    assert returned is ax
    plt.close(fig)


# --------------------------------------------------------------------- histogram

def test_plot_gap_histogram_emits_one_bar_per_bin():
    ax = plot_gap_histogram(_profile_record())
    assert len(ax.patches) == 4  # 4 bars
    heights = [p.get_height() for p in ax.patches]
    assert heights == [1, 2, 3, 2]


# --------------------------------------------------------------------- overlap

def test_plot_window_overlap_draws_one_line_with_lambda_x_axis():
    ax = plot_window_overlap(_overlap_record())
    x, y = ax.lines[0].get_data()
    np.testing.assert_allclose(x, (1.0, 0.5, 0.0))
    np.testing.assert_allclose(y, (-5.0, 0.0, 5.0))
    assert "reactant" in ax.get_xlabel()


# --------------------------------------------------------------------- fwd/rev

def test_plot_forward_reverse_residual_has_zero_axhline_and_data_line():
    ax = plot_forward_reverse_residual(_fwd_rev_record())
    # axhline + data line = 2 lines
    assert len(ax.lines) == 2
    # The data line has the residual values
    data_lines = [ln for ln in ax.lines if ln.get_marker() == "o"]
    assert len(data_lines) == 1
    _, y = data_lines[0].get_data()
    np.testing.assert_allclose(y, (-0.1, 0.0, -0.1))


# --------------------------------------------------------------------- state energy

def test_plot_state_energy_vs_lambda_draws_one_line_per_state():
    ax = plot_state_energy_vs_lambda(_state_energy_record())
    assert len(ax.lines) == 2
    labels = {ln.get_label() for ln in ax.lines}
    assert labels == {"reactant", "product"}


def test_plot_state_energy_vs_lambda_filters_by_state_names():
    ax = plot_state_energy_vs_lambda(_state_energy_record(), state_names=["product"])
    assert len(ax.lines) == 1
    assert ax.lines[0].get_label() == "product"


def test_plot_state_energy_vs_lambda_rejects_unknown_state():
    with pytest.raises(ValueError, match="not present"):
        plot_state_energy_vs_lambda(_state_energy_record(), state_names=["bogus"])


# --------------------------------------------------------------------- replica overlay

def test_plot_replica_profile_overlay_draws_replica_and_mean_lines():
    records = [
        _profile_record(),
        ProfileCurve(
            gap_centers_kcal_mol=(-4.5, -1.5, 1.5, 4.5),
            free_energy_kcal_mol=(2.2, 1.1, 0.0, 0.6),
            bin_counts=(1, 2, 3, 2),
            state_name="evb_ground",
            normalization="rs",
        ),
        ProfileCurve(
            gap_centers_kcal_mol=(-4.5, -1.5, 1.5, 4.5),
            free_energy_kcal_mol=(1.8, 0.9, 0.0, 0.4),
            bin_counts=(1, 2, 3, 2),
            state_name="evb_ground",
            normalization="rs",
        ),
    ]
    ax = plot_replica_profile_overlay(records)
    # 3 replica traces + 1 mean = 4 lines
    assert len(ax.lines) == 4
    # The mean line has label "mean (N=3)"
    mean_lines = [ln for ln in ax.lines if ln.get_label().startswith("mean")]
    assert len(mean_lines) == 1
    _, mean_y = mean_lines[0].get_data()
    np.testing.assert_allclose(mean_y, (2.0, 1.0, 0.0, 0.5))


def test_plot_replica_profile_overlay_without_mean_draws_only_replicas():
    records = [_profile_record(), _profile_record()]
    ax = plot_replica_profile_overlay(records, show_mean=False)
    assert len(ax.lines) == 2


def test_plot_replica_profile_overlay_rejects_empty_input():
    with pytest.raises(ValueError, match="non-empty"):
        plot_replica_profile_overlay([])


def test_plot_replica_profile_overlay_rejects_mismatched_gap_centers():
    a = _profile_record()
    b = ProfileCurve(
        gap_centers_kcal_mol=(-1.0, 0.0, 1.0),  # different length
        free_energy_kcal_mol=(0.0, 0.0, 0.0),
        bin_counts=(1, 1, 1),
        state_name="evb_ground",
        normalization="rs",
    )
    with pytest.raises(ValueError, match="identical gap_centers"):
        plot_replica_profile_overlay([a, b])


# --------------------------------------------------------------------- grid

def test_render_diagnostic_grid_builds_five_axes():
    fig = render_diagnostic_grid(_synthetic_analysis_dict())
    assert len(fig.axes) == 5
    titles = [ax.get_title() for ax in fig.axes]
    # Five distinct panel titles present
    assert any("Free-energy profile" in t for t in titles)
    assert any("Gap histogram" in t for t in titles)
    assert any("Window overlap" in t for t in titles)
    assert any("Forward/reverse" in t for t in titles)
    assert any("mean energy" in t for t in titles)


def test_render_diagnostic_grid_accepts_supplied_figure():
    my_fig = plt.figure(figsize=(10, 8))
    returned = render_diagnostic_grid(_synthetic_analysis_dict(), figure=my_fig)
    assert returned is my_fig
    assert len(returned.axes) == 5
