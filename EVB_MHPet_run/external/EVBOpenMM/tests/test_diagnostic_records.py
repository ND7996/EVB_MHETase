"""Regression tests for EVB diagnostic-record factories.

Constructs a synthetic ``analyze_evb_profile_records``-shaped dict (with raw
window records for the one panel that needs them) and verifies each
``@classmethod from_analysis`` factory picks the right slice of the data and
computes derived fields correctly.
"""
from __future__ import annotations

import math

import pytest

from evbopenmm.analysis.diagnostic_records import (
    ForwardReverseResidual,
    ProfileCurve,
    StateEnergyVsLambda,
    WindowOverlap,
)
from evbopenmm.models import FEPSampleRecord, FEPWindowRecord


def _make_sample(state_energies_kj_mol, md_step=0):
    return FEPSampleRecord(
        md_step=md_step,
        effective_energy_kj_mol=0.0,
        reaction_coordinate_kj_mol=0.0,
        state_energies_kj_mol=tuple(state_energies_kj_mol),
    )


def _make_window(index, lambda_values, samples):
    return FEPWindowRecord(
        index=index,
        lambda_values=tuple(lambda_values),
        samples=tuple(samples),
    )


def _synthetic_analysis():
    """Two-state toy analysis: 3 windows, 2 samples each, 4 gap bins."""
    state_names = ("reactant", "product")
    windows = (
        _make_window(0, (1.0, 0.0), [_make_sample([-10.0, 0.0]), _make_sample([-8.0, 2.0])]),
        _make_window(1, (0.5, 0.5), [_make_sample([-4.0, -4.0]), _make_sample([-2.0, -6.0])]),
        _make_window(2, (0.0, 1.0), [_make_sample([2.0, -8.0]), _make_sample([0.0, -10.0])]),
    )
    window_summaries = (
        {
            "index": 0,
            "lambda_values": {"reactant": 1.0, "product": 0.0},
            "n_samples": 2,
            "mean_reaction_coordinate_kcal_mol": -5.0,
            "cumulative_forward_kcal_mol": 0.0,
            "cumulative_reverse_kcal_mol": 0.0,
            "cumulative_average_kcal_mol": 0.0,
        },
        {
            "index": 1,
            "lambda_values": {"reactant": 0.5, "product": 0.5},
            "n_samples": 2,
            "mean_reaction_coordinate_kcal_mol": 0.0,
            "cumulative_forward_kcal_mol": 0.5,
            "cumulative_reverse_kcal_mol": 0.3,
            "cumulative_average_kcal_mol": 0.4,
        },
        {
            "index": 2,
            "lambda_values": {"reactant": 0.0, "product": 1.0},
            "n_samples": 2,
            "mean_reaction_coordinate_kcal_mol": 5.0,
            "cumulative_forward_kcal_mol": 1.0,
            "cumulative_reverse_kcal_mol": 0.8,
            "cumulative_average_kcal_mol": 0.9,
        },
    )
    return {
        "state_names": state_names,
        "energy_unit": "kcal/mol",
        "kT_kcal_mol": 0.592,
        "skip_samples": 0,
        "windows": windows,
        "window_summaries": window_summaries,
        "fep": {
            "forward_edge_dg_kcal_mol": (0.4, 0.3),
            "reverse_edge_dg_kcal_mol": (0.5, 0.3),
            "cumulative_forward_kcal_mol": (0.0, 0.4, 0.7),
            "cumulative_reverse_kcal_mol": (0.0, 0.5, 0.8),
            "cumulative_average_kcal_mol": (0.0, 0.45, 0.75),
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
            "dg_dagger_kcal_mol": None,
            "dg0_kcal_mol": None,
            "warnings": (),
        },
    }


# --------------------------------------------------------------------- ProfileCurve

def test_profile_curve_defaults_to_raw_ground_state():
    analysis = _synthetic_analysis()
    curve = ProfileCurve.from_analysis(analysis)
    assert curve.state_name == "evb_ground"
    assert curve.normalization == "raw"
    assert curve.free_energy_kcal_mol == (-1.5, -2.5, -3.5, -3.0)
    assert curve.gap_centers_kcal_mol == (-4.5, -1.5, 1.5, 4.5)
    assert curve.bin_counts == (1, 2, 2, 1)


def test_profile_curve_picks_right_state_and_normalization():
    analysis = _synthetic_analysis()
    curve = ProfileCurve.from_analysis(
        analysis, state_name="reactant", normalization="referenced"
    )
    assert curve.state_name == "reactant"
    assert curve.normalization == "referenced"
    assert curve.free_energy_kcal_mol == (1.0, 0.0, -1.0, -0.5)


def test_profile_curve_rejects_unknown_state():
    analysis = _synthetic_analysis()
    with pytest.raises(ValueError, match="not found in profile"):
        ProfileCurve.from_analysis(analysis, state_name="bogus")


def test_profile_curve_rejects_unknown_normalization():
    analysis = _synthetic_analysis()
    with pytest.raises(ValueError, match="Unknown normalization"):
        ProfileCurve.from_analysis(analysis, normalization="nonsense")  # type: ignore[arg-type]


# --------------------------------------------------------------------- WindowOverlap

def test_window_overlap_matches_summary_entries():
    analysis = _synthetic_analysis()
    overlap = WindowOverlap.from_analysis(analysis)
    assert overlap.reference_state_name == "reactant"
    assert overlap.lambda_values == (1.0, 0.5, 0.0)
    assert overlap.mean_gap_kcal_mol == (-5.0, 0.0, 5.0)


def test_window_overlap_picks_alternate_reference_state():
    analysis = _synthetic_analysis()
    overlap = WindowOverlap.from_analysis(analysis, reference_state_index=1)
    assert overlap.reference_state_name == "product"
    assert overlap.lambda_values == (0.0, 0.5, 1.0)


def test_window_overlap_rejects_out_of_range_reference():
    analysis = _synthetic_analysis()
    with pytest.raises(ValueError, match="out of range"):
        WindowOverlap.from_analysis(analysis, reference_state_index=5)


# --------------------------------------------------------------------- ForwardReverseResidual

def test_forward_reverse_residual_elementwise():
    analysis = _synthetic_analysis()
    fr = ForwardReverseResidual.from_analysis(analysis)
    assert fr.forward_edge_dg_kcal_mol == (0.4, 0.3)
    assert fr.reverse_edge_dg_kcal_mol == (0.5, 0.3)
    assert fr.residual_kcal_mol == pytest.approx((-0.1, 0.0), abs=1e-12)
    assert fr.window_index == (0, 1)


def test_forward_reverse_residual_rejects_length_mismatch():
    analysis = _synthetic_analysis()
    analysis["fep"] = dict(analysis["fep"])
    analysis["fep"]["forward_edge_dg_kcal_mol"] = (0.4, 0.3, 0.2)  # len 3 vs 2
    with pytest.raises(ValueError, match="equal length"):
        ForwardReverseResidual.from_analysis(analysis)


# --------------------------------------------------------------------- StateEnergyVsLambda

def test_state_energy_vs_lambda_reproduces_hand_calc_means():
    analysis = _synthetic_analysis()
    r = StateEnergyVsLambda.from_analysis(analysis)
    assert r.state_names == ("reactant", "product")
    assert r.reference_state_name == "reactant"
    assert r.lambda_values == (1.0, 0.5, 0.0)
    # Samples are stored in kcal/mol (default input_energy_unit), so means are
    # just arithmetic means of the stored values.
    expected_reactant = (
        (-10.0 + -8.0) / 2,
        (-4.0 + -2.0) / 2,
        (2.0 + 0.0) / 2,
    )
    expected_product = (
        (0.0 + 2.0) / 2,
        (-4.0 + -6.0) / 2,
        (-8.0 + -10.0) / 2,
    )
    assert r.mean_energies_kcal_mol["reactant"] == pytest.approx(expected_reactant, abs=1e-12)
    assert r.mean_energies_kcal_mol["product"] == pytest.approx(expected_product, abs=1e-12)


def test_state_energy_vs_lambda_respects_skip_samples():
    """skip_samples trims the leading samples of each window before averaging."""
    analysis = _synthetic_analysis()
    analysis["skip_samples"] = 1  # drop the first sample of each window
    r = StateEnergyVsLambda.from_analysis(analysis)
    # Only the second sample of each window contributes.
    assert r.mean_energies_kcal_mol["reactant"] == pytest.approx((-8.0, -2.0, 0.0), abs=1e-12)
    assert r.mean_energies_kcal_mol["product"] == pytest.approx((2.0, -6.0, -10.0), abs=1e-12)


def test_state_energy_vs_lambda_input_unit_kj_scales_to_kcal():
    """If the user declares the stored values are actually in kJ/mol, the
    factory must rescale to kcal/mol in the output."""
    analysis = _synthetic_analysis()
    r = StateEnergyVsLambda.from_analysis(analysis, input_energy_unit="kJ/mol")
    # With input_energy_unit='kJ/mol', each stored kJ value is divided by 4.184.
    kj_per_kcal = 4.184
    expected_reactant = (
        (-10.0 + -8.0) / 2 / kj_per_kcal,
        (-4.0 + -2.0) / 2 / kj_per_kcal,
        (2.0 + 0.0) / 2 / kj_per_kcal,
    )
    for obs, exp in zip(r.mean_energies_kcal_mol["reactant"], expected_reactant):
        assert math.isclose(obs, exp, rel_tol=1e-12)


def test_state_energy_vs_lambda_rejects_sample_state_count_mismatch():
    analysis = _synthetic_analysis()
    # Inject a 3-state sample into the 2-state analysis.
    windows = list(analysis["windows"])
    bad_samples = (_make_sample([0.0, 0.0, 0.0]),)
    windows[0] = FEPWindowRecord(index=0, lambda_values=(1.0, 0.0), samples=bad_samples)
    analysis["windows"] = tuple(windows)
    with pytest.raises(ValueError, match="state energies"):
        StateEnergyVsLambda.from_analysis(analysis)
