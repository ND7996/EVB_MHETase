"""Gap-histogram bounds for umbrella / EVB profile analysis.

The histogram range used to default to min/max over every sample, which is not robust: the
energy of a diabatic state evaluated on configurations sampled by another state develops a
heavy tail whenever the two states differ in nonbonded parameters, and a handful of such
samples can leave nearly every bin empty. These tests pin the contract of the bounds control:

  * default behaviour is byte-identical to the full sampled range (no silent result changes);
  * bounds restrict the HISTOGRAM only -- the FEP free-energy estimator still sees every sample;
  * out-of-range samples are EXCLUDED, not clamped into the edge bin;
  * the applied rule and the excluded count are reported;
  * malformed bounds raise.
"""
from __future__ import annotations

import math

import pytest

from evbopenmm.analysis.binning import percentile, resolve_gap_bounds
from evbopenmm.analysis.mapping_fep import analyze_mapping_fep_umbrella_records
from evbopenmm.models import FEPSampleRecord, FEPWindowRecord


# --------------------------------------------------------------------------- helpers
def _window(index, lambda_values, gaps, *, effective=0.0):
    """One window whose samples carry the given reaction-coordinate values (kJ/mol)."""
    samples = tuple(
        FEPSampleRecord(
            md_step=100 * i,
            effective_energy_kj_mol=effective,
            reaction_coordinate_kj_mol=float(gap),
            state_energies_kj_mol=(0.5 * float(gap), -0.5 * float(gap)),
        )
        for i, gap in enumerate(gaps)
    )
    return FEPWindowRecord(index=index, lambda_values=tuple(lambda_values), samples=samples)


def _records(tail=None):
    """Two windows spanning a clean gap ladder; `tail` appends outliers to the last window."""
    lo = [-20.0 + 0.5 * i for i in range(40)]
    hi = [0.0 + 0.5 * i for i in range(40)]
    if tail:
        hi = hi + list(tail)
    return [_window(0, (1.0, 0.0), lo), _window(1, (0.0, 1.0), hi)]


def _analyze(records, **kwargs):
    return analyze_mapping_fep_umbrella_records(
        records,
        state_names=("reactant", "product"),
        kT_kj_mol=2.494,
        skip_samples=0,
        n_gap_bins=10,
        min_points_per_bin=1,
        input_energy_unit="kJ/mol",
        **kwargs,
    )


# --------------------------------------------------------------------------- helper unit tests
def test_percentile_matches_linear_interpolation():
    values = [0.0, 1.0, 2.0, 3.0, 4.0]
    assert percentile(values, 0.0) == pytest.approx(0.0)
    assert percentile(values, 100.0) == pytest.approx(4.0)
    assert percentile(values, 50.0) == pytest.approx(2.0)
    assert percentile(values, 25.0) == pytest.approx(1.0)


def test_default_bounds_are_the_full_sampled_range():
    low, high, excluded, rule = resolve_gap_bounds([-3.0, 0.0, 7.0])
    assert (low, high) == (-3.0, 7.0)
    assert excluded == 0
    assert rule == "full sampled range"


def test_explicit_range_is_scaled_to_the_internal_unit():
    low, high, excluded, _ = resolve_gap_bounds(
        [0.0, 10.0, 100.0], gap_range=(0.0, 20.0), scale_to_internal=2.0
    )
    assert (low, high) == (0.0, 40.0)
    assert excluded == 1                      # only 100.0 falls outside [0, 40]


def test_percentile_range_trims_an_outlier():
    values = [float(i) for i in range(100)] + [1.0e6]
    low, high, excluded, rule = resolve_gap_bounds(values, gap_percentile_range=(0.0, 99.0))
    assert high < 1.0e5                       # the outlier no longer sets the upper bound
    assert excluded >= 1
    assert "percentile" in rule


@pytest.mark.parametrize(
    "kwargs, message",
    [
        ({"gap_range": (1.0, 0.0)}, "low < high"),
        ({"gap_range": (1.0,)}, r"\(low, high\) pair"),
        ({"gap_percentile_range": (50.0, 20.0)}, "0 <= low < high <= 100"),
        ({"gap_percentile_range": (-1.0, 50.0)}, "0 <= low < high <= 100"),
        ({"gap_range": (0.0, 1.0), "gap_percentile_range": (1.0, 99.0)}, "only one of"),
    ],
)
def test_malformed_bounds_raise(kwargs, message):
    with pytest.raises(ValueError, match=message):
        resolve_gap_bounds([0.0, 1.0, 2.0], **kwargs)


def test_bounds_excluding_every_sample_raise():
    with pytest.raises(ValueError, match="exclude every sample"):
        resolve_gap_bounds([0.0, 1.0], gap_range=(100.0, 200.0))


# --------------------------------------------------------------------------- analyzer contract
def test_default_analysis_unchanged_by_the_new_arguments():
    """Passing nothing must reproduce the historical result exactly."""
    baseline = _analyze(_records())
    explicit_none = _analyze(_records(), gap_range=None, gap_percentile_range=None)
    assert baseline["umbrella"]["gap_centers_kcal_mol"] == explicit_none["umbrella"]["gap_centers_kcal_mol"]
    assert baseline["window_summaries"] == explicit_none["window_summaries"]


def test_outlier_collapses_the_histogram_and_bounds_restore_it():
    """The regression this control exists for."""
    clean = _analyze(_records())
    spoiled = _analyze(_records(tail=[1.0e5]))
    clean_pop = sum(1 for c in clean["umbrella"]["bin_counts"] if c)
    spoiled_pop = sum(1 for c in spoiled["umbrella"]["bin_counts"] if c)
    assert spoiled_pop < clean_pop            # one outlier empties most bins

    # The upper percentile must sit BELOW the outlier fraction, or it interpolates into the
    # tail: with 1 outlier in 81 samples (1.2%), the 99th percentile is still ~2e4.
    rescued = _analyze(_records(tail=[1.0e5]), gap_percentile_range=(0.0, 98.0))
    rescued_pop = sum(1 for c in rescued["umbrella"]["bin_counts"] if c)
    assert rescued_pop > spoiled_pop
    assert rescued_pop >= clean_pop - 1        # essentially the clean histogram back


def test_percentile_must_undercut_the_outlier_fraction():
    """Documents the sharp edge above: a percentile inside the tail fraction does not help."""
    values = [float(i) for i in range(99)] + [1.0e6]     # 1% outliers
    _, too_high, _, _ = resolve_gap_bounds(values, gap_percentile_range=(0.0, 99.5))
    _, good, _, _ = resolve_gap_bounds(values, gap_percentile_range=(0.0, 98.0))
    assert too_high > 1.0e4                              # still dragged into the tail
    assert good < 100.0


def test_bounds_do_not_change_the_free_energy_estimator():
    """Restricting the histogram must leave the FEP edges untouched: they are accumulated over
    every sample before binning. This is the property that makes the control safe."""
    records = _records(tail=[1.0e5])
    full = _analyze(records)
    trimmed = _analyze(records, gap_percentile_range=(0.0, 98.0))
    assert full["fep"]["forward_edge_dg_kcal_mol"] == pytest.approx(
        trimmed["fep"]["forward_edge_dg_kcal_mol"])
    assert full["fep"]["reverse_edge_dg_kcal_mol"] == pytest.approx(
        trimmed["fep"]["reverse_edge_dg_kcal_mol"])
    assert full["fep"]["cumulative_average_kcal_mol"] == pytest.approx(
        trimmed["fep"]["cumulative_average_kcal_mol"])
    assert full["window_summaries"][1]["n_samples"] == trimmed["window_summaries"][1]["n_samples"]


def test_out_of_range_samples_are_excluded_not_clamped():
    """Clamping would pile outliers into the edge bin and distort exactly the region of
    interest; they must simply not be counted."""
    records = _records(tail=[1.0e5] * 5)
    trimmed = _analyze(records, gap_range=(-20.0, 20.0))
    binned = sum(trimmed["umbrella"]["bin_counts"])
    total = sum(len(w.samples) for w in records)
    assert binned == total - 5
