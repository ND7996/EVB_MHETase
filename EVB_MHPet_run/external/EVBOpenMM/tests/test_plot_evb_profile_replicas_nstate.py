"""Tests for the N-state replica plotter.

Verifies:
- N=3 smoke: figure has one axis per curve (3 diabatic + evb_ground); replica
  + aggregate-mean lines draw without errors; return payload carries the
  expected ``curve_names`` tuple.
- Validation: unknown curve raises; unknown profile_block raises; empty
  replica list raises; no-aggregate + ``include_aggregate_mean=True`` raises.
"""

from __future__ import annotations

import random

import pytest

matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg", force=True)

from evbopenmm.analysis import (
    aggregate_evb_profiles,
    analyze_evb_profile_records,
    analyze_evb_profile_replicas_result,
    analyze_mapping_fep_umbrella_records,
    plot_evb_profile_replicas,
)
from evbopenmm.models import FEPSampleRecord, FEPWindowRecord


_KT_KCAL_MOL = 0.596


def _kt_kj_mol(kt_kcal: float) -> float:
    return kt_kcal * 4.184


def _build_three_state_windows(seed: int) -> tuple[FEPWindowRecord, ...]:
    rng = random.Random(seed)
    windows: list[FEPWindowRecord] = []
    trajectory = (
        (1.0, 0.0, 0.0),
        (0.5, 0.5, 0.0),
        (0.0, 1.0, 0.0),
        (0.0, 0.5, 0.5),
        (0.0, 0.0, 1.0),
    )
    for w_idx, lam in enumerate(trajectory):
        samples: list[FEPSampleRecord] = []
        for step in range(50):
            e_r = 2.0 * lam[0] + rng.gauss(0.0, 0.3)
            e_i = 1.5 + rng.gauss(0.0, 0.3)
            e_p = -2.0 * lam[2] + rng.gauss(0.0, 0.3)
            effective = lam[0] * e_r + lam[1] * e_i + lam[2] * e_p + rng.gauss(0.0, 0.05)
            samples.append(
                FEPSampleRecord(
                    md_step=step,
                    effective_energy_kj_mol=effective,
                    reaction_coordinate_kj_mol=e_r - e_p,
                    state_energies_kj_mol=(float(e_r), float(e_i), float(e_p)),
                )
            )
        windows.append(
            FEPWindowRecord(
                index=w_idx,
                lambda_values=tuple(float(v) for v in lam),
                samples=tuple(samples),
            )
        )
    return tuple(windows)


def _three_state_analysis(records: tuple[FEPWindowRecord, ...]) -> dict[str, object]:
    base = analyze_mapping_fep_umbrella_records(
        records,
        state_names=("reactant", "intermediate", "product"),
        kT_kj_mol=_kt_kj_mol(_KT_KCAL_MOL),
        skip_samples=0,
        n_gap_bins=25,
        min_points_per_bin=5,
        input_energy_unit="kcal/mol",
    )
    return analyze_evb_profile_records(
        records,
        state_names=("reactant", "intermediate", "product"),
        base_analysis=base,
        coupling_matrix_kcal_mol=(
            (0.0, 0.5, 0.2),
            (0.5, 0.0, 0.5),
            (0.2, 0.5, 0.0),
        ),
        reaction_coordinate_states=(0, 2),
        skip_samples=0,
        n_gap_bins=25,
        min_points_per_bin=5,
        input_energy_unit="kcal/mol",
    )


def _three_state_replica_result() -> dict[str, object]:
    replica_window_records = tuple(_build_three_state_windows(seed) for seed in (1, 2, 3))
    return analyze_evb_profile_replicas_result(
        replica_window_records,
        analyze_profile=_three_state_analysis,
        aggregate_profiles=aggregate_evb_profiles,
        minimum_replicas_per_bin=1,
    )


def test_plot_evb_profile_replicas_three_state_smoke() -> None:
    import matplotlib.pyplot as plt

    result = _three_state_replica_result()
    payload = plot_evb_profile_replicas(result, include_aggregate_mean=True)
    try:
        assert payload["curve_names"] == (
            "reactant",
            "intermediate",
            "product",
            "evb_ground",
        )
        assert len(payload["axes"]) == 4
    finally:
        plt.close(payload["figure"])


def test_plot_evb_profile_replicas_custom_curve_subset() -> None:
    import matplotlib.pyplot as plt

    result = _three_state_replica_result()
    payload = plot_evb_profile_replicas(
        result,
        curves=("intermediate", "evb_ground"),
        include_aggregate_mean=False,
    )
    try:
        assert payload["curve_names"] == ("intermediate", "evb_ground")
        assert len(payload["axes"]) == 2
    finally:
        plt.close(payload["figure"])


def test_plot_evb_profile_replicas_rejects_unknown_curve() -> None:
    result = _three_state_replica_result()
    with pytest.raises(ValueError, match="Unsupported curve"):
        plot_evb_profile_replicas(result, curves=("not_a_state",))


def test_plot_evb_profile_replicas_rejects_unknown_profile_block() -> None:
    result = _three_state_replica_result()
    with pytest.raises(ValueError, match="Unsupported profile_block"):
        plot_evb_profile_replicas(result, profile_block="bad_block")


def test_plot_evb_profile_replicas_rejects_empty_replicas() -> None:
    with pytest.raises(ValueError, match="does not contain replica analyses"):
        plot_evb_profile_replicas({"replicas": tuple()})


def test_plot_evb_profile_replicas_requires_aggregate_when_mean_requested() -> None:
    result = _three_state_replica_result()
    mutated = {"replicas": result["replicas"]}
    with pytest.raises(ValueError, match="aggregate data is required"):
        plot_evb_profile_replicas(mutated, include_aggregate_mean=True)
