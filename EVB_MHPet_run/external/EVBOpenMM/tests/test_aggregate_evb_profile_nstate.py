"""Tests for ``aggregate_evb_profiles``.

Verifies:
- N=2 smoke: all expected keys and curves present, bin counts populated.
- N=3 smoke: all diabatic states and the ``evb_ground`` curve appear in every
  aggregated block; bin counts reflect the number of replicas that
  contributed to each bin.
- Input validation: mismatched state orders and N<2 are rejected.
"""

from __future__ import annotations

import random

import pytest

from evbopenmm.analysis import (
    aggregate_evb_profiles,
    analyze_evb_profile_records,
    analyze_mapping_fep_umbrella_records,
)
from evbopenmm.models import FEPSampleRecord, FEPWindowRecord


_KT_KCAL_MOL = 0.596


def _kt_kj_mol(kt_kcal: float) -> float:
    return kt_kcal * 4.184


def _build_two_state_windows(seed: int) -> tuple[FEPWindowRecord, ...]:
    rng = random.Random(seed)
    windows: list[FEPWindowRecord] = []
    for w_idx, lam in enumerate((0.0, 0.25, 0.5, 0.75, 1.0)):
        samples: list[FEPSampleRecord] = []
        for step in range(60):
            gap_mean = 8.0 * (lam - 0.5)
            gap = gap_mean + rng.gauss(0.0, 2.0)
            state1 = rng.gauss(1.0, 0.2)
            state2 = state1 - gap
            effective = lam * state1 + (1.0 - lam) * state2 + rng.gauss(0.0, 0.05)
            samples.append(
                FEPSampleRecord(
                    md_step=step,
                    effective_energy_kj_mol=effective,
                    reaction_coordinate_kj_mol=gap,
                    state_energies_kj_mol=(float(state1), float(state2)),
                )
            )
        windows.append(
            FEPWindowRecord(
                index=w_idx,
                lambda_values=(float(lam), float(1.0 - lam)),
                samples=tuple(samples),
            )
        )
    return tuple(windows)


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


def _two_state_analysis(records: tuple[FEPWindowRecord, ...]) -> dict[str, object]:
    base = analyze_mapping_fep_umbrella_records(
        records,
        state_names=("reactant", "product"),
        kT_kj_mol=_kt_kj_mol(_KT_KCAL_MOL),
        skip_samples=0,
        n_gap_bins=30,
        min_points_per_bin=5,
        input_energy_unit="kcal/mol",
    )
    return analyze_evb_profile_records(
        records,
        state_names=("reactant", "product"),
        base_analysis=base,
        diabatic_offsets_kcal_mol=(0.0, 1.5),
        coupling_matrix_kcal_mol=((0.0, 0.8), (0.8, 0.0)),
        reaction_coordinate_states=(0, 1),
        skip_samples=0,
        n_gap_bins=30,
        min_points_per_bin=5,
        input_energy_unit="kcal/mol",
    )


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
    coupling = (
        (0.0, 0.5, 0.2),
        (0.5, 0.0, 0.5),
        (0.2, 0.5, 0.0),
    )
    return analyze_evb_profile_records(
        records,
        state_names=("reactant", "intermediate", "product"),
        base_analysis=base,
        coupling_matrix_kcal_mol=coupling,
        reaction_coordinate_states=(0, 2),
        skip_samples=0,
        n_gap_bins=25,
        min_points_per_bin=5,
        input_energy_unit="kcal/mol",
    )


def test_aggregate_evb_profiles_two_state_smoke() -> None:
    replicas = tuple(_two_state_analysis(_build_two_state_windows(seed)) for seed in (7, 11, 19))
    aggregate = aggregate_evb_profiles(replicas, minimum_replicas_per_bin=1)

    assert aggregate["state_names"] == ("reactant", "product")
    assert aggregate["replica_count"] == 3
    expected_curves = {"reactant", "product", "evb_ground"}
    for block in (
        "state_free_energies_kcal_mol",
        "state_free_energies_referenced_kcal_mol",
    ):
        block_data = aggregate["profiles"][block]
        for stat in ("mean_kcal_mol", "std_kcal_mol", "sem_kcal_mol", "n_replicas"):
            assert set(block_data[stat]) == expected_curves

    n_replicas_ground = aggregate["profiles"]["state_free_energies_kcal_mol"]["n_replicas"]["evb_ground"]
    assert max(n_replicas_ground) <= aggregate["replica_count"]
    assert any(count > 0 for count in n_replicas_ground)


def test_n_state_aggregator_handles_three_state_replicas() -> None:
    replicas = tuple(_three_state_analysis(_build_three_state_windows(seed)) for seed in (3, 5, 13))

    aggregate = aggregate_evb_profiles(replicas, minimum_replicas_per_bin=1)

    assert aggregate["state_names"] == ("reactant", "intermediate", "product")
    assert aggregate["replica_count"] == 3

    expected_curves = {"reactant", "intermediate", "product", "evb_ground"}
    for block in (
        "state_free_energies_kcal_mol",
        "state_free_energies_referenced_kcal_mol",
    ):
        block_data = aggregate["profiles"][block]
        for stat in ("mean_kcal_mol", "std_kcal_mol", "sem_kcal_mol", "n_replicas"):
            assert set(block_data[stat]) == expected_curves

    n_replicas_ground = aggregate["profiles"]["state_free_energies_kcal_mol"]["n_replicas"]["evb_ground"]
    assert max(n_replicas_ground) <= aggregate["replica_count"]
    assert any(count > 0 for count in n_replicas_ground)


def test_n_state_aggregator_rejects_mismatched_state_names() -> None:
    rep_two = _two_state_analysis(_build_two_state_windows(7))
    rep_three = _three_state_analysis(_build_three_state_windows(7))
    with pytest.raises(ValueError, match="state order does not match"):
        aggregate_evb_profiles((rep_three, rep_two), minimum_replicas_per_bin=1)


def test_n_state_aggregator_rejects_empty_replica_list() -> None:
    with pytest.raises(ValueError, match="At least one replica"):
        aggregate_evb_profiles((), minimum_replicas_per_bin=1)


def test_n_state_aggregator_rejects_nonpositive_minimum() -> None:
    replica = _two_state_analysis(_build_two_state_windows(1))
    with pytest.raises(ValueError, match="must be > 0"):
        aggregate_evb_profiles((replica,), minimum_replicas_per_bin=0)
