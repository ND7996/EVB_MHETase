"""Tests for the replica analyzer and writers.

Verifies:
- ``write_evb_profile_outputs`` emits per-replica CSV + thermochemistry with
  one column per diabatic state + ``evb_ground``.
- ``write_evb_replica_outputs`` emits ensemble CSV + thermochemistry summary
  with N-state column layout.
- Running the orchestrator on N=2 inputs produces sane output shape.
"""

from __future__ import annotations

import csv
import random
from pathlib import Path

import pytest

from evbopenmm.analysis import (
    aggregate_evb_profiles,
    analyze_evb_profile_records,
    analyze_evb_profile_replicas_result,
    analyze_mapping_fep_umbrella_records,
    write_evb_profile_outputs,
    write_evb_replica_outputs,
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


def test_replica_orchestrator_two_state_smoke(tmp_path: Path) -> None:
    replica_window_records = tuple(_build_two_state_windows(seed) for seed in (7, 11))

    result = analyze_evb_profile_replicas_result(
        replica_window_records,
        analyze_profile=_two_state_analysis,
        aggregate_profiles=aggregate_evb_profiles,
        minimum_replicas_per_bin=1,
    )

    assert result["aggregate"]["state_names"] == ("reactant", "product")
    assert result["aggregate"]["replica_count"] == 2
    curves = ("reactant", "product", "evb_ground")
    for block in (
        "state_free_energies_kcal_mol",
        "state_free_energies_referenced_kcal_mol",
    ):
        for curve in curves:
            assert curve in result["aggregate"]["profiles"][block]["mean_kcal_mol"]


def test_write_evb_profile_outputs_three_state(tmp_path: Path) -> None:
    analysis = _three_state_analysis(_build_three_state_windows(5))
    write_evb_profile_outputs(analysis, output_directory=tmp_path)

    csv_path = tmp_path / "evb_profile.csv"
    txt_path = tmp_path / "evb_thermochemistry.txt"
    assert csv_path.exists()
    assert txt_path.exists()

    with csv_path.open("r", encoding="utf-8") as handle:
        rows = list(csv.reader(handle))
    header = rows[0]
    # RAW store: 3 diabatic states + evb_ground = 4 curves, raw free energy only,
    # plus bin_index, gap_center, n_points.
    assert header[:3] == ["bin_index", "gap_center", "n_points"]
    expected_suffixes = tuple(
        f"{name}_free_energy"
        for name in ("reactant", "intermediate", "product", "evb_ground")
    )
    assert tuple(header[3:]) == expected_suffixes
    assert len(rows) >= 2  # header + at least one data row

    summary = txt_path.read_text(encoding="utf-8")
    assert "N-state EVB profile summary" in summary
    assert "states: reactant, intermediate, product" in summary
    assert "coupling matrix" in summary
    assert "reaction coordinate" in summary


def test_write_evb_replica_outputs_three_state(tmp_path: Path) -> None:
    replicas = tuple(_three_state_analysis(_build_three_state_windows(seed)) for seed in (2, 3, 4))
    aggregate = aggregate_evb_profiles(replicas, minimum_replicas_per_bin=1)
    write_evb_replica_outputs(aggregate, output_directory=tmp_path)

    csv_path = tmp_path / "evb_replica_profile_ensemble.csv"
    txt_path = tmp_path / "evb_replica_thermochemistry.txt"
    assert csv_path.exists()
    assert txt_path.exists()

    with csv_path.open("r", encoding="utf-8") as handle:
        rows = list(csv.reader(handle))
    header = rows[0]
    assert header[:2] == ["bin_index", "gap_center"]
    # per curve: 2 blocks (raw, referenced) × 4 stats = 8 columns; 4 curves total.
    expected_per_curve = 8
    data_cols = len(header) - 2
    assert data_cols == 4 * expected_per_curve

    for curve in ("reactant", "intermediate", "product", "evb_ground"):
        for alias in ("raw", "referenced"):
            for stat in ("mean", "std", "sem", "n"):
                assert f"{curve}_{alias}_{stat}" in header

    summary = txt_path.read_text(encoding="utf-8")
    assert "states: reactant, intermediate, product" in summary
    assert "replicas: 3" in summary


def test_evb_system_method_wires_n_state_analyzer_through_writers(tmp_path: Path) -> None:
    # Use the submodule orchestrator directly rather than constructing an
    # EVBSystem (which requires PDBs and topology) — the public method on
    # EVBSystem is a thin wrapper, and the contract test already pins its
    # existence. This test checks the orchestrator + N-state writers land
    # sensible files on disk with the new naming.
    replica_window_records = tuple(_build_three_state_windows(seed) for seed in (1, 2))

    result = analyze_evb_profile_replicas_result(
        replica_window_records,
        analyze_profile=_three_state_analysis,
        aggregate_profiles=aggregate_evb_profiles,
        minimum_replicas_per_bin=1,
        output_directory=tmp_path,
        write_evb_profile_outputs=lambda analysis, outdir: write_evb_profile_outputs(
            analysis, output_directory=outdir
        ),
        write_replica_outputs=lambda aggregation, outdir: write_evb_replica_outputs(
            aggregation, output_directory=outdir
        ),
    )

    for idx in range(2):
        replica_dir = tmp_path / f"rep_{idx:03d}"
        assert (replica_dir / "evb_profile.csv").exists()
        assert (replica_dir / "evb_thermochemistry.txt").exists()
    assert (tmp_path / "evb_replica_profile_ensemble.csv").exists()
    assert (tmp_path / "evb_replica_thermochemistry.txt").exists()

    assert result["aggregate"]["state_names"] == ("reactant", "intermediate", "product")
    assert result["aggregate"]["replica_count"] == 2
