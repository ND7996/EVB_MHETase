"""Tests for load_profile_raw -- re-loading a stored evb_profile.csv into the RAW
profile dict so it can be re-analysed at any (alpha, H12) via analyze_evb_ground.

Covers both storage conventions: the NEW raw store (self-identified by the
evb_profile_meta.json sidecar) and an OLD alpha-baked CSV (de-baked given alpha_run).
"""
from __future__ import annotations

import csv
import random

import pytest

from evbopenmm.constants import KJ_PER_KCAL
from evbopenmm.models import FEPSampleRecord, FEPWindowRecord
from evbopenmm.analysis import (
    analyze_evb_ground,
    analyze_evb_profile_records,
    analyze_mapping_fep_umbrella_records,
    build_diabatic_profile,
    load_profile_raw,
    write_evb_profile_outputs,
)

_KT_KCAL = 0.593
_STATES = ("reactant", "product")
_COUPLING = ((0.0, 0.8), (0.8, 0.0))


def _build_two_state(seed: int) -> tuple[FEPWindowRecord, ...]:
    rng = random.Random(seed)
    windows = []
    for w_idx, lam in enumerate([i / 10 for i in range(11)]):
        samples = []
        for step in range(120):
            gap = 12.0 * (lam - 0.5) + rng.gauss(0.0, 2.0)
            s1 = rng.gauss(2.0, 0.4)
            s2 = s1 - gap
            samples.append(
                FEPSampleRecord(
                    md_step=step,
                    effective_energy_kj_mol=lam * s1 + (1 - lam) * s2,
                    reaction_coordinate_kj_mol=gap,
                    state_energies_kj_mol=(s1, s2),
                )
            )
        windows.append(FEPWindowRecord(index=w_idx, lambda_values=(lam, 1 - lam), samples=tuple(samples)))
    return tuple(windows)


def _base(records):
    return analyze_mapping_fep_umbrella_records(
        records, state_names=_STATES, kT_kj_mol=_KT_KCAL * KJ_PER_KCAL,
        skip_samples=0, n_gap_bins=30, min_points_per_bin=5, input_energy_unit="kcal/mol",
    )


def _raw(records):
    return build_diabatic_profile(
        records, state_names=_STATES, base_analysis=_base(records),
        reaction_coordinate_states=(0, 1), skip_samples=0, n_gap_bins=30,
        min_points_per_bin=5, input_energy_unit="kcal/mol",
    )


def _dg(analysis):
    return (analysis["dg_dagger_kcal_mol"], analysis["dg0_kcal_mol"])


def test_new_convention_roundtrip(tmp_path):
    """A freshly written RAW csv (with meta) loads back and re-analyses at any alpha,
    matching the in-memory raw; at the run's own alpha it reproduces the written dG."""
    records = _build_two_state(3)
    run_alpha = 2.5
    written = analyze_evb_profile_records(
        records, state_names=_STATES, base_analysis=_base(records),
        diabatic_offsets_kcal_mol=(0.0, run_alpha), coupling_matrix_kcal_mol=_COUPLING,
        reaction_coordinate_states=(0, 1), skip_samples=0, n_gap_bins=30,
        min_points_per_bin=5, input_energy_unit="kcal/mol",
    )
    write_evb_profile_outputs(written, output_directory=tmp_path)
    assert (tmp_path / "evb_profile_meta.json").exists()

    loaded = load_profile_raw(tmp_path / "evb_profile.csv")
    assert loaded["storage"] == "raw"

    # re-analyse at the run's own alpha -> reproduces the written dG (CSV is 8-decimal)
    same = analyze_evb_ground(loaded, diabatic_offsets_kcal_mol=(0.0, run_alpha), coupling_matrix_kcal_mol=_COUPLING)
    for a, b in zip(_dg(same), _dg(written)):
        assert a is not None and b is not None and abs(a - b) < 1e-6

    # re-analyse at OTHER alphas -> matches re-analysing the in-memory raw at those alphas
    mem = _raw(records)
    for alpha in (0.0, 5.0):
        got = analyze_evb_ground(loaded, diabatic_offsets_kcal_mol=(0.0, alpha), coupling_matrix_kcal_mol=_COUPLING)
        ref = analyze_evb_ground(mem, diabatic_offsets_kcal_mol=(0.0, alpha), coupling_matrix_kcal_mol=_COUPLING)
        for a, b in zip(_dg(got), _dg(ref)):
            assert a is not None and b is not None and abs(a - b) < 1e-6


def _write_old_baked_csv(path, raw, alpha_run):
    """Fake a pre-refactor alpha-baked CSV from a raw profile: product col += alpha_run,
    gap_center -= alpha_run; NO meta sidecar."""
    centers = raw["gap_centers_kcal_mol"]
    curves_kcal = [[None if v is None else v / KJ_PER_KCAL for v in curve] for curve in raw["state_free_energies_kj_mol"]]
    with open(path, "w", newline="", encoding="utf-8") as handle:
        w = csv.writer(handle)
        w.writerow(["bin_index", "gap_center", "n_points",
                    "reactant_free_energy", "product_free_energy", "evb_ground_free_energy"])
        for i, center in enumerate(centers):
            r = curves_kcal[0][i]
            p = curves_kcal[1][i]
            row = [i, f"{center - alpha_run:.8f}", 10,
                   "" if r is None else f"{r:.8f}",
                   "" if p is None else f"{p + alpha_run:.8f}",
                   ""]
            w.writerow(row)


def test_old_convention_debake_recovers_raw(tmp_path):
    """An OLD alpha-baked CSV, de-baked with alpha_run, recovers the raw curves and
    gives the same analyse result as the true raw profile."""
    records = _build_two_state(4)
    mem = _raw(records)
    alpha_run = 197.0
    csv_path = tmp_path / "evb_profile.csv"
    _write_old_baked_csv(csv_path, mem, alpha_run)

    loaded = load_profile_raw(csv_path, alpha_run=alpha_run)

    # recovered raw curves == originals
    for k in range(2):
        for a, b in zip(loaded["state_free_energies_kj_mol"][k], mem["state_free_energies_kj_mol"][k]):
            assert (a is None and b is None) or abs(a - b) < 1e-6
    for a, b in zip(loaded["gap_centers_kcal_mol"], mem["gap_centers_kcal_mol"]):
        assert abs(a - b) < 1e-6

    # and analysis matches the true raw at a couple of alphas
    for alpha in (106.0, 150.0):
        got = analyze_evb_ground(loaded, diabatic_offsets_kcal_mol=(0.0, alpha), coupling_matrix_kcal_mol=_COUPLING)
        ref = analyze_evb_ground(mem, diabatic_offsets_kcal_mol=(0.0, alpha), coupling_matrix_kcal_mol=_COUPLING)
        for a, b in zip(_dg(got), _dg(ref)):
            assert (a is None and b is None) or abs(a - b) < 1e-6


def test_old_convention_requires_alpha_run(tmp_path):
    records = _build_two_state(5)
    csv_path = tmp_path / "evb_profile.csv"
    _write_old_baked_csv(csv_path, _raw(records), 197.0)
    with pytest.raises(ValueError, match="alpha_run"):
        load_profile_raw(csv_path)
