"""Tests for the N-state-capable ``analyze_evb_profile_records``.

Verifies:
- N=2 smoke: finite curves, expected keys, populated bins, and that the
  ground-state profile lies at or below each diabatic at every populated bin.
- N=3 smoke: finite ground-state curve, per-state diabatic profiles exposed
  in the output dict.
- Input validation for mismatched state counts and invalid reaction
  coordinate indices.
"""

from __future__ import annotations

import math
import random

import pytest

from evbopenmm.analysis import (
    analyze_evb_profile_records,
    analyze_mapping_fep_umbrella_records,
)
from evbopenmm.models import FEPSampleRecord, FEPWindowRecord


_KT_KCAL_MOL = 0.596  # roughly room temperature in kcal/mol


def _build_two_state_window_records(seed: int = 0) -> tuple[FEPWindowRecord, ...]:
    rng = random.Random(seed)
    windows: list[FEPWindowRecord] = []
    lambda_grid = (0.0, 0.25, 0.5, 0.75, 1.0)
    for w_idx, lam in enumerate(lambda_grid):
        samples: list[FEPSampleRecord] = []
        for step in range(60):
            # Gaussian-ish around a lambda-dependent mean so bins get populated
            # and curves overlap between windows.
            gap_mean = 8.0 * (lam - 0.5)  # kcal/mol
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


def _build_three_state_window_records(seed: int = 0) -> tuple[FEPWindowRecord, ...]:
    rng = random.Random(seed)
    windows: list[FEPWindowRecord] = []
    # Simple sweep reactant → intermediate → product.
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
            # Move reactant/product diabatic means with lambda weights; keep
            # intermediate state at a roughly constant offset.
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


def _kt_kj_mol(kt_kcal: float) -> float:
    return kt_kcal * 4.184  # KJ_PER_KCAL


def test_n_state_analyzer_two_state_smoke_produces_valid_profile() -> None:
    records = _build_two_state_window_records(seed=7)
    alpha_kcal = 1.5
    hij_kcal = 0.8

    base = analyze_mapping_fep_umbrella_records(
        records,
        state_names=("reactant", "product"),
        kT_kj_mol=_kt_kj_mol(_KT_KCAL_MOL),
        skip_samples=0,
        n_gap_bins=30,
        min_points_per_bin=5,
        input_energy_unit="kcal/mol",
    )

    result = analyze_evb_profile_records(
        records,
        state_names=("reactant", "product"),
        base_analysis=base,
        diabatic_offsets_kcal_mol=(0.0, alpha_kcal),
        coupling_matrix_kcal_mol=((0.0, hij_kcal), (hij_kcal, 0.0)),
        reaction_coordinate_states=(0, 1),
        skip_samples=0,
        n_gap_bins=30,
        min_points_per_bin=5,
        input_energy_unit="kcal/mol",
    )

    assert result["state_names"] == ("reactant", "product")
    curves = result["profile"]["state_free_energies_kcal_mol"]
    assert set(curves) == {"reactant", "product", "evb_ground"}

    finite_ground = [v for v in curves["evb_ground"] if v is not None and math.isfinite(v)]
    assert len(finite_ground) > 0, "ground-state profile has no populated bins"

    # Stored diabats are RAW (no alpha); the variational bound holds against the
    # OFFSET-adjusted diabat e_k + offset_k (the analyser applies alpha to the ground).
    state_offsets = {"reactant": 0.0, "product": alpha_kcal}
    for diab_key in ("reactant", "product"):
        for d_val, g_val in zip(curves[diab_key], curves["evb_ground"]):
            if d_val is None or g_val is None:
                continue
            assert g_val <= d_val + state_offsets[diab_key] + 1e-9


def test_n_state_analyzer_surfaces_headline_results_at_top_level() -> None:
    """dg_dagger/dg0/transition_states must be reachable at the TOP LEVEL of the
    result, not only under ``thermochemistry``. A consumer reading the obvious
    top-level key must get the real value, never a silent ``None`` -- the bug
    that made the chorismate campaign report every replica as barrierless.
    """
    records = _build_two_state_window_records(seed=7)
    base = analyze_mapping_fep_umbrella_records(
        records,
        state_names=("reactant", "product"),
        kT_kj_mol=_kt_kj_mol(_KT_KCAL_MOL),
        skip_samples=0,
        n_gap_bins=30,
        min_points_per_bin=5,
        input_energy_unit="kcal/mol",
    )
    result = analyze_evb_profile_records(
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

    # Headline keys exist at the top level...
    for key in ("dg_dagger_kcal_mol", "dg0_kcal_mol", "transition_states"):
        assert key in result, f"headline result '{key}' missing from top level"
    # ...and are identical to the thermochemistry copy (single source of truth).
    thermo = result["thermochemistry"]
    assert result["dg_dagger_kcal_mol"] == thermo["dg_dagger_kcal_mol"]
    assert result["dg0_kcal_mol"] == thermo["dg0_kcal_mol"]
    assert result["transition_states"] == thermo["transition_states"]


def test_n_state_analyzer_handles_three_state_input_with_coupling_matrix() -> None:
    records = _build_three_state_window_records(seed=11)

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

    result = analyze_evb_profile_records(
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

    assert result["state_names"] == ("reactant", "intermediate", "product")
    curves = result["profile"]["state_free_energies_kcal_mol"]
    # All three diabatic state profiles + evb_ground must appear.
    assert set(curves) == {"reactant", "intermediate", "product", "evb_ground"}

    # At least one bin in the ground-state profile must be populated.
    ground = curves["evb_ground"]
    finite_ground = [v for v in ground if v is not None and math.isfinite(v)]
    assert len(finite_ground) > 0, "ground-state profile has no populated bins"

    # Ground state must lie at or below every diabatic curve wherever both are
    # defined (matrix diagonalization never raises the lowest eigenvalue above
    # the smallest diagonal entry).
    tolerance = 1e-9
    for state in ("reactant", "intermediate", "product"):
        diabatic = curves[state]
        for d_val, g_val in zip(diabatic, ground):
            if d_val is None or g_val is None:
                continue
            assert g_val <= d_val + tolerance, (
                f"ground-state {g_val} exceeds diabatic {state} {d_val} at some bin"
            )


def test_n_state_analyzer_rejects_mismatched_state_energy_count() -> None:
    records = _build_two_state_window_records(seed=3)
    base = analyze_mapping_fep_umbrella_records(
        records,
        state_names=("reactant", "product"),
        kT_kj_mol=_kt_kj_mol(_KT_KCAL_MOL),
        skip_samples=0,
        n_gap_bins=20,
        min_points_per_bin=5,
        input_energy_unit="kcal/mol",
    )

    with pytest.raises(ValueError, match="exactly 3 diabatic-state energies"):
        analyze_evb_profile_records(
            records,
            state_names=("reactant", "intermediate", "product"),
            base_analysis=base,
            skip_samples=0,
            n_gap_bins=20,
            min_points_per_bin=5,
            input_energy_unit="kcal/mol",
        )


def test_n_state_analyzer_rejects_invalid_reaction_coordinate_states() -> None:
    records = _build_three_state_window_records(seed=5)
    base = analyze_mapping_fep_umbrella_records(
        records,
        state_names=("reactant", "intermediate", "product"),
        kT_kj_mol=_kt_kj_mol(_KT_KCAL_MOL),
        skip_samples=0,
        n_gap_bins=20,
        min_points_per_bin=5,
        input_energy_unit="kcal/mol",
    )

    with pytest.raises(ValueError, match="two distinct indices"):
        analyze_evb_profile_records(
            records,
            state_names=("reactant", "intermediate", "product"),
            base_analysis=base,
            reaction_coordinate_states=(1, 1),
            skip_samples=0,
            n_gap_bins=20,
            min_points_per_bin=5,
            input_energy_unit="kcal/mol",
        )


# --- Gaussian off-diagonal coupling --------------------------------------


def _run_two_state_analyzer(
    *,
    coupling_form: str,
    width_matrix: tuple[tuple[float, ...], ...] | None,
    alpha_kcal: float = 1.5,
    hij_kcal: float = 0.8,
    seed: int = 7,
) -> dict:
    records = _build_two_state_window_records(seed=seed)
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
        diabatic_offsets_kcal_mol=(0.0, alpha_kcal),
        coupling_matrix_kcal_mol=((0.0, hij_kcal), (hij_kcal, 0.0)),
        reaction_coordinate_states=(0, 1),
        skip_samples=0,
        n_gap_bins=30,
        min_points_per_bin=5,
        input_energy_unit="kcal/mol",
        coupling_form=coupling_form,
        coupling_width_matrix_per_kcal2_mol2=width_matrix,
    )


def test_analyzer_gaussian_width_zero_matches_constant_form() -> None:
    # With mu = 0 the Gaussian factor is always 1, so the gaussian-form profile
    # must be bit-equivalent to the constant-form profile at every populated
    # bin.
    constant = _run_two_state_analyzer(coupling_form="constant", width_matrix=None)
    gaussian = _run_two_state_analyzer(
        coupling_form="gaussian",
        width_matrix=((0.0, 0.0), (0.0, 0.0)),
    )
    ground_const = constant["profile"]["state_free_energies_kcal_mol"]["evb_ground"]
    ground_gauss = gaussian["profile"]["state_free_energies_kcal_mol"]["evb_ground"]
    assert len(ground_const) == len(ground_gauss)
    for c_val, g_val in zip(ground_const, ground_gauss):
        if c_val is None and g_val is None:
            continue
        assert c_val is not None and g_val is not None
        assert g_val == pytest.approx(c_val, rel=0.0, abs=1e-10)


def test_analyzer_gaussian_reports_coupling_form_and_width_in_output() -> None:
    width = ((0.0, 0.25), (0.25, 0.0))
    result = _run_two_state_analyzer(
        coupling_form="gaussian", width_matrix=width,
    )
    evb_params = result["evb_parameters"]
    assert evb_params["coupling_form"] == "gaussian"
    assert evb_params["coupling_width_matrix_per_kcal2_mol2"] == width


def test_analyzer_constant_form_records_none_width_in_output() -> None:
    result = _run_two_state_analyzer(coupling_form="constant", width_matrix=None)
    evb_params = result["evb_parameters"]
    assert evb_params["coupling_form"] == "constant"
    assert evb_params["coupling_width_matrix_per_kcal2_mol2"] is None


def test_analyzer_rejects_gaussian_without_width_matrix() -> None:
    with pytest.raises(ValueError, match="coupling_form='gaussian'"):
        _run_two_state_analyzer(coupling_form="gaussian", width_matrix=None)


def test_analyzer_rejects_unknown_coupling_form() -> None:
    with pytest.raises(ValueError, match="coupling_form"):
        _run_two_state_analyzer(coupling_form="lorentzian", width_matrix=None)


def test_analyzer_rejects_width_matrix_with_wrong_shape() -> None:
    with pytest.raises(ValueError, match="must be 2x2"):
        _run_two_state_analyzer(
            coupling_form="gaussian",
            width_matrix=((0.0, 0.25, 0.0), (0.25, 0.0, 0.0), (0.0, 0.0, 0.0)),
        )
