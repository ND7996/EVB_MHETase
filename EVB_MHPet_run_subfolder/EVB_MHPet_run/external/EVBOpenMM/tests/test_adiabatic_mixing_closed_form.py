"""Closed-form parity tests for the adiabatic mixing reference.

The mixing scalars produced by ``compute_adiabatic_mixing`` are the canonical
Python reference for the symbolic expressions baked into the adiabatic
CustomIntegrator. Here we check that:

- with ``μ = 0`` (constant coupling) ``E_minus`` matches
  :func:`evb_ground_state_energy_kj_mol`;
- with ``μ > 0`` (Gaussian coupling) ``E_minus`` matches the 2-state
  reduction of :func:`evb_ground_state_energy_gaussian_coupling_nstate_kj_mol`;
- the unit-sum identity ``w₁ + w₂ = 1`` holds across the parameter grid;
- the population identity ``c₁² + c₂² = 1`` holds across the parameter grid.
"""

from __future__ import annotations

import math

import pytest

from evbopenmm.analysis.energetics import (
    evb_ground_state_energy_gaussian_coupling_nstate_kj_mol,
    evb_ground_state_energy_kj_mol,
)
from evbopenmm.sampling import compute_adiabatic_mixing


_PARAM_GRID = [
    # (V1, V2, A, mu, alpha)
    (10.0, 20.0, 5.0, 0.0, 0.0),
    (10.0, 10.0, 5.0, 0.0, 0.0),    # exact crossing
    (-30.0, 70.0, 8.0, 0.0, 5.0),    # large gap, offset
    (1.0, 50.0, 0.0, 0.0, 0.0),     # zero coupling — adiabatic = lower diabatic
    (10.0, 20.0, 5.0, 1e-3, 0.0),   # narrow Gaussian
    (10.0, 20.0, 5.0, 1e-2, 0.0),   # tighter Gaussian
    (-30.0, 70.0, 8.0, 5e-4, -3.0), # general Gaussian + offset
    (0.0, 0.0, 5.0, 0.0, 0.0),      # symmetric, exact crossing
]


@pytest.mark.parametrize(("V1", "V2", "A", "mu", "alpha"), _PARAM_GRID)
def test_e_minus_matches_constant_coupling_helper(V1, V2, A, mu, alpha) -> None:
    if mu != 0.0:
        pytest.skip("Constant-coupling helper does not model Gaussian H12.")
    mixing = compute_adiabatic_mixing(
        state1_energy_kj_mol=V1,
        state2_energy_kj_mol=V2,
        coupling_amplitude_kj_mol=A,
        coupling_width_per_kj2_mol2=mu,
        diabatic_offset_kj_mol=alpha,
    )
    expected = evb_ground_state_energy_kj_mol(
        V1, V2, alpha_kj_mol=alpha, hij_kj_mol=A
    )
    assert mixing["E_minus"] == pytest.approx(expected, abs=1e-9, rel=1e-12)


@pytest.mark.parametrize(("V1", "V2", "A", "mu", "alpha"), _PARAM_GRID)
def test_e_minus_matches_gaussian_coupling_helper(V1, V2, A, mu, alpha) -> None:
    mixing = compute_adiabatic_mixing(
        state1_energy_kj_mol=V1,
        state2_energy_kj_mol=V2,
        coupling_amplitude_kj_mol=A,
        coupling_width_per_kj2_mol2=mu,
        diabatic_offset_kj_mol=alpha,
    )
    # The N-state Gaussian helper folds α into state-2 diabatic energy
    # (per its own contract) and uses A_ij/μ_ij matrices.
    expected = evb_ground_state_energy_gaussian_coupling_nstate_kj_mol(
        diabatic_energies_kj_mol=[V1, V2 + alpha],
        coupling_amplitude_matrix_kj_mol=[[0.0, A], [A, 0.0]],
        coupling_width_matrix_per_kj2_mol2=[[0.0, mu], [mu, 0.0]],
    )
    assert mixing["E_minus"] == pytest.approx(expected, abs=1e-9, rel=1e-12)


@pytest.mark.parametrize(("V1", "V2", "A", "mu", "alpha"), _PARAM_GRID)
def test_population_unit_sum(V1, V2, A, mu, alpha) -> None:
    mixing = compute_adiabatic_mixing(
        state1_energy_kj_mol=V1,
        state2_energy_kj_mol=V2,
        coupling_amplitude_kj_mol=A,
        coupling_width_per_kj2_mol2=mu,
        diabatic_offset_kj_mol=alpha,
    )
    assert mixing["c1sq"] + mixing["c2sq"] == pytest.approx(1.0, abs=1e-12)
    assert 0.0 <= mixing["c1sq"] <= 1.0
    assert 0.0 <= mixing["c2sq"] <= 1.0


@pytest.mark.parametrize(("V1", "V2", "A", "mu", "alpha"), _PARAM_GRID)
def test_force_weight_unit_sum(V1, V2, A, mu, alpha) -> None:
    mixing = compute_adiabatic_mixing(
        state1_energy_kj_mol=V1,
        state2_energy_kj_mol=V2,
        coupling_amplitude_kj_mol=A,
        coupling_width_per_kj2_mol2=mu,
        diabatic_offset_kj_mol=alpha,
    )
    assert mixing["w1"] + mixing["w2"] == pytest.approx(1.0, abs=1e-12)


def test_zero_coupling_recovers_lower_diabatic() -> None:
    # With H₁₂ = 0 the eigenvalues are V₁ and V₂+α; ground state is the lower.
    mixing = compute_adiabatic_mixing(
        state1_energy_kj_mol=12.0,
        state2_energy_kj_mol=50.0,
        coupling_amplitude_kj_mol=0.0,
        coupling_width_per_kj2_mol2=0.0,
        diabatic_offset_kj_mol=0.0,
    )
    assert mixing["E_minus"] == pytest.approx(12.0)
    assert mixing["c1sq"] == pytest.approx(1.0)
    assert mixing["c2sq"] == pytest.approx(0.0)


def test_constant_coupling_recovers_when_mu_is_zero() -> None:
    # H₁₂ = A * exp(-μ ΔV²) with μ=0 should produce H12 == A everywhere.
    mixing = compute_adiabatic_mixing(
        state1_energy_kj_mol=-15.0,
        state2_energy_kj_mol=42.0,
        coupling_amplitude_kj_mol=7.0,
        coupling_width_per_kj2_mol2=0.0,
        diabatic_offset_kj_mol=2.5,
    )
    assert mixing["H12"] == pytest.approx(7.0, abs=1e-12)
    assert mixing["beta"] == 0.0  # constant coupling kills the geometry-dep term


def test_gaussian_coupling_decays_with_gap() -> None:
    near_crossing = compute_adiabatic_mixing(
        state1_energy_kj_mol=10.0,
        state2_energy_kj_mol=10.5,
        coupling_amplitude_kj_mol=20.0,
        coupling_width_per_kj2_mol2=1e-3,
    )
    far_from_crossing = compute_adiabatic_mixing(
        state1_energy_kj_mol=10.0,
        state2_energy_kj_mol=110.0,
        coupling_amplitude_kj_mol=20.0,
        coupling_width_per_kj2_mol2=1e-3,
    )
    assert abs(near_crossing["H12"]) > abs(far_from_crossing["H12"])
    # Far from the crossing, Gaussian H₁₂ → 0 → mixing weights collapse onto
    # whichever diabatic state is lower (state 1 here).
    assert far_from_crossing["c1sq"] == pytest.approx(1.0, abs=1e-3)
