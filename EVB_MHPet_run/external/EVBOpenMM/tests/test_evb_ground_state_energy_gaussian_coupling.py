"""Tests for the Gaussian-in-energy-gap ground-state energy primitive.

The Warshel/Aqvist form
``H_ij(dE) = A_ij * exp(-mu_ij * (E_i - E_j)^2)`` is the non-constant
alternative to :func:`evb_ground_state_energy_nstate_kj_mol`; these tests
pin down the correctness constraints that make it a safe drop-in:

- at the crossing ``E_i == E_j`` it matches the constant-coupling primitive;
- with zero width (``mu = 0``) it matches the constant-coupling primitive;
- with positive width and large gap it matches the uncoupled diabatic minimum;
- symmetry / shape / sign validation matches the constant primitive's contract.
"""

from __future__ import annotations

import math

import pytest

from evbopenmm.analysis import evb_ground_state_energy_nstate_kj_mol
from evbopenmm.analysis.energetics import (
    evb_ground_state_energy_gaussian_coupling_nstate_kj_mol,
)


def test_gaussian_zero_width_matches_constant_coupling() -> None:
    # With mu = 0 the Gaussian factor collapses to 1, so the amplitude matrix
    # *is* the constant coupling matrix.
    diabatic = [3.2, -1.7, 5.4, 0.1]
    amplitude = [
        [0.0, 0.6, 0.3, 0.1],
        [0.6, 0.0, 0.4, 0.2],
        [0.3, 0.4, 0.0, 0.5],
        [0.1, 0.2, 0.5, 0.0],
    ]
    width_zero = [[0.0] * 4 for _ in range(4)]
    gaussian = evb_ground_state_energy_gaussian_coupling_nstate_kj_mol(
        diabatic, amplitude, width_zero,
    )
    constant = evb_ground_state_energy_nstate_kj_mol(diabatic, amplitude)
    assert gaussian == pytest.approx(constant, rel=0.0, abs=1e-12)


def test_gaussian_at_crossing_matches_constant_coupling() -> None:
    # When all diabatic energies are degenerate (dE = 0 for every pair), the
    # Gaussian factor is exactly 1 regardless of width, so the result must
    # match the constant-coupling ground state.
    energy = 4.0
    coupling = 0.75
    diabatic = [energy, energy, energy]
    amplitude = [
        [0.0, coupling, coupling],
        [coupling, 0.0, coupling],
        [coupling, coupling, 0.0],
    ]
    width = [
        [0.0, 10.0, 10.0],
        [10.0, 0.0, 10.0],
        [10.0, 10.0, 0.0],
    ]
    gaussian = evb_ground_state_energy_gaussian_coupling_nstate_kj_mol(
        diabatic, amplitude, width,
    )
    constant = evb_ground_state_energy_nstate_kj_mol(diabatic, amplitude)
    assert gaussian == pytest.approx(constant, rel=0.0, abs=1e-10)


def test_gaussian_far_from_crossing_decouples_to_diabatic_minimum() -> None:
    # Large |dE| combined with a moderate width drives H_ij -> 0, so the
    # Gaussian ground-state must approach the minimum diabatic energy.
    diabatic = [0.0, 50.0]
    amplitude = [[0.0, 5.0], [5.0, 0.0]]
    width = [[0.0, 1.0], [1.0, 0.0]]  # H_12 ~ 5 * exp(-2500) ~ 0
    gaussian = evb_ground_state_energy_gaussian_coupling_nstate_kj_mol(
        diabatic, amplitude, width,
    )
    assert gaussian == pytest.approx(min(diabatic), rel=0.0, abs=1e-9)


def test_gaussian_matches_two_state_closed_form_at_tunable_gap() -> None:
    # For the two-state case the closed form is still
    #   E_- = 0.5 * ((E1 + E2) - sqrt((E1-E2)^2 + 4 H_12(dE)^2))
    # with H_12(dE) = A * exp(-mu * dE^2). Check across a representative grid.
    cases = (
        (0.0, 0.0, 2.0, 0.1),
        (0.0, 2.0, 2.0, 0.2),
        (-3.0, 4.0, 1.25, 0.05),
        (-10.0, 10.0, 3.0, 0.0),  # width 0 -> constant coupling
    )
    for e1, e2, amp, mu in cases:
        gap = e1 - e2
        h = amp * math.exp(-mu * gap * gap)
        expected = 0.5 * ((e1 + e2) - math.sqrt((e1 - e2) ** 2 + 4.0 * h * h))
        got = evb_ground_state_energy_gaussian_coupling_nstate_kj_mol(
            [e1, e2],
            [[0.0, amp], [amp, 0.0]],
            [[0.0, mu], [mu, 0.0]],
        )
        assert got == pytest.approx(expected, rel=0.0, abs=1e-10), (
            f"2-state Gaussian mismatch for e1={e1}, e2={e2}, amp={amp}, mu={mu}"
        )


def test_gaussian_rejects_negative_width() -> None:
    with pytest.raises(ValueError, match="must be >= 0"):
        evb_ground_state_energy_gaussian_coupling_nstate_kj_mol(
            [0.0, 0.0],
            [[0.0, 1.0], [1.0, 0.0]],
            [[0.0, -1.0], [-1.0, 0.0]],
        )


def test_gaussian_rejects_non_symmetric_amplitude() -> None:
    with pytest.raises(ValueError, match="must be symmetric"):
        evb_ground_state_energy_gaussian_coupling_nstate_kj_mol(
            [0.0, 0.0],
            [[0.0, 1.0], [2.0, 0.0]],
            [[0.0, 0.5], [0.5, 0.0]],
        )


def test_gaussian_rejects_non_symmetric_width() -> None:
    with pytest.raises(ValueError, match="must be symmetric"):
        evb_ground_state_energy_gaussian_coupling_nstate_kj_mol(
            [0.0, 0.0],
            [[0.0, 1.0], [1.0, 0.0]],
            [[0.0, 0.1], [0.3, 0.0]],
        )


def test_gaussian_rejects_nonzero_diagonal() -> None:
    with pytest.raises(ValueError, match="diagonal entry"):
        evb_ground_state_energy_gaussian_coupling_nstate_kj_mol(
            [0.0, 0.0],
            [[5.0, 1.0], [1.0, 0.0]],
            [[0.0, 0.1], [0.1, 0.0]],
        )


def test_gaussian_rejects_shape_mismatch() -> None:
    with pytest.raises(ValueError, match="must be a 3x3"):
        evb_ground_state_energy_gaussian_coupling_nstate_kj_mol(
            [0.0, 1.0, 2.0],
            [[0.0, 0.1], [0.1, 0.0]],
            [[0.0, 1.0], [1.0, 0.0]],
        )


def test_gaussian_rejects_single_state() -> None:
    with pytest.raises(ValueError, match="at least 2 diabatic states"):
        evb_ground_state_energy_gaussian_coupling_nstate_kj_mol(
            [3.0], [[0.0]], [[0.0]],
        )
