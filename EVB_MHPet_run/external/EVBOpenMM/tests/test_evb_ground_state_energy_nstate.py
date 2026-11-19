"""Tests for :func:`evbopenmm.analysis.evb_ground_state_energy_nstate_kj_mol`.

Establishes the N-state EVB Hamiltonian diagonalizer as the foundation for
Phase D multi-state analysis work. The two-state closed-form
:func:`evb_ground_state_energy_kj_mol` remains the hot-path implementation
for the existing two-state pipelines; these tests verify that the matrix
form produces identical results on the N=2 branch and behaves correctly
on N=3/N=4 analytic cases.
"""

from __future__ import annotations

import math

import pytest

from evbopenmm.analysis import (
    evb_ground_state_energy_kj_mol,
    evb_ground_state_energy_nstate_kj_mol,
)


def test_nstate_matches_two_state_closed_form_for_representative_grid() -> None:
    # Representative sweep across (E1, E2, alpha, H12) values. The matrix
    # form and closed-form expression must agree to double-precision accuracy.
    cases = (
        (0.0, 0.0, 0.0, 0.0),
        (0.0, 10.0, 0.0, 0.0),
        (0.0, 10.0, 0.0, 2.0),
        (0.0, 10.0, 3.0, 2.0),
        (-5.0, 5.0, 1.5, 4.0),
        (100.0, -100.0, 10.0, 50.0),
        (1e-6, -1e-6, 0.0, 1e-3),
    )
    for e1, e2, alpha, hij in cases:
        closed_form = evb_ground_state_energy_kj_mol(
            e1, e2, alpha_kj_mol=alpha, hij_kj_mol=hij
        )
        matrix_form = evb_ground_state_energy_nstate_kj_mol(
            [e1, e2 + alpha],
            [[0.0, hij], [hij, 0.0]],
        )
        assert matrix_form == pytest.approx(closed_form, rel=1e-12, abs=1e-12), (
            f"N=2 mismatch for e1={e1}, e2={e2}, alpha={alpha}, hij={hij}: "
            f"closed={closed_form}, matrix={matrix_form}"
        )


def test_uncoupled_case_returns_minimum_diabatic_energy() -> None:
    # With zero off-diagonal coupling, ground state degenerates to the
    # lowest diabatic energy.
    diabatic = [3.2, -1.7, 5.4, 0.1]
    zero_couplings = [[0.0] * 4 for _ in range(4)]
    assert evb_ground_state_energy_nstate_kj_mol(diabatic, zero_couplings) == pytest.approx(
        min(diabatic), rel=0.0, abs=1e-12
    )


def test_three_state_symmetric_analytic_case() -> None:
    # Three degenerate diabatic states with uniform off-diagonal coupling H:
    # Hamiltonian has eigenvalues {E + 2H, E - H, E - H}. Ground state = E - H.
    energy = 4.0
    coupling = 0.75
    diabatic = [energy, energy, energy]
    coupling_matrix = [
        [0.0, coupling, coupling],
        [coupling, 0.0, coupling],
        [coupling, coupling, 0.0],
    ]
    ground = evb_ground_state_energy_nstate_kj_mol(diabatic, coupling_matrix)
    assert ground == pytest.approx(energy - coupling, rel=0.0, abs=1e-10)


def test_four_state_identity_block_diagonal() -> None:
    # Two independent 2-state blocks: Hamiltonian splits as [[A, B], [B, A]]
    # twice. Ground state = lower eigenvalue of block 0.
    e1, e2, h = -3.0, 5.0, 1.5
    diabatic = [e1, e2, 10.0, 12.0]
    coupling = [
        [0.0, h, 0.0, 0.0],
        [h, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.3],
        [0.0, 0.0, 0.3, 0.0],
    ]
    ground = evb_ground_state_energy_nstate_kj_mol(diabatic, coupling)
    expected_block_1_lower = 0.5 * ((e1 + e2) - math.sqrt((e1 - e2) ** 2 + 4.0 * h * h))
    assert ground == pytest.approx(expected_block_1_lower, rel=0.0, abs=1e-10)


def test_rejects_non_symmetric_coupling_matrix() -> None:
    with pytest.raises(ValueError, match="must be symmetric"):
        evb_ground_state_energy_nstate_kj_mol(
            [0.0, 0.0],
            [[0.0, 1.0], [2.0, 0.0]],
        )


def test_rejects_nonzero_diagonal_entries_in_coupling_matrix() -> None:
    # Diagonal shifts should be folded into diabatic_energies, not the
    # off-diagonal matrix, to keep the API honest about what each arg means.
    with pytest.raises(ValueError, match="diagonal entry"):
        evb_ground_state_energy_nstate_kj_mol(
            [0.0, 0.0],
            [[5.0, 1.0], [1.0, 0.0]],
        )


def test_rejects_shape_mismatch() -> None:
    with pytest.raises(ValueError, match="must be a 3x3"):
        evb_ground_state_energy_nstate_kj_mol(
            [0.0, 1.0, 2.0],
            [[0.0, 0.1], [0.1, 0.0]],
        )


def test_rejects_single_state() -> None:
    with pytest.raises(ValueError, match="at least 2 diabatic states"):
        evb_ground_state_energy_nstate_kj_mol([3.0], [[0.0]])
