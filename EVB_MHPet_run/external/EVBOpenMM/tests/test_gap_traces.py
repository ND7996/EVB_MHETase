"""Regression tests for derived EVB gap traces.

All tests are analytical: the per-frame ground-state eigenvalue of a 2-state
Hamiltonian with equal diagonals E and coupling H is E - |H|; at the crossing
(E_0 = E_1) and with coupling H, the ground state is (E_0 + E_1)/2 - |H|; with
zero coupling the ground state is min over diagonals; the mapping-potential
at λ=(1, 0, …) recovers state-0's trace.
"""
from __future__ import annotations

import numpy as np
import pytest

from evbopenmm.analysis.gap_traces import (
    diabatic_gap_trace,
    evb_ground_state_trace_kj_mol,
    mapping_potential_trace,
)


# --------------------------------------------------------------------- gap

def test_gap_trace_elementwise_difference():
    """Simple two-state sweep: ΔE = E_1 - E_0."""
    e = np.array([
        [10.0, 5.0],
        [7.0, 7.0],
        [3.0, 9.0],
    ])
    out = diabatic_gap_trace(e, state_i=0, state_j=1)
    np.testing.assert_allclose(out, [-5.0, 0.0, 6.0], rtol=1e-14)


def test_gap_trace_sign_flips_when_indices_swap():
    e = np.array([[1.0, 4.0], [2.0, 5.0]])
    forward = diabatic_gap_trace(e, state_i=0, state_j=1)
    reverse = diabatic_gap_trace(e, state_i=1, state_j=0)
    np.testing.assert_allclose(forward, -reverse, rtol=1e-14)


def test_gap_trace_rejects_equal_indices():
    e = np.array([[1.0, 2.0]])
    with pytest.raises(ValueError, match="must be different"):
        diabatic_gap_trace(e, 0, 0)


def test_gap_trace_accepts_single_frame_1d_input():
    e = np.array([3.0, 7.0, 1.0])
    out = diabatic_gap_trace(e, state_i=0, state_j=2)
    assert out.shape == (1,)
    assert pytest.approx(out[0], rel=1e-14) == -2.0


# --------------------------------------------------------------------- ground state

def test_evb_ground_state_zero_coupling_is_min_of_diagonals():
    """With zero off-diagonal coupling, ground state = min per frame."""
    e = np.array([
        [10.0, 5.0, 3.0],
        [-1.0, 4.0, 8.0],
        [0.0, 0.0, 0.0],
    ])
    H = np.zeros((3, 3))
    trace = evb_ground_state_trace_kj_mol(e, H)
    np.testing.assert_allclose(trace, e.min(axis=1), rtol=1e-14)


def test_evb_ground_state_at_crossing_equals_diagonal_minus_abs_h():
    """When diagonals coincide (E_0 = E_1 = E) with off-diagonal ±H,
    ground state = E - |H|."""
    E = 7.5
    H = 2.3
    e = np.array([
        [E, E],
        [E, E],
        [E, E],
    ])
    coupling = np.array([[0.0, H], [H, 0.0]])
    trace = evb_ground_state_trace_kj_mol(e, coupling)
    np.testing.assert_allclose(trace, [E - abs(H)] * 3, rtol=1e-14)


def test_evb_ground_state_two_state_matches_closed_form():
    """General 2-state case: E_- = (E_0 + E_1)/2 - 0.5·sqrt(ΔE² + 4H²)."""
    rng = np.random.default_rng(11)
    e = rng.uniform(-5.0, 5.0, size=(15, 2))
    H = 1.1
    coupling = np.array([[0.0, H], [H, 0.0]])
    trace = evb_ground_state_trace_kj_mol(e, coupling)
    delta = e[:, 0] - e[:, 1]
    expected = 0.5 * (e[:, 0] + e[:, 1]) - 0.5 * np.sqrt(delta ** 2 + 4 * H ** 2)
    np.testing.assert_allclose(trace, expected, rtol=1e-12)


def test_evb_ground_state_rejects_nonzero_diagonal_coupling():
    e = np.array([[1.0, 2.0]])
    coupling = np.array([[0.3, 1.0], [1.0, 0.0]])
    with pytest.raises(ValueError, match="zero diagonal"):
        evb_ground_state_trace_kj_mol(e, coupling)


def test_evb_ground_state_rejects_asymmetric_coupling():
    e = np.array([[1.0, 2.0]])
    coupling = np.array([[0.0, 1.0], [2.0, 0.0]])
    with pytest.raises(ValueError, match="symmetric"):
        evb_ground_state_trace_kj_mol(e, coupling)


# --------------------------------------------------------------------- mapping potential

def test_mapping_potential_at_state_endpoint_recovers_that_state():
    """λ = e_k (one-hot on state k) → V_m(t) = E_k(t)."""
    e = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])
    for k in range(3):
        lam = np.zeros(3)
        lam[k] = 1.0
        trace = mapping_potential_trace(e, lam)
        np.testing.assert_allclose(trace, e[:, k], rtol=1e-14)


def test_mapping_potential_convex_combination_is_weighted_sum():
    e = np.array([[2.0, 10.0], [4.0, 12.0]])
    lam = [0.25, 0.75]
    trace = mapping_potential_trace(e, lam)
    expected = 0.25 * e[:, 0] + 0.75 * e[:, 1]
    np.testing.assert_allclose(trace, expected, rtol=1e-14)


def test_mapping_potential_rejects_wrong_lambda_length():
    e = np.array([[1.0, 2.0, 3.0]])
    with pytest.raises(ValueError, match="length 3"):
        mapping_potential_trace(e, [0.5, 0.5])
