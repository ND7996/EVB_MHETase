"""Regression tests for the pairwise nonbond-energy monitor.

Every test is grounded in a hand-worked analytical answer — no OpenMM or
EVBSystem constructed here. The library's EVBSystem-aware wrapper is
exercised indirectly via the identical plumbing in
``test_group_contributions.py``.
"""
from __future__ import annotations

import numpy as np
import pytest

from evbopenmm.analysis.nonbond_monitor import (
    COULOMB_CONSTANT_KJ_NM_PER_E2,
    compute_nonbond_pair_traces_raw,
)

KCAL_PER_KJ = 1.0 / 4.184


# --------------------------------------------------------------------- Coulomb

def test_pure_coulomb_two_point_charges_at_fixed_distance():
    """Two +1/-1 charges at r = 0.5 nm, zero LJ.

    V_coul = k · (+1)·(-1) / 0.5 nm = -277.87... kJ/mol ≈ -66.41 kcal/mol.
    """
    pos = np.array([[0, 0, 0], [0.5, 0, 0]], dtype=float)
    charges = np.array([+1.0, -1.0], dtype=float)
    sig = np.zeros(2)
    eps = np.zeros(2)
    out = compute_nonbond_pair_traces_raw(pos, [(0, 1)], charges, sig, eps)

    expected_kj = -COULOMB_CONSTANT_KJ_NM_PER_E2 / 0.5
    expected_kcal = expected_kj * KCAL_PER_KJ
    assert out["total"].shape == (1, 1)
    assert pytest.approx(out["total"][0, 0], rel=1e-12) == expected_kcal


def test_pure_coulomb_distance_sweep():
    """Energy must fall as 1/r across a multi-frame sweep."""
    r_values = np.array([0.2, 0.3, 0.5, 1.0])  # nm
    n_frames = r_values.size
    pos = np.zeros((n_frames, 2, 3))
    pos[:, 1, 0] = r_values
    charges = np.array([+2.0, -1.0], dtype=float)
    sig = np.zeros(2)
    eps = np.zeros(2)
    out = compute_nonbond_pair_traces_raw(
        pos, [(0, 1)], charges, sig, eps, output_energy_unit="kJ/mol"
    )
    expected = -2.0 * COULOMB_CONSTANT_KJ_NM_PER_E2 / r_values
    np.testing.assert_allclose(out["total"][:, 0], expected, rtol=1e-12)


# --------------------------------------------------------------------- LJ

def test_pure_lj_at_sigma_is_zero():
    """V_LJ(r=σ) = 4ε·[1 - 1] = 0 exactly."""
    sigma = 0.35
    pos = np.array([[0, 0, 0], [sigma, 0, 0]], dtype=float)
    charges = np.zeros(2)
    sig = np.array([sigma, sigma])
    eps = np.array([0.5, 0.5])  # kJ/mol (arbitrary, nonzero to matter)
    out = compute_nonbond_pair_traces_raw(pos, [(0, 1)], charges, sig, eps)
    assert pytest.approx(out["total"][0, 0], abs=1e-12) == 0.0


def test_pure_lj_at_r_min_equals_minus_epsilon():
    """V_LJ(r = 2^(1/6)·σ) = -ε. Check both the total and the kJ-mode output."""
    sigma = 0.35
    r_min = sigma * 2.0 ** (1.0 / 6.0)
    pos = np.array([[0, 0, 0], [r_min, 0, 0]], dtype=float)
    charges = np.zeros(2)
    eps_kj = 1.2  # kJ/mol
    sig = np.array([sigma, sigma])
    eps = np.array([eps_kj, eps_kj])
    out = compute_nonbond_pair_traces_raw(
        pos, [(0, 1)], charges, sig, eps, output_energy_unit="kJ/mol"
    )
    assert pytest.approx(out["total"][0, 0], rel=1e-12) == -eps_kj


# --------------------------------------------------------------------- decompose

def test_decompose_components_sum_to_total():
    """Returned 'coulomb' + 'lj' must equal 'total' element-wise across frames."""
    rng = np.random.default_rng(3)
    n_frames = 8
    pos = rng.uniform(-0.5, 0.5, size=(n_frames, 4, 3))
    # Ensure non-zero separations (offset atom 0 from 1, 2 from 3).
    pos[:, 0, 0] += 1.0
    pos[:, 2, 1] += 1.0
    charges = np.array([+0.5, -0.3, +0.8, -1.0])
    sig = np.array([0.30, 0.35, 0.25, 0.40])
    eps = np.array([0.5, 0.8, 0.2, 1.1])
    pairs = [(0, 1), (2, 3), (0, 2)]
    out = compute_nonbond_pair_traces_raw(
        pos, pairs, charges, sig, eps, decompose=True
    )
    assert set(out) == {"total", "coulomb", "lj"}
    np.testing.assert_allclose(
        out["coulomb"] + out["lj"], out["total"], rtol=1e-14, atol=1e-14
    )


# --------------------------------------------------------------------- mixing rules

def test_lj_mixing_rules_differ_when_sigmas_differ():
    """For unequal σ, LB and geometric mixing produce different energies."""
    pos = np.array([[0, 0, 0], [0.3, 0, 0]], dtype=float)
    charges = np.zeros(2)
    sig = np.array([0.30, 0.40])
    eps = np.array([1.0, 1.0])

    lb = compute_nonbond_pair_traces_raw(
        pos, [(0, 1)], charges, sig, eps, lj_combining="lorentz-berthelot"
    )
    geo = compute_nonbond_pair_traces_raw(
        pos, [(0, 1)], charges, sig, eps, lj_combining="geometric"
    )
    assert lb["total"][0, 0] != pytest.approx(geo["total"][0, 0])

    # Sanity: verify the LB result against the hand-calc σ_eff = 0.5·(0.3+0.4) = 0.35.
    sigma_eff_lb = 0.35
    r = 0.3
    sr6 = (sigma_eff_lb / r) ** 6
    v_kj = 4.0 * 1.0 * (sr6 ** 2 - sr6)
    v_kcal = v_kj * KCAL_PER_KJ
    assert pytest.approx(lb["total"][0, 0], rel=1e-12) == v_kcal


# --------------------------------------------------------------------- error paths

def test_rejects_self_pair():
    pos = np.zeros((1, 3, 3))
    charges = np.zeros(3)
    sig = np.zeros(3)
    eps = np.zeros(3)
    with pytest.raises(ValueError, match="self-pairs"):
        compute_nonbond_pair_traces_raw(pos, [(1, 1)], charges, sig, eps)


def test_rejects_out_of_range_index():
    pos = np.zeros((1, 3, 3))
    charges = np.zeros(3)
    sig = np.zeros(3)
    eps = np.zeros(3)
    with pytest.raises(ValueError, match="out of range"):
        compute_nonbond_pair_traces_raw(pos, [(0, 5)], charges, sig, eps)


def test_rejects_parameter_shape_mismatch():
    pos = np.zeros((1, 4, 3))
    charges = np.zeros(3)  # wrong length
    sig = np.zeros(4)
    eps = np.zeros(4)
    with pytest.raises(ValueError, match="charges_e"):
        compute_nonbond_pair_traces_raw(pos, [(0, 1)], charges, sig, eps)


def test_rejects_zero_distance_pair():
    pos = np.zeros((1, 2, 3))
    charges = np.array([1.0, -1.0])
    sig = np.ones(2) * 0.3
    eps = np.ones(2) * 0.5
    with pytest.raises(ValueError, match="Zero interatomic"):
        compute_nonbond_pair_traces_raw(pos, [(0, 1)], charges, sig, eps)
