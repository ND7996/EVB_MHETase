"""Tests for the distance-dependent (Q6-style) off-diagonal EVB coupling.

The Warshel/Q6 form ``H12(r) = A * exp(-mu * (r - r0))`` (Q6 ``qfep``:
``Hij = A*exp(-mu*(rkl - rxy0))``) is the distance-dependent alternative to the
constant-H12 path. These tests pin:

- ``mu = 0`` reduces to the constant coupling A (the existing default path);
- at ``r = r0`` the coupling equals A regardless of mu;
- the exponential decays with increasing r;
- the distance-coupling ground state matches the constant-H12 ground state when
  the coupling values coincide.
"""

from __future__ import annotations

import math

import pytest

from evbopenmm.analysis import (
    evb_distance_coupling_kj_mol,
    evb_ground_state_energy_distance_coupling_kj_mol,
    evb_ground_state_energy_kj_mol,
)


def test_zero_decay_is_constant_coupling() -> None:
    a = 12.5
    for r in (0.1, 0.2, 0.35, 0.8):
        assert evb_distance_coupling_kj_mol(r, amplitude_kj_mol=a, decay_per_nm=0.0) == pytest.approx(a)


def test_coupling_equals_amplitude_at_reference_distance() -> None:
    a, r0 = 9.0, 0.23
    assert evb_distance_coupling_kj_mol(
        r0, amplitude_kj_mol=a, decay_per_nm=30.0, reference_distance_nm=r0
    ) == pytest.approx(a)


def test_coupling_decays_with_distance() -> None:
    a, mu, r0 = 50.0, 25.0, 0.18
    near = evb_distance_coupling_kj_mol(0.20, amplitude_kj_mol=a, decay_per_nm=mu, reference_distance_nm=r0)
    far = evb_distance_coupling_kj_mol(0.40, amplitude_kj_mol=a, decay_per_nm=mu, reference_distance_nm=r0)
    assert near > far
    # explicit value check
    expected_far = a * math.exp(-mu * (0.40 - r0))
    assert far == pytest.approx(expected_far)


def test_ground_state_distance_coupling_matches_constant_when_values_agree() -> None:
    e1, e2, alpha = -150.0, -120.0, 10.0
    a, mu, r0, r = 40.0, 20.0, 0.18, 0.30
    hij = a * math.exp(-mu * (r - r0))
    via_distance = evb_ground_state_energy_distance_coupling_kj_mol(
        e1, e2, alpha_kj_mol=alpha,
        coupling_distance_nm=r, amplitude_kj_mol=a, decay_per_nm=mu, reference_distance_nm=r0,
    )
    via_constant = evb_ground_state_energy_kj_mol(e1, e2, alpha_kj_mol=alpha, hij_kj_mol=hij)
    assert via_distance == pytest.approx(via_constant)


def test_ground_state_zero_decay_matches_constant_h12_path() -> None:
    e1, e2, alpha, a = -10.0, 25.0, 3.0, 7.5
    via_distance = evb_ground_state_energy_distance_coupling_kj_mol(
        e1, e2, alpha_kj_mol=alpha, coupling_distance_nm=0.9, amplitude_kj_mol=a, decay_per_nm=0.0,
    )
    via_constant = evb_ground_state_energy_kj_mol(e1, e2, alpha_kj_mol=alpha, hij_kj_mol=a)
    assert via_distance == pytest.approx(via_constant)
