"""Tests for the umbrella-on-ΔV restraint inside the adiabatic integrator.

The restraint adds ``U_umbrella = 0.5 * K * (ΔV − ΔV_center)²`` to the
adiabatic ground-state surface. Its gradient w.r.t. coordinates is
``K * (ΔV − ΔV_center) * (∇V_2 − ∇V_1)`` — i.e. a per-state weight shift
``∓K * (ΔV − ΔV_center)`` on top of the bare adiabatic weights ``w_i``.

Tests cover:

- the Python reference ``compute_adiabatic_mixing`` returns ``w*_eff = w*``
  when ``K = 0`` (the default), so existing A2/A3 closed-form parity tests
  still trivially apply;
- ``w1_eff + w2_eff`` always sums to 1 (umbrella is a symmetric shift);
- the integrator's per-step ``U_umbrella`` and ``w*_eff`` global variables
  match the Python reference at finite ``K`` and finite ``ΔV − ΔV_center``;
- analytic ``F_adia`` (read from the integrator's per-DOF variable) agrees
  with the central-difference gradient of the augmented potential
  ``E_- + U_umbrella``.
"""

from __future__ import annotations

import openmm
import pytest
from openmm import unit

from evbopenmm.sampling import (
    build_langevin_middle_adiabatic_integrator,
    compute_adiabatic_mixing,
)


def _build_synthetic_system() -> tuple[openmm.System, list[openmm.Vec3]]:
    """Three harmonic bonds across two particles, each in its own force group."""

    system = openmm.System()
    system.addParticle(12.0 * unit.dalton)
    system.addParticle(35.5 * unit.dalton)

    bond_u = openmm.HarmonicBondForce()
    bond_u.addBond(0, 1, 0.10 * unit.nanometer, 100.0 * unit.kilojoules_per_mole / unit.nanometer ** 2)
    bond_u.setForceGroup(0)
    system.addForce(bond_u)

    bond_s1 = openmm.HarmonicBondForce()
    bond_s1.addBond(0, 1, 0.18 * unit.nanometer, 250.0 * unit.kilojoules_per_mole / unit.nanometer ** 2)
    bond_s1.setForceGroup(1)
    system.addForce(bond_s1)

    bond_s2 = openmm.HarmonicBondForce()
    bond_s2.addBond(0, 1, 0.30 * unit.nanometer, 180.0 * unit.kilojoules_per_mole / unit.nanometer ** 2)
    bond_s2.setForceGroup(2)
    system.addForce(bond_s2)

    positions = [
        openmm.Vec3(0.0, 0.0, 0.0),
        openmm.Vec3(0.22, 0.0, 0.0),
    ]
    return system, positions


MASKS = (1 << 0, 1 << 1, 1 << 2)


def _diabatic_energies_kj(
    context: openmm.Context,
    *,
    u_mask: int,
    s1_mask: int,
    s2_mask: int,
) -> tuple[float, float]:
    def _energy_for(mask: int) -> float:
        snapshot = context.getState(getEnergy=True, groups=mask)
        return float(snapshot.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))

    e_u = _energy_for(u_mask)
    e_s1 = _energy_for(s1_mask)
    e_s2 = _energy_for(s2_mask)
    return e_u + e_s1, e_u + e_s2


# ----------------------------------------------------------------------
# Pure-Python reference behaviour
# ----------------------------------------------------------------------


def test_reference_zero_K_is_noop() -> None:
    """K = 0 collapses w*_eff onto the bare w*."""

    base = compute_adiabatic_mixing(
        state1_energy_kj_mol=10.0,
        state2_energy_kj_mol=42.0,
        coupling_amplitude_kj_mol=20.0,
    )
    with_umbrella_off = compute_adiabatic_mixing(
        state1_energy_kj_mol=10.0,
        state2_energy_kj_mol=42.0,
        coupling_amplitude_kj_mol=20.0,
        umbrella_force_constant_per_kj_mol=0.0,
        umbrella_dv_center_kj_mol=12345.0,  # center is irrelevant when K=0
    )
    for key in ("w1", "w2", "c1sq", "c2sq", "E_minus"):
        assert base[key] == pytest.approx(with_umbrella_off[key])
    assert with_umbrella_off["w1_eff"] == pytest.approx(with_umbrella_off["w1"])
    assert with_umbrella_off["w2_eff"] == pytest.approx(with_umbrella_off["w2"])
    assert with_umbrella_off["U_umbrella"] == 0.0


@pytest.mark.parametrize(
    ("V1", "V2", "K", "dV_center"),
    [
        (10.0, 20.0, 0.01, 0.0),
        (10.0, 20.0, 0.05, 50.0),
        (10.0, 20.0, 0.05, -50.0),
        (-30.0, 70.0, 0.001, 90.0),
    ],
)
def test_reference_unit_sum_invariants(V1, V2, K, dV_center) -> None:
    mixing = compute_adiabatic_mixing(
        state1_energy_kj_mol=V1,
        state2_energy_kj_mol=V2,
        coupling_amplitude_kj_mol=15.0,
        umbrella_force_constant_per_kj_mol=K,
        umbrella_dv_center_kj_mol=dV_center,
    )
    # The umbrella shift is symmetric: w1_eff + w2_eff = w1 + w2 = 1.
    assert mixing["w1_eff"] + mixing["w2_eff"] == pytest.approx(1.0, abs=1e-12)
    assert mixing["c1sq"] + mixing["c2sq"] == pytest.approx(1.0, abs=1e-12)
    # Restraint energy is non-negative for K >= 0.
    assert mixing["U_umbrella"] >= 0.0


# ----------------------------------------------------------------------
# Integrator-globals readback
# ----------------------------------------------------------------------


_PARAM_GRID = [
    # (K, dV_center)
    (0.0, 0.0),         # umbrella off
    (0.01, 50.0),
    (0.05, -100.0),
    (0.001, 200.0),
]


@pytest.mark.parametrize(("K", "dV_center"), _PARAM_GRID)
def test_integrator_umbrella_globals_match_python_reference(K, dV_center) -> None:
    A = 12.0
    alpha = 3.0
    system, positions = _build_synthetic_system()
    integrator = build_langevin_middle_adiabatic_integrator(
        timestep=0.5,
        temperature=300.0,
        friction=1.0,
        force_group_masks=MASKS,
        coupling_amplitude_kj_mol=A,
        coupling_width_per_kj2_mol2=0.0,
        diabatic_offset_kj_mol=alpha,
        umbrella_force_constant_per_kj_mol=K,
        umbrella_dv_center_kj_mol=dV_center,
    )
    context = openmm.Context(system, integrator, openmm.Platform.getPlatformByName("Reference"))
    context.setPositions(positions)

    V1, V2 = _diabatic_energies_kj(context, u_mask=MASKS[0], s1_mask=MASKS[1], s2_mask=MASKS[2])
    expected = compute_adiabatic_mixing(
        state1_energy_kj_mol=V1,
        state2_energy_kj_mol=V2,
        coupling_amplitude_kj_mol=A,
        coupling_width_per_kj2_mol2=0.0,
        diabatic_offset_kj_mol=alpha,
        umbrella_force_constant_per_kj_mol=K,
        umbrella_dv_center_kj_mol=dV_center,
    )

    integrator.step(1)

    for key in ("w1_eff", "w2_eff", "U_umbrella"):
        actual = float(integrator.getGlobalVariableByName(key))
        assert actual == pytest.approx(expected[key], abs=1e-7, rel=1e-9), (
            f"{key} readback mismatch: actual={actual} expected={expected[key]}"
        )


# ----------------------------------------------------------------------
# Finite-difference force test (umbrella included)
# ----------------------------------------------------------------------


def _augmented_e_at(
    context: openmm.Context,
    positions: list[openmm.Vec3],
    *,
    A: float,
    mu: float,
    alpha: float,
    K: float,
    dV_center: float,
) -> float:
    """E_minus + U_umbrella at the supplied coordinates."""

    context.setPositions(positions)

    def _energy(mask: int) -> float:
        snapshot = context.getState(getEnergy=True, groups=mask)
        return float(snapshot.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))

    e_u = _energy(MASKS[0])
    e_s1 = _energy(MASKS[1])
    e_s2 = _energy(MASKS[2])
    V1 = e_u + e_s1
    V2 = e_u + e_s2
    mix = compute_adiabatic_mixing(
        state1_energy_kj_mol=V1,
        state2_energy_kj_mol=V2,
        coupling_amplitude_kj_mol=A,
        coupling_width_per_kj2_mol2=mu,
        diabatic_offset_kj_mol=alpha,
        umbrella_force_constant_per_kj_mol=K,
        umbrella_dv_center_kj_mol=dV_center,
    )
    return mix["E_minus"] + mix["U_umbrella"]


@pytest.mark.parametrize(
    ("K", "dV_center"),
    [
        (0.01, 50.0),
        (0.05, -100.0),
    ],
)
def test_integrator_force_includes_umbrella_gradient(K, dV_center) -> None:
    A = 12.0
    mu = 0.0
    alpha = 0.0
    system, positions = _build_synthetic_system()
    integrator = build_langevin_middle_adiabatic_integrator(
        timestep=0.5,
        temperature=300.0,
        friction=1.0,
        force_group_masks=MASKS,
        coupling_amplitude_kj_mol=A,
        coupling_width_per_kj2_mol2=mu,
        diabatic_offset_kj_mol=alpha,
        umbrella_force_constant_per_kj_mol=K,
        umbrella_dv_center_kj_mol=dV_center,
    )
    context = openmm.Context(system, integrator, openmm.Platform.getPlatformByName("Reference"))
    context.setPositions(positions)

    integrator.step(1)
    f_adia_raw = integrator.getPerDofVariableByName("F_adia")
    f_adia = [[float(component) for component in vec] for vec in f_adia_raw]

    eps_nm = 5e-6
    fd_force: list[list[float]] = []
    for atom_idx in range(len(positions)):
        atom_force = [0.0, 0.0, 0.0]
        for dim in range(3):
            plus = [openmm.Vec3(*p) for p in positions]
            minus = [openmm.Vec3(*p) for p in positions]
            v_plus = list(plus[atom_idx])
            v_minus = list(minus[atom_idx])
            v_plus[dim] += eps_nm
            v_minus[dim] -= eps_nm
            plus[atom_idx] = openmm.Vec3(*v_plus)
            minus[atom_idx] = openmm.Vec3(*v_minus)
            e_plus = _augmented_e_at(context, plus, A=A, mu=mu, alpha=alpha, K=K, dV_center=dV_center)
            e_minus_val = _augmented_e_at(context, minus, A=A, mu=mu, alpha=alpha, K=K, dV_center=dV_center)
            atom_force[dim] = -(e_plus - e_minus_val) / (2.0 * eps_nm)
        fd_force.append(atom_force)

    for atom_idx in range(len(positions)):
        for dim in range(3):
            assert f_adia[atom_idx][dim] == pytest.approx(
                fd_force[atom_idx][dim], abs=1e-2, rel=1e-4
            ), (
                f"force mismatch at K={K} dV0={dV_center} atom={atom_idx} dim={dim}: "
                f"integrator={f_adia[atom_idx][dim]} FD={fd_force[atom_idx][dim]}"
            )
