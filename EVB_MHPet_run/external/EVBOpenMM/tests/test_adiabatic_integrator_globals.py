"""Verify the adiabatic CustomIntegrator's symbolic expressions evaluate
correctly inside OpenMM.

We construct a synthetic minimal ``openmm.System`` with three explicit
HarmonicBondForce instances in three distinct force groups (universal,
state-1, state-2). That gives us deterministic V₁, V₂ values to compare
against, isolated from the EVB scaffold-construction code paths (those are
covered separately by ``test_adiabatic_force_group_partition`` and the
existing phase-A scaffold tests).

For each ``(A, μ, α)`` row we:

1. compute the expected mixing in pure Python via
   :func:`compute_adiabatic_mixing`;
2. run a single integrator step;
3. read back the integrator's internal globals and compare.

The Langevin-Middle integrator does a single force evaluation at the start
of the step, so the readback values reflect the *initial* positions and
match the pre-step Python reference exactly.

The NVE integrator does two evaluations per step (before each half-kick),
so we recompute the reference at the post-step positions before comparing.
"""

from __future__ import annotations

import math

import openmm
import pytest
from openmm import unit

from evbopenmm.sampling import (
    build_langevin_middle_adiabatic_integrator,
    build_nve_adiabatic_integrator,
    compute_adiabatic_mixing,
)


def _build_synthetic_system() -> tuple[openmm.System, list[openmm.Vec3]]:
    """Three bonds across two particles, each in its own force group.

    - group 0 (universal): k_U·(r − r₀_U)² /2
    - group 1 (state-1): k_S1·(r − r₀_S1)² /2
    - group 2 (state-2): k_S2·(r − r₀_S2)² /2

    By giving each bond a different equilibrium and stiffness we make
    V₁ ≠ V₂ at any non-trivial geometry, so the mixing is exercised
    non-trivially.
    """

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


def _diabatic_energies_kj(
    context: openmm.Context,
    *,
    u_mask: int,
    s1_mask: int,
    s2_mask: int,
) -> tuple[float, float]:
    def _energy_for(mask: int) -> float:
        if mask == 0:
            return 0.0
        snapshot = context.getState(getEnergy=True, groups=mask)
        return float(snapshot.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))

    e_u = _energy_for(u_mask)
    e_s1 = _energy_for(s1_mask)
    e_s2 = _energy_for(s2_mask)
    return e_u + e_s1, e_u + e_s2


_MIXING_KEYS = ("dV", "H12", "denom", "c1sq", "c2sq", "beta", "w1", "w2")


def _read_mixing(integrator: openmm.CustomIntegrator) -> dict[str, float]:
    return {key: integrator.getGlobalVariableByName(key) for key in _MIXING_KEYS}


_PARAM_GRID = [
    # (A, μ, α)
    (5.0, 0.0, 0.0),
    (12.0, 0.0, 3.0),
    (5.0, 1e-3, 0.0),
    (12.0, 5e-4, -2.0),
    (0.0, 0.0, 0.0),  # zero-coupling sanity (NVE only — Langevin needs deterministic kT but is fine)
]

MASKS = (1 << 0, 1 << 1, 1 << 2)


@pytest.mark.parametrize(("A", "mu", "alpha"), _PARAM_GRID)
def test_langevin_globals_match_python_reference(A, mu, alpha) -> None:
    system, positions = _build_synthetic_system()
    integrator = build_langevin_middle_adiabatic_integrator(
        timestep=0.5,
        temperature=300.0,
        friction=1.0,
        force_group_masks=MASKS,
        coupling_amplitude_kj_mol=A,
        coupling_width_per_kj2_mol2=mu,
        diabatic_offset_kj_mol=alpha,
    )
    context = openmm.Context(system, integrator, openmm.Platform.getPlatformByName("Reference"))
    context.setPositions(positions)

    V1, V2 = _diabatic_energies_kj(context, u_mask=MASKS[0], s1_mask=MASKS[1], s2_mask=MASKS[2])
    expected = compute_adiabatic_mixing(
        state1_energy_kj_mol=V1,
        state2_energy_kj_mol=V2,
        coupling_amplitude_kj_mol=A,
        coupling_width_per_kj2_mol2=mu,
        diabatic_offset_kj_mol=alpha,
    )

    integrator.step(1)
    actual = _read_mixing(integrator)

    # Langevin-Middle uses a single force evaluation at the beginning of
    # the step, so internal globals reflect the initial-position V₁/V₂.
    for key in _MIXING_KEYS:
        assert actual[key] == pytest.approx(expected[key], abs=1e-7, rel=1e-9), (
            f"Langevin readback mismatch on {key!r}: "
            f"actual={actual[key]} expected={expected[key]}"
        )


@pytest.mark.parametrize(("A", "mu", "alpha"), _PARAM_GRID)
def test_nve_globals_match_python_reference(A, mu, alpha) -> None:
    system, positions = _build_synthetic_system()
    integrator = build_nve_adiabatic_integrator(
        timestep=0.5,
        force_group_masks=MASKS,
        coupling_amplitude_kj_mol=A,
        coupling_width_per_kj2_mol2=mu,
        diabatic_offset_kj_mol=alpha,
    )
    context = openmm.Context(system, integrator, openmm.Platform.getPlatformByName("Reference"))
    context.setPositions(positions)

    integrator.step(1)
    actual = _read_mixing(integrator)

    # NVE recomputes mixing twice per step; the readback values therefore
    # reflect the *post-drift* positions.
    V1_post, V2_post = _diabatic_energies_kj(
        context, u_mask=MASKS[0], s1_mask=MASKS[1], s2_mask=MASKS[2]
    )
    expected_post = compute_adiabatic_mixing(
        state1_energy_kj_mol=V1_post,
        state2_energy_kj_mol=V2_post,
        coupling_amplitude_kj_mol=A,
        coupling_width_per_kj2_mol2=mu,
        diabatic_offset_kj_mol=alpha,
    )
    for key in _MIXING_KEYS:
        assert actual[key] == pytest.approx(expected_post[key], abs=1e-7, rel=1e-9), (
            f"NVE readback mismatch on {key!r}: "
            f"actual={actual[key]} expected_post={expected_post[key]}"
        )


def test_validator_rejects_overlapping_masks() -> None:
    with pytest.raises(ValueError, match="overlap"):
        build_nve_adiabatic_integrator(
            timestep=0.5,
            force_group_masks=(0b011, 0b010, 0b100),  # U and S1 share bit 1
            coupling_amplitude_kj_mol=5.0,
        )


def test_validator_rejects_wrong_arity() -> None:
    with pytest.raises(ValueError, match="3-tuple"):
        build_langevin_middle_adiabatic_integrator(
            timestep=0.5,
            temperature=300.0,
            friction=1.0,
            force_group_masks=(0b001, 0b010),  # only two
            coupling_amplitude_kj_mol=5.0,
        )
