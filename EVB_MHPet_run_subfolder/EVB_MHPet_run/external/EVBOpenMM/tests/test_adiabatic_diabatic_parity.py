"""Verify the A=0 limit of adiabatic dynamics reduces to single-state MD.

When the off-diagonal coupling is zero (``A=0`` and any ``μ``) and the
system is far from the diabatic crossing, the lower eigenvalue of the EVB
Hamiltonian is exactly the lower diabatic energy. The mixing weights
collapse onto ``(w1, w2) = (1, 0)`` (state 1 lower) or ``(0, 1)`` (state 2
lower), so the adiabatic force matches the pure-state force exactly.

We exploit that as a parity check: at ``A=0`` with V₁ << V₂, an NVE
adiabatic trajectory must reproduce, step-by-step, an NVE trajectory of
the same system with only the universal + state-1 forces active. NVE is
deterministic given identical positions, velocities, and integrator
construction, so no statistical tolerance is needed beyond floating-point
roundoff.
"""

from __future__ import annotations

import openmm
import pytest
from openmm import unit

from evbopenmm.sampling import build_nve_adiabatic_integrator


def _full_three_group_system() -> tuple[openmm.System, list[openmm.Vec3]]:
    """Same fixture as in the integrator tests."""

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
        openmm.Vec3(0.18, 0.0, 0.0),  # near state-1 equilibrium → V₁ << V₂
    ]
    return system, positions


def _state1_only_system() -> tuple[openmm.System, list[openmm.Vec3]]:
    """Reference system with only universal + state-1 bonds (drop state-2)."""

    system = openmm.System()
    system.addParticle(12.0 * unit.dalton)
    system.addParticle(35.5 * unit.dalton)

    bond_u = openmm.HarmonicBondForce()
    bond_u.addBond(0, 1, 0.10 * unit.nanometer, 100.0 * unit.kilojoules_per_mole / unit.nanometer ** 2)
    system.addForce(bond_u)

    bond_s1 = openmm.HarmonicBondForce()
    bond_s1.addBond(0, 1, 0.18 * unit.nanometer, 250.0 * unit.kilojoules_per_mole / unit.nanometer ** 2)
    system.addForce(bond_s1)

    positions = [
        openmm.Vec3(0.0, 0.0, 0.0),
        openmm.Vec3(0.18, 0.0, 0.0),
    ]
    return system, positions


MASKS = (1 << 0, 1 << 1, 1 << 2)


def _run_n_steps(
    system: openmm.System,
    integrator: openmm.Integrator,
    positions: list[openmm.Vec3],
    *,
    n_steps: int,
) -> list[list[float]]:
    """Run NVE for n_steps with zero initial velocities, return final positions."""

    context = openmm.Context(
        system, integrator, openmm.Platform.getPlatformByName("Reference")
    )
    context.setPositions(positions)
    # Zero velocities — fully deterministic NVE.
    context.setVelocitiesToTemperature(0.0 * unit.kelvin)
    integrator.step(n_steps)
    state = context.getState(getPositions=True)
    return [
        [float(component.value_in_unit(unit.nanometer)) for component in vec]
        for vec in state.getPositions()
    ]


def test_adiabatic_at_zero_coupling_matches_state1_dynamics() -> None:
    n_steps = 50

    # Adiabatic NVE on the full 3-group EVB system, with A=0:
    # dV ≈ V₂ - V₁ ≫ 0, c1sq → 1, c2sq → 0, w1 → 1, w2 → 0.
    full_system, full_positions = _full_three_group_system()
    adiabatic_int = build_nve_adiabatic_integrator(
        timestep=0.5 * unit.femtosecond,
        force_group_masks=MASKS,
        coupling_amplitude_kj_mol=0.0,
        coupling_width_per_kj2_mol2=0.0,
        diabatic_offset_kj_mol=0.0,
    )
    adiabatic_final = _run_n_steps(
        full_system, adiabatic_int, full_positions, n_steps=n_steps
    )

    # Reference NVE on the universal + state-1 system only.
    ref_system, ref_positions = _state1_only_system()
    ref_int = openmm.VerletIntegrator(0.5 * unit.femtosecond)
    ref_final = _run_n_steps(ref_system, ref_int, ref_positions, n_steps=n_steps)

    for atom_idx in range(len(full_positions)):
        for dim in range(3):
            assert adiabatic_final[atom_idx][dim] == pytest.approx(
                ref_final[atom_idx][dim], abs=1e-7, rel=1e-9
            ), (
                f"adiabatic vs state-1 NVE divergence at atom={atom_idx} dim={dim}: "
                f"adiabatic={adiabatic_final[atom_idx][dim]} ref={ref_final[atom_idx][dim]}"
            )


def test_adiabatic_at_zero_coupling_locks_populations_on_lower_state() -> None:
    """At A=0 far from the crossing, c1sq=1 and c2sq=0 throughout the run."""

    full_system, full_positions = _full_three_group_system()
    adiabatic_int = build_nve_adiabatic_integrator(
        timestep=0.5 * unit.femtosecond,
        force_group_masks=MASKS,
        coupling_amplitude_kj_mol=0.0,
        coupling_width_per_kj2_mol2=0.0,
        diabatic_offset_kj_mol=0.0,
    )
    context = openmm.Context(
        full_system, adiabatic_int, openmm.Platform.getPlatformByName("Reference")
    )
    context.setPositions(full_positions)
    context.setVelocitiesToTemperature(0.0 * unit.kelvin)

    for _ in range(10):
        adiabatic_int.step(1)
        c1sq = float(adiabatic_int.getGlobalVariableByName("c1sq"))
        c2sq = float(adiabatic_int.getGlobalVariableByName("c2sq"))
        # Floating-point: dV/denom = sign(dV) so c1sq is exactly 1.0 or
        # exactly 0.0 in IEEE 754 only when dV² + 4·H₁₂² = dV². With H₁₂=0
        # that's true. So tolerance can be tight.
        assert c1sq == pytest.approx(1.0, abs=1e-12)
        assert c2sq == pytest.approx(0.0, abs=1e-12)
