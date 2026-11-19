"""Verify the integrator's adiabatic force matches the finite-difference
gradient of :math:`E_-`.

The adiabatic gradient identity used by the CustomIntegrator is

.. math::
   -\\nabla E_- = -\\nabla V_U + w_1\\,(-\\nabla V_{S1}) + w_2\\,(-\\nabla V_{S2})

with weights ``w_i`` that depend on the diabatic energies through the
mixing scalars from :func:`compute_adiabatic_mixing`. We:

1. step a Langevin-Middle integrator once (force evaluated at the initial
   positions);
2. read back ``F_adia`` (per-DOF), the forces the kick used;
3. independently compute :math:`E_-` at perturbed positions and form the
   central-difference gradient via the same Python reference;
4. assert the two agree to a tight tolerance.

This catches sign mistakes in the integrator string expressions, errors in
the Hellmann–Feynman derivation, and anything that breaks the
universal/state-1/state-2 partition.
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
    """Three harmonic bonds on two particles, each in its own force group."""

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


def _evaluate_e_minus(
    context: openmm.Context,
    positions: list[openmm.Vec3],
    *,
    A: float,
    mu: float,
    alpha: float,
) -> float:
    context.setPositions(positions)

    def _energy(mask: int) -> float:
        snapshot = context.getState(getEnergy=True, groups=mask)
        return float(snapshot.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))

    e_u = _energy(MASKS[0])
    e_s1 = _energy(MASKS[1])
    e_s2 = _energy(MASKS[2])
    V1 = e_u + e_s1
    V2 = e_u + e_s2
    return compute_adiabatic_mixing(
        state1_energy_kj_mol=V1,
        state2_energy_kj_mol=V2,
        coupling_amplitude_kj_mol=A,
        coupling_width_per_kj2_mol2=mu,
        diabatic_offset_kj_mol=alpha,
    )["E_minus"]


def _finite_difference_force(
    context: openmm.Context,
    positions: list[openmm.Vec3],
    *,
    A: float,
    mu: float,
    alpha: float,
    eps_nm: float = 5e-6,
) -> list[list[float]]:
    """Central-difference gradient of E_minus, returned as forces (-∇E_-)."""

    n_atoms = len(positions)
    forces: list[list[float]] = []
    for atom_idx in range(n_atoms):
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
            e_plus = _evaluate_e_minus(context, plus, A=A, mu=mu, alpha=alpha)
            e_minus = _evaluate_e_minus(context, minus, A=A, mu=mu, alpha=alpha)
            atom_force[dim] = -(e_plus - e_minus) / (2.0 * eps_nm)
        forces.append(atom_force)
    return forces


@pytest.mark.parametrize(
    ("A", "mu", "alpha"),
    [
        (5.0, 0.0, 0.0),       # constant coupling, symmetric
        (12.0, 0.0, 3.0),      # constant coupling, asymmetric offset
        (8.0, 1e-3, 0.0),      # narrow Gaussian
        (12.0, 5e-4, -2.0),    # general Gaussian + offset (β ≠ 0)
    ],
)
def test_integrator_force_matches_finite_difference(
    A: float, mu: float, alpha: float
) -> None:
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

    integrator.step(1)
    # Langevin-Middle evaluates the force once at the start of the step,
    # so F_adia reflects the *initial* positions.
    f_adia_raw = integrator.getPerDofVariableByName("F_adia")
    f_adia = [[float(component) for component in vec] for vec in f_adia_raw]

    # Restore initial positions and probe the FD gradient using the same
    # context (no integration involved — purely energy queries).
    fd_force = _finite_difference_force(
        context, positions, A=A, mu=mu, alpha=alpha
    )

    # Tolerances: forces here are O(10^2) kJ/mol/nm; central difference
    # at eps=5e-6 nm gives a few-decimal-place agreement.
    for atom_idx in range(len(positions)):
        for dim in range(3):
            assert f_adia[atom_idx][dim] == pytest.approx(
                fd_force[atom_idx][dim], abs=1e-2, rel=1e-4
            ), (
                f"force mismatch at atom={atom_idx} dim={dim}: "
                f"integrator={f_adia[atom_idx][dim]} "
                f"finite_difference={fd_force[atom_idx][dim]}"
            )
