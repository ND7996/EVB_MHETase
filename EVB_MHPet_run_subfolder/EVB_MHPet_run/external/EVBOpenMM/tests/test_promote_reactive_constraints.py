"""Unit tests for promote_reactive_constraints_to_bonds.

Guards the reactive-EVB proton-transfer setup: a reactive X-H bond built with
constraints=HBonds becomes an OpenMM constraint (removed from the bond force),
which hides it from reactive-bond detection and (for a shared transferring H)
gets dropped by the scaffold, leaving the atom unbonded. The helper restores
such pairs as flexible harmonic bonds.
"""
import warnings

import openmm
from openmm import unit

from evbopenmm.forces import promote_reactive_constraints_to_bonds


def _toy_system() -> openmm.System:
    s = openmm.System()
    for _ in range(4):
        s.addParticle(1.0)
    s.addConstraint(0, 1, 0.096 * unit.nanometer)  # reactive O-H
    s.addConstraint(2, 3, 0.101 * unit.nanometer)  # unrelated
    return s


def test_promotes_only_targeted_constraint_to_bond():
    s = _toy_system()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        n = promote_reactive_constraints_to_bonds(s, [(0, 1)])
    assert n == 1
    # reactive constraint gone; the unrelated one remains
    assert s.getNumConstraints() == 1
    a, b, _ = s.getConstraintParameters(0)
    assert {a, b} == {2, 3}
    # a HarmonicBondForce now carries (0,1) at r0 = 0.096 nm
    bond_forces = [f for f in s.getForces() if isinstance(f, openmm.HarmonicBondForce)]
    assert len(bond_forces) == 1 and bond_forces[0].getNumBonds() == 1
    i, j, r0, k = bond_forces[0].getBondParameters(0)
    assert {i, j} == {0, 1}
    assert abs(r0.value_in_unit(unit.nanometer) - 0.096) < 1e-9
    assert k.value_in_unit(unit.kilojoule_per_mole / unit.nanometer ** 2) > 0
    assert any("flexible harmonic bond" in str(m.message) for m in caught)


def test_pair_order_irrelevant():
    s = _toy_system()
    assert promote_reactive_constraints_to_bonds(s, [(1, 0)], warn=False) == 1
    assert s.getNumConstraints() == 1


def test_no_targets_and_nonmatching_are_noops():
    s = _toy_system()
    assert promote_reactive_constraints_to_bonds(s, [], warn=False) == 0
    assert promote_reactive_constraints_to_bonds(s, [(0, 3)], warn=False) == 0
    assert s.getNumConstraints() == 2


def test_multiple_reactive_pairs_reverse_safe():
    """Removing several constraints must be index-safe (reverse iteration)."""
    s = openmm.System()
    for _ in range(6):
        s.addParticle(1.0)
    s.addConstraint(0, 1, 0.096 * unit.nanometer)
    s.addConstraint(2, 3, 0.101 * unit.nanometer)
    s.addConstraint(4, 5, 0.109 * unit.nanometer)
    n = promote_reactive_constraints_to_bonds(s, [(0, 1), (4, 5)], warn=False)
    assert n == 2
    assert s.getNumConstraints() == 1
    a, b, _ = s.getConstraintParameters(0)
    assert {a, b} == {2, 3}
