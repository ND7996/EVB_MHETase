"""Tests for EVBSystem.check_forcefield_consistency and its comparison core.

The guard's job: confirm the EVB build's NON-reactive nonbonded parameters are identical
across diabatic states (and vs an optional reference System), so a plain-MD snapshot can
seed the EVB run consistently; only reactive-region atoms may differ.
"""
import openmm
import pytest

from evbopenmm import EVBSystem


def _nb_system(charges, sigma=0.3, epsilon=0.5):
    system = openmm.System()
    nb = openmm.NonbondedForce()
    for q in charges:
        system.addParticle(1.0)
        nb.addParticle(q, sigma, epsilon)
    system.addForce(nb)
    return system


def test_compare_excuses_allowed_atoms():
    a = _nb_system([0.1, -0.2, 0.1])
    b = _nb_system([0.1, 0.5, 0.1])  # differs only at particle 1
    # particle 1 declared reactive -> no mismatch
    assert EVBSystem._compare_nonbonded_consistency({"a": a, "b": b}, {1}, 1e-6, 1e-6) == []


def test_compare_flags_unexcused_difference():
    a = _nb_system([0.1, -0.2, 0.1])
    b = _nb_system([0.1, 0.5, 0.1])
    mm = EVBSystem._compare_nonbonded_consistency({"a": a, "b": b}, set(), 1e-6, 1e-6)
    assert len(mm) == 1 and mm[0]["kind"] == "particle" and mm[0]["atom"] == 1


def test_compare_flags_lj_difference():
    a = _nb_system([0.1, 0.1], sigma=0.30)
    b = _nb_system([0.1, 0.1], sigma=0.34)  # LJ sigma differs on every atom
    mm = EVBSystem._compare_nonbonded_consistency({"a": a, "b": b}, set(), 1e-6, 1e-6)
    assert len(mm) == 2


def test_compare_flags_particle_count_mismatch():
    a = _nb_system([0.1, 0.1])
    b = _nb_system([0.1, 0.1, 0.1])
    mm = EVBSystem._compare_nonbonded_consistency({"a": a, "b": b}, set(), 1e-6, 1e-6)
    assert any(m["kind"] == "count" for m in mm)


def test_check_forcefield_consistency_water_dimer():
    """Integration: a 2-state water-dimer EVB build is self-consistent across states."""
    pytest.importorskip("openff.toolkit")
    from test_evb_system_phase_a_contract import (
        WATER_DIMER_REACTANT_PDB, WATER_DIMER_PRODUCT_PDB,
        _water_dimer_atom_mapping, _write_state,
    )
    import tempfile
    from pathlib import Path
    with tempfile.TemporaryDirectory() as td:
        r = _write_state(Path(td) / "reactant.pdb", WATER_DIMER_REACTANT_PDB)
        p = _write_state(Path(td) / "product.pdb", WATER_DIMER_PRODUCT_PDB)
        evb = EVBSystem(reactant=r, product=p,
                        atom_mapping=_water_dimer_atom_mapping(), auto_build_forces=False)
        evb.build_evb_system(initial_state="reactant")
        report = evb.check_forcefield_consistency(raise_on_mismatch=False, print_summary=False)
        assert report["consistent"] is True
        assert report["n_atoms"] == 6
