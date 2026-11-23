"""Guard: validate_state_dependent_exclusions warns when forming/breaking bonds exist
but add_state_dependent_onethree_exclusion_patches() was never called.

Without that patch the scaffold's nonbonded exclusions reflect only the initial state's
topology, so a forming bond's 1-3 neighbours stay fully interacting in the product
diabat instead of being excluded -- worth ~30 kcal/mol of PMF asymmetry for identity
SN2, and enough to push the reacting fragments apart when the product diabat carries
large formal charges.

The check reads one flag and the reactive-pair map, so it is exercised on a bare
instance (EVBSystem.__new__) -- no full system build required.
"""
import warnings

import pytest

from evbopenmm.system import EVBSystem


def _obj(reactive=True, patched=False, detection_raises=False):
    o = EVBSystem.__new__(EVBSystem)
    o._onethree_patch_applied = patched

    def _pairs():
        if detection_raises:
            raise RuntimeError("scaffold not built")
        return {("vb1", "vb2"): object()} if reactive else {}

    o.get_forming_breaking_bond_pairs = _pairs
    return o


def _warned(o, **kw):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        o.validate_state_dependent_exclusions(**kw)
    return [w for w in caught
            if "add_state_dependent_onethree_exclusion_patches" in str(w.message)]


def test_warns_when_reactive_and_unpatched():
    assert _warned(_obj(reactive=True, patched=False))


def test_no_warning_when_patched():
    assert not _warned(_obj(reactive=True, patched=True))


def test_no_warning_without_reactive_bonds():
    assert not _warned(_obj(reactive=False, patched=False))


def test_raise_on_error():
    with pytest.raises(RuntimeError, match="onethree_exclusion_patches"):
        _obj(reactive=True, patched=False).validate_state_dependent_exclusions(
            raise_on_error=True)


def test_detection_failure_is_silent():
    """Detection must never break a run: if the reactive-pair map cannot be built
    (scaffold not ready), the validator returns quietly rather than raising."""
    assert not _warned(_obj(detection_raises=True))


def test_patch_flag_survives_empty_result():
    """A patch run that finds no state-dependent pairs must still count as applied --
    the pair set is legitimately empty then, which is why a separate flag exists."""
    o = _obj(reactive=True, patched=True)
    o._state_dependent_onefour_pairs = frozenset()
    assert not _warned(o)
