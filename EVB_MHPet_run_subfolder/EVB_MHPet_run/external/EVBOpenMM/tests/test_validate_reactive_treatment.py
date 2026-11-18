"""Guard: validate_reactive_treatment warns when reactive Morse bonds are installed
without a soft-pair vdW replacement (the reactive atoms would keep hard LJ, whose
r**-12 wall makes the forming-bond region unstable).

The check reads only the two force registries, so we exercise it on a bare instance
(EVBSystem.__new__) with those attributes set — no full system build required.
"""
import warnings

import pytest

from evbopenmm.system import EVBSystem


def _obj(morse=False, softpair=False):
    o = EVBSystem.__new__(EVBSystem)
    o._state_specific_reactive_morse_bond_forces = {"vb1": object()} if morse else {}
    o._state_specific_reactive_vdw_forces = {"vb1": object()} if softpair else {}
    return o


def test_warns_when_morse_without_softpair():
    o = _obj(morse=True, softpair=False)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        o.validate_reactive_treatment()
    assert any("soft-pair" in str(w.message) for w in caught)


def test_no_warning_when_softpair_present():
    o = _obj(morse=True, softpair=True)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        o.validate_reactive_treatment()
    assert not any("soft-pair" in str(w.message) for w in caught)


def test_no_warning_without_reactive_bonds():
    o = _obj(morse=False, softpair=False)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        o.validate_reactive_treatment()
    assert caught == []


def test_raise_on_error():
    o = _obj(morse=True, softpair=False)
    with pytest.raises(RuntimeError, match="soft-pair"):
        o.validate_reactive_treatment(raise_on_error=True)
