"""OPLS preset water-model selection: model='spce' must parameterize added solvent as
SPC/E, not silently fall back to the shipped TIP3P template.

The OPLS preset loads its own water XML (defining the HOH residue template), so a second
water XML cannot simply be layered on (duplicate HOH / clashing 1-4 scales). EVBSystem
therefore SWAPS the shipped tip3p.xml for an OPLS-consistent spce.xml when the most recent
solvation call requested SPC/E. These tests pin the swap logic and the resulting charges.
"""
import os

import pytest
from openmm import app, unit

from evbopenmm import EVBSystem

OPLS = EVBSystem.OPLSAAM_FORCE_FIELD_FILES
OPLS_TIP3P = EVBSystem._OPLS_WATER_MODEL_FILES["tip3p"]
OPLS_SPCE = EVBSystem._OPLS_WATER_MODEL_FILES["spce"]


def _bare(model):
    obj = EVBSystem.__new__(EVBSystem)
    obj._solvation_water_model = model
    return obj


def test_default_tip3p_leaves_files_unchanged():
    assert _bare("tip3p")._apply_water_model_to_files(OPLS) == OPLS


def test_spce_swaps_opls_tip3p_for_spce():
    swapped = _bare("spce")._apply_water_model_to_files(OPLS)
    assert OPLS_TIP3P not in swapped
    assert OPLS_SPCE in swapped
    # only the water file changes; opls-aam.xml + patches keep their positions/order
    assert [os.path.basename(f) for f in swapped] == \
        ["opls-aam.xml", "spce.xml", "opls-aam-patches.xml"]


def test_missing_attribute_defaults_to_tip3p():
    obj = EVBSystem.__new__(EVBSystem)          # no _solvation_water_model set
    assert obj._apply_water_model_to_files(OPLS) == OPLS


def test_spce_without_opls_tip3p_raises():
    with pytest.raises(ValueError, match="no OPLS water template"):
        _bare("spce")._apply_water_model_to_files(("amber14-all.xml",))


def _water_topology():
    top = app.Topology()
    chain = top.addChain()
    res = top.addResidue("HOH", chain)
    o = top.addAtom("O", app.element.oxygen, res)
    h1 = top.addAtom("H1", app.element.hydrogen, res)
    h2 = top.addAtom("H2", app.element.hydrogen, res)
    top.addBond(o, h1); top.addBond(o, h2)
    return top, o


@pytest.mark.parametrize("model,expected_O_charge", [("tip3p", -0.834), ("spce", -0.8476)])
def test_load_force_field_assigns_requested_water_charges(model, expected_O_charge):
    """_load_force_field under the OPLS preset must yield the requested water model's
    partial charges when createSystem parameterizes a bare water."""
    ff = _bare(model)._load_force_field("opls-aam")
    top, o = _water_topology()
    system = ff.createSystem(top, nonbondedMethod=app.NoCutoff, rigidWater=False)
    nb = next(f for f in system.getForces() if f.__class__.__name__ == "NonbondedForce")
    q = nb.getParticleParameters(o.index)[0].value_in_unit(unit.elementary_charge)
    assert q == pytest.approx(expected_O_charge, abs=1e-4)
