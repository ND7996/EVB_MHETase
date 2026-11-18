"""Periodic box shape selection + the minimum-image cutoff validator.

``solvate_periodic_box_states``/``solvate_states`` accept ``box_shape`` ('cube',
'dodecahedron', 'octahedron') and forward it to OpenMM's addSolvent. Because a
truncated octahedron / rhombic dodecahedron is non-orthorhombic, the cutoff limit is
the perpendicular face distance, not the box-vector length -- so the validator uses
``_min_image_width_nm`` rather than the naive diagonal. These tests pin the geometry
math (which OpenMM must agree with) and the validation guards.
"""
import math

import pytest
from openmm import Vec3, unit

from evbopenmm import EVBSystem


def _q(vectors_nm):
    """Wrap a list of 3 (x,y,z) tuples (nm) as an OpenMM box-vector Quantity list."""
    return [Vec3(*v) * unit.nanometer for v in vectors_nm]


def test_min_image_width_of_a_cube_is_the_edge():
    vecs = _q([(2.4, 0, 0), (0, 2.4, 0), (0, 0, 2.4)])
    assert EVBSystem._min_image_width_nm(vecs) == pytest.approx(2.4, abs=1e-9)


def test_min_image_width_of_a_rectangular_box_is_the_shortest_edge():
    vecs = _q([(3.0, 0, 0), (0, 1.8, 0), (0, 0, 2.5)])
    assert EVBSystem._min_image_width_nm(vecs) == pytest.approx(1.8, abs=1e-9)


def test_min_image_width_of_a_triclinic_octahedron_matches_openmm_limit():
    """Textbook truncated-octahedron vectors for d=1.96 nm. OpenMM accepts a cutoff up
    to width/2 and rejects above (verified separately); the width formula must reproduce
    the perpendicular face distance V/|b x c|."""
    d = 1.96
    vecs = _q([(d, 0, 0),
               (d / 3, 2 * math.sqrt(2) / 3 * d, 0),
               (-d / 3, math.sqrt(2) / 3 * d, math.sqrt(6) / 3 * d)])
    # V = 4*sqrt(3)/9 * d^3 ; |b x c| = sqrt(8/9) * d^2 ; width = V/|bxc|
    expected = (4 * math.sqrt(3) / 9 * d**3) / (math.sqrt(8.0 / 9.0) * d**2)
    assert EVBSystem._min_image_width_nm(vecs) == pytest.approx(expected, rel=1e-6)


def _bare_solvatable():
    """A minimally-initialized EVBSystem for exercising the pure validation branches of
    solvate_states without an OpenFF build (the guards run before any solvent is added)."""
    obj = EVBSystem.__new__(EVBSystem)
    return obj


def test_bad_box_shape_is_rejected():
    obj = _bare_solvatable()
    obj._states = {"reactant": object()}
    with pytest.raises(ValueError, match="box_shape 'sphere' is not supported"):
        obj.solvate_states(reference_state="reactant", box_shape="sphere")


def test_box_shape_cannot_combine_with_explicit_box_size():
    obj = _bare_solvatable()
    obj._states = {"reactant": object()}
    with pytest.raises(ValueError, match="cannot be .*combined with an explicit 'box_size'"):
        obj.solvate_states(
            reference_state="reactant", padding=None,
            box_size=(3.0, 3.0, 3.0), box_shape="octahedron",
        )
