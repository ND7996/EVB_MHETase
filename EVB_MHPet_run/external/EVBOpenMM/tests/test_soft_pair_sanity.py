"""Guard: the soft-pair must be soft where the bond forms.

The Q6 soft-pair replaces the reactive pair's Lennard-Jones so the atoms can reach
bonding distance without an r**-12 wall. If it is itself stiff at the Morse r0 it
rebuilds that wall and the reaction may never be sampled. Being a pure exponential,
this is checkable in closed form before any simulation runs.
"""
import warnings

import pytest

from evbopenmm.forces import check_soft_pair_at_bond_distances, soft_pair_energy_kcal_mol

# Conventional per-element values. C is from Q6's ccl_cl.fep; the rest are convention.
CONVENTIONAL = {"C": (91.0, 2.5), "O": (85.0, 2.5), "N": (85.0, 2.5), "H": (40.0, 2.0)}


def test_matches_the_closed_form():
    """A = C_i*C_j, B = a_i*a_j, evaluated in Angstrom."""
    import math
    expected = (91.0 * 85.0) * math.exp(-(2.5 * 2.5) * 1.4311)
    got = soft_pair_energy_kcal_mol("O", "C", 0.14311,
                                    parameters_by_atom_type=CONVENTIONAL)
    assert got == pytest.approx(expected)


def test_missing_elements_fall_back_to_defaults():
    a = soft_pair_energy_kcal_mol("Xx", "Yy", 0.15)
    b = soft_pair_energy_kcal_mol("Xx", "Yy", 0.15,
                                  parameters_by_atom_type={"C": (91.0, 2.5)})
    assert a == pytest.approx(b)


def test_conventional_values_are_soft_at_a_forming_c_o_bond():
    """~1 kcal/mol at a forming C-O bond is the healthy regime."""
    value = soft_pair_energy_kcal_mol("O", "C", 0.14311,
                                      parameters_by_atom_type=CONVENTIONAL)
    assert value < 5.0


def test_energy_decreases_with_distance():
    near = soft_pair_energy_kcal_mol("O", "C", 0.14, parameters_by_atom_type=CONVENTIONAL)
    far = soft_pair_energy_kcal_mol("O", "C", 0.30, parameters_by_atom_type=CONVENTIONAL)
    assert far < near


def test_clean_parameter_set_passes_silently():
    pairs = [("O", "C", 0.14311), ("N", "H", 0.10135), ("O", "H", 0.09641)]
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        energies = check_soft_pair_at_bond_distances(
            pairs, parameters_by_atom_type=CONVENTIONAL)   # DEFAULT threshold
    assert not [w for w in caught if "soft-pair is stiff" in str(w.message)]
    assert len(energies) == 3


def test_lj_fitted_values_are_flagged_as_too_stiff():
    """Fitting the soft-pair to the LJ repulsion reproduces the wall it should remove.

    These oxygen values come from such a fit; at the forming-bond distance they give
    hundreds of kcal/mol instead of ~1.
    """
    lj_fitted = {"C": (91.0, 2.5), "O": (1150.8, 1.493)}
    value = soft_pair_energy_kcal_mol("O", "C", 0.14311,
                                      parameters_by_atom_type=lj_fitted)
    assert value > 100.0

    with pytest.warns(UserWarning, match="soft-pair is stiff"):
        check_soft_pair_at_bond_distances([("O", "C", 0.14311)],
                                          parameters_by_atom_type=lj_fitted)


def test_raise_on_error():
    with pytest.raises(RuntimeError, match="soft-pair is stiff"):
        check_soft_pair_at_bond_distances(
            [("O", "C", 0.14311)],
            parameters_by_atom_type={"C": (91.0, 2.5), "O": (1150.8, 1.493)},
            raise_on_error=True)


def test_labels_appear_in_the_report():
    energies = check_soft_pair_at_bond_distances(
        [("O", "C", 0.14311)], parameters_by_atom_type=CONVENTIONAL,
        labels=["Ser-OG...C(carbonyl)"], max_kcal_mol=1e9)
    assert "Ser-OG...C(carbonyl)" in energies


def test_label_count_mismatch_is_rejected():
    """Zipping mismatched labels would silently drop pairs from the check."""
    with pytest.raises(ValueError, match="silently drop pairs"):
        check_soft_pair_at_bond_distances(
            [("O", "C", 0.143), ("N", "H", 0.101)],
            parameters_by_atom_type=CONVENTIONAL,
            labels=["only-one"])


def test_conventional_values_pass_at_the_default_threshold():
    """The default must not flag the library's own recommended values.

    A guard that warns on the conventional set gets switched off. The X-H pairs reach
    ~21-27 kcal/mol at their bonded r0 and are healthy; only a soft-pair fitted to
    Lennard-Jones (hundreds) should trip.
    """
    pairs = [("O", "C", 0.14311), ("N", "H", 0.10135), ("O", "H", 0.09641)]
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        check_soft_pair_at_bond_distances(pairs, parameters_by_atom_type=CONVENTIONAL)
    assert not [w for w in caught if "soft-pair is stiff" in str(w.message)]


def test_lj_fitted_values_still_trip_the_default_threshold():
    with pytest.warns(UserWarning, match="soft-pair is stiff"):
        check_soft_pair_at_bond_distances(
            [("O", "C", 0.14311)],
            parameters_by_atom_type={"C": (91.0, 2.5), "O": (1150.8, 1.493)})
