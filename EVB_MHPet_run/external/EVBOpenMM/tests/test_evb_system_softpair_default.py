"""Regression: reactive soft-pair is in the unconditional auto-build path.

The Q6-binary-accurate soft-pair on forming/breaking reactive pairs is the
parity-validated behaviour of EVBOpenMM's EVB layer. After the parity work
landed it was opt-in via ``add_reactive_softpair_vdw_forces``; this
test pins the new default so the engine produces Q6-compatible behaviour
regardless of which force field parameterizes the rest of the system.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from evbopenmm import EVBSystem
from evbopenmm.models import MorseBondParameter


REPO_ROOT = Path(__file__).resolve().parents[1]


# Placeholder Morse parameters for the C-Cl reactive bond. The library
# requires Morse parameters for every reactive pair, so the regression
# tests must supply them; the values here are reasonable but should not
# be relied on as scientifically calibrated -- production callers must
# fit Morse to their own QM dissociation curves.
SN2_TEST_MORSE = MorseBondParameter(r0_nm=0.1785, de_kj_mol=351.5, alpha_per_nm=18.5)
SN2_INPUTS = (
    REPO_ROOT
    / "tutorials"
    / "scaas_mapping_fep"
    / "ch3cl_cl_evb_scaas_mapping_fep_walkthrough"
    / "inputs"
)

# Same atom mapping as ``tools/sn2/build_sn2_system.SN2_ATOM_MAPPING``.
SN2_ATOM_MAPPING = {
    ("reactant", "A", 1, "C1"): ("product", "B", 2, "C1"),
    ("reactant", "A", 1, "H1"): ("product", "B", 2, "H1"),
    ("reactant", "A", 1, "H2"): ("product", "B", 2, "H2"),
    ("reactant", "A", 1, "H3"): ("product", "B", 2, "H3"),
    ("reactant", "A", 1, "CL1"): ("product", "A", 1, "CL1"),
    ("reactant", "B", 2, "CL1"): ("product", "B", 2, "CL1"),
}


def _openff_optional_imports_available() -> bool:
    """openff-toolkit / rdkit / openmmforcefields are optional deps; skip when absent.

    Also requires ``pkg_resources`` (setuptools), which the openff plugins
    discover force-field directories through. Some minimal CI envs ship
    openff-toolkit without it, in which case parameterisation crashes deep
    inside the toolkit; skip the test rather than chase that environment.
    """
    try:
        import openff.toolkit  # noqa: F401
        import rdkit  # noqa: F401
        import openmmforcefields  # noqa: F401
        import pkg_resources  # noqa: F401
    except ImportError:
        return False
    return True


@pytest.mark.skipif(
    not _openff_optional_imports_available(),
    reason="openff-toolkit / rdkit / openmmforcefields not installed",
)
def test_default_construction_attaches_softpair_when_reactive_pairs_exist(
    tmp_path: Path,
) -> None:
    evb = EVBSystem(
        reactant=SN2_INPUTS / "pdb" / "CH3Cl_Cl-.pdb",
        product=SN2_INPUTS / "pdb" / "Cl-_CH3Cl.pdb",
        atom_mapping=SN2_ATOM_MAPPING,
        ligand_sdf_files={
            "CCL": SN2_INPUTS / "mol" / "CH3Cl.sdf",
            "CL": SN2_INPUTS / "mol" / "Cl-.sdf",
        },
        ligand_charges={"CCL": 0.0, "CL": -1.0},
        parameterization_output=tmp_path / "openff_cache",
        verbose=False,
        reactive_morse_parameters=SN2_TEST_MORSE,
    )

    # Default __init__ MUST attach reactive soft-pair forces when reactive pairs exist.
    assert evb._state_specific_reactive_vdw_forces, (
        "reactive soft-pair forces must be attached automatically when the "
        "EVB system has forming/breaking bond pairs."
    )
    assert set(evb._state_specific_reactive_vdw_forces.keys()) == {"reactant", "product"}
    for state_name, force in evb._state_specific_reactive_vdw_forces.items():
        # The state filter must keep the bonded reactive pair OUT of that state's
        # softpair force (Morse handles the bonded-state energy).
        assert force.getNumBonds() >= 1, (
            f"State '{state_name}' should have at least one softpair bond "
            "(the non-bonded-in-this-state reactive pair)."
        )


@pytest.mark.skipif(
    not _openff_optional_imports_available(),
    reason="openff-toolkit / rdkit / openmmforcefields not installed",
)
def test_per_atom_softpair_overrides_propagate_through_init(tmp_path: Path) -> None:
    """The SN2 study passes Q6 ``ccl_cl.fep`` per-atom values -- they must
    survive the auto-build path and end up in the softpair force's per-bond
    parameters (A_cross, B_cross from geometric combining of per-atom (C, a))."""

    KJ_PER_KCAL = 4.184
    sn2_softpair = {"C": (91.0, 2.5), "Cl": (90.0, 2.5)}
    expected_a_cross_kj = 91.0 * 90.0 * KJ_PER_KCAL  # C * Cl
    expected_b_cross_per_nm = 2.5 * 2.5 / 0.1  # geometric of (a/A)

    evb = EVBSystem(
        reactant=SN2_INPUTS / "pdb" / "CH3Cl_Cl-.pdb",
        product=SN2_INPUTS / "pdb" / "Cl-_CH3Cl.pdb",
        atom_mapping=SN2_ATOM_MAPPING,
        ligand_sdf_files={
            "CCL": SN2_INPUTS / "mol" / "CH3Cl.sdf",
            "CL": SN2_INPUTS / "mol" / "Cl-.sdf",
        },
        ligand_charges={"CCL": 0.0, "CL": -1.0},
        parameterization_output=tmp_path / "openff_cache",
        verbose=False,
        softpair_parameters_by_atom_type=sn2_softpair,
        reactive_morse_parameters=SN2_TEST_MORSE,
    )

    force = evb._state_specific_reactive_vdw_forces["reactant"]
    # Each non-bonded-in-this-state reactive C-Cl pair carries (A_cross, B_cross, q_i*q_j)
    # as per-bond parameters.
    assert force.getNumBonds() >= 1
    _, _, params = force.getBondParameters(0)
    a_cross, b_cross = float(params[0]), float(params[1])
    assert a_cross == pytest.approx(expected_a_cross_kj, rel=1e-9)
    assert b_cross == pytest.approx(expected_b_cross_per_nm, rel=1e-9)


@pytest.mark.skipif(
    not _openff_optional_imports_available(),
    reason="openff-toolkit / rdkit / openmmforcefields not installed",
)
def test_construction_without_reactive_morse_parameters_raises(tmp_path: Path) -> None:
    """Reactive pairs without Morse parameters MUST raise -- a force-field
    parameterisation alone yields a harmonic bond, which can't dissociate."""
    with pytest.raises(ValueError, match="reactive_morse_parameters"):
        EVBSystem(
            reactant=SN2_INPUTS / "pdb" / "CH3Cl_Cl-.pdb",
            product=SN2_INPUTS / "pdb" / "Cl-_CH3Cl.pdb",
            atom_mapping=SN2_ATOM_MAPPING,
            ligand_sdf_files={
                "CCL": SN2_INPUTS / "mol" / "CH3Cl.sdf",
                "CL": SN2_INPUTS / "mol" / "Cl-.sdf",
            },
            ligand_charges={"CCL": 0.0, "CL": -1.0},
            parameterization_output=tmp_path / "openff_cache",
            verbose=False,
            # reactive_morse_parameters intentionally omitted
        )


@pytest.mark.skipif(
    not _openff_optional_imports_available(),
    reason="openff-toolkit / rdkit / openmmforcefields not installed",
)
def test_morse_replaces_harmonic_for_reactive_pair(tmp_path: Path) -> None:
    """The reactive harmonic-bond entries must be zeroed out (k=0) and a
    matching Morse force must be present for the bonded state."""
    evb = EVBSystem(
        reactant=SN2_INPUTS / "pdb" / "CH3Cl_Cl-.pdb",
        product=SN2_INPUTS / "pdb" / "Cl-_CH3Cl.pdb",
        atom_mapping=SN2_ATOM_MAPPING,
        ligand_sdf_files={
            "CCL": SN2_INPUTS / "mol" / "CH3Cl.sdf",
            "CL": SN2_INPUTS / "mol" / "Cl-.sdf",
        },
        ligand_charges={"CCL": 0.0, "CL": -1.0},
        parameterization_output=tmp_path / "openff_cache",
        verbose=False,
        reactive_morse_parameters=SN2_TEST_MORSE,
    )

    # 1) Reactive harmonic state-specific entries zeroed (k=0)
    for state_name, force in evb._state_specific_bond_forces.items():
        for i in range(force.getNumBonds()):
            _, _, params = force.getBondParameters(i)
            assert float(params[1]) == pytest.approx(0.0, abs=1e-12), (
                f"Reactive bond entry in state '{state_name}' must have k=0 "
                "(replaced by Morse)."
            )

    # 2) Morse force exists for both states with the supplied parameters
    morse_forces = evb._state_specific_reactive_morse_bond_forces
    assert set(morse_forces.keys()) == {"reactant", "product"}
    for state_name, force in morse_forces.items():
        assert force.getNumBonds() >= 1
        _, _, params = force.getBondParameters(0)
        r0, de, alpha = float(params[0]), float(params[1]), float(params[2])
        assert r0 == pytest.approx(SN2_TEST_MORSE.r0_nm, rel=1e-9)
        assert de == pytest.approx(SN2_TEST_MORSE.de_kj_mol, rel=1e-9)
        assert alpha == pytest.approx(SN2_TEST_MORSE.alpha_per_nm, rel=1e-9)
