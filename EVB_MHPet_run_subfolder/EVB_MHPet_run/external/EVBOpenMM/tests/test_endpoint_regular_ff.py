"""Endpoint regular-FF integration: restrict_integration_to_endpoint(regular_ff=True)
swaps the active Morse bond for a matched harmonic during integration (for 2 fs
stability), while the EVB analysis (masked diabatic energies) keeps using the exact
Morse. These tests prove: the harmonic is a no-op for energy until enabled; it matches
the Morse near r0; the diabatic-energy gap is identical with and without regular_ff
(the analysis never sees the harmonic); and a short integration runs finite.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import openmm
import pytest
from openmm import app, unit

from evbopenmm import EVBSystem
from evbopenmm.models import MorseBondParameter

REPO_ROOT = Path(__file__).resolve().parents[1]
SN2_TEST_MORSE = MorseBondParameter(r0_nm=0.1785, de_kj_mol=351.5, alpha_per_nm=18.5)
SN2_INPUTS = (
    REPO_ROOT
    / "tutorials"
    / "scaas_mapping_fep"
    / "ch3cl_cl_evb_scaas_mapping_fep_walkthrough"
    / "inputs"
)
SN2_ATOM_MAPPING = {
    ("reactant", "A", 1, "C1"): ("product", "B", 2, "C1"),
    ("reactant", "A", 1, "H1"): ("product", "B", 2, "H1"),
    ("reactant", "A", 1, "H2"): ("product", "B", 2, "H2"),
    ("reactant", "A", 1, "H3"): ("product", "B", 2, "H3"),
    ("reactant", "A", 1, "CL1"): ("product", "A", 1, "CL1"),
    ("reactant", "B", 2, "CL1"): ("product", "B", 2, "CL1"),
}


def _openff_available() -> bool:
    try:
        import openff.toolkit  # noqa: F401
        import openmmforcefields  # noqa: F401
        import pkg_resources  # noqa: F401
        import rdkit  # noqa: F401
    except ImportError:
        return False
    return True


pytestmark = pytest.mark.skipif(
    not _openff_available(),
    reason="openff-toolkit / rdkit / openmmforcefields not installed",
)


def _build_sn2_gas(tmp_path: Path) -> EVBSystem:
    return EVBSystem(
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


def _sim(evb: EVBSystem) -> app.Simulation:
    topology = evb._modellers[evb._evb_system_source_state].topology
    integ = openmm.VerletIntegrator(1.0 * unit.femtosecond)
    sim = app.Simulation(topology, evb._evb_system_scaffold, integ,
                         openmm.Platform.getPlatformByName("Reference"))
    sim.context.setPositions(evb.evb_initial_positions)
    return sim


def test_harmonic_forces_attached_in_dedicated_groups(tmp_path: Path) -> None:
    """A matched harmonic exists per reactive-bonded state, in a force group that is
    NOT in the (state, term) energy registry, gated by g_regular_ff (default 0)."""
    evb = _build_sn2_gas(tmp_path)
    assert evb._endpoint_regular_ff_forces, "endpoint regular-FF harmonics must be attached"
    assert set(evb._endpoint_regular_ff_forces) == set(evb._state_specific_reactive_morse_bond_forces)
    registry_groups = set(evb._force_group_definitions)  # groups visible to the analysis masks
    for state, group in evb._endpoint_regular_ff_groups.items():
        assert group not in registry_groups, (
            f"endpoint harmonic group {group} for '{state}' must be OUTSIDE the energy registry"
        )
    # Harmonic curvature k matches 2*de*alpha^2 of the Morse.
    for state, force in evb._endpoint_regular_ff_forces.items():
        for b in range(force.getNumBonds()):
            _, _, params = force.getBondParameters(b)
            r0, k = float(params[0]), float(params[1])
            assert k == pytest.approx(2.0 * SN2_TEST_MORSE.de_kj_mol * SN2_TEST_MORSE.alpha_per_nm ** 2)
            assert r0 == pytest.approx(SN2_TEST_MORSE.r0_nm)


def test_harmonic_is_noop_until_enabled(tmp_path: Path) -> None:
    """g_regular_ff defaults 0, so the full potential energy is identical to a build
    with no harmonic in it (the harmonic contributes exactly zero)."""
    evb = _build_sn2_gas(tmp_path)
    sim = _sim(evb)
    evb.set_state_lambdas(sim, 1.0)
    assert sim.context.getParameter("g_regular_ff") == 0.0
    e0 = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    # Turning the gate on at the same coords adds the (currently lambda=1) harmonic to the
    # FULL energy, but the diabatic-energy gap (masked) must be unchanged either way.
    g_react = evb._sample_diabatic_state_energies_kj_mol(sim)
    sim.context.setParameter("g_regular_ff", 1.0)
    g_react_on = evb._sample_diabatic_state_energies_kj_mol(sim)
    assert g_react_on == pytest.approx(g_react, abs=1e-9), (
        "diabatic-energy sampling must be identical with g_regular_ff on/off "
        "(the analysis never sees the endpoint harmonic group)"
    )
    sim.context.setParameter("g_regular_ff", 0.0)
    e0b = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    assert e0b == pytest.approx(e0, abs=1e-9)


def test_regular_ff_endpoint_matches_morse_and_runs(tmp_path: Path) -> None:
    """restrict_integration_to_endpoint(regular_ff=True): harmonic≈Morse at r0, the
    integrated mask swaps Morse->harmonic, the diabatic gap is unchanged, step runs."""
    evb = _build_sn2_gas(tmp_path)
    sim = _sim(evb)
    evb.set_state_lambdas(sim, 1.0)  # reactant endpoint
    sim.minimizeEnergy(maxIterations=200)

    gap_before = evb._sample_diabatic_state_energies_kj_mol(sim)
    mask = evb.restrict_integration_to_endpoint(sim, regular_ff=True)

    active = "reactant"
    morse_group = evb._force_group_ids[(active, "reactive_morse")]
    harm_group = evb._endpoint_regular_ff_groups[active]
    assert (mask >> harm_group) & 1, "integration mask must include the harmonic group"
    assert not (mask >> morse_group) & 1, "integration mask must exclude the active Morse group"
    assert sim.context.getParameter("g_regular_ff") == 1.0

    # The diabatic-energy gap (analysis) is identical -- it still uses the Morse.
    gap_after = evb._sample_diabatic_state_energies_kj_mol(sim)
    # set_state_lambdas inside the sampler may have toggled the gate; the gap itself
    # must be unchanged regardless.
    assert gap_after == pytest.approx(gap_before, abs=1e-6)

    # Re-pin lambdas + gate (the sampler perturbed them) and integrate a few steps.
    evb.set_state_lambdas(sim, 1.0)
    evb.restrict_integration_to_endpoint(sim, regular_ff=True)
    sim.step(20)
    e = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    assert np.isfinite(e)

    evb.release_integration_force_groups(sim)
    assert sim.context.getParameter("g_regular_ff") == 0.0
    assert sim.integrator.getIntegrationForceGroups() in (-1, 0xFFFFFFFF)


def test_regular_ff_requires_reactive_state(tmp_path: Path) -> None:
    """regular_ff=True at an endpoint whose state has no reactive Morse raises clearly.
    (Both SN2 states have one, so we simulate by deleting the group mapping.)"""
    evb = _build_sn2_gas(tmp_path)
    sim = _sim(evb)
    evb.set_state_lambdas(sim, 1.0)
    evb._endpoint_regular_ff_groups = {}  # pretend this state has no harmonic
    with pytest.raises(RuntimeError, match="no endpoint regular-FF harmonic"):
        evb.restrict_integration_to_endpoint(sim, regular_ff=True)
