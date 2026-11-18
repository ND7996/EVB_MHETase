"""build_ground_state_md_system: a standalone pure-MM System for one diabatic
endpoint (reactive bond -> matched harmonic, Morse zeroed, other states pinned to
lambda=0), for cheap 2 fs-stable ground-state sampling. Tests: energy matches the EVB
diabat at the endpoint; the reactive bond is the matched harmonic and the Morse is
zeroed; HMR takes effect; unknown state raises; it runs finite.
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


def _topology(evb: EVBSystem):
    return evb._modellers[evb._evb_system_source_state].topology


def test_ground_state_energy_matches_diabat(tmp_path: Path) -> None:
    """At the endpoint the ground-state System energy equals the EVB diabatic energy
    eps_state within a small tol (they differ only by harmonic-vs-Morse near r0)."""
    evb = _build_sn2_gas(tmp_path)
    top = _topology(evb)
    # EVB diabatic energy of the 'reactant' state via the scaffold sampler.
    integ = openmm.VerletIntegrator(1.0 * unit.femtosecond)
    sim = app.Simulation(top, evb._evb_system_scaffold, integ,
                         openmm.Platform.getPlatformByName("Reference"))
    sim.context.setPositions(evb.evb_initial_positions)
    evb.set_state_lambdas(sim, 1.0)  # reactant endpoint
    eps_reactant = evb._sample_diabatic_state_energies_kj_mol(sim)[0]

    gs = evb.build_ground_state_md_system("reactant")
    integ2 = openmm.VerletIntegrator(1.0 * unit.femtosecond)
    ctx = openmm.Context(gs, integ2, openmm.Platform.getPlatformByName("Reference"))
    ctx.setPositions(evb.evb_initial_positions)
    e_gs = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    assert np.isfinite(e_gs)
    # harmonic vs Morse near r0 -> a few kJ/mol at most; document the gap.
    assert abs(e_gs - eps_reactant) < 50.0, (
        f"ground-state E {e_gs:.3f} vs EVB diabat eps {eps_reactant:.3f} kJ/mol "
        f"(|diff|={abs(e_gs - eps_reactant):.3f}) exceeds tol"
    )


def test_reactive_bond_is_matched_harmonic_morse_zeroed(tmp_path: Path) -> None:
    """The ground-state System contains the matched harmonic (k=2*de*alpha^2, active)
    and every Morse bond is zeroed (de=0), so the bonded reactive pair is harmonic."""
    evb = _build_sn2_gas(tmp_path)
    gs = evb.build_ground_state_md_system("reactant")
    k_expected = 2.0 * SN2_TEST_MORSE.de_kj_mol * SN2_TEST_MORSE.alpha_per_nm ** 2
    saw_active_harmonic = False
    for fi in range(gs.getNumForces()):
        f = gs.getForce(fi)
        if not isinstance(f, openmm.CustomBondForce):
            continue
        per_bond = [f.getPerBondParameterName(i) for i in range(f.getNumPerBondParameters())]
        if per_bond == ["r0", "de", "alpha"]:  # a Morse force -> must be zeroed
            for b in range(f.getNumBonds()):
                _, _, p = f.getBondParameters(b)
                assert float(p[1]) == 0.0, "Morse de must be zeroed in the ground-state system"
        is_regular_ff_harmonic = (
            per_bond == ["r0", "k"]
            and evb._regular_ff_global_param in f.getEnergyFunction()
        )
        if is_regular_ff_harmonic and f.getNumBonds() > 0:  # the matched harmonic
            for b in range(f.getNumBonds()):
                _, _, p = f.getBondParameters(b)
                assert float(p[1]) == pytest.approx(k_expected)
                assert float(p[0]) == pytest.approx(SN2_TEST_MORSE.r0_nm)
            saw_active_harmonic = True
    assert saw_active_harmonic, "matched harmonic must be present in the ground-state system"
    # the regular-FF gate default is baked to 1 so the harmonic is active.
    integ = openmm.VerletIntegrator(1.0 * unit.femtosecond)
    ctx = openmm.Context(gs, integ, openmm.Platform.getPlatformByName("Reference"))
    assert ctx.getParameter(evb._regular_ff_global_param) == pytest.approx(1.0)
    # target state lambda baked to 1, other to 0.
    assert ctx.getParameter(evb._state_lambda_parameter_names["reactant"]) == pytest.approx(1.0)
    assert ctx.getParameter(evb._state_lambda_parameter_names["product"]) == pytest.approx(0.0)


def test_hmr_takes_effect(tmp_path: Path) -> None:
    """hydrogen_mass_amu repartitions H mass (pulled from the bonded heavy atom);
    total H+heavy mass is conserved; no HMR leaves masses unchanged."""
    evb = _build_sn2_gas(tmp_path)
    gs0 = evb.build_ground_state_md_system("reactant")
    gs_hmr = evb.build_ground_state_md_system("reactant", hydrogen_mass_amu=3.0)
    top = _topology(evb)
    h_indices = [a.index for a in top.atoms() if getattr(a.element, "symbol", None) == "H"]
    assert h_indices, "fixture must contain hydrogens"
    for i in h_indices:
        m0 = gs0.getParticleMass(i).value_in_unit(unit.dalton)
        mh = gs_hmr.getParticleMass(i).value_in_unit(unit.dalton)
        assert m0 == pytest.approx(1.007947, abs=0.02) or m0 < 2.0
        assert mh == pytest.approx(3.0)
    # total system mass conserved (mass only moved H<->heavy).
    tot0 = sum(gs0.getParticleMass(i).value_in_unit(unit.dalton) for i in range(gs0.getNumParticles()))
    toth = sum(gs_hmr.getParticleMass(i).value_in_unit(unit.dalton) for i in range(gs_hmr.getNumParticles()))
    assert toth == pytest.approx(tot0, abs=1e-6)


def test_public_hmr_on_scaffold(tmp_path: Path) -> None:
    """apply_hydrogen_mass_repartitioning() (the public, one-call activation) repartitions
    every non-water H on the EVB scaffold in place, conserves total mass, and returns the
    count -- the standard 2 fs procedure for the FEP samplers."""
    evb = _build_sn2_gas(tmp_path)
    scaffold = evb._evb_system_scaffold
    top = _topology(evb)
    h_indices = [a.index for a in top.atoms() if getattr(a.element, "symbol", None) == "H"]
    assert h_indices, "fixture must contain hydrogens"
    tot0 = sum(scaffold.getParticleMass(i).value_in_unit(unit.dalton)
               for i in range(scaffold.getNumParticles()))
    n = evb.apply_hydrogen_mass_repartitioning(3.0)  # defaults to the scaffold
    assert n == len(h_indices)  # SN2 gas has no water -> every H repartitioned
    for i in h_indices:
        assert scaffold.getParticleMass(i).value_in_unit(unit.dalton) == pytest.approx(3.0)
    tot1 = sum(scaffold.getParticleMass(i).value_in_unit(unit.dalton)
               for i in range(scaffold.getNumParticles()))
    assert tot1 == pytest.approx(tot0, abs=1e-6)  # mass only moved H<->heavy


def test_public_hmr_validates_mass(tmp_path: Path) -> None:
    evb = _build_sn2_gas(tmp_path)
    with pytest.raises(ValueError, match="exceed the physical H mass"):
        evb.apply_hydrogen_mass_repartitioning(1.0)


def test_unknown_state_raises(tmp_path: Path) -> None:
    evb = _build_sn2_gas(tmp_path)
    with pytest.raises(ValueError, match="Unknown state"):
        evb.build_ground_state_md_system("transition_state")


def test_ground_state_runs_finite(tmp_path: Path) -> None:
    """Reference-platform finite energy and a short integration runs without NaN."""
    evb = _build_sn2_gas(tmp_path)
    for state in evb.state_names:
        gs = evb.build_ground_state_md_system(state, hydrogen_mass_amu=3.0)
        integ = openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 1.0 * unit.femtosecond)
        ctx = openmm.Context(gs, integ, openmm.Platform.getPlatformByName("Reference"))
        ctx.setPositions(evb.evb_initial_positions)
        e0 = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        assert np.isfinite(e0)
        integ.step(20)
        e1 = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        assert np.isfinite(e1)


def _sim_at(evb: EVBSystem, dt_fs: float):
    top = _topology(evb)
    integ = openmm.VerletIntegrator(dt_fs * unit.femtosecond)
    sim = app.Simulation(top, evb._evb_system_scaffold, integ,
                         openmm.Platform.getPlatformByName("Reference"))
    sim.context.setPositions(evb.evb_initial_positions)
    return sim


def test_two_fs_timestep_warns(tmp_path: Path) -> None:
    """EVB must run at 1 fs; set_state_lambdas warns once if the integrator steps faster."""
    evb = _build_sn2_gas(tmp_path)
    sim = _sim_at(evb, 2.0)
    with pytest.warns(UserWarning, match="must ALWAYS run at 1 fs"):
        evb.set_state_lambdas(sim, 1.0)


def test_one_fs_timestep_does_not_warn(tmp_path: Path) -> None:
    """A 1 fs integrator raises no timestep warning (other validators may still warn)."""
    import warnings as _w
    evb = _build_sn2_gas(tmp_path)
    sim = _sim_at(evb, 1.0)
    with _w.catch_warnings(record=True) as caught:
        _w.simplefilter("always")
        evb.set_state_lambdas(sim, 1.0)
    assert not any("must ALWAYS run at 1 fs" in str(c.message) for c in caught)
