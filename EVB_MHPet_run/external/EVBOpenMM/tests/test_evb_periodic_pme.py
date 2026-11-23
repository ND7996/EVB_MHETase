"""Tests for periodic (PBC) EVB electrostatics.

Stage 1 (this file initially): periodic box plumbing and CutoffPeriodic LJ.
The water-dimer fixture needs no OpenFF and is solvatable with the built-in
TIP3P templates, so these tests run in the runtime-light environment.
"""

from __future__ import annotations

from pathlib import Path

import openmm
import pytest
from openmm import app, unit

from evbopenmm import EVBSystem


WATER_DIMER_REACTANT_PDB = """\
ATOM      1  O   HOH A   1       0.000   0.000   0.000  1.00  0.00           O
ATOM      2  H1  HOH A   1       0.957   0.000   0.000  1.00  0.00           H
ATOM      3  H2  HOH A   1      -0.240   0.927   0.000  1.00  0.00           H
ATOM      4  O   HOH A   2       5.000   0.000   0.000  1.00  0.00           O
ATOM      5  H1  HOH A   2       5.957   0.000   0.000  1.00  0.00           H
ATOM      6  H2  HOH A   2       4.760   0.927   0.000  1.00  0.00           H
TER
END
"""

WATER_DIMER_PRODUCT_PDB = """\
ATOM      1  O   HOH A   1       0.100   0.000   0.000  1.00  0.00           O
ATOM      2  H1  HOH A   1       1.057   0.000   0.000  1.00  0.00           H
ATOM      3  H2  HOH A   1      -0.140   0.927   0.000  1.00  0.00           H
ATOM      4  O   HOH A   2       5.100   0.000   0.000  1.00  0.00           O
ATOM      5  H1  HOH A   2       6.057   0.000   0.000  1.00  0.00           H
ATOM      6  H2  HOH A   2       4.860   0.927   0.000  1.00  0.00           H
TER
END
"""


def _atom_mapping() -> dict[tuple[str, str, int, str], tuple[str, str, int, str]]:
    mapping: dict[tuple[str, str, int, str], tuple[str, str, int, str]] = {}
    for residue_id in (1, 2):
        for atom_name in ("O", "H1", "H2"):
            mapping[("reactant", "A", residue_id, atom_name)] = ("product", "A", residue_id, atom_name)
    return mapping


def _build_water_dimer_evb(tmp_path: Path, *, add_forces: bool = True) -> EVBSystem:
    reactant = (tmp_path / "reactant.pdb")
    reactant.write_text(WATER_DIMER_REACTANT_PDB, encoding="utf-8")
    product = (tmp_path / "product.pdb")
    product.write_text(WATER_DIMER_PRODUCT_PDB, encoding="utf-8")

    evb = EVBSystem(
        reactant=reactant,
        product=product,
        atom_mapping=_atom_mapping(),
        auto_build_forces=False,
    )
    evb.build_evb_system(initial_state="reactant")
    if add_forces:
        evb.add_vdw_forces()
        evb.add_bond_forces()
        evb.add_angle_forces()
        evb.add_torsion_forces()
    return evb


def _custom_nonbonded_methods(system: openmm.System) -> set[int]:
    return {
        f.getNonbondedMethod()
        for f in system.getForces()
        if isinstance(f, openmm.CustomNonbondedForce)
    }


def test_default_path_uses_cutoff_nonperiodic(tmp_path: Path) -> None:
    """Default (non-periodic) build is unchanged: all custom forces CutoffNonPeriodic."""
    evb = _build_water_dimer_evb(tmp_path)
    assert evb._boundary_mode == "nonperiodic"
    methods = _custom_nonbonded_methods(evb._evb_system_scaffold)
    assert methods == {openmm.CustomNonbondedForce.CutoffNonPeriodic}


def test_periodic_solvation_stamps_box_and_sets_cutoff_periodic(tmp_path: Path) -> None:
    evb = _build_water_dimer_evb(tmp_path)
    summary = evb.solvate_periodic_box_states(
        padding=0.9, neutralize=False, nonbonded_cutoff=0.9
    )

    assert summary["solvation_mode"] == "periodic"
    assert evb._boundary_mode == "periodic"

    # Box preserved on every state topology AND stamped on the scaffold System.
    for state_name in ("reactant", "product"):
        assert evb.states[state_name].topology.getPeriodicBoxVectors() is not None
    scaffold_box = evb._evb_system_scaffold.getDefaultPeriodicBoxVectors()
    assert scaffold_box is not None
    edge = float(scaffold_box[0][0].value_in_unit(unit.nanometer))
    assert edge == pytest.approx(summary["box_edges_nm"][0], rel=1e-9)

    methods = _custom_nonbonded_methods(evb._evb_system_scaffold)
    assert methods == {openmm.CustomNonbondedForce.CutoffPeriodic}


def test_periodic_build_runs_on_reference_platform(tmp_path: Path) -> None:
    evb = _build_water_dimer_evb(tmp_path)
    evb.solvate_periodic_box_states(padding=0.9, neutralize=False, nonbonded_cutoff=0.9)

    topology = evb._modellers[evb._evb_system_source_state].topology
    integrator = openmm.LangevinMiddleIntegrator(
        300.0 * unit.kelvin, 5.0 / unit.picosecond, 0.5 * unit.femtosecond
    )
    sim = app.Simulation(
        topology,
        evb._evb_system_scaffold,
        integrator,
        openmm.Platform.getPlatformByName("Reference"),
    )
    sim.context.setPositions(evb.evb_initial_positions)
    evb.set_state_lambdas(sim, 0.5)
    energy = sim.context.getState(getEnergy=True).getPotentialEnergy()
    value = energy.value_in_unit(unit.kilojoules_per_mole)
    assert value == value  # not NaN
    assert abs(value) < 1e7
    sim.step(10)


def test_periodic_cutoff_larger_than_half_box_raises(tmp_path: Path) -> None:
    evb = _build_water_dimer_evb(tmp_path, add_forces=False)
    # padding 0.9 -> ~1.8 nm box; a 1.5 nm cutoff needs a >=3.0 nm box.
    with pytest.raises(ValueError, match="minimum-image width"):
        evb.solvate_periodic_box_states(
            padding=0.9, neutralize=False, nonbonded_cutoff=1.5
        )


def test_enable_scaas_after_periodic_raises(tmp_path: Path) -> None:
    evb = _build_water_dimer_evb(tmp_path)
    evb.solvate_periodic_box_states(padding=0.9, neutralize=False, nonbonded_cutoff=0.9)
    with pytest.raises(RuntimeError, match="incompatible with periodic"):
        evb.enable_scaas(solvent_radius_angstrom=8.0, polarisation=False)


# --- Stage 1: exact per-state PME electrostatics ---------------------------


def _pme_forces(system: openmm.System) -> list[openmm.NonbondedForce]:
    return [f for f in system.getForces() if isinstance(f, openmm.NonbondedForce)]


def test_default_path_has_no_pme_force(tmp_path: Path) -> None:
    """Non-periodic build keeps electrostatics in custom forces: no NonbondedForce."""
    evb = _build_water_dimer_evb(tmp_path)
    assert _pme_forces(evb._evb_system_scaffold) == []
    assert evb._state_pme_g_param_names == {}


def test_per_state_pme_forces_present_and_use_pme(tmp_path: Path) -> None:
    evb = _build_water_dimer_evb(tmp_path)
    evb.solvate_periodic_box_states(padding=0.9, neutralize=False, nonbonded_cutoff=0.9)

    pme = _pme_forces(evb._evb_system_scaffold)
    assert len(pme) == len(evb.state_names)
    for force in pme:
        assert force.getNonbondedMethod() == openmm.NonbondedForce.PME
    # Each PME force is registered under its state so it joins that state's
    # diabatic force-group mask.
    groups = {
        state: term
        for gid, (state, term) in evb._force_group_definitions.items()
        if term == "nonbonded_pme"
    }
    assert set(groups) == set(evb.state_names)


def _simulation(evb: EVBSystem) -> app.Simulation:
    topology = evb._modellers[evb._evb_system_source_state].topology
    sim = app.Simulation(
        topology,
        evb._evb_system_scaffold,
        openmm.VerletIntegrator(1.0 * unit.femtosecond),
        openmm.Platform.getPlatformByName("Reference"),
    )
    sim.context.setPositions(evb.evb_initial_positions)
    return sim


def test_pme_energy_scales_linearly_with_lambda(tmp_path: Path) -> None:
    """g_state = sqrt(lambda) makes each state's full Ewald energy scale by lambda."""
    evb = _build_water_dimer_evb(tmp_path)
    evb.solvate_periodic_box_states(padding=0.9, neutralize=False, nonbonded_cutoff=0.9)
    sim = _simulation(evb)
    group = evb._state_specific_pme_forces["reactant"].getForceGroup()

    evb.set_state_lambdas(sim, 1.0)  # reactant = 1
    assert sim.context.getParameter("evb_pme_g_reactant") == pytest.approx(1.0)
    e_full = sim.context.getState(
        getEnergy=True, groups=1 << group
    ).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    assert abs(e_full) > 1.0  # genuinely nonzero water electrostatics

    evb.set_state_lambdas(sim, 0.5)
    assert sim.context.getParameter("evb_pme_g_reactant") == pytest.approx(0.5 ** 0.5)
    e_half = sim.context.getState(
        getEnergy=True, groups=1 << group
    ).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    assert e_half == pytest.approx(0.5 * e_full, rel=1e-6)


def test_pme_matches_reference_coulomb_at_lambda_one(tmp_path: Path) -> None:
    """No double-count: PME(reactant) at lambda=1 equals the reference state's
    Coulomb-only PME energy."""
    evb = _build_water_dimer_evb(tmp_path)
    evb.solvate_periodic_box_states(padding=0.9, neutralize=False, nonbonded_cutoff=0.9)
    positions = evb.evb_initial_positions

    ref = evb.build_state_systems(
        nonbondedMethod=openmm.app.PME, nonbondedCutoff=0.9 * unit.nanometer
    )["reactant"]
    nb = next(f for f in ref.getForces() if isinstance(f, openmm.NonbondedForce))
    for i in range(nb.getNumParticles()):
        q, s, _e = nb.getParticleParameters(i)
        nb.setParticleParameters(i, q, s, 0.0)
    for i in range(nb.getNumExceptions()):
        a, b, qp, s, _e = nb.getExceptionParameters(i)
        nb.setExceptionParameters(i, a, b, qp, s, 0.0)
    for fi in reversed(range(ref.getNumForces())):
        if not isinstance(ref.getForce(fi), openmm.NonbondedForce):
            ref.removeForce(fi)
    ctx = openmm.Context(
        ref,
        openmm.VerletIntegrator(1.0 * unit.femtosecond),
        openmm.Platform.getPlatformByName("Reference"),
    )
    ctx.setPositions(positions)
    e_ref = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
        unit.kilojoules_per_mole
    )

    sim = _simulation(evb)
    evb.set_state_lambdas(sim, 1.0)
    group = evb._state_specific_pme_forces["reactant"].getForceGroup()
    e_evb = sim.context.getState(
        getEnergy=True, groups=1 << group
    ).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)

    assert e_evb == pytest.approx(e_ref, abs=1e-4)


# ---------------------------------------------------------------------------
# Endpoint integration-force-group restriction (skip zero-weighted diabats)
# ---------------------------------------------------------------------------

def _verlet_sim(evb: EVBSystem) -> app.Simulation:
    topology = evb._modellers[evb._evb_system_source_state].topology
    sim = app.Simulation(
        topology,
        evb._evb_system_scaffold,
        openmm.VerletIntegrator(0.5 * unit.femtosecond),
        openmm.Platform.getPlatformByName("Reference"),
    )
    sim.context.setPositions(evb.evb_initial_positions)
    return sim


def test_active_state_force_group_masks_are_disjoint(tmp_path: Path) -> None:
    evb = _build_water_dimer_evb(tmp_path)
    evb.solvate_periodic_box_states(padding=0.9, neutralize=False, nonbonded_cutoff=0.9)
    per_state, shared = evb._state_force_group_masks()
    assert per_state["reactant"] & per_state["product"] == 0          # disjoint diabats
    assert shared & per_state["reactant"] == 0 and shared & per_state["product"] == 0
    mask_r = evb.active_state_integration_force_groups("reactant")
    assert mask_r == (shared | per_state["reactant"])
    assert mask_r & per_state["product"] == 0                         # excludes product-only groups


def test_restrict_to_endpoint_is_exact_and_bit_identical(tmp_path: Path) -> None:
    """Dropping the zero-weighted product groups at lambda=1 leaves both the energy
    and the propagated trajectory unchanged (exact, not an approximation)."""
    import numpy as np

    evb = _build_water_dimer_evb(tmp_path)
    evb.solvate_periodic_box_states(padding=0.9, neutralize=False, nonbonded_cutoff=0.9)
    sim_full, sim_rest = _verlet_sim(evb), _verlet_sim(evb)
    evb.set_state_lambdas(sim_full, 1.0)
    evb.set_state_lambdas(sim_rest, 1.0)

    mask = evb.restrict_integration_to_endpoint(sim_rest, verify=True)  # verify must pass
    e_full = sim_full.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
        unit.kilojoules_per_mole)
    e_mask = sim_rest.context.getState(getEnergy=True, groups=mask).getPotentialEnergy().value_in_unit(
        unit.kilojoules_per_mole)
    assert e_full == pytest.approx(e_mask, abs=1e-6)

    sim_full.step(20); sim_rest.step(20)
    xf = sim_full.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    xr = sim_rest.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    assert float(np.abs(np.asarray(xf) - np.asarray(xr)).max()) < 1e-9


def test_restrict_refuses_non_endpoint(tmp_path: Path) -> None:
    evb = _build_water_dimer_evb(tmp_path)
    evb.solvate_periodic_box_states(padding=0.9, neutralize=False, nonbonded_cutoff=0.9)
    sim = _verlet_sim(evb)
    evb.set_state_lambdas(sim, 0.5)                                   # not an endpoint
    with pytest.raises(RuntimeError, match="endpoint"):
        evb.restrict_integration_to_endpoint(sim, verify=True)


def test_release_restores_all_force_groups(tmp_path: Path) -> None:
    evb = _build_water_dimer_evb(tmp_path)
    evb.solvate_periodic_box_states(padding=0.9, neutralize=False, nonbonded_cutoff=0.9)
    sim = _verlet_sim(evb)
    evb.set_state_lambdas(sim, 1.0)
    evb.restrict_integration_to_endpoint(sim, verify=False)
    assert sim.integrator.getIntegrationForceGroups() not in (-1, 0xFFFFFFFF)  # restricted
    evb.release_integration_force_groups(sim)
    assert sim.integrator.getIntegrationForceGroups() in (-1, 0xFFFFFFFF)      # all groups
