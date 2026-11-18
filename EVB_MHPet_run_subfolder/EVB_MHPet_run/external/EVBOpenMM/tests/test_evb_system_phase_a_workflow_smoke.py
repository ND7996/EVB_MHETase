from __future__ import annotations

from pathlib import Path

import openmm
import pytest
from openmm import app
from openmm import unit

from evbopenmm import EVBSystem
import evbopenmm.system as system_module
from evbopenmm.scaas import (
    ANGSTROM_TO_NM,
    KJ_PER_KCAL,
    SCAASBackendResolution,
    build_q6_radial_boundary_parameters,
)

from _backend_markers import requires_scaas_cpp_backend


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


def _write_state(path: Path, contents: str) -> Path:
    path.write_text(contents, encoding="utf-8")
    return path


def _water_dimer_atom_mapping() -> dict[tuple[str, str, int, str], tuple[str, str, int, str]]:
    mapping: dict[tuple[str, str, int, str], tuple[str, str, int, str]] = {}
    for residue_id in (1, 2):
        for atom_name in ("O", "H1", "H2"):
            mapping[("reactant", "A", residue_id, atom_name)] = ("product", "A", residue_id, atom_name)
    return mapping


def _build_water_dimer_evb(tmp_path: Path) -> EVBSystem:
    reactant = _write_state(tmp_path / "reactant.pdb", WATER_DIMER_REACTANT_PDB)
    product = _write_state(tmp_path / "product.pdb", WATER_DIMER_PRODUCT_PDB)

    evb = EVBSystem(
        reactant=reactant,
        product=product,
        atom_mapping=_water_dimer_atom_mapping(),
        auto_build_forces=False,
    )
    evb.build_evb_system(initial_state="reactant")
    evb.add_vdw_forces()
    evb.add_bond_forces()
    evb.add_angle_forces()
    evb.add_torsion_forces()
    return evb


def _global_parameter_default(force: object, parameter_name: str) -> float:
    get_count = getattr(force, "getNumGlobalParameters")
    get_name = getattr(force, "getGlobalParameterName")
    get_default = getattr(force, "getGlobalParameterDefaultValue")
    count = int(get_count())
    for idx in range(count):
        if str(get_name(idx)) == parameter_name:
            return float(get_default(idx))
    raise KeyError(parameter_name)


def test_solvate_states_smoke_rebuilds_force_surface(tmp_path: Path) -> None:
    evb = _build_water_dimer_evb(tmp_path)

    summary = evb.solvate_states(num_added=1, padding=None, rebuild_forces=True)

    assert summary["reference_state"] == "reactant"
    assert summary["added_atom_count_per_state"] == 3
    assert summary["added_residue_count_reference"] == 1
    assert summary["state_atom_counts"]["reactant"] == 9
    assert summary["state_atom_counts"]["product"] == 9
    assert evb.states["reactant"].n_atoms == 9
    assert evb.states["product"].n_atoms == 9
    assert len(evb.evb_initial_positions) == 9

    systems = evb.build_state_systems()
    assert systems["reactant"].getNumParticles() == 9
    assert systems["product"].getNumParticles() == 9

    force_names = set(evb.get_evb_forces())
    assert {"nonbonded_shared", "bond_shared", "angle_shared", "torsion_shared"} <= force_names


def _get_state_nb(evb: EVBSystem, state_name: str) -> openmm.NonbondedForce:
    sys_obj = evb._state_systems[state_name]
    for fi in range(sys_obj.getNumForces()):
        force = sys_obj.getForce(fi)
        if isinstance(force, openmm.NonbondedForce):
            return force
    raise AssertionError(f"No NonbondedForce in state '{state_name}'")


def test_solvate_states_preserves_solute_nb_overrides(tmp_path: Path) -> None:
    """Regression: aqueous-solvent bundle builds were silently losing caller-applied
    NonbondedForce overrides (e.g. per-atom charges) because
    ``solvate_states`` rebuilt each state System from the ForceField, overwriting
    the custom parameters. With ``preserve_solute_parameters=True`` (the
    default), solute NonbondedForce particle parameters must survive the
    rebuild.
    """
    evb = _build_water_dimer_evb(tmp_path)
    evb.build_state_systems()

    override_q = -0.9999
    override_sigma = 0.5 * unit.nanometer
    override_eps = 1.23 * unit.kilojoules_per_mole
    for state_name in ("reactant", "product"):
        nb = _get_state_nb(evb, state_name)
        nb.setParticleParameters(
            0,
            override_q * unit.elementary_charge,
            override_sigma,
            override_eps,
        )

    evb.solvate_states(num_added=1, padding=None, rebuild_forces=True)

    for state_name in ("reactant", "product"):
        nb = _get_state_nb(evb, state_name)
        q, sigma, eps = nb.getParticleParameters(0)
        assert pytest.approx(override_q, abs=1e-9) == q.value_in_unit(unit.elementary_charge)
        assert pytest.approx(
            override_sigma.value_in_unit(unit.nanometer), abs=1e-9
        ) == sigma.value_in_unit(unit.nanometer)
        assert pytest.approx(
            override_eps.value_in_unit(unit.kilojoules_per_mole), abs=1e-9
        ) == eps.value_in_unit(unit.kilojoules_per_mole)


def test_solvate_states_preserve_off_drops_overrides(tmp_path: Path) -> None:
    """Opt-out: preserve_solute_parameters=False reverts to the old behavior —
    overrides are discarded by the rebuild. Kept as an explicit knob for
    callers who want exactly that."""
    evb = _build_water_dimer_evb(tmp_path)
    evb.build_state_systems()

    baseline_q = _get_state_nb(evb, "reactant").getParticleParameters(0)[0].value_in_unit(
        unit.elementary_charge
    )
    override_q = baseline_q - 0.42
    for state_name in ("reactant", "product"):
        nb = _get_state_nb(evb, state_name)
        q, sigma, eps = nb.getParticleParameters(0)
        nb.setParticleParameters(0, override_q * unit.elementary_charge, sigma, eps)

    evb.solvate_states(
        num_added=1,
        padding=None,
        rebuild_forces=True,
        preserve_solute_parameters=False,
    )

    q_after = _get_state_nb(evb, "reactant").getParticleParameters(0)[0].value_in_unit(
        unit.elementary_charge
    )
    assert pytest.approx(baseline_q, abs=1e-9) == q_after
    assert abs(q_after - override_q) > 1e-6


def test_softpair_state_filter_omits_bonded_reactive_pairs(tmp_path: Path) -> None:
    """Regression: Q6's ``[soft_pairs]`` scheme does NOT add softpair Coulomb
    or exponential repulsion for a reactive pair that is 1-2 bonded in the
    current state — the bond energy is entirely carried by the state's Morse
    term. ``add_reactive_softpair_vdw_forces`` must filter each state's
    emitted CustomBondForce so bonded reactive pairs are skipped.

    We simulate this by monkey-patching ``get_forming_breaking_bond_pairs``
    to declare one pair as bonded in "reactant" only; the filter should then
    emit 0 entries on the reactant-state softpair force and 1 on the product-
    state force. Without the filter, both would have 1 (double-counting
    Coulomb on the Morse-bonded pair).
    """
    from types import MappingProxyType

    evb = _build_water_dimer_evb(tmp_path)
    evb.build_state_systems()

    # Pick the two oxygens (atom 0 and atom 3) as a synthetic reactive pair.
    # It does not need to be a *physical* forming/breaking bond for this test;
    # we just need `reactive_pairs=[pair]` to drive the code path with one pair.
    atom0_ref = evb._atom_reference_from_index("reactant", 0)
    atom3_ref = evb._atom_reference_from_index("reactant", 3)
    pair = evb._canonical_pair_key(
        evb._atom_canonical_labels[atom0_ref],
        evb._atom_canonical_labels[atom3_ref],
    )

    # Fake that the pair is "bonded" in the reactant state only.
    fake_mapping = MappingProxyType(
        {pair: MappingProxyType({"reactant": object()})}
    )
    evb.get_forming_breaking_bond_pairs = lambda: fake_mapping  # type: ignore[assignment]

    added = evb.add_reactive_softpair_vdw_forces(reactive_pairs=[pair])

    # reactant state has all (one) reactive pair filtered out -> no softpair
    # force is registered for that state. product state gets its one entry.
    assert "reactant" not in added, (
        "State 'reactant' marks this pair as bonded — no softpair force should be emitted"
    )
    assert "product" in added, "State 'product' should have a softpair force"
    assert added["product"].getNumBonds() == 1, (
        "State 'product' does not mark this pair as bonded — softpair force should include it"
    )


def test_explicit_per_pair_softpair_ab_override(tmp_path: Path) -> None:
    """``softpair_ab_by_pair`` sets the per-bond (A, B) directly, overriding the
    per-element geometric combining. This is the faithful route for importing
    published Q/Åqvist soft-repulsion tabulated per pair (e.g. two same-element
    atoms carrying different soft-pair amplitudes, as in the TIM SI Table S2)."""
    evb = _build_water_dimer_evb(tmp_path)
    evb.build_state_systems()
    # No bonded reactive pairs -> the selected synthetic pair is emitted in both states.
    evb.get_forming_breaking_bond_pairs = lambda: {}  # type: ignore[assignment]

    atom0_ref = evb._atom_reference_from_index("reactant", 0)
    atom3_ref = evb._atom_reference_from_index("reactant", 3)
    pair = evb._canonical_pair_key(
        evb._atom_canonical_labels[atom0_ref],
        evb._atom_canonical_labels[atom3_ref],
    )
    A_kj, B_per_nm = 1234.5, 67.8  # arbitrary, NOT a per-element product of any default
    added = evb.add_reactive_softpair_vdw_forces(
        reactive_pairs=[pair],
        softpair_ab_by_pair={pair: (A_kj, B_per_nm)},
    )
    forces = [f for f in added.values() if f.getNumBonds() >= 1]
    assert forces, "the selected (unbonded) pair must appear in at least one state's softpair force"
    _, _, params = forces[0].getBondParameters(0)
    assert float(params[0]) == pytest.approx(A_kj), "explicit A must override element combining"
    assert float(params[1]) == pytest.approx(B_per_nm), "explicit B must override element combining"


def test_per_pair_softpair_ab_rejects_unselected_pair(tmp_path: Path) -> None:
    """A per-pair override key that is not in ``reactive_pairs`` is a caller error."""
    evb = _build_water_dimer_evb(tmp_path)
    evb.build_state_systems()
    a0 = evb._atom_reference_from_index("reactant", 0)
    a1 = evb._atom_reference_from_index("reactant", 1)
    a3 = evb._atom_reference_from_index("reactant", 3)
    selected = evb._canonical_pair_key(
        evb._atom_canonical_labels[a0], evb._atom_canonical_labels[a3]
    )
    unselected = evb._canonical_pair_key(
        evb._atom_canonical_labels[a0], evb._atom_canonical_labels[a1]
    )
    with pytest.raises(ValueError, match="not among the selected"):
        evb.add_reactive_softpair_vdw_forces(
            reactive_pairs=[selected],
            softpair_ab_by_pair={unselected: (100.0, 20.0)},
        )


def test_solvate_states_preserves_periodic_box_for_all_states(tmp_path: Path) -> None:
    evb = _build_water_dimer_evb(tmp_path)

    evb.solvate_states(
        padding=0.8 * unit.nanometer,
        neutralize=False,
        ionic_strength=None,
        rebuild_forces=True,
    )

    for state_name in ("reactant", "product"):
        assert evb.states[state_name].topology.getPeriodicBoxVectors() is not None
        assert evb._modellers[state_name].topology.getPeriodicBoxVectors() is not None

    systems = evb.build_state_systems(
        nonbondedMethod=openmm.app.PME,
        nonbondedCutoff=0.4 * unit.nanometer,
        constraints=openmm.app.HBonds,
        rigidWater=True,
    )

    assert systems["reactant"].getNumParticles() == evb.states["reactant"].n_atoms
    assert systems["product"].getNumParticles() == evb.states["product"].n_atoms


@requires_scaas_cpp_backend
def test_enable_scaas_smoke_updates_force_surface_and_disable_flag(tmp_path: Path) -> None:
    evb = _build_water_dimer_evb(tmp_path)
    evb.solvate_states(num_added=1, padding=None, rebuild_forces=True)

    diagnostics = evb.enable_scaas(
        solvent_radius_angstrom=8.0,
        polarisation=False,
    )

    assert diagnostics["enabled"] is True
    assert diagnostics["backend"] == "cpp"
    assert diagnostics["polarisation_enabled"] is False
    assert diagnostics["solvent_molecule_count"] == 3

    forces = evb.get_evb_forces()
    assert "scaas_solvent_radial" in forces
    assert "scaas_polarisation" not in forces
    assert _global_parameter_default(forces["scaas_solvent_radial"], "scaas_enable") == pytest.approx(1.0)

    evb.disable_scaas()

    assert _global_parameter_default(forces["scaas_solvent_radial"], "scaas_enable") == pytest.approx(0.0)


@requires_scaas_cpp_backend
def test_enable_scaas_assigns_distinct_force_groups_and_keeps_energy_breakdown_consistent(tmp_path: Path) -> None:
    evb = _build_water_dimer_evb(tmp_path)
    evb.solvate_states(num_added=1, padding=None, rebuild_forces=True)
    evb.enable_scaas(solvent_radius_angstrom=8.0, polarisation=True)

    forces = evb.get_evb_forces()
    assert "scaas_solvent_radial" in forces
    assert "scaas_polarisation" in forces

    radial_group = int(forces["scaas_solvent_radial"].getForceGroup())
    polarisation_group = int(forces["scaas_polarisation"].getForceGroup())
    assert radial_group != polarisation_group

    if "scaas_shell_fix" in forces:
        shell_fix_group = int(forces["scaas_shell_fix"].getForceGroup())
        assert shell_fix_group not in {radial_group, polarisation_group}

    integrator = openmm.VerletIntegrator(1.0 * unit.femtoseconds)
    simulation = app.Simulation(
        evb.states["reactant"].topology,
        evb.evb_scaffold,
        integrator,
        openmm.Platform.getPlatformByName("Reference"),
    )
    simulation.context.setPositions(evb.evb_initial_positions)

    breakdown = evb.get_energy_breakdown(simulation.context)
    grand_total_kj_mol = breakdown["grand_total"].value_in_unit(unit.kilojoule_per_mole)
    context_total_kj_mol = simulation.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
        unit.kilojoule_per_mole
    )

    assert pytest.approx(context_total_kj_mol, rel=1e-12, abs=1e-12) == grand_total_kj_mol


def test_prebuilt_state_system_mass_validation_tolerates_small_table_differences() -> None:
    assert EVBSystem._particle_masses_match(35.45 * unit.dalton, 35.4532 * unit.dalton)
    assert not EVBSystem._particle_masses_match(35.45 * unit.dalton, 35.50 * unit.dalton)


@requires_scaas_cpp_backend
def test_enable_scaas_radial_force_uses_q6_boundary_defaults(tmp_path: Path, monkeypatch) -> None:
    evb = _build_water_dimer_evb(tmp_path)
    evb.solvate_states(num_added=1, padding=None, rebuild_forces=True)
    monkeypatch.setattr(
        system_module,
        "resolve_scaas_backend",
        lambda backend: SCAASBackendResolution(
            requested_backend=str(backend),
            selected_backend="cpp",
            used_fallback=False,
            fallback_reason=None,
        ),
    )

    evb.enable_scaas(
        solvent_radius_angstrom=25.0,
        temperature=300.0,
        radial_force_kcal_mol_a2=60.0,
        polarisation=False,
    )

    radial_force = evb.get_evb_forces()["scaas_solvent_radial"]
    params = build_q6_radial_boundary_parameters(
        solvent_radius_angstrom=25.0,
        temperature_kelvin=300.0,
        radial_force_kcal_mol_a2=60.0,
    )

    assert _global_parameter_default(radial_force, "r0") == pytest.approx(
        params.effective_boundary_angstrom * ANGSTROM_TO_NM,
        rel=0.0,
        abs=1e-12,
    )
    assert _global_parameter_default(radial_force, "kr") == pytest.approx(
        60.0 * KJ_PER_KCAL / (ANGSTROM_TO_NM**2),
        rel=0.0,
        abs=1e-12,
    )
    assert _global_parameter_default(radial_force, "de") == pytest.approx(
        params.morse_depth_kcal_mol * KJ_PER_KCAL,
        rel=0.0,
        abs=1e-12,
    )
    assert _global_parameter_default(radial_force, "alpha") == pytest.approx(
        params.morse_width_per_angstrom / ANGSTROM_TO_NM,
        rel=0.0,
        abs=1e-12,
    )


@requires_scaas_cpp_backend
def test_equilibrate_schedule_smoke_with_scaas_restraints_and_outputs(tmp_path: Path) -> None:
    evb = _build_water_dimer_evb(tmp_path)
    evb.solvate_states(num_added=1, padding=None, rebuild_forces=True)
    evb.enable_scaas(solvent_radius_angstrom=8.0, polarisation=False)

    summary_file = tmp_path / "equilibration_summary.csv"
    coords_file = tmp_path / "equilibration_coords.csv"
    report_file = tmp_path / "equilibration.dcd"
    topology_file = tmp_path / "equilibration_topology.pdb"

    result = evb.equilibrate_schedule(
        timesteps=(0.5,),
        steps=(1,),
        temperatures=(50.0,),
        equilibration_lambda=0.5,
        initialize_velocities="first",
        random_seed=7,
        platform=openmm.Platform.getPlatformByName("Reference"),
        coordinate_report_interval_ps=0.0005,
        coordinate_report_file=report_file,
        coordinate_topology_file=topology_file,
        summary_file=summary_file,
        coordinate_csv_file=coords_file,
        coordinate_csv_interval_steps=1,
        solute_restraints=True,
        solute_restraint_atom_indices=(0, 1, 2),
        solute_restraint_k_start=2000.0 * unit.kilojoules_per_mole / unit.nanometer**2,
        solute_restraint_k_end=2000.0 * unit.kilojoules_per_mole / unit.nanometer**2,
        fail_on_instability=True,
    )

    assert result["created_simulation"] is True
    assert result["completed_steps"] == 1
    assert result["unstable"] is False
    assert result["instability_reason"] is None
    assert result["solute_restraints"] is True
    assert result["solute_restraint_atom_indices"] == (0, 1, 2)
    assert result["summary_file"] == str(summary_file)
    assert result["coordinate_csv_file"] == str(coords_file)
    assert result["coordinate_report_file"] == str(report_file)
    assert result["coordinate_topology_file"] == str(topology_file)
    assert result["coordinate_report_interval_steps"] == 1

    stage = result["stages"][0]
    assert stage["completed_steps"] == 1
    assert stage["unstable"] is False
    assert dict(stage["lambda_values"]) == {"reactant": 0.5, "product": 0.5}

    assert summary_file.exists()
    assert coords_file.exists()
    assert report_file.exists()
    assert topology_file.exists()

    summary_lines = summary_file.read_text(encoding="utf-8").strip().splitlines()
    coords_lines = coords_file.read_text(encoding="utf-8").strip().splitlines()
    assert len(summary_lines) == 2
    assert len(coords_lines) == 1 + evb.states["reactant"].n_atoms
