from __future__ import annotations

import io
import sys
import types
from contextlib import redirect_stdout
from types import SimpleNamespace

import openmm
from openmm import unit

from evbopenmm.analysis import (
    aggregate_evb_profiles,
    analyze_evb_profile_records,
    analyze_evb_profile_replicas_result,
    analyze_mapping_fep_umbrella_records,
    build_evb_energy_breakdown,
    detect_profile_thermochemistry,
    effective_energy_from_state_energies,
    energy_scale_to_kj,
    evb_ground_state_energy_kj_mol,
    fit_evb_parameters_nstate,
    fit_evb_parameters_replicas_nstate,
    inclusive_scan_values,
    interpolate_profile_to_grid,
    kj_to_kcal,
    log_mean_exp,
    mean_std_sem,
    plot_evb_profile_replicas,
    print_energy_debug_summary,
    profile_min_normalize,
    reaction_coordinate_from_state_energies,
    reduce_reference_terms,
    sample_diabatic_state_energies_kj_mol,
    split_nonbonded_energy,
    write_evb_profile_outputs,
    write_evb_replica_outputs,
    write_mapping_fep_outputs,
)
from evbopenmm.constants import KJ_PER_KCAL
from evbopenmm.models import FEPSampleRecord, FEPWindowRecord, MDEnergySampleRecord
from evbopenmm.sampling import (
    apply_lambda_stage_sequence,
    build_restraint_schedule_kj_mol_nm2,
    build_stage_result,
    coerce_lambda_stage_sequence,
    collect_fep_window_records,
    collect_md_energy_samples,
    default_equilibration_schedule,
    detect_stage_instability,
    estimate_kinetic_dof,
    remove_coordinate_reporter,
    resolve_mapping_coordinate_outputs,
    run_endpoint_state_comparison,
    run_mapping_window_workflow,
    scan_positions_nm,
    simulation_timestep_ps,
    setup_coordinate_reporting,
    steps_from_report_interval_ps,
    summarize_md_energy_samples,
    validate_velocity_mode,
)


class _FakeState:
    def __init__(self, potential_kj_mol: float, kinetic_kj_mol: float = 0.0) -> None:
        self._potential = potential_kj_mol
        self._kinetic = kinetic_kj_mol

    def getPotentialEnergy(self):
        return self._potential * unit.kilojoules_per_mole

    def getKineticEnergy(self):
        return self._kinetic * unit.kilojoules_per_mole


class _FakeDiabaticContext:
    def __init__(self) -> None:
        self.lambdas = {"state_1": 1.0, "state_2": 0.0}
        self.active_state = "state_1"

    def getState(self, *, getEnergy: bool = False):
        del getEnergy
        potential = 1.5 if self.active_state == "state_1" else 3.5
        return _FakeState(potential)


class _FakeEnergyContext:
    def __init__(self, simulation: "_FakeEnergySimulation") -> None:
        self._simulation = simulation

    def getState(self, *, getEnergy: bool = False):
        del getEnergy
        total_steps = float(self._simulation.total_steps)
        return _FakeState(total_steps, 0.5 * total_steps)


class _FakeEnergySimulation:
    def __init__(self) -> None:
        self.total_steps = 0
        self.context = _FakeEnergyContext(self)

    def step(self, n_steps: int) -> None:
        self.total_steps += int(n_steps)


class _FakePositionState:
    def __init__(self, positions) -> None:
        self._positions = positions

    def getPositions(self):
        return self._positions


class _FakeReportingContext:
    def __init__(self, positions) -> None:
        self._positions = positions

    def getState(self, *, getPositions: bool = False):
        del getPositions
        return _FakePositionState(self._positions)


class _FakeReportingSimulation:
    def __init__(self, topology, positions) -> None:
        self.topology = topology
        self.context = _FakeReportingContext(positions)
        self.reporters = []


class _FakeVelocityState:
    def __init__(self, velocities) -> None:
        self._velocities = velocities

    def getVelocities(self):
        return self._velocities


class _FakeEndpointContext:
    def __init__(self) -> None:
        self.positions = None
        self.velocities = None

    def setPositions(self, positions) -> None:
        self.positions = positions

    def setVelocitiesToTemperature(self, temperature, seed=None) -> None:
        del temperature, seed
        self.velocities = (openmm.Vec3(1.0, 0.0, 0.0), openmm.Vec3(0.0, 1.0, 0.0))

    def setVelocities(self, velocities) -> None:
        self.velocities = velocities

    def getState(self, *, getVelocities: bool = False):
        del getVelocities
        return _FakeVelocityState(self.velocities)


class _FakeEndpointSimulation:
    def __init__(self, system_tag) -> None:
        self.system = system_tag
        self.context = _FakeEndpointContext()


def test_analysis_energy_helpers_cover_core_math() -> None:
    assert effective_energy_from_state_energies((0.25, 0.75), (10.0, 20.0)) == 17.5
    assert reaction_coordinate_from_state_energies((1.0, -1.0), (10.0, 4.0)) == 6.0
    assert abs(log_mean_exp((1000.0, 1000.0)) - 1000.0) <= 1e-12
    assert abs(kj_to_kcal(KJ_PER_KCAL) - 1.0) <= 1e-12
    assert abs(energy_scale_to_kj("kcal/mol") - KJ_PER_KCAL) <= 1e-12
    assert evb_ground_state_energy_kj_mol(1.0, 3.0, alpha_kj_mol=0.0, hij_kj_mol=0.0) == 1.0


def test_analysis_statistics_helpers_normalize_and_scan() -> None:
    assert profile_min_normalize((3.0, None, 5.5)) == (0.0, None, 2.5)

    mean, std, sem = mean_std_sem((1.0, 2.0, 3.0))
    assert abs(mean - 2.0) <= 1e-12
    assert abs(std - 1.0) <= 1e-12
    assert abs(sem - (1.0 / (3.0 ** 0.5))) <= 1e-12

    assert inclusive_scan_values((0.0, 1.0), 0.4, name="alpha") == (0.0, 0.4, 0.8, 1.0)


def test_sample_diabatic_state_energies_restores_context_lambdas() -> None:
    simulation = SimpleNamespace(context=_FakeDiabaticContext())

    energies = sample_diabatic_state_energies_kj_mol(
        simulation=simulation,
        state_names=("state_1", "state_2"),
        context_lambda_snapshot=lambda context: dict(context.lambdas),
        apply_indicator_lambdas=lambda context, *, active_state: setattr(context, "active_state", active_state),
        apply_context_lambdas=lambda context, mapping: setattr(context, "lambdas", dict(mapping)),
    )

    assert energies == (1.5, 3.5)
    assert simulation.context.lambdas == {"state_1": 1.0, "state_2": 0.0}


def test_runtime_sampling_helpers_collect_and_summarize_md_samples() -> None:
    simulation = _FakeEnergySimulation()

    samples = collect_md_energy_samples(
        simulation,
        equilibration_steps=2,
        production_steps=5,
        sample_interval=2,
    )

    assert tuple(sample.md_step for sample in samples) == (2, 4, 5)
    assert tuple(sample.potential_energy_kj_mol for sample in samples) == (4.0, 6.0, 7.0)

    summary = summarize_md_energy_samples(samples)
    assert abs(summary["potential_energy_kj_mol"] - ((4.0 + 6.0 + 7.0) / 3.0)) <= 1e-12
    assert abs(summary["kinetic_energy_kj_mol"] - ((2.0 + 3.0 + 3.5) / 3.0)) <= 1e-12


def test_runtime_schedule_helpers_cover_timestep_lambda_and_dof() -> None:
    integrator = openmm.LangevinMiddleIntegrator(
        300.0 * unit.kelvin,
        1.0 / unit.picosecond,
        2.0 * unit.femtoseconds,
    )
    simulation = SimpleNamespace(integrator=integrator, context=SimpleNamespace())

    assert abs(simulation_timestep_ps(simulation) - 0.002) <= 1e-12
    assert steps_from_report_interval_ps(0.01, 0.002) == 5

    timesteps_fs, steps_per_stage, temperatures_k = default_equilibration_schedule()
    assert timesteps_fs[0] == 0.5
    assert steps_per_stage[0] == 100
    assert temperatures_k[0] == 25.0

    system = openmm.System()
    system.addParticle(12.0)
    system.addParticle(1.0)
    system.addConstraint(0, 1, 0.1)
    system.addForce(openmm.CMMotionRemover())
    assert estimate_kinetic_dof(system) == 2

    lambda_sequence = coerce_lambda_stage_sequence(
        {"state_1": 0.2, "state_2": 0.3},
        state_names=("state_1", "state_2", "state_3"),
        coerce_lambda_sequence=lambda values: (
            float(tuple(values)[0]),
            float(tuple(values)[1]),
            1.0 - sum(float(value) for value in tuple(values)),
        ),
        normalize_full_lambda_sequence=lambda values: tuple(float(value) for value in values),
    )
    applied = apply_lambda_stage_sequence(
        simulation,
        lambda_sequence,
        state_names=("state_1", "state_2", "state_3"),
        apply_context_lambdas=lambda context, mapping: setattr(context, "lambdas", dict(mapping)),
    )

    assert dict(applied) == {"state_1": 0.2, "state_2": 0.3, "state_3": 0.5}
    assert simulation.context.lambdas == dict(applied)


def test_equilibration_helpers_cover_velocity_mode_restraints_and_instability(tmp_path) -> None:
    assert validate_velocity_mode(" each ") == "each"

    restraint_schedule = build_restraint_schedule_kj_mol_nm2(
        n_stages=3,
        solute_restraint_k_schedule=None,
        solute_restraint_k_start=2.0,
        solute_restraint_k_end=0.0,
        coerce_force_constant_kj_mol_nm2=lambda value, label: float(value) * unit.kilojoules_per_mole / unit.nanometer**2,
    )
    assert restraint_schedule == (2.0, 1.0, 0.0)

    positions_nm = (
        openmm.Vec3(0.1, -0.2, 0.3),
        openmm.Vec3(float("nan"), 0.0, 0.0),
    )
    max_abs, nonfinite = scan_positions_nm(positions_nm)
    assert abs(max_abs - 0.3) <= 1e-12
    assert nonfinite == 1

    instability = detect_stage_instability(
        potential_kj_mol=10.0,
        kinetic_kj_mol=5.0,
        nonfinite_coords=1,
        max_abs_coord_nm=0.3,
        stage_index=0,
        stage_step=4,
        global_step=4,
        energy_abs_cap_kj_mol=100.0,
        max_abs_coord_nm_cap=None,
    )
    assert instability is not None

    stage_result = build_stage_result(
        stage_index=0,
        stage_name="stage_1",
        target_steps=10,
        completed_steps=4,
        dt_femtoseconds=1.0,
        target_temperature_kelvin=300.0,
        friction_per_picosecond=1.0,
        solute_restraint_k_kj_mol_nm2=2.0,
        lambda_values={"state_1": 1.0, "state_2": 0.0},
        unstable=True,
        message=instability,
    )
    assert stage_result["unstable"] is True
    assert stage_result["lambda_values"]["state_1"] == 1.0

    topology = openmm.app.Topology()
    chain = topology.addChain()
    residue = topology.addResidue("HOH", chain)
    topology.addAtom("O", openmm.app.element.oxygen, residue)
    positions = [openmm.Vec3(0.0, 0.0, 0.0)] * unit.nanometer
    simulation = _FakeReportingSimulation(topology, positions)

    reporter, interval_steps, coordinate_path, topology_path = setup_coordinate_reporting(
        simulation=simulation,
        coordinate_report_interval_ps=0.01,
        coordinate_report_file=tmp_path / "traj.dcd",
        coordinate_report_append=False,
        coordinate_topology_file=None,
        simulation_timestep_ps=lambda simulation_obj: 0.002,
        steps_from_report_interval_ps=steps_from_report_interval_ps,
    )

    assert reporter is not None
    assert interval_steps == 5
    assert coordinate_path is not None and coordinate_path.exists()
    assert topology_path is not None and topology_path.exists()
    assert len(simulation.reporters) == 1

    remove_coordinate_reporter(simulation, reporter)
    assert simulation.reporters == []


def test_collect_fep_window_records_builds_records_from_window_loop() -> None:
    simulation = _FakeEnergySimulation()
    current_lambdas = {"state_1": 1.0, "state_2": 0.0}

    records = collect_fep_window_records(
        simulation=simulation,
        windows=((1.0, 0.0), (0.0, 1.0)),
        state_names=("state_1", "state_2"),
        equilibration_steps=1,
        production_steps=4,
        sample_interval=2,
        coefficients=(1.0, -1.0),
        set_state_lambdas=lambda simulation_obj, partial_values: {
            "state_1": float(partial_values),
            "state_2": 1.0 - float(partial_values),
        },
        sample_diabatic_state_energies_kj_mol=lambda simulation_obj: (
            float(simulation_obj.total_steps),
            float(simulation_obj.total_steps) + 2.0,
        ),
        effective_energy_from_state_energies=lambda lambda_values, energies: sum(
            weight * energy for weight, energy in zip(lambda_values, energies)
        ),
        reaction_coordinate_from_state_energies=lambda coefficients, energies: sum(
            weight * energy for weight, energy in zip(coefficients, energies)
        ),
    )

    assert len(records) == 2
    assert records[0].lambda_values == (1.0, 0.0)
    assert tuple(sample.md_step for sample in records[0].samples) == (2, 4)
    assert records[1].lambda_values == (0.0, 1.0)
    assert tuple(sample.md_step for sample in records[1].samples) == (2, 4)


def test_mapping_fep_analysis_and_output_helpers_cover_basic_path(tmp_path) -> None:
    window_records = (
        FEPWindowRecord(
            index=0,
            lambda_values=(1.0, 0.0),
            samples=(
                FEPSampleRecord(1, effective_energy_kj_mol=1.0, reaction_coordinate_kj_mol=-1.0, state_energies_kj_mol=(1.0, 2.0)),
                FEPSampleRecord(2, effective_energy_kj_mol=1.2, reaction_coordinate_kj_mol=-0.5, state_energies_kj_mol=(1.2, 2.2)),
            ),
        ),
        FEPWindowRecord(
            index=1,
            lambda_values=(0.0, 1.0),
            samples=(
                FEPSampleRecord(1, effective_energy_kj_mol=2.0, reaction_coordinate_kj_mol=0.5, state_energies_kj_mol=(1.5, 2.0)),
                FEPSampleRecord(2, effective_energy_kj_mol=2.2, reaction_coordinate_kj_mol=1.0, state_energies_kj_mol=(1.7, 2.2)),
            ),
        ),
    )

    analysis = analyze_mapping_fep_umbrella_records(
        window_records,
        state_names=("state_1", "state_2"),
        kT_kj_mol=2.5,
        skip_samples=0,
        n_gap_bins=4,
        min_points_per_bin=1,
        input_energy_unit="kJ/mol",
    )

    assert analysis["energy_unit"] == "kcal/mol"
    assert len(analysis["fep"]["forward_edge_dg_kcal_mol"]) == 1
    assert len(analysis["umbrella"]["gap_centers_kcal_mol"]) == 4
    assert set(analysis["umbrella"]["state_free_energies_kcal_mol"].keys()) == {"state_1", "state_2"}

    write_mapping_fep_outputs(analysis, output_directory=tmp_path)
    assert (tmp_path / "fep_windows.csv").exists()
    assert (tmp_path / "fep_edges.csv").exists()
    assert (tmp_path / "umbrella_profile.csv").exists()


def test_profile_helpers_cover_analysis_aggregation_and_output(tmp_path) -> None:
    assert interpolate_profile_to_grid((0.0, 2.0), (0.0, 2.0), (0.0, 1.0, 2.0, 3.0), tolerance=1e-8) == (
        0.0,
        1.0,
        2.0,
        None,
    )

    extrema = detect_profile_thermochemistry((-2.0, -1.0, 0.0, 1.0, 2.0), (2.0, 0.0, 3.0, 0.0, 1.0))
    assert extrema["reactant"]["index"] == 1
    assert extrema["product"]["index"] == 3
    assert tuple(entry["index"] for entry in extrema["transition_states"]) == (2,)

    window_records = (
        FEPWindowRecord(
            index=0,
            lambda_values=(1.0, 0.0),
            samples=(
                FEPSampleRecord(1, effective_energy_kj_mol=1.0, reaction_coordinate_kj_mol=-1.0, state_energies_kj_mol=(1.0, 2.0)),
                FEPSampleRecord(2, effective_energy_kj_mol=1.2, reaction_coordinate_kj_mol=-0.5, state_energies_kj_mol=(1.2, 2.2)),
            ),
        ),
        FEPWindowRecord(
            index=1,
            lambda_values=(0.0, 1.0),
            samples=(
                FEPSampleRecord(1, effective_energy_kj_mol=2.0, reaction_coordinate_kj_mol=0.5, state_energies_kj_mol=(1.5, 2.0)),
                FEPSampleRecord(2, effective_energy_kj_mol=2.2, reaction_coordinate_kj_mol=1.0, state_energies_kj_mol=(1.7, 2.2)),
            ),
        ),
    )

    base_analysis = analyze_mapping_fep_umbrella_records(
        window_records,
        state_names=("state_1", "state_2"),
        kT_kj_mol=2.5,
        skip_samples=0,
        n_gap_bins=4,
        min_points_per_bin=1,
        input_energy_unit="kJ/mol",
    )
    analysis = analyze_evb_profile_records(
        window_records,
        state_names=("state_1", "state_2"),
        base_analysis=base_analysis,
        diabatic_offsets_kcal_mol=(0.0, 0.0),
        coupling_matrix_kcal_mol=((0.0, 0.0), (0.0, 0.0)),
        reaction_coordinate_states=(0, 1),
        skip_samples=0,
        n_gap_bins=4,
        min_points_per_bin=1,
        input_energy_unit="kJ/mol",
    )

    assert analysis["state_names"] == ("state_1", "state_2")
    assert "evb_ground" in analysis["profile"]["state_free_energies_kcal_mol"]

    write_evb_profile_outputs(analysis, output_directory=tmp_path)
    assert (tmp_path / "evb_profile.csv").exists()
    assert (tmp_path / "evb_thermochemistry.txt").exists()

    analysis_1 = {
        "state_names": ("state_1", "state_2"),
        "energy_unit": "kcal/mol",
        "profile": {
            "gap_centers_kcal_mol": (-1.0, 0.0, 1.0),
            "state_free_energies_kcal_mol": {
                "state_1": (0.0, 1.0, 2.0),
                "state_2": (2.0, 1.0, 0.0),
                "evb_ground": (0.5, 1.5, 0.5),
            },
            "state_free_energies_min_normalized_kcal_mol": {
                "state_1": (0.0, 1.0, 2.0),
                "state_2": (2.0, 1.0, 0.0),
                "evb_ground": (0.0, 1.0, 0.0),
            },
            "state_free_energies_referenced_kcal_mol": {
                "state_1": (0.0, 1.0, 2.0),
                "state_2": (2.0, 1.0, 0.0),
                "evb_ground": (0.0, 1.0, 0.0),
            },
        },
        "thermochemistry": {
            "dg_dagger_kcal_mol": 1.5,
            "dg0_kcal_mol": -0.5,
            "warnings": ("replica 1 warning",),
        },
    }
    analysis_2 = {
        "state_names": ("state_1", "state_2"),
        "energy_unit": "kcal/mol",
        "profile": {
            "gap_centers_kcal_mol": (-1.0, 0.0, 1.0),
            "state_free_energies_kcal_mol": {
                "state_1": (1.0, 2.0, 3.0),
                "state_2": (3.0, 2.0, 1.0),
                "evb_ground": (1.5, 2.5, 1.5),
            },
            "state_free_energies_min_normalized_kcal_mol": {
                "state_1": (0.0, 1.0, 2.0),
                "state_2": (2.0, 1.0, 0.0),
                "evb_ground": (0.0, 1.0, 0.0),
            },
            "state_free_energies_referenced_kcal_mol": {
                "state_1": (0.0, 1.0, 2.0),
                "state_2": (2.0, 1.0, 0.0),
                "evb_ground": (0.0, 1.0, 0.0),
            },
        },
        "thermochemistry": {
            "dg_dagger_kcal_mol": 2.5,
            "dg0_kcal_mol": -1.5,
            "warnings": ("replica 2 warning",),
        },
    }

    aggregate = aggregate_evb_profiles((analysis_1, analysis_2), minimum_replicas_per_bin=1)
    assert aggregate["replica_count"] == 2
    assert abs(aggregate["thermochemistry"]["dg_dagger_mean_kcal_mol"] - 2.0) <= 1e-12
    assert abs(aggregate["thermochemistry"]["dg0_mean_kcal_mol"] + 1.0) <= 1e-12
    assert abs(aggregate["profiles"]["state_free_energies_kcal_mol"]["mean_kcal_mol"]["evb_ground"][1] - 2.0) <= 1e-12

    write_evb_replica_outputs(aggregate, output_directory=tmp_path)
    assert (tmp_path / "evb_replica_profile_ensemble.csv").exists()
    assert (tmp_path / "evb_replica_thermochemistry.txt").exists()


def test_fit_evb_parameters_nstate_recovers_analytic_minimum() -> None:
    # Synthetic candidate: dg_dagger = offset[product] + H, dg0 = offset[product] - H.
    # Targets (dg_dagger=3, dg0=-1) → offset=1, H=2 is the unique analytic solution.
    def _analyze_candidate(couplings, offsets):
        h_value = couplings[("product", "reactant")]
        offset_value = offsets["product"]
        return {
            "thermochemistry": {
                "dg_dagger_kcal_mol": offset_value + h_value,
                "dg0_kcal_mol": offset_value - h_value,
                "warnings": tuple(),
            }
        }

    result = fit_evb_parameters_nstate(
        state_names=("reactant", "product"),
        coupling_pattern=(("reactant", "product"),),
        diabatic_offset_pattern=("product",),
        analyze_candidate=_analyze_candidate,
        target_dg_dagger_kcal_mol=3.0,
        target_dg0_kcal_mol=-1.0,
        initial_couplings_kcal_mol={("reactant", "product"): 0.5},
        initial_offsets_kcal_mol={"product": 0.5},
        coupling_bounds_kcal_mol=(-5.0, 5.0),
        offset_bounds_kcal_mol=(-5.0, 5.0),
    )

    assert result["state_names"] == ("reactant", "product")
    assert result["coupling_pattern"] == (("product", "reactant"),)
    h_final = result["best_couplings_kcal_mol"][("product", "reactant")]
    offset_final = result["best_offsets_kcal_mol"]["product"]
    assert abs(h_final - 2.0) <= 1e-2
    assert abs(offset_final - 1.0) <= 1e-2
    assert result["objective_kcal2_mol2"] <= 1e-4


def test_fit_evb_parameters_replicas_nstate_uses_ensemble_means() -> None:
    def _analyze_candidate(couplings, offsets):
        h_value = couplings[("product", "reactant")]
        offset_value = offsets["product"]
        return {
            "replicas": tuple(),
            "aggregate": {
                "thermochemistry": {
                    "dg_dagger_mean_kcal_mol": offset_value + h_value,
                    "dg0_mean_kcal_mol": offset_value - h_value,
                    "warnings": tuple(),
                }
            },
        }

    result = fit_evb_parameters_replicas_nstate(
        state_names=("reactant", "product"),
        replica_count=3,
        coupling_pattern=(("reactant", "product"),),
        diabatic_offset_pattern=("product",),
        analyze_candidate=_analyze_candidate,
        target_dg_dagger_kcal_mol=3.0,
        target_dg0_kcal_mol=-1.0,
        coupling_bounds_kcal_mol=(-5.0, 5.0),
        offset_bounds_kcal_mol=(-5.0, 5.0),
    )

    assert result["replica_count"] == 3
    h_final = result["best_couplings_kcal_mol"][("product", "reactant")]
    offset_final = result["best_offsets_kcal_mol"]["product"]
    assert abs(h_final - 2.0) <= 1e-2
    assert abs(offset_final - 1.0) <= 1e-2
    assert "aggregate" in result["best_replica_result"]


def test_mapping_workflow_helpers_resolve_outputs_and_run_generic_flow(tmp_path) -> None:
    coordinate_file, topology_file = resolve_mapping_coordinate_outputs(
        coordinate_report_interval_ps=0.01,
        coordinate_report_file=None,
        coordinate_topology_file=None,
        output_directory=tmp_path,
    )
    assert coordinate_file == tmp_path / "coordinates.dcd"
    assert topology_file == tmp_path / "coordinates.pdb"

    written = []
    analysis = run_mapping_window_workflow(
        coordinate_report_interval_ps=0.01,
        coordinate_report_file=None,
        coordinate_topology_file=None,
        output_directory=tmp_path,
        collect_records=lambda resolved_coordinate_file, resolved_coordinate_topology_file: (
            resolved_coordinate_file,
            resolved_coordinate_topology_file,
        ),
        analyze_records=lambda records: {
            "coordinate_report_file": records[0],
            "coordinate_topology_file": records[1],
        },
        write_outputs=(
            lambda payload, outdir: written.append((payload["coordinate_report_file"], payload["coordinate_topology_file"], outdir)),
        ),
    )

    assert analysis["coordinate_report_file"] == tmp_path / "coordinates.dcd"
    assert analysis["coordinate_topology_file"] == tmp_path / "coordinates.pdb"
    assert written == [(tmp_path / "coordinates.dcd", tmp_path / "coordinates.pdb", tmp_path)]


def test_replica_analysis_helper_covers_loop_aggregation_and_output_hooks(tmp_path) -> None:
    analyses = {
        "rep_0": {
            "state_names": ("state_1", "state_2"),
            "energy_unit": "kcal/mol",
            "profile": {
                "gap_centers_kcal_mol": (-1.0, 0.0, 1.0),
                "state_free_energies_kcal_mol": {
                    "state_1": (0.0, 1.0, 2.0),
                    "state_2": (2.0, 1.0, 0.0),
                    "evb_ground": (0.5, 1.5, 0.5),
                },
                "state_free_energies_min_normalized_kcal_mol": {
                    "state_1": (0.0, 1.0, 2.0),
                    "state_2": (2.0, 1.0, 0.0),
                    "evb_ground": (0.0, 1.0, 0.0),
                },
                "state_free_energies_referenced_kcal_mol": {
                    "state_1": (0.0, 1.0, 2.0),
                    "state_2": (2.0, 1.0, 0.0),
                    "evb_ground": (0.0, 1.0, 0.0),
                },
            },
            "thermochemistry": {
                "dg_dagger_kcal_mol": 1.5,
                "dg0_kcal_mol": -0.5,
                "warnings": tuple(),
            },
        },
        "rep_1": {
            "state_names": ("state_1", "state_2"),
            "energy_unit": "kcal/mol",
            "profile": {
                "gap_centers_kcal_mol": (-1.0, 0.0, 1.0),
                "state_free_energies_kcal_mol": {
                    "state_1": (1.0, 2.0, 3.0),
                    "state_2": (3.0, 2.0, 1.0),
                    "evb_ground": (1.5, 2.5, 1.5),
                },
                "state_free_energies_min_normalized_kcal_mol": {
                    "state_1": (0.0, 1.0, 2.0),
                    "state_2": (2.0, 1.0, 0.0),
                    "evb_ground": (0.0, 1.0, 0.0),
                },
                "state_free_energies_referenced_kcal_mol": {
                    "state_1": (0.0, 1.0, 2.0),
                    "state_2": (2.0, 1.0, 0.0),
                    "evb_ground": (0.0, 1.0, 0.0),
                },
            },
            "thermochemistry": {
                "dg_dagger_kcal_mol": 2.5,
                "dg0_kcal_mol": -1.5,
                "warnings": tuple(),
            },
        },
    }

    fep_writes = []
    profile_writes = []
    replica_writes = []

    result = analyze_evb_profile_replicas_result(
        (("rep_0",), ("rep_1",)),
        analyze_profile=lambda records: analyses[str(records[0])],
        aggregate_profiles=aggregate_evb_profiles,
        minimum_replicas_per_bin=1,
        output_directory=tmp_path,
        write_mapping_fep_outputs=lambda analysis, outdir: fep_writes.append((analysis["thermochemistry"]["dg_dagger_kcal_mol"], outdir.name)),
        write_evb_profile_outputs=lambda analysis, outdir: profile_writes.append((analysis["thermochemistry"]["dg0_kcal_mol"], outdir.name)),
        write_replica_outputs=lambda aggregation, outdir: replica_writes.append((aggregation["replica_count"], outdir)),
    )

    assert len(result["replicas"]) == 2
    assert result["aggregate"]["replica_count"] == 2
    assert fep_writes == [(1.5, "rep_000"), (2.5, "rep_001")]
    assert profile_writes == [(-0.5, "rep_000"), (-1.5, "rep_001")]
    assert replica_writes == [(2, tmp_path)]


def test_diagnostics_helpers_cover_breakdown_nonbonded_split_summary_and_plotting() -> None:
    breakdown = build_evb_energy_breakdown(
        force_group_ids={
            (None, "shared"): 0,
            ("state_1", "nonbonded"): 1,
            ("state_1", "bond"): 2,
            ("state_2", "nonbonded"): 3,
        },
        group_energies={
            0: 1.5 * unit.kilojoules_per_mole,
            1: 2.0 * unit.kilojoules_per_mole,
            2: 3.0 * unit.kilojoules_per_mole,
            3: 4.0 * unit.kilojoules_per_mole,
        },
        state_names=("state_1", "state_2"),
    )
    assert abs(breakdown["shared_total"].value_in_unit(unit.kilojoules_per_mole) - 1.5) <= 1e-12
    assert abs(breakdown["states"]["state_1"]["total"].value_in_unit(unit.kilojoules_per_mole) - 5.0) <= 1e-12
    assert abs(breakdown["grand_total"].value_in_unit(unit.kilojoules_per_mole) - 10.5) <= 1e-12

    nonbonded = openmm.NonbondedForce()
    nonbonded.addParticle(1.0, 0.3, 0.2)
    reference_terms, other_terms = reduce_reference_terms(
        context=SimpleNamespace(),
        group_metadata={
            0: {"category": "bond", "label": "bond"},
            1: {"category": "nonbonded", "label": "nb", "force": nonbonded},
            2: {"category": "custom", "label": "custom_term"},
        },
        group_energies={
            0: 2.0 * unit.kilojoules_per_mole,
            1: 5.0 * unit.kilojoules_per_mole,
            2: 7.0 * unit.kilojoules_per_mole,
        },
        split_nonbonded_energy=lambda **kwargs: (
            1.5 * unit.kilojoules_per_mole,
            3.5 * unit.kilojoules_per_mole,
        ),
    )
    assert abs(reference_terms["bond"].value_in_unit(unit.kilojoules_per_mole) - 2.0) <= 1e-12
    assert abs(reference_terms["nonbonded"].value_in_unit(unit.kilojoules_per_mole) - 5.0) <= 1e-12
    assert abs(other_terms["custom_term"].value_in_unit(unit.kilojoules_per_mole) - 7.0) <= 1e-12

    system = openmm.System()
    system.addParticle(1.0)
    system.addParticle(1.0)
    split_force = openmm.NonbondedForce()
    split_force.setForceGroup(0)
    split_force.addParticle(0.5, 0.3, 0.2)
    split_force.addParticle(-0.5, 0.25, 0.15)
    system.addForce(split_force)
    integrator = openmm.VerletIntegrator(0.001)
    context = openmm.Context(system, integrator, openmm.Platform.getPlatformByName("Reference"))
    context.setPositions(
        [
            openmm.Vec3(0.0, 0.0, 0.0),
            openmm.Vec3(0.25, 0.0, 0.0),
        ]
        * unit.nanometer
    )
    total_energy = context.getState(getEnergy=True, groups=1 << 0).getPotentialEnergy()
    vdw_energy, electro_energy = split_nonbonded_energy(force=split_force, context=context, group=0)
    residual = total_energy - (vdw_energy + electro_energy)
    assert abs(residual.value_in_unit(unit.kilojoules_per_mole)) <= 1e-6
    del context
    del integrator

    debug_data = {
        "evb_breakdown": {"shared_total": 1.0 * unit.kilojoules_per_mole},
        "evb_state_total": 2.0 * unit.kilojoules_per_mole,
        "evb_state_total_with_shared": 3.0 * unit.kilojoules_per_mole,
        "reference_grand_total": 4.0 * unit.kilojoules_per_mole,
        "shared_term_estimates": {"nonbonded": 0.2 * unit.kilojoules_per_mole},
        "shared_term_spread": {"nonbonded": 0.1},
        "shared_term_estimate_residual": 0.0 * unit.kilojoules_per_mole,
        "states": {
            "state_1": {
                "evb_terms": {"nonbonded": 0.5 * unit.kilojoules_per_mole},
                "evb_terms_with_shared_estimate": {"nonbonded": 0.7 * unit.kilojoules_per_mole},
                "reference_terms": {"nonbonded": 0.8 * unit.kilojoules_per_mole},
                "term_deltas": {"nonbonded": 0.3 * unit.kilojoules_per_mole},
                "term_deltas_with_shared_estimate": {"nonbonded": 0.1 * unit.kilojoules_per_mole},
                "total_delta": 0.4 * unit.kilojoules_per_mole,
            },
            "state_2": {
                "evb_terms": {"nonbonded": 0.4 * unit.kilojoules_per_mole},
                "evb_terms_with_shared_estimate": {"nonbonded": 0.6 * unit.kilojoules_per_mole},
                "reference_terms": {"nonbonded": 0.9 * unit.kilojoules_per_mole},
                "term_deltas": {"nonbonded": 0.5 * unit.kilojoules_per_mole},
                "term_deltas_with_shared_estimate": {"nonbonded": 0.3 * unit.kilojoules_per_mole},
                "total_delta": 0.2 * unit.kilojoules_per_mole,
            },
        },
    }
    for state_name in ("state_1", "state_2"):
        for term in ("bond", "angle", "torsion"):
            debug_data["states"][state_name]["evb_terms"][term] = 0.0 * unit.kilojoules_per_mole
            debug_data["states"][state_name]["evb_terms_with_shared_estimate"][term] = 0.0 * unit.kilojoules_per_mole
            debug_data["states"][state_name]["reference_terms"][term] = 0.0 * unit.kilojoules_per_mole
            debug_data["states"][state_name]["term_deltas"][term] = 0.0 * unit.kilojoules_per_mole
            debug_data["states"][state_name]["term_deltas_with_shared_estimate"][term] = 0.0 * unit.kilojoules_per_mole

    buffer = io.StringIO()
    with redirect_stdout(buffer):
        print_energy_debug_summary(debug_data, state_names=("state_1", "state_2"))
    assert "EVB Debug Energy Summary" in buffer.getvalue()

    class _FakeAxis:
        def __init__(self) -> None:
            self.plots = []
            self.ylabel = None
            self.title = None
            self.xlabel = None
            self.legend_calls = 0

        def plot(self, *args, **kwargs) -> None:
            self.plots.append((args, kwargs))

        def set_ylabel(self, value) -> None:
            self.ylabel = value

        def set_title(self, value) -> None:
            self.title = value

        def grid(self, **kwargs) -> None:
            del kwargs

        def legend(self, **kwargs) -> None:
            del kwargs
            self.legend_calls += 1

        def set_xlabel(self, value) -> None:
            self.xlabel = value

    class _FakeAxesGrid:
        def __init__(self, axes) -> None:
            self._axes = axes

        def __getitem__(self, key):
            rows, column = key
            assert isinstance(rows, slice)
            assert column == 0
            return self._axes

    class _FakeFigure:
        def __init__(self) -> None:
            self.title = None
            self.tight_layout_calls = []

        def suptitle(self, value) -> None:
            self.title = value

        def tight_layout(self, rect=None) -> None:
            self.tight_layout_calls.append(rect)

    fake_axes = [_FakeAxis(), _FakeAxis()]
    fake_figure = _FakeFigure()

    matplotlib_module = types.ModuleType("matplotlib")
    pyplot_module = types.ModuleType("matplotlib.pyplot")
    pyplot_module.get_cmap = lambda name: (lambda value: (name, float(value)))
    pyplot_module.subplots = (
        lambda nrows, ncols, figsize, sharex, squeeze: (
            fake_figure,
            _FakeAxesGrid(fake_axes),
        )
    )
    matplotlib_module.pyplot = pyplot_module
    previous_matplotlib = sys.modules.get("matplotlib")
    previous_pyplot = sys.modules.get("matplotlib.pyplot")
    sys.modules["matplotlib"] = matplotlib_module
    sys.modules["matplotlib.pyplot"] = pyplot_module
    try:
        plot_result = plot_evb_profile_replicas(
            {
                "replicas": (
                    {
                        "state_names": ("state_1", "state_2"),
                        "profile": {
                            "gap_centers_kcal_mol": (-1.0, 1.0),
                            "state_free_energies_kcal_mol": {
                                "state_1": (0.0, 1.0),
                                "state_2": (1.0, 0.0),
                                "evb_ground": (0.2, 0.4),
                            },
                        },
                    },
                    {
                        "state_names": ("state_1", "state_2"),
                        "profile": {
                            "gap_centers_kcal_mol": (-1.0, 1.0),
                            "state_free_energies_kcal_mol": {
                                "state_1": (0.1, 1.1),
                                "state_2": (1.1, 0.1),
                                "evb_ground": (0.3, 0.5),
                            },
                        },
                    },
                ),
                "aggregate": {
                    "gap_centers_kcal_mol": (-1.0, 1.0),
                    "profiles": {
                        "state_free_energies_kcal_mol": {
                            "mean_kcal_mol": {
                                "state_1": (0.05, 1.05),
                                "state_2": (1.05, 0.05),
                                "evb_ground": (0.25, 0.45),
                            }
                        }
                    },
                },
            },
            curves=("state_1", "evb_ground"),
            title="Replica Curves",
        )
    finally:
        if previous_matplotlib is None:
            sys.modules.pop("matplotlib", None)
        else:
            sys.modules["matplotlib"] = previous_matplotlib
        if previous_pyplot is None:
            sys.modules.pop("matplotlib.pyplot", None)
        else:
            sys.modules["matplotlib.pyplot"] = previous_pyplot

    assert plot_result["curve_names"] == ("state_1", "evb_ground")
    assert plot_result["figure"] is fake_figure
    assert len(fake_axes[0].plots) == 3
    assert len(fake_axes[1].plots) == 3
    assert fake_axes[-1].xlabel == "Reaction coordinate (kcal/mol)"
    assert fake_figure.title == "Replica Curves"


def test_run_endpoint_state_comparison_builds_evb_and_reference_payloads() -> None:
    def _create_simulation(**kwargs):
        return _FakeEndpointSimulation(kwargs["system"])

    def _collect_md_samples(simulation, *, equilibration_steps, production_steps, sample_interval):
        del equilibration_steps, production_steps, sample_interval
        base = 1.0 if simulation.system == "evb" else 2.0
        return (
            MDEnergySampleRecord(1, base, base + 1.0, 2.0 * base + 1.0),
            MDEnergySampleRecord(2, base + 2.0, base + 3.0, 2.0 * base + 5.0),
        )

    def _summarize(samples):
        return summarize_md_energy_samples(samples)

    result = run_endpoint_state_comparison(
        state_name="state_1",
        state_seed=7,
        evb_source_state="state_1",
        evb_topology="evb_topology",
        evb_system="evb",
        evb_start_positions=(openmm.Vec3(0.0, 0.0, 0.0), openmm.Vec3(1.0, 0.0, 0.0)),
        expected_particles=2,
        reference_topology="ref_topology",
        reference_system="ref",
        temperature=300.0 * unit.kelvin,
        friction=1.0 / unit.picosecond,
        timestep=1.0 * unit.femtoseconds,
        platform=None,
        platform_properties=None,
        initialize_velocities=True,
        equilibration_steps=0,
        production_steps=10,
        sample_interval=5,
        create_langevin_middle_simulation=_create_simulation,
        attach_scaas_to_simulation=lambda simulation, initialize: None,
        apply_indicator_lambdas=lambda context, *, active_state: None,
        coerce_vec3_tuple=lambda values, **kwargs: tuple(values),
        vec3s_to_quantity=lambda values, **kwargs: tuple(values),
        collect_md_energy_samples=_collect_md_samples,
        get_state_lambdas=lambda simulation: {"state_1": 1.0, "state_2": 0.0},
        remap_positions_for_state=lambda **kwargs: tuple(kwargs["source_positions"]),
        summarize_md_energy_samples=_summarize,
    )

    assert result["seed"] == 7
    assert result["evb_endpoint"]["lambda_values"]["state_1"] == 1.0
    assert len(result["evb_endpoint"]["samples"]) == 2
    assert len(result["reference_ff"]["samples"]) == 2
    assert "total_energy_kj_mol" in result["mean_energy_delta_kj_mol"]
