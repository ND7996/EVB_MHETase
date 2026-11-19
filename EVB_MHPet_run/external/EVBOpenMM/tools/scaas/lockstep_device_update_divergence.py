#!/usr/bin/env python3
"""Run lockstep CUDA comparisons for default vs opt-in SCAAS device-update paths."""

from __future__ import annotations

import argparse
import gc
import importlib.util
import json
import math
import os
import sys
import time
from contextlib import contextmanager
from pathlib import Path
from typing import Iterator, Mapping, Sequence

import numpy as np
import openmm
from openmm import app, unit

from evbopenmm.scaas_contract import (
    CUDA_LOCKSTEP_TOLERANCE_CONTRACT_NAME,
    SCAASCudaLockstepToleranceContract,
    SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT,
    cuda_lockstep_tolerance_contract_dict,
    lockstep_contract_failures,
)


LEGACY_OPTIN_ENV_FLAG = "EVBOPENMM_SCAAS_EXPERIMENTAL_DEVICE_UPDATE"
DISABLE_ENV_FLAG = "EVBOPENMM_SCAAS_DISABLE_DEVICE_UPDATE"
SOLUTE_RESTRAINT_GLOBAL_PARAMETER = "k_solute_posres"
DEFAULT_LOCKSTEP_CONTRACT = SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--state-a", required=True, help="Path to first EVB state PDB.")
    parser.add_argument("--state-b", required=True, help="Path to second EVB state PDB.")
    parser.add_argument("--state-a-name", default="state_a")
    parser.add_argument("--state-b-name", default="state_b")
    parser.add_argument("--radius-angstrom", type=float, default=18.0)
    parser.add_argument("--temperature-k", type=float, default=300.0)
    parser.add_argument("--friction-ps", type=float, default=5.0)
    parser.add_argument("--timestep-fs", type=float, default=0.5)
    parser.add_argument("--pol-update-steps", type=int, default=100)
    parser.add_argument("--platform", default="CUDA")
    parser.add_argument("--precision", default="single")
    parser.add_argument("--protocol-kind", choices=("fixed_lambda", "mapping_windows"), default="fixed_lambda")
    parser.add_argument("--integrator-kind", choices=("verlet", "langevin"), default="verlet")
    parser.add_argument("--initial-lambda", type=float, default=0.5)
    parser.add_argument("--random-seed", type=int, default=13)
    parser.add_argument("--steps", type=int, default=220)
    parser.add_argument("--shared-minimize", choices=("on", "off"), default="on")
    parser.add_argument("--shared-minimize-max-iterations", type=int, default=200)
    parser.add_argument("--lambda-start", type=float, default=0.99)
    parser.add_argument("--lambda-end", type=float, default=0.01)
    parser.add_argument("--lambda-step", type=float, default=-0.01)
    parser.add_argument("--equilibration-steps", type=int, default=100)
    parser.add_argument("--production-steps", type=int, default=500)
    parser.add_argument("--sample-interval", type=int, default=10)
    parser.add_argument("--pre-equilibration", choices=("on", "off"), default="on")
    parser.add_argument("--pre-equilibration-lambda", type=float, default=0.5)
    parser.add_argument("--pre-equilibration-random-seed", type=int, default=13)
    parser.add_argument(
        "--prepare-scaas-sphere",
        choices=("on", "off"),
        default="on",
    )
    parser.add_argument("--sphere-reference-state", default=None)
    parser.add_argument("--sphere-buffer-angstrom", type=float, default=2.0)
    parser.add_argument(
        "--auto-build-forces",
        choices=("on", "off"),
        default="on",
    )
    parser.add_argument(
        "--atom-mapping",
        action="append",
        default=[],
        metavar="LEFT=RIGHT",
    )
    parser.add_argument(
        "--ligand-charge",
        action="append",
        default=[],
        metavar="RES=CHARGE",
    )
    parser.add_argument(
        "--ligand-sdf",
        action="append",
        default=[],
        metavar="RES=PATH",
    )
    parser.add_argument("--position-tol-nm", type=float, default=float(DEFAULT_LOCKSTEP_CONTRACT.position_tol_nm))
    parser.add_argument("--velocity-tol-nm-ps", type=float, default=float(DEFAULT_LOCKSTEP_CONTRACT.velocity_tol_nm_ps))
    parser.add_argument(
        "--force-component-tol-kj-mol-nm",
        type=float,
        default=float(DEFAULT_LOCKSTEP_CONTRACT.force_component_tol_kj_mol_nm),
    )
    parser.add_argument("--theta-tol-rad", type=float, default=float(DEFAULT_LOCKSTEP_CONTRACT.theta_tol_rad))
    parser.add_argument(
        "--potential-energy-tol-kj-mol",
        type=float,
        default=float(DEFAULT_LOCKSTEP_CONTRACT.potential_energy_tol_kj_mol),
    )
    parser.add_argument(
        "--effective-energy-tol-kj-mol",
        type=float,
        default=float(DEFAULT_LOCKSTEP_CONTRACT.effective_energy_tol_kj_mol),
    )
    parser.add_argument(
        "--reaction-coordinate-tol-kj-mol",
        type=float,
        default=float(DEFAULT_LOCKSTEP_CONTRACT.reaction_coordinate_tol_kj_mol),
    )
    parser.add_argument(
        "--store-step-records",
        choices=("on", "off"),
        default="off",
    )
    parser.add_argument("--output-json", default=None)
    return parser.parse_args()


def _load_profile_module():
    module_path = Path(__file__).resolve().with_name("profile_scaas_update_path.py")
    module_name = "profile_scaas_update_path"
    spec = importlib.util.spec_from_file_location(module_name, module_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Unable to load profile module from {module_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)  # type: ignore[assignment]
    return module


@contextmanager
def device_update_mode(*, opt_in: bool) -> Iterator[None]:
    old_disable = os.environ.get(DISABLE_ENV_FLAG)
    old_legacy = os.environ.get(LEGACY_OPTIN_ENV_FLAG)
    os.environ.pop(DISABLE_ENV_FLAG, None)
    if opt_in:
        os.environ[LEGACY_OPTIN_ENV_FLAG] = "1"
    else:
        os.environ.pop(LEGACY_OPTIN_ENV_FLAG, None)
    try:
        yield
    finally:
        if old_disable is None:
            os.environ.pop(DISABLE_ENV_FLAG, None)
        else:
            os.environ[DISABLE_ENV_FLAG] = old_disable
        if old_legacy is None:
            os.environ.pop(LEGACY_OPTIN_ENV_FLAG, None)
        else:
            os.environ[LEGACY_OPTIN_ENV_FLAG] = old_legacy


def _serialize_diagnostics(diagnostics: Mapping[str, object]) -> dict[str, object]:
    theta_corr_raw = diagnostics.get("theta_corr", ())
    theta_corr = [float(value) for value in theta_corr_raw] if theta_corr_raw is not None else []
    profiling_raw = diagnostics.get("profiling", {})
    profiling = dict(profiling_raw) if isinstance(profiling_raw, Mapping) else {}
    return {
        "backend": diagnostics.get("backend"),
        "polarisation_updates": int(diagnostics.get("polarisation_updates", 0)),
        "last_polarisation_update_step": diagnostics.get("last_polarisation_update_step"),
        "theta_corr": theta_corr,
        "profiling": profiling,
    }


def _max_abs_diff(values_a: Sequence[float], values_b: Sequence[float]) -> float | None:
    if len(values_a) != len(values_b) or not values_a:
        return None
    return max(abs(float(a) - float(b)) for a, b in zip(values_a, values_b))


def _mean_abs_diff(values_a: Sequence[float], values_b: Sequence[float]) -> float | None:
    if len(values_a) != len(values_b) or not values_a:
        return None
    return sum(abs(float(a) - float(b)) for a, b in zip(values_a, values_b)) / float(len(values_a))


def _scalar_abs_diff(left: float | None, right: float | None) -> float | None:
    if left is None or right is None:
        return None
    left_value = float(left)
    right_value = float(right)
    if not math.isfinite(left_value) or not math.isfinite(right_value):
        return None
    return abs(left_value - right_value)


def _named_scalar_abs_diffs(
    left: Mapping[str, float] | None,
    right: Mapping[str, float] | None,
) -> dict[str, float] | None:
    if left is None or right is None:
        return None
    left_keys = {str(key) for key in left}
    right_keys = {str(key) for key in right}
    if left_keys != right_keys:
        return None
    diffs: dict[str, float] = {}
    for key in sorted(left_keys):
        left_value = float(left[key])
        right_value = float(right[key])
        if not math.isfinite(left_value) or not math.isfinite(right_value):
            continue
        diffs[key] = abs(left_value - right_value)
    return diffs


def _max_named_scalar_abs_diff(diffs: Mapping[str, float] | None) -> float | None:
    if not diffs:
        return None
    return max(float(value) for value in diffs.values())


def _vector_diff_stats(left: np.ndarray, right: np.ndarray) -> dict[str, object]:
    left_arr = np.asarray(left, dtype=np.float64)
    right_arr = np.asarray(right, dtype=np.float64)
    if left_arr.shape != right_arr.shape:
        return {
            "shape_equal": False,
            "component_max_abs_diff": None,
            "component_mean_abs_diff": None,
            "component_rms_diff": None,
            "atom_norm_max_abs_diff": None,
            "atom_norm_mean_abs_diff": None,
        }
    if left_arr.size == 0:
        return {
            "shape_equal": True,
            "component_max_abs_diff": 0.0,
            "component_mean_abs_diff": 0.0,
            "component_rms_diff": 0.0,
            "atom_norm_max_abs_diff": 0.0,
            "atom_norm_mean_abs_diff": 0.0,
        }
    diff = left_arr - right_arr
    abs_diff = np.abs(diff)
    atom_norm_diff = np.linalg.norm(diff, axis=1) if diff.ndim == 2 else np.abs(diff)
    return {
        "shape_equal": True,
        "component_max_abs_diff": float(np.max(abs_diff)),
        "component_mean_abs_diff": float(np.mean(abs_diff)),
        "component_rms_diff": float(np.sqrt(np.mean(np.square(diff)))),
        "atom_norm_max_abs_diff": float(np.max(atom_norm_diff)),
        "atom_norm_mean_abs_diff": float(np.mean(atom_norm_diff)),
    }


def _create_integrator(
    *,
    kind: str,
    temperature_k: float,
    friction_ps: float,
    timestep_fs: float,
    random_seed: int,
) -> openmm.Integrator:
    key = str(kind).strip().lower()
    if key == "verlet":
        return openmm.VerletIntegrator(float(timestep_fs) * unit.femtoseconds)
    if key == "langevin":
        integrator = openmm.LangevinMiddleIntegrator(
            float(temperature_k) * unit.kelvin,
            float(friction_ps) / unit.picosecond,
            float(timestep_fs) * unit.femtoseconds,
        )
        if hasattr(integrator, "setRandomNumberSeed"):
            integrator.setRandomNumberSeed(int(random_seed))
        return integrator
    raise ValueError(f"Unsupported integrator kind '{kind}'.")


def _resolve_window_lambda_sequence(system, lambda_values: Sequence[float]) -> tuple[float, ...]:
    return tuple(float(value) for value in lambda_values)


def _window_partial_lambda_values(lambda_values: Sequence[float]) -> Iterable[float] | float:
    if len(lambda_values) == 2:
        return float(lambda_values[0])
    return tuple(float(value) for value in lambda_values[:-1])


def _iter_window_blocks(
    *,
    equilibration_steps: int,
    production_steps: int,
    sample_interval: int,
) -> tuple[dict[str, object], ...]:
    blocks: list[dict[str, object]] = []
    if int(equilibration_steps) > 0:
        blocks.append(
            {
                "phase": "equilibration",
                "steps": int(equilibration_steps),
                "phase_step_end": int(equilibration_steps),
                "block_index": 0,
            }
        )
    remaining = int(production_steps)
    block_index = 0
    phase_step_end = 0
    while remaining > 0:
        advance = min(int(sample_interval), remaining)
        phase_step_end += advance
        blocks.append(
            {
                "phase": "production",
                "steps": int(advance),
                "phase_step_end": int(phase_step_end),
                "block_index": int(block_index),
            }
        )
        block_index += 1
        remaining -= advance
    return tuple(blocks)


def _build_system_for_mode(
    profile_mod,
    *,
    opt_in: bool,
    args: argparse.Namespace,
    platform,
    platform_properties,
    atom_mapping,
    ligand_charges,
    ligand_sdf_files,
):
    with device_update_mode(opt_in=opt_in):
        system, setup_simulation = profile_mod.build_simulation(
            state_a=str(args.state_a),
            state_b=str(args.state_b),
            state_a_name=str(args.state_a_name),
            state_b_name=str(args.state_b_name),
            auto_build_forces=(args.auto_build_forces == "on"),
            backend="cpp",
            atom_mapping=atom_mapping,
            ligand_charges=ligand_charges,
            ligand_sdf_files=ligand_sdf_files,
            radius_angstrom=float(args.radius_angstrom),
            center_nm=None,
            prepare_scaas_sphere=(args.prepare_scaas_sphere == "on"),
            sphere_reference_state=args.sphere_reference_state,
            sphere_buffer_angstrom=float(args.sphere_buffer_angstrom),
            temperature_k=float(args.temperature_k),
            friction_ps=float(args.friction_ps),
            timestep_fs=float(args.timestep_fs),
            pol_update_steps=int(args.pol_update_steps),
            platform=platform,
            platform_properties=platform_properties,
        )
    del setup_simulation
    gc.collect()
    return system


def _instantiate_simulation(
    system,
    *,
    args: argparse.Namespace,
    platform,
    platform_properties,
):
    if system._evb_system_source_state is None or system._evb_system_scaffold is None:
        raise RuntimeError("EVB scaffold not initialized for lockstep simulation.")
    topology = system._modellers[system._evb_system_source_state].topology
    integrator = _create_integrator(
        kind=str(args.integrator_kind),
        temperature_k=float(args.temperature_k),
        friction_ps=float(args.friction_ps),
        timestep_fs=float(args.timestep_fs),
        random_seed=int(args.random_seed),
    )
    if platform is None:
        simulation = app.Simulation(topology, system._evb_system_scaffold, integrator)
    else:
        simulation = app.Simulation(
            topology,
            system._evb_system_scaffold,
            integrator,
            platform,
            dict(platform_properties or {}),
        )
    simulation.context.setPositions(system.evb_initial_positions)
    lambda_map = system.set_state_lambdas(simulation, float(args.initial_lambda))
    system.attach_scaas(simulation, initialize=True)
    lambda_sequence = tuple(float(lambda_map[state]) for state in system.state_names)
    return simulation, lambda_sequence


def _copy_initial_velocities(
    *,
    source_simulation,
    target_simulation,
    temperature_k: float,
    random_seed: int,
) -> None:
    source_simulation.context.setVelocitiesToTemperature(float(temperature_k) * unit.kelvin, int(random_seed))
    velocity_state = source_simulation.context.getState(getVelocities=True)
    target_simulation.context.setVelocities(velocity_state.getVelocities())


def _shared_minimize_start_positions(
    system,
    *,
    initial_positions,
    initial_lambda: float,
    max_iterations: int,
    platform,
    platform_properties,
) -> tuple[object, dict[str, object]]:
    if system._evb_system_source_state is None or system._evb_system_scaffold is None:
        raise RuntimeError("EVB scaffold not initialized for shared minimization.")
    topology = system._modellers[system._evb_system_source_state].topology
    integrator = openmm.VerletIntegrator(0.001 * unit.picoseconds)
    if platform is None:
        simulation = app.Simulation(topology, system._evb_system_scaffold, integrator)
    else:
        simulation = app.Simulation(
            topology,
            system._evb_system_scaffold,
            integrator,
            platform,
            dict(platform_properties or {}),
        )
    simulation.context.setPositions(initial_positions)
    system.set_state_lambdas(simulation, float(initial_lambda))
    system.attach_scaas(simulation, initialize=True)
    simulation.minimizeEnergy(maxIterations=int(max_iterations))
    state = simulation.context.getState(getPositions=True, getEnergy=True)
    positions = state.getPositions(asNumpy=False)
    potential_energy = float(state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))
    return positions, {
        "attempted": True,
        "max_iterations": int(max_iterations),
        "potential_energy_kj_mol": potential_energy,
        "used_minimized_positions": bool(math.isfinite(potential_energy)),
    }


def _collect_context_parameters(system, simulation) -> dict[str, float]:
    context = simulation.context
    parameter_names: set[str] = set()
    scaffold = getattr(system, "_evb_system_scaffold", None)
    if scaffold is not None:
        for force_index in range(scaffold.getNumForces()):
            force = scaffold.getForce(force_index)
            if not hasattr(force, "getNumGlobalParameters") or not hasattr(force, "getGlobalParameterName"):
                continue
            for parameter_index in range(force.getNumGlobalParameters()):
                parameter_names.add(str(force.getGlobalParameterName(parameter_index)))
    parameter_names.add(SOLUTE_RESTRAINT_GLOBAL_PARAMETER)
    for state_name in getattr(system, "state_names", ()):
        parameter_name = system._state_lambda_parameter_names.get(state_name) or f"lambda_{state_name}"
        parameter_names.add(str(parameter_name))

    values: dict[str, float] = {}
    for name in sorted(parameter_names):
        if not system._context_parameter_exists(context, name):
            continue
        values[name] = float(system._context_get_parameter_or_default(context, name, default=0.0))
    return values


def _serialize_quantity_value(value) -> object:
    if isinstance(value, unit.Quantity):
        return float(value.value_in_unit(unit.kilojoules_per_mole))
    if isinstance(value, Mapping):
        return {str(key): _serialize_quantity_value(inner) for key, inner in value.items()}
    if isinstance(value, (tuple, list)):
        return [_serialize_quantity_value(item) for item in value]
    return value


def _serialize_force_group_energies(system, simulation) -> tuple[dict[str, object], ...]:
    group_energies = system._collect_group_energies(simulation.context)
    serialized: list[dict[str, object]] = []
    for group in sorted(system._force_group_definitions):
        state_name, term = system._force_group_definitions[group]
        energy = group_energies.get(group, 0.0 * unit.kilojoules_per_mole)
        serialized.append(
            {
                "group": int(group),
                "state": None if state_name is None else str(state_name),
                "term": str(term),
                "energy_kj_mol": float(energy.value_in_unit(unit.kilojoules_per_mole)),
            }
        )
    return tuple(serialized)


def _serialize_indicator_force_group_energies(system, simulation) -> dict[str, object]:
    context = simulation.context
    original_lambdas = system._context_lambda_snapshot(context)
    indicator_groups: dict[str, object] = {}
    try:
        for state_name in system.state_names:
            system._apply_indicator_lambdas(context, active_state=state_name)
            total_state = context.getState(getEnergy=True)
            indicator_groups[str(state_name)] = {
                "potential_energy_kj_mol": float(
                    total_state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
                ),
                "force_group_energies_kj_mol": list(_serialize_force_group_energies(system, simulation)),
            }
    finally:
        system._apply_context_lambdas(context, original_lambdas)
    return indicator_groups


def _serialize_integrator_state(simulation) -> dict[str, float | None]:
    integrator = simulation.integrator
    step_size_fs = None
    temperature_k = None
    friction_ps = None
    if hasattr(integrator, "getStepSize"):
        try:
            step_size_fs = float(integrator.getStepSize().value_in_unit(unit.femtoseconds))
        except Exception:
            step_size_fs = None
    if hasattr(integrator, "getTemperature"):
        try:
            temperature_k = float(integrator.getTemperature().value_in_unit(unit.kelvin))
        except Exception:
            temperature_k = None
    if hasattr(integrator, "getFriction"):
        try:
            friction_ps = float(integrator.getFriction().value_in_unit(unit.picosecond**-1))
        except Exception:
            friction_ps = None
    return {
        "step_size_fs": step_size_fs,
        "temperature_k": temperature_k,
        "friction_ps": friction_ps,
    }


def _augment_snapshot_with_decomposition(snapshot: Mapping[str, object], system, simulation) -> dict[str, object]:
    enriched = dict(snapshot)
    enriched["context_parameters"] = _collect_context_parameters(system, simulation)
    enriched["force_group_energies_kj_mol"] = _serialize_force_group_energies(system, simulation)
    enriched["indicator_force_group_energies_kj_mol"] = _serialize_indicator_force_group_energies(system, simulation)
    enriched["energy_breakdown_kj_mol"] = _serialize_quantity_value(system.get_energy_breakdown(simulation.context))
    enriched["integrator_state"] = _serialize_integrator_state(simulation)
    return enriched


def _snapshot(
    system,
    simulation,
    *,
    lambda_sequence: Sequence[float],
    coefficients: Sequence[float],
) -> dict[str, object]:
    state = simulation.context.getState(
        getPositions=True,
        getVelocities=True,
        getForces=True,
        getEnergy=True,
    )
    positions_nm = np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer), dtype=np.float64)
    velocities_nm_ps = np.asarray(
        state.getVelocities(asNumpy=True).value_in_unit(unit.nanometer / unit.picosecond),
        dtype=np.float64,
    )
    forces_kj_mol_nm = np.asarray(
        state.getForces(asNumpy=True).value_in_unit(unit.kilojoules_per_mole / unit.nanometer),
        dtype=np.float64,
    )
    potential_energy_kj_mol = float(state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))
    state_energies = tuple(float(value) for value in system._sample_diabatic_state_energies_kj_mol(simulation))
    state_energy_map = {
        str(state_name): float(state_energies[index])
        for index, state_name in enumerate(system.state_names)
    }
    effective_energy = float(system._effective_energy_from_state_energies(lambda_sequence, state_energies))
    reaction_coordinate = float(system._reaction_coordinate_from_state_energies(coefficients, state_energies))
    diagnostics = _serialize_diagnostics(dict(system.get_scaas_diagnostics(simulation)))
    context_lambdas = {
        str(name): float(value)
        for name, value in system._context_lambda_snapshot(simulation.context).items()
    }
    restraint_force_constant = None
    if system._context_parameter_exists(simulation.context, SOLUTE_RESTRAINT_GLOBAL_PARAMETER):
        restraint_force_constant = float(
            system._context_get_parameter_or_default(
                simulation.context,
                SOLUTE_RESTRAINT_GLOBAL_PARAMETER,
                default=0.0,
            )
        )
    return {
        "step": int(simulation.currentStep),
        "positions_nm": positions_nm,
        "velocities_nm_ps": velocities_nm_ps,
        "forces_kj_mol_nm": forces_kj_mol_nm,
        "potential_energy_kj_mol": potential_energy_kj_mol,
        "state_energies_kj_mol": state_energy_map,
        "effective_energy_kj_mol": effective_energy,
        "reaction_coordinate_kj_mol": reaction_coordinate,
        "context_lambdas": context_lambdas,
        "restraint_force_constant_kj_mol_nm2": restraint_force_constant,
        "diagnostics": diagnostics,
    }


def _snapshot_difference(left: Mapping[str, object], right: Mapping[str, object]) -> dict[str, object]:
    left_diag = dict(left.get("diagnostics", {}))
    right_diag = dict(right.get("diagnostics", {}))
    left_theta = [float(value) for value in left_diag.get("theta_corr", ())]
    right_theta = [float(value) for value in right_diag.get("theta_corr", ())]
    state_energy_diffs = _named_scalar_abs_diffs(
        left.get("state_energies_kj_mol"),
        right.get("state_energies_kj_mol"),
    )
    context_lambda_diffs = _named_scalar_abs_diffs(
        left.get("context_lambdas"),
        right.get("context_lambdas"),
    )
    position_stats = _vector_diff_stats(left.get("positions_nm", ()), right.get("positions_nm", ()))
    velocity_stats = _vector_diff_stats(left.get("velocities_nm_ps", ()), right.get("velocities_nm_ps", ()))
    force_stats = _vector_diff_stats(left.get("forces_kj_mol_nm", ()), right.get("forces_kj_mol_nm", ()))
    return {
        "step": int(left.get("step", 0)),
        "position_shape_equal": bool(position_stats["shape_equal"]),
        "position_component_max_abs_diff_nm": position_stats["component_max_abs_diff"],
        "position_component_mean_abs_diff_nm": position_stats["component_mean_abs_diff"],
        "position_component_rms_diff_nm": position_stats["component_rms_diff"],
        "position_atom_norm_max_abs_diff_nm": position_stats["atom_norm_max_abs_diff"],
        "position_atom_norm_mean_abs_diff_nm": position_stats["atom_norm_mean_abs_diff"],
        "velocity_shape_equal": bool(velocity_stats["shape_equal"]),
        "velocity_component_max_abs_diff_nm_ps": velocity_stats["component_max_abs_diff"],
        "velocity_component_mean_abs_diff_nm_ps": velocity_stats["component_mean_abs_diff"],
        "velocity_component_rms_diff_nm_ps": velocity_stats["component_rms_diff"],
        "velocity_atom_norm_max_abs_diff_nm_ps": velocity_stats["atom_norm_max_abs_diff"],
        "velocity_atom_norm_mean_abs_diff_nm_ps": velocity_stats["atom_norm_mean_abs_diff"],
        "force_shape_equal": bool(force_stats["shape_equal"]),
        "force_component_max_abs_diff_kj_mol_nm": force_stats["component_max_abs_diff"],
        "force_component_mean_abs_diff_kj_mol_nm": force_stats["component_mean_abs_diff"],
        "force_component_rms_diff_kj_mol_nm": force_stats["component_rms_diff"],
        "force_atom_norm_max_abs_diff_kj_mol_nm": force_stats["atom_norm_max_abs_diff"],
        "force_atom_norm_mean_abs_diff_kj_mol_nm": force_stats["atom_norm_mean_abs_diff"],
        "potential_energy_abs_diff_kj_mol": _scalar_abs_diff(
            left.get("potential_energy_kj_mol"),
            right.get("potential_energy_kj_mol"),
        ),
        "state_energy_abs_diff_kj_mol": state_energy_diffs,
        "state_energy_max_abs_diff_kj_mol": _max_named_scalar_abs_diff(state_energy_diffs),
        "effective_energy_abs_diff_kj_mol": _scalar_abs_diff(
            left.get("effective_energy_kj_mol"),
            right.get("effective_energy_kj_mol"),
        ),
        "reaction_coordinate_abs_diff_kj_mol": _scalar_abs_diff(
            left.get("reaction_coordinate_kj_mol"),
            right.get("reaction_coordinate_kj_mol"),
        ),
        "context_lambda_abs_diff": context_lambda_diffs,
        "context_lambda_max_abs_diff": _max_named_scalar_abs_diff(context_lambda_diffs),
        "restraint_force_constant_abs_diff_kj_mol_nm2": _scalar_abs_diff(
            left.get("restraint_force_constant_kj_mol_nm2"),
            right.get("restraint_force_constant_kj_mol_nm2"),
        ),
        "theta_corr_max_abs_diff": _max_abs_diff(left_theta, right_theta),
        "theta_corr_mean_abs_diff": _mean_abs_diff(left_theta, right_theta),
        "polarisation_updates_equal": int(left_diag.get("polarisation_updates", 0))
        == int(right_diag.get("polarisation_updates", 0)),
        "last_polarisation_update_step_equal": left_diag.get("last_polarisation_update_step")
        == right_diag.get("last_polarisation_update_step"),
    }


def _detect_divergence(comparison: Mapping[str, object], args: argparse.Namespace) -> list[str]:
    contract = SCAASCudaLockstepToleranceContract(
        position_tol_nm=float(args.position_tol_nm),
        velocity_tol_nm_ps=float(args.velocity_tol_nm_ps),
        force_component_tol_kj_mol_nm=float(args.force_component_tol_kj_mol_nm),
        theta_tol_rad=float(args.theta_tol_rad),
        potential_energy_tol_kj_mol=float(args.potential_energy_tol_kj_mol),
        effective_energy_tol_kj_mol=float(args.effective_energy_tol_kj_mol),
        reaction_coordinate_tol_kj_mol=float(args.reaction_coordinate_tol_kj_mol),
    )
    return lockstep_contract_failures(comparison, contract)


def _serialize_snapshot(snapshot: Mapping[str, object]) -> dict[str, object]:
    diagnostics = dict(snapshot.get("diagnostics", {}))
    serialized = {
        "step": int(snapshot.get("step", 0)),
        "potential_energy_kj_mol": float(snapshot.get("potential_energy_kj_mol", 0.0)),
        "state_energies_kj_mol": {
            str(name): float(value)
            for name, value in dict(snapshot.get("state_energies_kj_mol", {})).items()
        },
        "effective_energy_kj_mol": float(snapshot.get("effective_energy_kj_mol", 0.0)),
        "reaction_coordinate_kj_mol": float(snapshot.get("reaction_coordinate_kj_mol", 0.0)),
        "context_lambdas": {
            str(name): float(value)
            for name, value in dict(snapshot.get("context_lambdas", {})).items()
        },
        "restraint_force_constant_kj_mol_nm2": snapshot.get("restraint_force_constant_kj_mol_nm2"),
        "diagnostics": diagnostics,
    }
    if "context_parameters" in snapshot:
        serialized["context_parameters"] = {
            str(name): float(value)
            for name, value in dict(snapshot.get("context_parameters", {})).items()
        }
    if "force_group_energies_kj_mol" in snapshot:
        serialized["force_group_energies_kj_mol"] = list(snapshot.get("force_group_energies_kj_mol", ()))
    if "energy_breakdown_kj_mol" in snapshot:
        serialized["energy_breakdown_kj_mol"] = snapshot.get("energy_breakdown_kj_mol")
    if "indicator_force_group_energies_kj_mol" in snapshot:
        serialized["indicator_force_group_energies_kj_mol"] = snapshot.get("indicator_force_group_energies_kj_mol")
    if "integrator_state" in snapshot:
        serialized["integrator_state"] = dict(snapshot.get("integrator_state", {}))
    return serialized


def _snapshot_invalid_reasons(snapshot: Mapping[str, object], *, prefix: str) -> list[str]:
    reasons: list[str] = []

    def _array_all_finite(key: str) -> bool:
        value = np.asarray(snapshot.get(key, ()), dtype=np.float64)
        return bool(np.all(np.isfinite(value)))

    def _scalar_finite(key: str) -> bool:
        value = snapshot.get(key)
        return value is not None and math.isfinite(float(value))

    diagnostics = dict(snapshot.get("diagnostics", {}))
    theta_values = np.asarray(diagnostics.get("theta_corr", ()), dtype=np.float64)

    if not _array_all_finite("positions_nm"):
        reasons.append(f"{prefix}_positions_nonfinite")
    if not _array_all_finite("velocities_nm_ps"):
        reasons.append(f"{prefix}_velocities_nonfinite")
    if not _array_all_finite("forces_kj_mol_nm"):
        reasons.append(f"{prefix}_forces_nonfinite")
    if not _scalar_finite("potential_energy_kj_mol"):
        reasons.append(f"{prefix}_potential_energy_nonfinite")
    if not _scalar_finite("effective_energy_kj_mol"):
        reasons.append(f"{prefix}_effective_energy_nonfinite")
    if not _scalar_finite("reaction_coordinate_kj_mol"):
        reasons.append(f"{prefix}_reaction_coordinate_nonfinite")
    if theta_values.size > 0 and not bool(np.all(np.isfinite(theta_values))):
        reasons.append(f"{prefix}_theta_corr_nonfinite")
    return reasons


def _make_divergence_record(
    *,
    comparison: Mapping[str, object],
    reasons: Sequence[str],
    metadata: Mapping[str, object],
    default_before: Mapping[str, object] | None = None,
    opt_in_before: Mapping[str, object] | None = None,
    default_after: Mapping[str, object] | None = None,
    opt_in_after: Mapping[str, object] | None = None,
) -> dict[str, object]:
    record = {
        "step": int(comparison.get("step", 0)),
        "comparison": dict(comparison),
        "divergence_reasons": tuple(str(reason) for reason in reasons),
        "metadata": dict(metadata),
    }
    if default_before is not None:
        record["pre_step_default_snapshot"] = _serialize_snapshot(default_before)
    if opt_in_before is not None:
        record["pre_step_opt_in_snapshot"] = _serialize_snapshot(opt_in_before)
    if default_after is not None:
        record["post_step_default_snapshot"] = _serialize_snapshot(default_after)
    if opt_in_after is not None:
        record["post_step_opt_in_snapshot"] = _serialize_snapshot(opt_in_after)
    return record


def _capture_checkpoint(simulation) -> bytes:
    return bytes(simulation.context.createCheckpoint())


def _restore_checkpoint(simulation, checkpoint: bytes) -> None:
    simulation.context.loadCheckpoint(checkpoint)


def _run_step_and_compare(
    *,
    default_system,
    default_simulation,
    opt_in_system,
    opt_in_simulation,
    lambda_sequence: Sequence[float],
    coefficients: Sequence[float],
    args: argparse.Namespace,
    metadata: Mapping[str, object],
    step_records: list[dict[str, object]] | None = None,
) -> dict[str, object] | None:
    default_before = _snapshot(
        default_system,
        default_simulation,
        lambda_sequence=lambda_sequence,
        coefficients=coefficients,
    )
    opt_in_before = _snapshot(
        opt_in_system,
        opt_in_simulation,
        lambda_sequence=lambda_sequence,
        coefficients=coefficients,
    )
    default_simulation.step(1)
    opt_in_simulation.step(1)
    default_after = _snapshot(
        default_system,
        default_simulation,
        lambda_sequence=lambda_sequence,
        coefficients=coefficients,
    )
    opt_in_after = _snapshot(
        opt_in_system,
        opt_in_simulation,
        lambda_sequence=lambda_sequence,
        coefficients=coefficients,
    )
    comparison = _snapshot_difference(default_after, opt_in_after)
    reasons = _snapshot_invalid_reasons(default_after, prefix="default")
    reasons.extend(_snapshot_invalid_reasons(opt_in_after, prefix="opt_in"))
    reasons.extend(_detect_divergence(comparison, args))
    if step_records is not None:
        record = dict(comparison)
        record.update(dict(metadata))
        record["divergent"] = bool(reasons)
        record["divergence_reasons"] = tuple(reasons)
        step_records.append(record)
    if not reasons:
        return None
    default_after = _augment_snapshot_with_decomposition(default_after, default_system, default_simulation)
    opt_in_after = _augment_snapshot_with_decomposition(opt_in_after, opt_in_system, opt_in_simulation)
    return _make_divergence_record(
        comparison=comparison,
        reasons=reasons,
        metadata=metadata,
        default_before=default_before,
        opt_in_before=opt_in_before,
        default_after=default_after,
        opt_in_after=opt_in_after,
    )


def _compare_current_state(
    *,
    default_system,
    default_simulation,
    opt_in_system,
    opt_in_simulation,
    lambda_sequence: Sequence[float],
    coefficients: Sequence[float],
    args: argparse.Namespace,
    metadata: Mapping[str, object],
    step_records: list[dict[str, object]] | None = None,
) -> dict[str, object] | None:
    default_snapshot = _snapshot(
        default_system,
        default_simulation,
        lambda_sequence=lambda_sequence,
        coefficients=coefficients,
    )
    opt_in_snapshot = _snapshot(
        opt_in_system,
        opt_in_simulation,
        lambda_sequence=lambda_sequence,
        coefficients=coefficients,
    )
    comparison = _snapshot_difference(default_snapshot, opt_in_snapshot)
    reasons = _snapshot_invalid_reasons(default_snapshot, prefix="default")
    reasons.extend(_snapshot_invalid_reasons(opt_in_snapshot, prefix="opt_in"))
    reasons.extend(_detect_divergence(comparison, args))
    if step_records is not None:
        record = dict(comparison)
        record.update(dict(metadata))
        record["divergent"] = bool(reasons)
        record["divergence_reasons"] = tuple(reasons)
        step_records.append(record)
    if not reasons:
        return None
    default_snapshot = _augment_snapshot_with_decomposition(default_snapshot, default_system, default_simulation)
    opt_in_snapshot = _augment_snapshot_with_decomposition(opt_in_snapshot, opt_in_system, opt_in_simulation)
    return _make_divergence_record(
        comparison=comparison,
        reasons=reasons,
        metadata=metadata,
        default_after=default_snapshot,
        opt_in_after=opt_in_snapshot,
    )


def _run_fixed_lambda_protocol(
    *,
    default_system,
    default_simulation,
    opt_in_system,
    opt_in_simulation,
    lambda_sequence: Sequence[float],
    coefficients: Sequence[float],
    args: argparse.Namespace,
    step_records: list[dict[str, object]] | None,
) -> tuple[dict[str, object] | None, dict[str, object]]:
    first_divergence = _compare_current_state(
        default_system=default_system,
        default_simulation=default_simulation,
        opt_in_system=opt_in_system,
        opt_in_simulation=opt_in_simulation,
        lambda_sequence=lambda_sequence,
        coefficients=coefficients,
        args=args,
        metadata={"protocol_phase": "initial"},
        step_records=step_records,
    )
    if first_divergence is not None:
        return first_divergence, {"completed_steps": 0}

    for step_index in range(1, int(args.steps) + 1):
        first_divergence = _run_step_and_compare(
            default_system=default_system,
            default_simulation=default_simulation,
            opt_in_system=opt_in_system,
            opt_in_simulation=opt_in_simulation,
            lambda_sequence=lambda_sequence,
            coefficients=coefficients,
            args=args,
            metadata={"protocol_phase": "fixed_lambda", "step_index": int(step_index)},
            step_records=step_records,
        )
        if first_divergence is not None:
            return first_divergence, {"completed_steps": int(step_index)}
    return None, {"completed_steps": int(args.steps)}


def _prepare_solute_restraints_for_lockstep(
    *,
    system,
    simulation,
    random_seed: int,
    stage_count: int,
) -> tuple[float, ...]:
    if system._evb_system_scaffold is None:
        raise RuntimeError("EVB scaffold is not initialized for restraint preparation.")

    restraint_atom_indices = tuple(
        system._default_solute_restraint_atom_indices(
            topology=simulation.topology,
            system=simulation.system,
            include_hydrogens=False,
            solvent_residue_names=None,
        )
    )
    if not restraint_atom_indices:
        raise RuntimeError("No atoms were selected for lockstep pre-equilibration restraints.")

    if stage_count <= 1:
        restraint_schedule = (2000.0,)
    else:
        restraint_schedule = tuple(
            2000.0 + (0.0 - 2000.0) * (float(stage_idx) / float(stage_count - 1))
            for stage_idx in range(stage_count)
        )

    positions = system._coerce_vec3_tuple(
        simulation.context.getState(getPositions=True).getPositions(),
        quantity_unit=unit.nanometer,
        expected_count=simulation.system.getNumParticles(),
        label="simulation positions",
    )
    restraint_force = openmm.CustomExternalForce(
        f"0.5*{SOLUTE_RESTRAINT_GLOBAL_PARAMETER}*((x-x0)^2+(y-y0)^2+(z-z0)^2)"
    )
    restraint_force.addGlobalParameter(SOLUTE_RESTRAINT_GLOBAL_PARAMETER, float(restraint_schedule[0]))
    restraint_force.addPerParticleParameter("x0")
    restraint_force.addPerParticleParameter("y0")
    restraint_force.addPerParticleParameter("z0")
    for atom_index in restraint_atom_indices:
        reference = positions[atom_index]
        restraint_force.addParticle(
            atom_index,
            (float(reference.x), float(reference.y), float(reference.z)),
        )

    system._evb_system_scaffold.addForce(restraint_force)
    system._register_force_to_group(restraint_force, term="equilibration_restraint", state=None)
    simulation.context.reinitialize(preserveState=True)
    system._attach_scaas_to_simulation(simulation, initialize=True)

    integrator = simulation.integrator
    if hasattr(integrator, "setRandomNumberSeed"):
        try:
            integrator.setRandomNumberSeed(int(random_seed))
        except Exception:
            pass

    if not system._context_parameter_exists(simulation.context, SOLUTE_RESTRAINT_GLOBAL_PARAMETER):
        raise RuntimeError(
            "Failed to initialize lockstep solute restraint context parameter "
            f"'{SOLUTE_RESTRAINT_GLOBAL_PARAMETER}'."
        )
    simulation.context.setParameter(SOLUTE_RESTRAINT_GLOBAL_PARAMETER, float(restraint_schedule[0]))
    return restraint_schedule


def _run_pre_equilibration_protocol(
    *,
    default_system,
    default_simulation,
    opt_in_system,
    opt_in_simulation,
    coefficients: Sequence[float],
    args: argparse.Namespace,
    step_records: list[dict[str, object]] | None,
) -> tuple[dict[str, object] | None, dict[str, object]]:
    pre_lambda_sequence = tuple(float(value) for value in default_system._coerce_lambda_stage_sequence(float(args.pre_equilibration_lambda)))
    timesteps_fs, stage_steps, temperatures_k = default_system._default_equilibration_schedule()
    stage_count = int(len(stage_steps))

    default_restraint_schedule = _prepare_solute_restraints_for_lockstep(
        system=default_system,
        simulation=default_simulation,
        random_seed=int(args.pre_equilibration_random_seed),
        stage_count=stage_count,
    )
    opt_in_restraint_schedule = _prepare_solute_restraints_for_lockstep(
        system=opt_in_system,
        simulation=opt_in_simulation,
        random_seed=int(args.pre_equilibration_random_seed),
        stage_count=stage_count,
    )

    for stage_index, (timestep_fs, steps_in_stage, temperature_k) in enumerate(
        zip(timesteps_fs, stage_steps, temperatures_k)
    ):
        default_integrator = default_simulation.integrator
        opt_in_integrator = opt_in_simulation.integrator
        if not hasattr(default_integrator, "setStepSize") or not hasattr(opt_in_integrator, "setStepSize"):
            raise RuntimeError("Lockstep pre-equilibration requires integrators with setStepSize().")
        if not hasattr(default_integrator, "setTemperature") or not hasattr(opt_in_integrator, "setTemperature"):
            raise RuntimeError("Lockstep pre-equilibration requires integrators with setTemperature().")
        if not hasattr(default_integrator, "setFriction") or not hasattr(opt_in_integrator, "setFriction"):
            raise RuntimeError("Lockstep pre-equilibration requires Langevin-style integrators with setFriction().")

        timestep = float(timestep_fs) * unit.femtoseconds
        temperature = float(temperature_k) * unit.kelvin
        friction = 1.0 / unit.picosecond

        default_integrator.setStepSize(timestep)
        opt_in_integrator.setStepSize(timestep)
        default_integrator.setTemperature(temperature)
        opt_in_integrator.setTemperature(temperature)
        default_integrator.setFriction(friction)
        opt_in_integrator.setFriction(friction)

        default_simulation.context.setParameter(
            SOLUTE_RESTRAINT_GLOBAL_PARAMETER,
            float(default_restraint_schedule[stage_index]),
        )
        opt_in_simulation.context.setParameter(
            SOLUTE_RESTRAINT_GLOBAL_PARAMETER,
            float(opt_in_restraint_schedule[stage_index]),
        )

        default_system._apply_lambda_stage_sequence(default_simulation, pre_lambda_sequence)
        opt_in_system._apply_lambda_stage_sequence(opt_in_simulation, pre_lambda_sequence)

        if stage_index == 0:
            default_simulation.context.setVelocitiesToTemperature(
                temperature,
                int(args.pre_equilibration_random_seed),
            )
            velocity_state = default_simulation.context.getState(getVelocities=True)
            opt_in_simulation.context.setVelocities(velocity_state.getVelocities())

        for stage_step in range(1, int(steps_in_stage) + 1):
            divergence = _run_step_and_compare(
                default_system=default_system,
                default_simulation=default_simulation,
                opt_in_system=opt_in_system,
                opt_in_simulation=opt_in_simulation,
                lambda_sequence=pre_lambda_sequence,
                coefficients=coefficients,
                args=args,
                metadata={
                    "protocol_phase": "pre_equilibration",
                    "stage_index": int(stage_index),
                    "stage_step": int(stage_step),
                    "stage_steps": int(steps_in_stage),
                    "lambda_values": tuple(float(value) for value in pre_lambda_sequence),
                },
                step_records=step_records,
            )
            if divergence is not None:
                return divergence, {
                    "completed_pre_equilibration_steps": int(
                        sum(int(value) for value in stage_steps[:stage_index]) + stage_step
                    ),
                    "completed_pre_equilibration_stages": int(stage_index),
                }

    default_simulation.context.setParameter(SOLUTE_RESTRAINT_GLOBAL_PARAMETER, 0.0)
    opt_in_simulation.context.setParameter(SOLUTE_RESTRAINT_GLOBAL_PARAMETER, 0.0)
    return None, {
        "completed_pre_equilibration_steps": int(sum(int(value) for value in stage_steps)),
        "completed_pre_equilibration_stages": int(stage_count),
    }


def _run_mapping_windows_protocol(
    *,
    default_system,
    default_simulation,
    opt_in_system,
    opt_in_simulation,
    coefficients: Sequence[float],
    args: argparse.Namespace,
    step_records: list[dict[str, object]] | None,
) -> tuple[dict[str, object] | None, dict[str, object]]:
    windows = tuple(
        _resolve_window_lambda_sequence(default_system, values)
        for values in default_system._resolve_lambda_windows(
            lambda_schedule=None,
            lambda_start=float(args.lambda_start),
            lambda_end=float(args.lambda_end),
            lambda_step=float(args.lambda_step),
        )
    )

    if not windows:
        raise RuntimeError("Resolved mapping-window schedule is empty.")

    initial_lambda_sequence = tuple(float(value) for value in default_system.get_state_lambdas(default_simulation).values())
    first_divergence = _compare_current_state(
        default_system=default_system,
        default_simulation=default_simulation,
        opt_in_system=opt_in_system,
        opt_in_simulation=opt_in_simulation,
        lambda_sequence=initial_lambda_sequence,
        coefficients=coefficients,
        args=args,
        metadata={"protocol_phase": "initial"},
        step_records=step_records,
    )
    if first_divergence is not None:
        return first_divergence, {
            "completed_pre_equilibration_steps": 0,
            "completed_pre_equilibration_stages": 0,
            "completed_windows": 0,
            "completed_blocks": 0,
        }

    if args.pre_equilibration == "on":
        first_divergence, pre_equil_summary = _run_pre_equilibration_protocol(
            default_system=default_system,
            default_simulation=default_simulation,
            opt_in_system=opt_in_system,
            opt_in_simulation=opt_in_simulation,
            coefficients=coefficients,
            args=args,
            step_records=step_records,
        )
        if first_divergence is not None:
            pre_equil_summary.setdefault("completed_windows", 0)
            pre_equil_summary.setdefault("completed_blocks", 0)
            return first_divergence, pre_equil_summary
    else:
        pre_equil_summary = {
            "completed_pre_equilibration_steps": 0,
            "completed_pre_equilibration_stages": 0,
        }

    completed_blocks = 0
    for window_index, lambda_sequence in enumerate(windows):
        partial_values = _window_partial_lambda_values(lambda_sequence)
        default_system.set_state_lambdas(default_simulation, partial_values)
        opt_in_system.set_state_lambdas(opt_in_simulation, partial_values)

        boundary_metadata = {
            "protocol_phase": "window_boundary",
            "window_index": int(window_index),
            "lambda_values": tuple(float(value) for value in lambda_sequence),
        }
        first_divergence = _compare_current_state(
            default_system=default_system,
            default_simulation=default_simulation,
            opt_in_system=opt_in_system,
            opt_in_simulation=opt_in_simulation,
            lambda_sequence=lambda_sequence,
            coefficients=coefficients,
            args=args,
            metadata=boundary_metadata,
            step_records=step_records,
        )
        if first_divergence is not None:
            return first_divergence, {
                **pre_equil_summary,
                "completed_windows": int(window_index),
                "completed_blocks": int(completed_blocks),
            }

        phase_step_start = {"equilibration": 0, "production": 0}
        for block in _iter_window_blocks(
            equilibration_steps=int(args.equilibration_steps),
            production_steps=int(args.production_steps),
            sample_interval=int(args.sample_interval),
        ):
            phase_name = str(block["phase"])
            block_steps = int(block["steps"])
            block_index = int(block["block_index"])
            phase_step_end = int(block["phase_step_end"])
            block_metadata = {
                "protocol_phase": phase_name,
                "window_index": int(window_index),
                "block_index": int(block_index),
                "block_steps": int(block_steps),
                "phase_step_start": int(phase_step_start[phase_name]),
                "phase_step_end": int(phase_step_end),
                "lambda_values": tuple(float(value) for value in lambda_sequence),
            }

            default_checkpoint = _capture_checkpoint(default_simulation)
            opt_in_checkpoint = _capture_checkpoint(opt_in_simulation)
            default_simulation.step(block_steps)
            opt_in_simulation.step(block_steps)

            first_divergence = _compare_current_state(
                default_system=default_system,
                default_simulation=default_simulation,
                opt_in_system=opt_in_system,
                opt_in_simulation=opt_in_simulation,
                lambda_sequence=lambda_sequence,
                coefficients=coefficients,
                args=args,
                metadata=block_metadata,
                step_records=step_records,
            )
            if first_divergence is not None:
                _restore_checkpoint(default_simulation, default_checkpoint)
                _restore_checkpoint(opt_in_simulation, opt_in_checkpoint)
                for refine_offset in range(1, block_steps + 1):
                    step_metadata = {
                        "protocol_phase": f"{phase_name}_refine",
                        "window_index": int(window_index),
                        "block_index": int(block_index),
                        "phase_step_start": int(phase_step_start[phase_name]),
                        "phase_step_end": int(phase_step_start[phase_name] + refine_offset),
                        "lambda_values": tuple(float(value) for value in lambda_sequence),
                    }
                    refined = _run_step_and_compare(
                        default_system=default_system,
                        default_simulation=default_simulation,
                        opt_in_system=opt_in_system,
                        opt_in_simulation=opt_in_simulation,
                        lambda_sequence=lambda_sequence,
                        coefficients=coefficients,
                        args=args,
                        metadata=step_metadata,
                        step_records=step_records,
                    )
                    if refined is not None:
                        return refined, {
                            **pre_equil_summary,
                            "completed_windows": int(window_index),
                            "completed_blocks": int(completed_blocks),
                        }
                raise RuntimeError(
                    f"Failed to refine first divergent block for window {window_index}, phase {phase_name}, block {block_index}."
                )

            phase_step_start[phase_name] = phase_step_end
            completed_blocks += 1

    return None, {
        **pre_equil_summary,
        "completed_windows": int(len(windows)),
        "completed_blocks": int(completed_blocks),
    }


def main() -> None:
    args = parse_args()
    if args.protocol_kind == "fixed_lambda" and args.steps <= 0:
        raise ValueError("'steps' must be > 0.")
    if args.protocol_kind == "mapping_windows":
        if args.equilibration_steps < 0:
            raise ValueError("'equilibration_steps' must be >= 0.")
        if args.production_steps <= 0:
            raise ValueError("'production_steps' must be > 0.")
        if args.sample_interval <= 0:
            raise ValueError("'sample_interval' must be > 0.")

    profile_mod = _load_profile_module()
    platform, platform_properties = profile_mod.resolve_platform(args.platform, args.precision)
    atom_mapping = profile_mod.parse_atom_mapping(args.atom_mapping)
    ligand_charges = profile_mod.parse_ligand_charges(args.ligand_charge)
    ligand_sdf_files = profile_mod.parse_ligand_sdf(args.ligand_sdf)

    build_start = time.perf_counter()
    default_system = _build_system_for_mode(
        profile_mod,
        opt_in=False,
        args=args,
        platform=platform,
        platform_properties=platform_properties,
        atom_mapping=atom_mapping,
        ligand_charges=ligand_charges,
        ligand_sdf_files=ligand_sdf_files,
    )
    opt_in_system = _build_system_for_mode(
        profile_mod,
        opt_in=True,
        args=args,
        platform=platform,
        platform_properties=platform_properties,
        atom_mapping=atom_mapping,
        ligand_charges=ligand_charges,
        ligand_sdf_files=ligand_sdf_files,
    )
    initial_positions = default_system.evb_initial_positions
    minimization_summary: dict[str, object] = {"attempted": False}
    if args.shared_minimize == "on":
        minimized_positions, minimization_summary = _shared_minimize_start_positions(
            default_system,
            initial_positions=initial_positions,
            initial_lambda=float(args.initial_lambda),
            max_iterations=int(args.shared_minimize_max_iterations),
            platform=platform,
            platform_properties=platform_properties,
        )
        if bool(minimization_summary.get("used_minimized_positions", False)):
            initial_positions = minimized_positions

    default_simulation, lambda_sequence = _instantiate_simulation(
        default_system,
        args=args,
        platform=platform,
        platform_properties=platform_properties,
    )
    opt_in_simulation, _ = _instantiate_simulation(
        opt_in_system,
        args=args,
        platform=platform,
        platform_properties=platform_properties,
    )
    coefficients = tuple(float(value) for value in default_system._resolve_reaction_coordinate_coefficients(None))

    default_simulation.context.setPositions(initial_positions)
    opt_in_simulation.context.setPositions(initial_positions)
    _copy_initial_velocities(
        source_simulation=default_simulation,
        target_simulation=opt_in_simulation,
        temperature_k=float(args.temperature_k),
        random_seed=int(args.random_seed),
    )

    step_records: list[dict[str, object]] = []
    first_divergence: dict[str, object] | None = None
    protocol_summary: dict[str, object] = {}
    failure_info: dict[str, object] | None = None

    try:
        if args.protocol_kind == "fixed_lambda":
            first_divergence, protocol_summary = _run_fixed_lambda_protocol(
                default_system=default_system,
                default_simulation=default_simulation,
                opt_in_system=opt_in_system,
                opt_in_simulation=opt_in_simulation,
                lambda_sequence=lambda_sequence,
                coefficients=coefficients,
                args=args,
                step_records=step_records if args.store_step_records == "on" else None,
            )
        else:
            first_divergence, protocol_summary = _run_mapping_windows_protocol(
                default_system=default_system,
                default_simulation=default_simulation,
                opt_in_system=opt_in_system,
                opt_in_simulation=opt_in_simulation,
                coefficients=coefficients,
                args=args,
                step_records=step_records if args.store_step_records == "on" else None,
            )
    except Exception as exc:
        failure_info = {
            "error_type": type(exc).__name__,
            "error_message": str(exc),
        }

    wall_seconds = time.perf_counter() - build_start
    report = {
        "status": "failed" if failure_info is not None else "ok",
        "config": {
            "protocol_kind": str(args.protocol_kind),
            "integrator_kind": str(args.integrator_kind),
            "steps": int(args.steps),
            "random_seed": int(args.random_seed),
            "initial_lambda": float(args.initial_lambda),
            "shared_minimize": bool(args.shared_minimize == "on"),
            "shared_minimize_max_iterations": int(args.shared_minimize_max_iterations),
            "lambda_start": float(args.lambda_start),
            "lambda_end": float(args.lambda_end),
            "lambda_step": float(args.lambda_step),
            "equilibration_steps": int(args.equilibration_steps),
            "production_steps": int(args.production_steps),
            "sample_interval": int(args.sample_interval),
            "pre_equilibration": bool(args.pre_equilibration == "on"),
            "pre_equilibration_lambda": float(args.pre_equilibration_lambda),
            "pre_equilibration_random_seed": int(args.pre_equilibration_random_seed),
            "platform": str(args.platform),
            "precision": str(args.precision),
            "radius_angstrom": float(args.radius_angstrom),
            "temperature_k": float(args.temperature_k),
            "friction_ps": float(args.friction_ps),
            "timestep_fs": float(args.timestep_fs),
            "pol_update_steps": int(args.pol_update_steps),
        },
        "tolerances": {
            "position_tol_nm": float(args.position_tol_nm),
            "velocity_tol_nm_ps": float(args.velocity_tol_nm_ps),
            "force_component_tol_kj_mol_nm": float(args.force_component_tol_kj_mol_nm),
            "theta_tol_rad": float(args.theta_tol_rad),
            "potential_energy_tol_kj_mol": float(args.potential_energy_tol_kj_mol),
            "effective_energy_tol_kj_mol": float(args.effective_energy_tol_kj_mol),
            "reaction_coordinate_tol_kj_mol": float(args.reaction_coordinate_tol_kj_mol),
        },
        "tolerance_contract": {
            "name": CUDA_LOCKSTEP_TOLERANCE_CONTRACT_NAME,
            "defaults": cuda_lockstep_tolerance_contract_dict(),
            "selected": {
                "position_tol_nm": float(args.position_tol_nm),
                "velocity_tol_nm_ps": float(args.velocity_tol_nm_ps),
                "force_component_tol_kj_mol_nm": float(args.force_component_tol_kj_mol_nm),
                "theta_tol_rad": float(args.theta_tol_rad),
                "potential_energy_tol_kj_mol": float(args.potential_energy_tol_kj_mol),
                "effective_energy_tol_kj_mol": float(args.effective_energy_tol_kj_mol),
                "reaction_coordinate_tol_kj_mol": float(args.reaction_coordinate_tol_kj_mol),
                "polarisation_updates_must_match": bool(DEFAULT_LOCKSTEP_CONTRACT.polarisation_updates_must_match),
                "last_update_step_must_match": bool(DEFAULT_LOCKSTEP_CONTRACT.last_update_step_must_match),
            },
        },
        "wall_seconds": float(wall_seconds),
        "shared_minimization": dict(minimization_summary),
        "first_divergence": first_divergence,
        "protocol_summary": dict(protocol_summary),
        "final_default_step": int(default_simulation.currentStep),
        "final_opt_in_step": int(opt_in_simulation.currentStep),
        "default_final_diagnostics": _serialize_diagnostics(dict(default_system.get_scaas_diagnostics(default_simulation))),
        "opt_in_final_diagnostics": _serialize_diagnostics(dict(opt_in_system.get_scaas_diagnostics(opt_in_simulation))),
    }
    if failure_info is not None:
        report.update(failure_info)
    if args.store_step_records == "on":
        report["step_records"] = tuple(step_records)

    if args.output_json is not None:
        output_path = Path(args.output_json)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(json.dumps(report, indent=2, sort_keys=True), encoding="utf-8")
        print(f"Wrote lockstep divergence report to {output_path}")
    else:
        print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
