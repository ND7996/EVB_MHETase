#!/usr/bin/env python3
"""Compare default vs opt-in CUDA device-update behavior on a shared trajectory."""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import os
import sys
from contextlib import contextmanager
from pathlib import Path
from typing import Iterator, Mapping, Sequence

import numpy as np
import openmm
from openmm import app, unit

from evbopenmm import _scaas_cpp
from evbopenmm.scaas_contract import (
    CUDA_LOCKSTEP_TOLERANCE_CONTRACT_NAME,
    SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT,
    cuda_lockstep_tolerance_contract_dict,
    frame_summary_contract_failures,
)

LEGACY_OPTIN_ENV_FLAG = "EVBOPENMM_SCAAS_EXPERIMENTAL_DEVICE_UPDATE"
DISABLE_ENV_FLAG = "EVBOPENMM_SCAAS_DISABLE_DEVICE_UPDATE"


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
    parser.add_argument("--initial-lambda", type=float, default=0.5)
    parser.add_argument("--source-mode", choices=("default", "opt_in"), default="default")
    parser.add_argument("--source-random-seed", type=int, default=13)
    parser.add_argument("--warmup-steps", type=int, default=100)
    parser.add_argument("--steps", type=int, default=200)
    parser.add_argument(
        "--frame-stride",
        type=int,
        default=1,
        help="Compare every Nth post-warmup frame while replaying the full shared history up to that frame.",
    )
    parser.add_argument(
        "--store-frames",
        choices=("on", "off"),
        default="off",
        help="Store per-frame comparison payloads in the JSON output.",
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


def _stats(values: Sequence[float]) -> dict[str, float | int | None]:
    finite_values = [float(value) for value in values if math.isfinite(float(value))]
    if not finite_values:
        return {"count": 0, "mean": None, "max": None, "min": None}
    return {
        "count": int(len(finite_values)),
        "mean": sum(finite_values) / float(len(finite_values)),
        "max": max(finite_values),
        "min": min(finite_values),
    }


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


def _forces_kj_mol_nm_from_state(state: openmm.State) -> np.ndarray:
    return np.asarray(
        state.getForces(asNumpy=True).value_in_unit(unit.kilojoules_per_mole / unit.nanometer),
        dtype=np.float64,
    )


def _sample_frame(
    system,
    simulation,
    *,
    lambda_sequence: Sequence[float],
    coefficients: Sequence[float],
    state=None,
) -> dict[str, object]:
    if state is None:
        state = simulation.context.getState(getEnergy=True, getForces=True)
    potential_energy_kj_mol = float(state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))
    state_energies = tuple(float(value) for value in system._sample_diabatic_state_energies_kj_mol(simulation))
    effective_energy = float(system._effective_energy_from_state_energies(lambda_sequence, state_energies))
    reaction_coordinate = float(system._reaction_coordinate_from_state_energies(coefficients, state_energies))
    forces_kj_mol_nm = _forces_kj_mol_nm_from_state(state)
    diagnostics = _serialize_diagnostics(dict(system.get_scaas_diagnostics(simulation)))
    return {
        "step": int(simulation.currentStep),
        "potential_energy_kj_mol": potential_energy_kj_mol,
        "effective_energy_kj_mol": effective_energy,
        "reaction_coordinate_kj_mol": reaction_coordinate,
        "state_energies_kj_mol": state_energies,
        "forces_kj_mol_nm": forces_kj_mol_nm,
        "diagnostics": diagnostics,
    }


def _frame_difference(left: Mapping[str, object], right: Mapping[str, object]) -> dict[str, object]:
    left_diag = dict(left.get("diagnostics", {}))
    right_diag = dict(right.get("diagnostics", {}))
    left_theta = [float(value) for value in left_diag.get("theta_corr", ())]
    right_theta = [float(value) for value in right_diag.get("theta_corr", ())]
    left_forces = np.asarray(left.get("forces_kj_mol_nm", ()), dtype=np.float64)
    right_forces = np.asarray(right.get("forces_kj_mol_nm", ()), dtype=np.float64)
    forces_shape_equal = bool(left_forces.shape == right_forces.shape)
    force_component_max_abs_diff = None
    force_component_mean_abs_diff = None
    force_component_rms_diff = None
    force_atom_norm_max_abs_diff = None
    force_atom_norm_mean_abs_diff = None
    if forces_shape_equal and left_forces.size > 0:
        diff = left_forces - right_forces
        abs_diff = np.abs(diff)
        atom_norm_diff = np.linalg.norm(diff, axis=1)
        force_component_max_abs_diff = float(np.max(abs_diff))
        force_component_mean_abs_diff = float(np.mean(abs_diff))
        force_component_rms_diff = float(np.sqrt(np.mean(np.square(diff))))
        force_atom_norm_max_abs_diff = float(np.max(atom_norm_diff))
        force_atom_norm_mean_abs_diff = float(np.mean(atom_norm_diff))
    return {
        "step": int(left.get("step", 0)),
        "potential_energy_abs_diff_kj_mol": _scalar_abs_diff(
            left.get("potential_energy_kj_mol"),
            right.get("potential_energy_kj_mol"),
        ),
        "effective_energy_abs_diff_kj_mol": _scalar_abs_diff(
            left.get("effective_energy_kj_mol"),
            right.get("effective_energy_kj_mol"),
        ),
        "reaction_coordinate_abs_diff_kj_mol": _scalar_abs_diff(
            left.get("reaction_coordinate_kj_mol"),
            right.get("reaction_coordinate_kj_mol"),
        ),
        "force_shape_equal": forces_shape_equal,
        "force_component_max_abs_diff_kj_mol_nm": force_component_max_abs_diff,
        "force_component_mean_abs_diff_kj_mol_nm": force_component_mean_abs_diff,
        "force_component_rms_diff_kj_mol_nm": force_component_rms_diff,
        "force_atom_norm_max_abs_diff_kj_mol_nm": force_atom_norm_max_abs_diff,
        "force_atom_norm_mean_abs_diff_kj_mol_nm": force_atom_norm_mean_abs_diff,
        "theta_corr_max_abs_diff": _max_abs_diff(left_theta, right_theta),
        "theta_corr_mean_abs_diff": _mean_abs_diff(left_theta, right_theta),
        "polarisation_updates_equal": int(left_diag.get("polarisation_updates", 0))
        == int(right_diag.get("polarisation_updates", 0)),
        "last_polarisation_update_step_equal": left_diag.get("last_polarisation_update_step")
        == right_diag.get("last_polarisation_update_step"),
    }


def _summarize_frame_differences(frames: Sequence[Mapping[str, object]]) -> dict[str, object]:
    if not frames:
        summary = {
            "frame_count": 0,
            "potential_energy_abs_diff_kj_mol": _stats(()),
            "effective_energy_abs_diff_kj_mol": _stats(()),
            "reaction_coordinate_abs_diff_kj_mol": _stats(()),
            "force_component_max_abs_diff_kj_mol_nm": _stats(()),
            "force_component_mean_abs_diff_kj_mol_nm": _stats(()),
            "force_component_rms_diff_kj_mol_nm": _stats(()),
            "force_atom_norm_max_abs_diff_kj_mol_nm": _stats(()),
            "force_atom_norm_mean_abs_diff_kj_mol_nm": _stats(()),
            "theta_corr_max_abs_diff": _stats(()),
            "theta_corr_mean_abs_diff": _stats(()),
            "force_shape_equal_all": True,
            "polarisation_updates_equal_all": True,
            "last_polarisation_update_step_equal_all": True,
            "final_frame": None,
        }
        summary["tolerance_contract"] = {
            "name": CUDA_LOCKSTEP_TOLERANCE_CONTRACT_NAME,
            "values": cuda_lockstep_tolerance_contract_dict(),
            "failures": [],
            "within_contract": True,
        }
        return summary

    def _collect(name: str) -> list[float]:
        values: list[float] = []
        for frame in frames:
            value = frame.get(name)
            if value is None:
                continue
            values.append(float(value))
        return values

    summary = {
        "frame_count": int(len(frames)),
        "potential_energy_abs_diff_kj_mol": _stats(_collect("potential_energy_abs_diff_kj_mol")),
        "effective_energy_abs_diff_kj_mol": _stats(_collect("effective_energy_abs_diff_kj_mol")),
        "reaction_coordinate_abs_diff_kj_mol": _stats(_collect("reaction_coordinate_abs_diff_kj_mol")),
        "force_component_max_abs_diff_kj_mol_nm": _stats(_collect("force_component_max_abs_diff_kj_mol_nm")),
        "force_component_mean_abs_diff_kj_mol_nm": _stats(_collect("force_component_mean_abs_diff_kj_mol_nm")),
        "force_component_rms_diff_kj_mol_nm": _stats(_collect("force_component_rms_diff_kj_mol_nm")),
        "force_atom_norm_max_abs_diff_kj_mol_nm": _stats(_collect("force_atom_norm_max_abs_diff_kj_mol_nm")),
        "force_atom_norm_mean_abs_diff_kj_mol_nm": _stats(_collect("force_atom_norm_mean_abs_diff_kj_mol_nm")),
        "theta_corr_max_abs_diff": _stats(_collect("theta_corr_max_abs_diff")),
        "theta_corr_mean_abs_diff": _stats(_collect("theta_corr_mean_abs_diff")),
        "force_shape_equal_all": all(bool(frame.get("force_shape_equal", False)) for frame in frames),
        "polarisation_updates_equal_all": all(
            bool(frame.get("polarisation_updates_equal", False)) for frame in frames
        ),
        "last_polarisation_update_step_equal_all": all(
            bool(frame.get("last_polarisation_update_step_equal", False)) for frame in frames
        ),
        "final_frame": dict(frames[-1]),
    }
    failures = frame_summary_contract_failures(summary, SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT)
    summary["tolerance_contract"] = {
        "name": CUDA_LOCKSTEP_TOLERANCE_CONTRACT_NAME,
        "values": cuda_lockstep_tolerance_contract_dict(),
        "failures": failures,
        "within_contract": len(failures) == 0,
    }
    return summary


def _build_simulation_for_mode(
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
        system, simulation = profile_mod.build_simulation(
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
    lambda_map = system.set_state_lambdas(simulation, float(args.initial_lambda))
    lambda_sequence = tuple(float(lambda_map[state]) for state in system.state_names)
    return system, simulation, lambda_sequence


def _build_zero_step_replay_simulation(
    system,
    *,
    initial_lambda: float,
    temperature_k: float,
    platform,
    platform_properties,
):
    if system._evb_system_source_state is None or system._evb_system_scaffold is None:
        raise RuntimeError("EVB scaffold not initialized for replay simulation.")
    topology = system._modellers[system._evb_system_source_state].topology
    integrator = openmm.VerletIntegrator(0.0 * unit.femtoseconds)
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
    simulation.context.setVelocitiesToTemperature(float(temperature_k) * unit.kelvin, 20260306)
    lambda_map = system.set_state_lambdas(simulation, float(initial_lambda))
    system.attach_scaas(simulation, initialize=True)
    lambda_sequence = tuple(float(lambda_map[state]) for state in system.state_names)
    return simulation, lambda_sequence


def _get_polarisation_force(system) -> openmm.CustomCompoundBondForce:
    runtime = getattr(system, "_scaas_runtime", None)
    force = None if runtime is None else getattr(runtime, "polarisation_force", None)
    if force is None:
        raise RuntimeError("SCAAS replay requires a native polarisation force on the EVB system.")
    return force


def _replay_frame(
    system,
    *,
    positions_history_nm: Sequence[np.ndarray],
    sample_step: int,
    initial_lambda: float,
    temperature_k: float,
    coefficients: Sequence[float],
    platform,
    platform_properties,
) -> dict[str, object]:
    simulation, lambda_sequence = _build_zero_step_replay_simulation(
        system,
        initial_lambda=float(initial_lambda),
        temperature_k=float(temperature_k),
        platform=platform,
        platform_properties=platform_properties,
    )
    polarisation_force = _get_polarisation_force(system)
    try:
        simulation.currentStep = 0
        _scaas_cpp.trigger_cuda_native_runtime_update(
            force=polarisation_force,
            context=simulation.context,
            step=0,
        )
        last_state = None
        for frame_index in range(int(sample_step)):
            frame_step = int(frame_index + 1)
            positions_quantity = np.asarray(positions_history_nm[frame_index], dtype=np.float64) * unit.nanometer
            simulation.currentStep = frame_step
            simulation.context.setPositions(positions_quantity)
            _scaas_cpp.trigger_cuda_native_runtime_update(
                force=polarisation_force,
                context=simulation.context,
                step=frame_step,
            )
            last_state = simulation.context.getState(getEnergy=True, getForces=True)
        if last_state is None:
            raise RuntimeError("Replay produced no state evaluations.")
        return _sample_frame(
            system,
            simulation,
            lambda_sequence=lambda_sequence,
            coefficients=coefficients,
            state=last_state,
        )
    except Exception as exc:
        raise RuntimeError(
            f"Shared-trajectory replay failed at sample_step={int(sample_step)}: {exc}"
        ) from exc


def main() -> None:
    args = parse_args()
    if args.warmup_steps < 0:
        raise ValueError("'warmup_steps' must be >= 0.")
    if args.steps <= 0:
        raise ValueError("'steps' must be > 0.")
    if args.frame_stride <= 0:
        raise ValueError("'frame_stride' must be > 0.")

    profile_mod = _load_profile_module()
    platform, platform_properties = profile_mod.resolve_platform(args.platform, args.precision)
    atom_mapping = profile_mod.parse_atom_mapping(args.atom_mapping)
    ligand_charges = profile_mod.parse_ligand_charges(args.ligand_charge)
    ligand_sdf_files = profile_mod.parse_ligand_sdf(args.ligand_sdf)

    source_opt_in = args.source_mode == "opt_in"
    source_system, source_simulation, lambda_sequence = _build_simulation_for_mode(
        profile_mod,
        opt_in=source_opt_in,
        args=args,
        platform=platform,
        platform_properties=platform_properties,
        atom_mapping=atom_mapping,
        ligand_charges=ligand_charges,
        ligand_sdf_files=ligand_sdf_files,
    )
    coefficients = tuple(float(value) for value in source_system._resolve_reaction_coordinate_coefficients(None))
    source_integrator = source_simulation.integrator
    if hasattr(source_integrator, "setRandomNumberSeed"):
        source_integrator.setRandomNumberSeed(int(args.source_random_seed))
    source_simulation.context.setVelocitiesToTemperature(
        float(args.temperature_k) * unit.kelvin,
        int(args.source_random_seed),
    )

    default_system, default_setup_simulation, _ = _build_simulation_for_mode(
        profile_mod,
        opt_in=False,
        args=args,
        platform=platform,
        platform_properties=platform_properties,
        atom_mapping=atom_mapping,
        ligand_charges=ligand_charges,
        ligand_sdf_files=ligand_sdf_files,
    )
    opt_in_system, opt_in_setup_simulation, _ = _build_simulation_for_mode(
        profile_mod,
        opt_in=True,
        args=args,
        platform=platform,
        platform_properties=platform_properties,
        atom_mapping=atom_mapping,
        ligand_charges=ligand_charges,
        ligand_sdf_files=ligand_sdf_files,
    )
    del default_setup_simulation
    del opt_in_setup_simulation

    total_steps = int(args.warmup_steps) + int(args.steps)
    positions_history_nm: list[np.ndarray] = []
    sampled_steps: list[int] = []
    source_frames_by_step: dict[int, dict[str, object]] = {}
    shared_default_opt_in_frames: list[dict[str, object]] = []
    shared_source_replay_frames: list[dict[str, object]] = []

    try:
        for _ in range(total_steps):
            source_simulation.step(1)
            source_state = source_simulation.context.getState(getPositions=True, getEnergy=True, getForces=True)
            positions_nm = np.asarray(
                source_state.getPositions(asNumpy=True).value_in_unit(unit.nanometer),
                dtype=np.float64,
            )
            positions_history_nm.append(np.array(positions_nm, copy=True))

            current_step = int(source_simulation.currentStep)
            if current_step <= int(args.warmup_steps):
                continue
            measured_step = current_step - int(args.warmup_steps)
            if measured_step % int(args.frame_stride) != 0 and current_step != total_steps:
                continue

            sampled_steps.append(current_step)

            source_frames_by_step[current_step] = _sample_frame(
                source_system,
                source_simulation,
                lambda_sequence=lambda_sequence,
                coefficients=coefficients,
                state=source_state,
            )
        last_default_frame: dict[str, object] | None = None
        last_opt_in_frame: dict[str, object] | None = None
        for sample_step in sampled_steps:
            source_frame = source_frames_by_step[sample_step]
            default_frame = _replay_frame(
                default_system,
                positions_history_nm=positions_history_nm,
                sample_step=int(sample_step),
                initial_lambda=float(args.initial_lambda),
                temperature_k=float(args.temperature_k),
                coefficients=coefficients,
                platform=platform,
                platform_properties=platform_properties,
            )
            opt_in_frame = _replay_frame(
                opt_in_system,
                positions_history_nm=positions_history_nm,
                sample_step=int(sample_step),
                initial_lambda=float(args.initial_lambda),
                temperature_k=float(args.temperature_k),
                coefficients=coefficients,
                platform=platform,
                platform_properties=platform_properties,
            )
            shared_default_opt_in_frames.append(_frame_difference(default_frame, opt_in_frame))
            replay_frame = default_frame if args.source_mode == "default" else opt_in_frame
            shared_source_replay_frames.append(_frame_difference(source_frame, replay_frame))
            last_default_frame = default_frame
            last_opt_in_frame = opt_in_frame
    except Exception as exc:
        report = {
            "status": "failed",
            "error_type": type(exc).__name__,
            "error_message": str(exc),
            "config": {
                "source_mode": args.source_mode,
                "warmup_steps": int(args.warmup_steps),
                "steps": int(args.steps),
                "frame_stride": int(args.frame_stride),
                "initial_lambda": float(args.initial_lambda),
                "platform": str(args.platform),
                "precision": str(args.precision),
            },
        }
        if args.output_json is not None:
            output_path = Path(args.output_json)
            output_path.parent.mkdir(parents=True, exist_ok=True)
            output_path.write_text(json.dumps(report, indent=2, sort_keys=True), encoding="utf-8")
            print(f"Wrote failed comparison report to {output_path}")
        raise

    source_diag = _serialize_diagnostics(dict(source_system.get_scaas_diagnostics(source_simulation)))
    if not shared_default_opt_in_frames or last_default_frame is None or last_opt_in_frame is None:
        raise RuntimeError("Shared-trajectory replay produced no comparison frames.")
    default_diag = dict(last_default_frame["diagnostics"])
    opt_in_diag = dict(last_opt_in_frame["diagnostics"])

    report = {
        "status": "ok",
        "config": {
            "source_mode": args.source_mode,
            "source_random_seed": int(args.source_random_seed),
            "warmup_steps": int(args.warmup_steps),
            "steps": int(args.steps),
            "frame_stride": int(args.frame_stride),
            "initial_lambda": float(args.initial_lambda),
            "platform": str(args.platform),
            "precision": str(args.precision),
            "radius_angstrom": float(args.radius_angstrom),
            "temperature_k": float(args.temperature_k),
            "friction_ps": float(args.friction_ps),
            "timestep_fs": float(args.timestep_fs),
            "pol_update_steps": int(args.pol_update_steps),
        },
        "source": {
            "final_step": int(source_simulation.currentStep),
            "diagnostics": source_diag,
        },
        "default": {
            "final_step": int(last_default_frame["step"]),
            "diagnostics": default_diag,
        },
        "opt_in": {
            "final_step": int(last_opt_in_frame["step"]),
            "diagnostics": opt_in_diag,
        },
        "sampled_steps": tuple(int(step) for step in sampled_steps),
        "comparison": _summarize_frame_differences(shared_default_opt_in_frames),
        "source_replay_validation": _summarize_frame_differences(shared_source_replay_frames),
    }
    if args.store_frames == "on":
        report["comparison_frames"] = tuple(shared_default_opt_in_frames)
        report["source_replay_validation_frames"] = tuple(shared_source_replay_frames)

    if args.output_json is not None:
        output_path = Path(args.output_json)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(json.dumps(report, indent=2, sort_keys=True), encoding="utf-8")
        print(f"Wrote shared-trajectory comparison report to {output_path}")
    else:
        print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
