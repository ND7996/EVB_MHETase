#!/usr/bin/env python3
"""Compare observable-level EVB+SCAAS outputs for default vs opt-in CUDA device update paths."""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import os
import sys
import time
from contextlib import contextmanager
from pathlib import Path
from typing import Iterator, Mapping, Sequence

import openmm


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
    parser.add_argument("--left-mode", choices=("default", "opt_in"), default="default")
    parser.add_argument("--right-mode", choices=("default", "opt_in"), default="opt_in")
    parser.add_argument("--shared-minimize", choices=("on", "off"), default="on")
    parser.add_argument("--shared-minimize-max-iterations", type=int, default=200)
    parser.add_argument("--lambda-start", type=float, default=0.99)
    parser.add_argument("--lambda-end", type=float, default=0.01)
    parser.add_argument("--lambda-step", type=float, default=-0.01)
    parser.add_argument("--equilibration-steps", type=int, default=100)
    parser.add_argument("--production-steps", type=int, default=500)
    parser.add_argument("--sample-interval", type=int, default=10)
    parser.add_argument("--skip-samples", type=int, default=2)
    parser.add_argument("--n-gap-bins", type=int, default=30)
    parser.add_argument("--min-points-per-bin", type=int, default=5)
    parser.add_argument(
        "--pre-equilibration",
        choices=("on", "off"),
        default="on",
    )
    parser.add_argument("--pre-equilibration-lambda", type=float, default=0.5)
    parser.add_argument("--pre-equilibration-random-seed", type=int, default=13)
    parser.add_argument("--random-seed", type=int, default=13)
    parser.add_argument(
        "--pre-equilibration-seed-list",
        default=None,
        help="Optional comma-separated list of pre-equilibration seeds. Must match --seed-list length when set.",
    )
    parser.add_argument(
        "--seed-list",
        default=None,
        help="Optional comma-separated list of production seeds. Runs one matched default/opt-in comparison per seed.",
    )
    parser.add_argument("--coordinate-report-interval-ps", type=float, default=None)
    parser.add_argument("--output-root", default=None, help="Optional directory for per-mode FEP CSV outputs.")
    parser.add_argument("--output-json", default=None, help="Optional JSON summary path.")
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


def _parse_int_list(text: str | None) -> list[int]:
    if text is None:
        return []
    values: list[int] = []
    for token in str(text).split(","):
        item = token.strip()
        if not item:
            continue
        values.append(int(item))
    return values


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


def _finite_profile_diff(values_a: Sequence[float | None], values_b: Sequence[float | None]) -> dict[str, float | int | None]:
    paired = [
        (float(left), float(right))
        for left, right in zip(values_a, values_b)
        if left is not None and right is not None
    ]
    if not paired:
        return {"count": 0, "max_abs_diff": None, "mean_abs_diff": None}
    diffs = [abs(left - right) for left, right in paired]
    return {
        "count": int(len(diffs)),
        "max_abs_diff": max(diffs),
        "mean_abs_diff": sum(diffs) / float(len(diffs)),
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


def _mode_to_opt_in(mode_name: str) -> bool:
    key = str(mode_name).strip().lower()
    if key == "default":
        return False
    if key == "opt_in":
        return True
    raise ValueError(f"Unsupported mode '{mode_name}'.")


def _compute_shared_start_positions(
    profile_mod,
    *,
    args: argparse.Namespace,
    platform,
    platform_properties,
    atom_mapping,
    ligand_charges,
    ligand_sdf_files,
) -> tuple[object | None, dict[str, object]]:
    if args.shared_minimize != "on":
        return None, {"attempted": False}

    with device_update_mode(opt_in=False):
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
        if args.initial_lambda is not None:
            system.set_state_lambdas(simulation, float(args.initial_lambda))
        simulation.minimizeEnergy(maxIterations=int(args.shared_minimize_max_iterations))
        state = simulation.context.getState(getPositions=True, getEnergy=True)
        positions = state.getPositions(asNumpy=False)
        potential_energy = float(state.getPotentialEnergy().value_in_unit(openmm.unit.kilojoules_per_mole))
    return positions, {
        "attempted": True,
        "max_iterations": int(args.shared_minimize_max_iterations),
        "potential_energy_kj_mol": potential_energy,
        "used_minimized_positions": bool(math.isfinite(potential_energy)),
    }


def _summarize_analysis(
    analysis: Mapping[str, object],
    diagnostics: Mapping[str, object],
    *,
    wall_seconds: float,
    raw_output_directory: str | None,
) -> dict[str, object]:
    fep = analysis.get("fep", {})
    umbrella = analysis.get("umbrella", {})
    window_summaries = tuple(analysis.get("window_summaries", ()))
    forward = [float(value) for value in fep.get("cumulative_forward_kcal_mol", ())]
    reverse = [float(value) for value in fep.get("cumulative_reverse_kcal_mol", ())]
    average = [float(value) for value in fep.get("cumulative_average_kcal_mol", ())]
    bin_counts = [int(value) for value in umbrella.get("bin_counts", ())]
    finite_bin_count = sum(1 for value in bin_counts if int(value) > 0)
    return {
        "status": "ok",
        "wall_seconds": float(wall_seconds),
        "window_count": int(len(window_summaries)),
        "final_cumulative_forward_kcal_mol": None if not forward else forward[-1],
        "final_cumulative_reverse_kcal_mol": None if not reverse else reverse[-1],
        "final_cumulative_average_kcal_mol": None if not average else average[-1],
        "window_summaries": [
            {
                "index": int(summary["index"]),
                "n_samples": int(summary["n_samples"]),
                "mean_effective_energy_kcal_mol": float(summary["mean_effective_energy_kcal_mol"]),
                "mean_reaction_coordinate_kcal_mol": float(summary["mean_reaction_coordinate_kcal_mol"]),
                "cumulative_average_kcal_mol": float(summary["cumulative_average_kcal_mol"]),
            }
            for summary in window_summaries
        ],
        "umbrella_bin_count": int(len(bin_counts)),
        "umbrella_nonempty_bin_count": int(finite_bin_count),
        "umbrella_state_free_energies_normalized_kcal_mol": {
            str(state): [
                None if value is None else float(value)
                for value in values
            ]
            for state, values in dict(umbrella.get("state_free_energies_normalized_kcal_mol", {})).items()
        },
        "diagnostics": _serialize_diagnostics(diagnostics),
        "raw_output_directory": raw_output_directory,
    }


def _compare_runs(left_run: Mapping[str, object], right_run: Mapping[str, object]) -> dict[str, object]:
    if left_run.get("status") != "ok" or right_run.get("status") != "ok":
        return {
            "left_status": left_run.get("status"),
            "right_status": right_run.get("status"),
            "left_error": left_run.get("error_message"),
            "right_error": right_run.get("error_message"),
            "polarisation_updates_equal": False,
            "last_polarisation_update_step_equal": False,
            "theta_corr_max_abs_diff": None,
            "theta_corr_mean_abs_diff": None,
            "stability_failure_detected": True,
        }

    left_windows = list(left_run.get("window_summaries", ()))
    right_windows = list(right_run.get("window_summaries", ()))
    paired_window_count = min(len(left_windows), len(right_windows))

    def _window_metric(metric_name: str) -> dict[str, float | int | None]:
        if paired_window_count <= 0:
            return {"count": 0, "max_abs_diff": None, "mean_abs_diff": None}
        left_values = [float(left_windows[idx][metric_name]) for idx in range(paired_window_count)]
        right_values = [float(right_windows[idx][metric_name]) for idx in range(paired_window_count)]
        return {
            "count": int(paired_window_count),
            "max_abs_diff": _max_abs_diff(left_values, right_values),
            "mean_abs_diff": _mean_abs_diff(left_values, right_values),
        }

    left_diag = dict(left_run.get("diagnostics", {}))
    right_diag = dict(right_run.get("diagnostics", {}))
    left_theta = [float(value) for value in left_diag.get("theta_corr", ())]
    right_theta = [float(value) for value in right_diag.get("theta_corr", ())]

    left_profiles = dict(left_run.get("umbrella_state_free_energies_normalized_kcal_mol", {}))
    right_profiles = dict(right_run.get("umbrella_state_free_energies_normalized_kcal_mol", {}))
    umbrella_diffs = {
        state: _finite_profile_diff(
            list(left_profiles.get(state, ())),
            list(right_profiles.get(state, ())),
        )
        for state in sorted(set(left_profiles) | set(right_profiles))
    }

    return {
        "final_cumulative_forward_abs_diff_kcal_mol": None
        if left_run.get("final_cumulative_forward_kcal_mol") is None or right_run.get("final_cumulative_forward_kcal_mol") is None
        else abs(
            float(left_run["final_cumulative_forward_kcal_mol"]) -
            float(right_run["final_cumulative_forward_kcal_mol"])
        ),
        "final_cumulative_reverse_abs_diff_kcal_mol": None
        if left_run.get("final_cumulative_reverse_kcal_mol") is None or right_run.get("final_cumulative_reverse_kcal_mol") is None
        else abs(
            float(left_run["final_cumulative_reverse_kcal_mol"]) -
            float(right_run["final_cumulative_reverse_kcal_mol"])
        ),
        "final_cumulative_average_abs_diff_kcal_mol": None
        if left_run.get("final_cumulative_average_kcal_mol") is None or right_run.get("final_cumulative_average_kcal_mol") is None
        else abs(
            float(left_run["final_cumulative_average_kcal_mol"]) -
            float(right_run["final_cumulative_average_kcal_mol"])
        ),
        "window_cumulative_average_abs_diff_kcal_mol": _window_metric("cumulative_average_kcal_mol"),
        "window_mean_effective_energy_abs_diff_kcal_mol": _window_metric("mean_effective_energy_kcal_mol"),
        "window_mean_reaction_coordinate_abs_diff_kcal_mol": _window_metric("mean_reaction_coordinate_kcal_mol"),
        "umbrella_normalized_profile_abs_diff_kcal_mol": umbrella_diffs,
        "theta_corr_max_abs_diff": _max_abs_diff(left_theta, right_theta),
        "theta_corr_mean_abs_diff": _mean_abs_diff(left_theta, right_theta),
        "theta_corr_size_left": int(len(left_theta)),
        "theta_corr_size_right": int(len(right_theta)),
        "polarisation_updates_equal": int(left_diag.get("polarisation_updates", 0))
        == int(right_diag.get("polarisation_updates", 0)),
        "last_polarisation_update_step_equal": left_diag.get("last_polarisation_update_step")
        == right_diag.get("last_polarisation_update_step"),
        "wall_seconds_right_over_left": (
            float(right_run["wall_seconds"]) / float(left_run["wall_seconds"])
            if float(left_run["wall_seconds"]) > 0.0 else None
        ),
    }


def _run_mode(
    profile_mod,
    *,
    opt_in: bool,
    mode_name: str,
    args: argparse.Namespace,
    platform,
    platform_properties,
    atom_mapping,
    ligand_charges,
    ligand_sdf_files,
    output_root: Path | None,
    pre_equilibration_seed: int,
    production_seed: int,
    shared_start_positions,
) -> dict[str, object]:
    with device_update_mode(opt_in=opt_in):
        raw_output_directory = None
        if output_root is not None:
            mode_output_root = output_root / mode_name
            mode_output_root.mkdir(parents=True, exist_ok=True)
            raw_output_directory = str(mode_output_root)

        start = time.perf_counter()
        try:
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
            if args.initial_lambda is not None:
                system.set_state_lambdas(simulation, float(args.initial_lambda))
            if shared_start_positions is not None:
                simulation.context.setPositions(shared_start_positions)
                if args.initial_lambda is not None:
                    system.set_state_lambdas(simulation, float(args.initial_lambda))

            analysis = system.run_mapping_fep_umbrella(
                simulation=simulation,
                lambda_start=float(args.lambda_start),
                lambda_end=float(args.lambda_end),
                lambda_step=float(args.lambda_step),
                equilibration_steps=int(args.equilibration_steps),
                production_steps=int(args.production_steps),
                sample_interval=int(args.sample_interval),
                skip_samples=int(args.skip_samples),
                n_gap_bins=int(args.n_gap_bins),
                min_points_per_bin=int(args.min_points_per_bin),
                temperature=float(args.temperature_k),
                timestep=float(args.timestep_fs),
                friction=float(args.friction_ps),
                random_seed=int(production_seed),
                platform=platform,
                platform_properties=platform_properties,
                output_directory=raw_output_directory,
                coordinate_report_interval_ps=args.coordinate_report_interval_ps,
                pre_equilibration=(args.pre_equilibration == "on"),
                pre_equilibration_lambda=float(args.pre_equilibration_lambda),
                pre_equilibration_random_seed=int(pre_equilibration_seed),
                pre_equilibration_solute_restraints=True,
                pre_equilibration_solute_restraint_k_start=2000.0,
                pre_equilibration_solute_restraint_k_end=0.0,
            )
            wall_seconds = time.perf_counter() - start
            diagnostics = dict(system.get_scaas_diagnostics(simulation))
        except Exception as exc:
            return {
                "status": "failed",
                "wall_seconds": float(time.perf_counter() - start),
                "error_type": type(exc).__name__,
                "error_message": str(exc),
                "raw_output_directory": raw_output_directory,
            }
    return _summarize_analysis(
        analysis,
        diagnostics,
        wall_seconds=wall_seconds,
        raw_output_directory=raw_output_directory,
    )


def _aggregate_replica_results(replicas: Sequence[Mapping[str, object]]) -> dict[str, object]:
    if not replicas:
        return {}

    def _collect(path: str) -> list[float]:
        values: list[float] = []
        for replica in replicas:
            current: object = replica
            for key in path.split("."):
                if not isinstance(current, Mapping):
                    current = None
                    break
                current = current.get(key)
            if current is None:
                continue
            values.append(float(current))
        return values

    success_count = sum(
        1
        for replica in replicas
        if isinstance(replica.get("comparison"), Mapping)
        and replica["comparison"].get("stability_failure_detected") is not True
    )
    failure_count = int(len(replicas) - success_count)

    def _stats(values: Sequence[float]) -> dict[str, float | int | None]:
        if not values:
            return {"count": 0, "mean": None, "max": None, "min": None}
        return {
            "count": int(len(values)),
            "mean": sum(values) / float(len(values)),
            "max": max(values),
            "min": min(values),
        }

    return {
        "replica_count": int(len(replicas)),
        "successful_replica_count": int(success_count),
        "failed_replica_count": int(failure_count),
        "final_cumulative_average_abs_diff_kcal_mol": _stats(
            _collect("comparison.final_cumulative_average_abs_diff_kcal_mol")
        ),
        "theta_corr_max_abs_diff": _stats(_collect("comparison.theta_corr_max_abs_diff")),
        "left_final_cumulative_average_kcal_mol": _stats(
            _collect("left.final_cumulative_average_kcal_mol")
        ),
        "right_final_cumulative_average_kcal_mol": _stats(
            _collect("right.final_cumulative_average_kcal_mol")
        ),
    }


def main() -> None:
    args = parse_args()
    if args.coordinate_report_interval_ps is not None and args.output_root is None:
        raise ValueError("Set --output-root when using --coordinate-report-interval-ps.")
    profile_mod = _load_profile_module()
    platform, platform_properties = profile_mod.resolve_platform(args.platform, args.precision)
    atom_mapping = profile_mod.parse_atom_mapping(args.atom_mapping)
    ligand_charges = profile_mod.parse_ligand_charges(args.ligand_charge)
    ligand_sdf_files = profile_mod.parse_ligand_sdf(args.ligand_sdf)
    output_root = None if args.output_root is None else Path(args.output_root)
    shared_start_positions, minimization_summary = _compute_shared_start_positions(
        profile_mod,
        args=args,
        platform=platform,
        platform_properties=platform_properties,
        atom_mapping=atom_mapping,
        ligand_charges=ligand_charges,
        ligand_sdf_files=ligand_sdf_files,
    )
    if not bool(minimization_summary.get("used_minimized_positions", False)):
        shared_start_positions = None
    production_seeds = _parse_int_list(args.seed_list)
    if not production_seeds:
        production_seeds = [int(args.random_seed)]
    pre_equilibration_seeds = _parse_int_list(args.pre_equilibration_seed_list)
    if not pre_equilibration_seeds:
        pre_equilibration_seeds = [int(args.pre_equilibration_random_seed) for _ in production_seeds]
    if len(pre_equilibration_seeds) != len(production_seeds):
        raise ValueError("--pre-equilibration-seed-list must match --seed-list length.")

    replicas: list[dict[str, object]] = []
    for replica_index, (pre_seed, prod_seed) in enumerate(zip(pre_equilibration_seeds, production_seeds)):
        left_mode = str(args.left_mode)
        right_mode = str(args.right_mode)
        print(
            f"Running replica {replica_index} | pre-equil seed={pre_seed} | production seed={prod_seed} | {left_mode} mode..."
        )
        replica_output_root = None if output_root is None else output_root / f"replica_{replica_index:03d}"
        left_run = _run_mode(
            profile_mod,
            opt_in=_mode_to_opt_in(left_mode),
            mode_name=left_mode,
            args=args,
            platform=platform,
            platform_properties=platform_properties,
            atom_mapping=atom_mapping,
            ligand_charges=ligand_charges,
            ligand_sdf_files=ligand_sdf_files,
            output_root=replica_output_root,
            pre_equilibration_seed=int(pre_seed),
            production_seed=int(prod_seed),
            shared_start_positions=shared_start_positions,
        )
        print(
            f"Running replica {replica_index} | pre-equil seed={pre_seed} | production seed={prod_seed} | {right_mode} mode..."
        )
        right_run = _run_mode(
            profile_mod,
            opt_in=_mode_to_opt_in(right_mode),
            mode_name=right_mode,
            args=args,
            platform=platform,
            platform_properties=platform_properties,
            atom_mapping=atom_mapping,
            ligand_charges=ligand_charges,
            ligand_sdf_files=ligand_sdf_files,
            output_root=replica_output_root,
            pre_equilibration_seed=int(pre_seed),
            production_seed=int(prod_seed),
            shared_start_positions=shared_start_positions,
        )
        comparison = _compare_runs(left_run, right_run)
        replicas.append(
            {
                "replica_index": int(replica_index),
                "pre_equilibration_random_seed": int(pre_seed),
                "random_seed": int(prod_seed),
                "left_mode": left_mode,
                "right_mode": right_mode,
                "left": left_run,
                "right": right_run,
                "comparison": comparison,
            }
        )
        print(
            f"Replica result | status_{left_mode}="
            f"{left_run.get('status')} | status_{right_mode}={right_run.get('status')} | "
            "final cumulative average abs diff="
            f"{comparison.get('final_cumulative_average_abs_diff_kcal_mol')} kcal/mol | theta_corr max abs diff="
            f"{comparison.get('theta_corr_max_abs_diff')}"
        )

    first_replica = replicas[0]
    summary_replica = next(
        (
            replica
            for replica in replicas
            if replica.get("left", {}).get("status") == "ok"
            and replica.get("right", {}).get("status") == "ok"
        ),
        first_replica,
    )
    payload = {
        "config": {
            "state_a": str(args.state_a),
            "state_b": str(args.state_b),
            "state_a_name": str(args.state_a_name),
            "state_b_name": str(args.state_b_name),
            "radius_angstrom": float(args.radius_angstrom),
            "temperature_k": float(args.temperature_k),
            "friction_ps": float(args.friction_ps),
            "timestep_fs": float(args.timestep_fs),
            "pol_update_steps": int(args.pol_update_steps),
            "platform": str(args.platform),
            "precision": str(args.precision),
            "prepare_scaas_sphere": bool(args.prepare_scaas_sphere == "on"),
            "sphere_reference_state": args.sphere_reference_state,
            "sphere_buffer_angstrom": float(args.sphere_buffer_angstrom),
            "auto_build_forces": bool(args.auto_build_forces == "on"),
            "atom_mapping_count": 0 if atom_mapping is None else len(atom_mapping),
            "initial_lambda": None if args.initial_lambda is None else float(args.initial_lambda),
            "left_mode": str(args.left_mode),
            "right_mode": str(args.right_mode),
            "shared_minimize": bool(args.shared_minimize == "on"),
            "shared_minimize_max_iterations": int(args.shared_minimize_max_iterations),
            "lambda_start": float(args.lambda_start),
            "lambda_end": float(args.lambda_end),
            "lambda_step": float(args.lambda_step),
            "equilibration_steps": int(args.equilibration_steps),
            "production_steps": int(args.production_steps),
            "sample_interval": int(args.sample_interval),
            "skip_samples": int(args.skip_samples),
            "n_gap_bins": int(args.n_gap_bins),
            "min_points_per_bin": int(args.min_points_per_bin),
            "pre_equilibration": bool(args.pre_equilibration == "on"),
            "pre_equilibration_lambda": float(args.pre_equilibration_lambda),
            "pre_equilibration_random_seed": int(args.pre_equilibration_random_seed),
            "random_seed": int(args.random_seed),
            "pre_equilibration_seed_list": tuple(int(value) for value in pre_equilibration_seeds),
            "seed_list": tuple(int(value) for value in production_seeds),
            "coordinate_report_interval_ps": args.coordinate_report_interval_ps,
        },
        "shared_minimization": dict(minimization_summary),
        "left": first_replica["left"],
        "right": first_replica["right"],
        "comparison": first_replica["comparison"],
        "replicas": replicas,
        "aggregate": _aggregate_replica_results(replicas),
    }
    if str(args.left_mode) == "default":
        payload["default"] = first_replica["left"]
    if str(args.right_mode) == "default":
        payload["default"] = first_replica["right"]
    if str(args.left_mode) == "opt_in":
        payload["opt_in"] = first_replica["left"]
    if str(args.right_mode) == "opt_in":
        payload["opt_in"] = first_replica["right"]

    print(
        "Summary replica | index="
        f"{summary_replica['replica_index']} | {left_mode}_status={summary_replica['left'].get('status')} | "
        f"{right_mode}_status={summary_replica['right'].get('status')} | final cumulative average {left_mode}="
        f"{summary_replica['left'].get('final_cumulative_average_kcal_mol')} kcal/mol | {right_mode}="
        f"{summary_replica['right'].get('final_cumulative_average_kcal_mol')} kcal/mol | abs diff="
        f"{summary_replica['comparison'].get('final_cumulative_average_abs_diff_kcal_mol')} kcal/mol"
    )
    print(
        "Theta correction drift | max abs diff="
        f"{summary_replica['comparison'].get('theta_corr_max_abs_diff')} | updates_equal="
        f"{summary_replica['comparison'].get('polarisation_updates_equal')} | last_step_equal="
        f"{summary_replica['comparison'].get('last_polarisation_update_step_equal')}"
    )

    if args.output_json is not None:
        output_path = Path(args.output_json)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        print(f"Wrote comparison report to {output_path}")


if __name__ == "__main__":
    main()
