#!/usr/bin/env python3
"""Run SCAAS diagnostics and optionally compare cpp platform parity against a Q6 reference or matrix contract."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Dict, Iterable, Mapping, Sequence

import numpy as np
import openmm
from openmm import app, unit

from evbopenmm import EVBSystem
from evbopenmm.scaas_contract import (
    CUDA_LOCKSTEP_TOLERANCE_CONTRACT_NAME,
    DIAGNOSTICS_PARITY_CONTRACT_NAME,
    SAMPLED_METRIC_PARITY_CONTRACT_NAME,
    SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT,
    cuda_lockstep_tolerance_contract_dict,
    diagnostics_contract_failures,
    diagnostics_parity_contract_dict,
    frame_summary_contract_failures,
    lockstep_contract_failures,
    sampled_metric_abs_tolerance,
    sampled_metric_parity_contract_dict,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--state-a", required=True, help="Path to first EVB state PDB.")
    parser.add_argument("--state-b", required=True, help="Path to second EVB state PDB.")
    parser.add_argument("--state-a-name", default="state_a")
    parser.add_argument("--state-b-name", default="state_b")
    parser.add_argument(
        "--parameterization-output",
        default=None,
        help="Optional OpenFF parameterization cache/output directory reused across scenarios.",
    )
    parser.add_argument("--radius-angstrom", type=float, required=True, help="SCAAS solvent radius (A).")
    parser.add_argument("--center", type=float, nargs=3, default=None, metavar=("X", "Y", "Z"), help="SCAAS center (nm).")
    parser.add_argument("--temperature-k", type=float, default=300.0)
    parser.add_argument("--friction-ps", type=float, default=5.0)
    parser.add_argument("--timestep-fs", type=float, default=1.0)
    parser.add_argument(
        "--integrator-kind",
        choices=("langevin", "verlet"),
        default="verlet",
        help="Use Verlet for deterministic backend/platform parity runs.",
    )
    parser.add_argument("--random-seed", type=int, default=20260306)
    parser.add_argument("--warmup-steps", type=int, default=2000)
    parser.add_argument("--steps", type=int, default=20000)
    parser.add_argument("--sample-interval", type=int, default=100)
    parser.add_argument("--platform", default=None, help="OpenMM platform (CPU/OpenCL/CUDA/Reference).")
    parser.add_argument(
        "--matrix-platforms",
        default=None,
        help="Optional comma-separated platform list for parity-matrix mode (for example: CPU,Reference).",
    )
    parser.add_argument("--precision", default=None, help="OpenMM Precision property for CUDA/OpenCL.")
    parser.add_argument(
        "--backend",
        choices=("cpp",),
        default="cpp",
        help="Backend used for validation runs. The tooling surface is cpp-only.",
    )
    parser.add_argument(
        "--matrix-execution-mode",
        choices=("auto", "independent", "shared_start", "lockstep"),
        default="auto",
        help=(
            "How backend/platform matrix scenarios are executed. "
            "'shared_start' reuses one deterministic start state per platform/backend comparison. "
            "'lockstep' steps compared backends from the same start and evaluates live sampled state differences."
        ),
    )
    parser.add_argument(
        "--prepare-scaas-sphere",
        choices=("on", "off"),
        default="on",
        help="Run solvate_scaas_sphere_states(...) before enabling SCAAS.",
    )
    parser.add_argument("--sphere-reference-state", default=None)
    parser.add_argument("--sphere-buffer-angstrom", type=float, default=2.0)
    parser.add_argument(
        "--auto-build-forces",
        choices=("on", "off"),
        default="on",
        help="Build EVB bonded/nonbonded forces before validation run.",
    )
    parser.add_argument(
        "--atom-mapping",
        action="append",
        default=[],
        metavar="LEFT=RIGHT",
        help="Optional EVB atom mapping entry. Format: state:chain:resid:atom=state:chain:resid:atom.",
    )
    parser.add_argument(
        "--ligand-charge",
        action="append",
        default=[],
        metavar="RES=CHARGE",
        help="Optional residue total charge entry for OpenFF auto-parameterization (repeatable).",
    )
    parser.add_argument(
        "--ligand-sdf",
        action="append",
        default=[],
        metavar="RES=PATH",
        help="Optional residue SDF path entry for OpenFF auto-parameterization (repeatable).",
    )
    parser.add_argument(
        "--polarisation",
        choices=("on", "off"),
        default="on",
        help="Enable SCAAS polarization restraint.",
    )
    parser.add_argument(
        "--charge-correction",
        choices=("on", "off"),
        default="on",
        help="Enable Q6 charge correction when polarization is enabled.",
    )
    parser.add_argument("--pol-update-steps", type=int, default=100)
    parser.add_argument(
        "--solvent-residue-names",
        default="HOH,WAT,SOL,TIP3,TIP3P,SPC,SPCE",
        help="Comma-separated solvent residue names.",
    )
    parser.add_argument("--output-csv", default=None, help="Optional path to write sampled metrics as CSV.")
    parser.add_argument("--summary-json", default=None, help="Optional path to write summary JSON.")
    parser.add_argument(
        "--reference-csv",
        default=None,
        help="Optional Q6 reference CSV. Common numeric columns will be compared by step.",
    )
    return parser.parse_args()


def resolve_platform(name: str | None, precision: str | None) -> tuple[openmm.Platform | None, Mapping[str, str] | None]:
    if name is None:
        return None, None
    platform = openmm.Platform.getPlatformByName(str(name))
    properties: Dict[str, str] = {}
    if precision is not None and str(name).upper() in {"CUDA", "OPENCL"}:
        properties["Precision"] = str(precision)
    return platform, properties or None


def parse_atom_mapping(values: Sequence[str]) -> Mapping[tuple[str, str, int, str], tuple[str, str, int, str]] | None:
    if not values:
        return None
    parsed: Dict[tuple[str, str, int, str], tuple[str, str, int, str]] = {}
    for raw in values:
        token = str(raw).strip()
        if not token or "=" not in token:
            raise ValueError(f"Invalid --atom-mapping entry '{raw}'. Expected LEFT=RIGHT.")
        left_raw, right_raw = token.split("=", 1)

        def _parse_ref(text: str) -> tuple[str, str, int, str]:
            pieces = [part.strip() for part in text.split(":")]
            if len(pieces) != 4:
                raise ValueError(f"Invalid atom reference '{text}'. Expected state:chain:resid:atom.")
            return (pieces[0], pieces[1], int(pieces[2]), pieces[3])

        parsed[_parse_ref(left_raw)] = _parse_ref(right_raw)
    return parsed


def parse_ligand_charges(values: Sequence[str]) -> Mapping[str, float] | None:
    if not values:
        return None
    parsed: Dict[str, float] = {}
    for raw in values:
        token = str(raw).strip()
        if not token or "=" not in token:
            raise ValueError(f"Invalid --ligand-charge entry '{raw}'. Expected RES=CHARGE.")
        residue, charge = token.split("=", 1)
        parsed[residue.strip()] = float(charge)
    return parsed


def parse_ligand_sdf(values: Sequence[str]) -> Mapping[str, Path] | None:
    if not values:
        return None
    parsed: Dict[str, Path] = {}
    for raw in values:
        token = str(raw).strip()
        if not token or "=" not in token:
            raise ValueError(f"Invalid --ligand-sdf entry '{raw}'. Expected RES=PATH.")
        residue, path = token.split("=", 1)
        parsed[residue.strip()] = Path(path).expanduser().resolve()
    return parsed


def _parse_csv_tokens(text: str | None) -> list[str]:
    if text is None:
        return []
    return [token.strip() for token in str(text).split(",") if token.strip()]


def select_state_indicator_lambdas(n_states: int) -> Sequence[float] | float:
    if n_states < 2:
        raise ValueError("Validation requires at least two EVB states.")
    values = [0.0 for _ in range(n_states - 1)]
    values[0] = 1.0
    if len(values) == 1:
        return values[0]
    return values


def assign_unique_scaas_force_groups(system: EVBSystem) -> Mapping[str, int]:
    if system._evb_system_scaffold is None:
        raise RuntimeError("EVB scaffold is missing.")

    scaas_forces = {name: force for name, force in system.get_evb_forces().items() if name.startswith("scaas_")}
    if not scaas_forces:
        return {}

    used_groups = {force.getForceGroup() for force in system._evb_system_scaffold.getForces()}
    available_groups = [group for group in range(31, -1, -1) if group not in used_groups]
    if len(available_groups) < len(scaas_forces):
        raise RuntimeError(
            "Not enough free OpenMM force groups to isolate SCAAS components for diagnostics."
        )

    mapping: Dict[str, int] = {}
    for idx, name in enumerate(sorted(scaas_forces)):
        group = available_groups[idx]
        scaas_forces[name].setForceGroup(group)
        mapping[name] = group
    return mapping


def build_simulation(
    args: argparse.Namespace,
    *,
    backend: str,
    platform_name: str | None,
) -> tuple[EVBSystem, app.Simulation, Mapping[str, int]]:
    atom_mapping = parse_atom_mapping(args.atom_mapping)
    ligand_charges = parse_ligand_charges(args.ligand_charge)
    ligand_sdf_files = parse_ligand_sdf(args.ligand_sdf)
    state_map = {
        str(args.state_a_name): str(args.state_a),
        str(args.state_b_name): str(args.state_b),
    }
    system = EVBSystem(
        state_map,
        auto_build_forces=(args.auto_build_forces == "on"),
        atom_mapping=atom_mapping,
        ligand_charges=ligand_charges,
        ligand_sdf_files=ligand_sdf_files,
        parameterization_output=None if args.parameterization_output is None else str(args.parameterization_output),
    )

    center_nm = None if args.center is None else tuple(float(x) for x in args.center)
    run_start_positions = system.evb_initial_positions
    if args.prepare_scaas_sphere == "on":
        solvation = system.solvate_scaas_sphere_states(
            solvent_radius_angstrom=float(args.radius_angstrom),
            reference_state=str(args.sphere_reference_state or args.state_a_name),
            sphere_buffer_angstrom=float(args.sphere_buffer_angstrom),
            neutralize=False,
            ionic_strength=None,
        )
        run_start_positions = system.evb_initial_positions
        if center_nm is None:
            center_nm = tuple(float(x) for x in solvation["sphere_center_nm"])

        if system._evb_system_source_state is None or system._evb_system_scaffold is None:
            raise RuntimeError("EVB scaffold not initialized after sphere solvation.")
        platform, properties = resolve_platform(platform_name, args.precision)
        topology = system._modellers[system._evb_system_source_state].topology
        min_integrator = openmm.VerletIntegrator(0.001 * unit.picoseconds)
        if platform is None:
            min_simulation = app.Simulation(topology, system._evb_system_scaffold, min_integrator)
        else:
            min_simulation = app.Simulation(topology, system._evb_system_scaffold, min_integrator, platform, dict(properties or {}))
        min_simulation.context.setPositions(run_start_positions)
        system.set_state_lambdas(min_simulation, 0.5)
        min_simulation.minimizeEnergy(maxIterations=200)
        minimized = min_simulation.context.getState(getPositions=True, getEnergy=True)
        minimized_energy = float(minimized.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))
        if math.isfinite(minimized_energy):
            run_start_positions = minimized.getPositions(asNumpy=False)

    residue_names = [token.strip() for token in str(args.solvent_residue_names).split(",") if token.strip()]

    scaas_info = system.enable_scaas(
        solvent_radius_angstrom=float(args.radius_angstrom),
        center=center_nm,
        polarisation=(args.polarisation == "on"),
        charge_correction=(args.charge_correction == "on"),
        pol_update_steps=int(args.pol_update_steps),
        solvent_residue_names=residue_names,
        temperature=float(args.temperature_k) * unit.kelvin,
        backend=str(backend),
    )
    print(
        "SCAAS enabled: "
        f"waters={scaas_info['solvent_molecule_count']}, "
        f"shells={len(scaas_info['shells'])}, "
        f"polarisation={scaas_info['polarisation_enabled']}, "
        f"backend={scaas_info.get('backend')}"
    )

    scaas_group_map = assign_unique_scaas_force_groups(system)

    if system._evb_system_source_state is None or system._evb_system_scaffold is None:
        raise RuntimeError("EVB scaffold not initialized.")

    platform, properties = resolve_platform(platform_name, args.precision)
    topology = system._modellers[system._evb_system_source_state].topology
    if args.integrator_kind == "verlet":
        integrator = openmm.VerletIntegrator(float(args.timestep_fs) * unit.femtoseconds)
    else:
        integrator = openmm.LangevinMiddleIntegrator(
            float(args.temperature_k) * unit.kelvin,
            float(args.friction_ps) / unit.picosecond,
            float(args.timestep_fs) * unit.femtoseconds,
        )
        if hasattr(integrator, "setRandomNumberSeed"):
            integrator.setRandomNumberSeed(int(args.random_seed))
    if platform is None:
        simulation = app.Simulation(topology, system._evb_system_scaffold, integrator)
    else:
        simulation = app.Simulation(topology, system._evb_system_scaffold, integrator, platform, dict(properties or {}))

    simulation.context.setPositions(run_start_positions)
    lambdas = select_state_indicator_lambdas(len(system.state_names))
    system.set_state_lambdas(simulation, lambdas)
    system.attach_scaas(simulation, initialize=True)
    simulation.context.setVelocitiesToTemperature(float(args.temperature_k) * unit.kelvin, int(args.random_seed))
    return system, simulation, scaas_group_map


def group_energy_kj(context: openmm.Context, group: int | None) -> float:
    if group is None:
        return 0.0
    state = context.getState(getEnergy=True, groups=1 << int(group))
    return float(state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))


def compute_shell_observables(
    *,
    positions_nm: np.ndarray,
    center_nm: Sequence[float],
    molecules: Sequence[object],
    shells: Sequence[object],
) -> Mapping[str, float]:
    center = np.array(center_nm, dtype=float)
    n_wat = len(molecules)
    theta = np.zeros(n_wat, dtype=float)
    radius = np.zeros(n_wat, dtype=float)

    for idx, mol in enumerate(molecules):
        oxygen = positions_nm[mol.oxygen_index]
        h1 = positions_nm[mol.hydrogen1_index]
        h2 = positions_nm[mol.hydrogen2_index]
        mu = h1 + h2 - 2.0 * oxygen
        rc = oxygen - center
        mu_norm = float(np.linalg.norm(mu))
        rc_norm = float(np.linalg.norm(rc))
        radius[idx] = rc_norm
        if mu_norm <= 1e-12 or rc_norm <= 1e-12:
            theta[idx] = 0.0
            continue
        cos_theta = float(np.dot(mu, rc) / (mu_norm * rc_norm))
        cos_theta = max(-1.0, min(1.0, cos_theta))
        theta[idx] = math.acos(cos_theta)

    records: Dict[str, float] = {
        "theta_all_mean_deg": float(np.mean(theta) * 180.0 / math.pi) if n_wat > 0 else float("nan"),
        "radius_all_mean_nm": float(np.mean(radius)) if n_wat > 0 else float("nan"),
    }

    if not shells:
        return records

    inner_boundary = float(shells[-1].outer_radius_nm) - float(shells[-1].thickness_nm)
    shell_members: list[list[int]] = [[] for _ in shells]

    for mol_idx, rc in enumerate(radius):
        if rc <= inner_boundary:
            continue
        shell_idx = 0
        for candidate in range(len(shells) - 1, 0, -1):
            if rc <= float(shells[candidate].outer_radius_nm):
                shell_idx = candidate
                break
        shell_members[shell_idx].append(mol_idx)

    total_shell_count = 0
    for idx, members in enumerate(shell_members, start=1):
        count = len(members)
        total_shell_count += count
        records[f"shell_{idx}_count"] = float(count)
        if count > 0:
            mean_theta_deg = float(np.mean(theta[members]) * 180.0 / math.pi)
            mean_radius_nm = float(np.mean(radius[members]))
        else:
            mean_theta_deg = float("nan")
            mean_radius_nm = float("nan")
        records[f"shell_{idx}_mean_theta_deg"] = mean_theta_deg
        records[f"shell_{idx}_mean_radius_nm"] = mean_radius_nm

    records["outer_shell_total_count"] = float(total_shell_count)
    return records


def write_records_csv(path: Path, records: Sequence[Mapping[str, object]]) -> None:
    if not records:
        raise ValueError("No records to write.")

    fieldnames: list[str] = []
    seen: set[str] = set()
    for row in records:
        for key in row:
            if key in seen:
                continue
            seen.add(key)
            fieldnames.append(key)

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in records:
            writer.writerow(row)


def _maybe_float(value: object) -> float | None:
    if value is None:
        return None
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        return None
    if math.isnan(parsed):
        return None
    return parsed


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


def _records_by_step(rows: Iterable[Mapping[str, object]]) -> Dict[int, Mapping[str, object]]:
    by_step: Dict[int, Mapping[str, object]] = {}
    for row in rows:
        if "step" not in row:
            continue
        step_value = _maybe_float(row.get("step"))
        if step_value is None:
            continue
        by_step[int(round(step_value))] = row
    return by_step


def compare_with_reference(
    records: Sequence[Mapping[str, object]],
    reference_csv_path: Path,
) -> Mapping[str, object]:
    with reference_csv_path.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        reference_rows = [dict(row) for row in reader]

    simulated = _records_by_step(records)
    reference = _records_by_step(reference_rows)
    shared_steps = sorted(set(simulated) & set(reference))

    if not shared_steps:
        return {
            "reference_rows": len(reference_rows),
            "shared_steps": 0,
            "columns": {},
            "warning": "No overlapping 'step' values between simulation and reference CSV.",
        }

    sim_columns = set().union(*(row.keys() for row in simulated.values()))
    ref_columns = set().union(*(row.keys() for row in reference.values()))
    common_columns = sorted((sim_columns & ref_columns) - {"step"})

    comparison: Dict[str, Mapping[str, float | int]] = {}
    for column in common_columns:
        errors: list[float] = []
        signed: list[float] = []
        for step in shared_steps:
            sim_value = _maybe_float(simulated[step].get(column))
            ref_value = _maybe_float(reference[step].get(column))
            if sim_value is None or ref_value is None:
                continue
            delta = sim_value - ref_value
            signed.append(delta)
            errors.append(abs(delta))

        if not errors:
            continue

        rmse = math.sqrt(sum((value * value) for value in signed) / float(len(signed)))
        comparison[column] = {
            "n": len(errors),
            "mean_abs": sum(errors) / float(len(errors)),
            "max_abs": max(errors),
            "rmse": rmse,
            "mean_signed": sum(signed) / float(len(signed)),
        }

    return {
        "reference_rows": len(reference_rows),
        "shared_steps": len(shared_steps),
        "columns": comparison,
    }


def compare_sampled_records(
    left_records: Sequence[Mapping[str, object]],
    right_records: Sequence[Mapping[str, object]],
) -> Mapping[str, object]:
    left = _records_by_step(left_records)
    right = _records_by_step(right_records)
    shared_steps = sorted(set(left) & set(right))
    if not shared_steps:
        return {
            "shared_steps": 0,
            "columns": {},
            "tolerance_contract": {
                "sampled_metrics": {
                    "name": SAMPLED_METRIC_PARITY_CONTRACT_NAME,
                    "values": sampled_metric_parity_contract_dict(),
                    "failures": ["shared_steps"],
                    "within_contract": False,
                },
                "diagnostics": {
                    "name": DIAGNOSTICS_PARITY_CONTRACT_NAME,
                    "values": diagnostics_parity_contract_dict(),
                    "failures": ["shared_steps"],
                    "within_contract": False,
                },
            },
            "warning": "No overlapping sampled steps between records.",
        }

    common_columns = sorted((set().union(*(row.keys() for row in left.values())) & set().union(*(row.keys() for row in right.values()))) - {"step"})
    columns: dict[str, dict[str, object]] = {}
    sampled_failures: list[str] = []
    diagnostics_theta_max_abs_diff: float | None = None
    diagnostics_updates_equal = True
    diagnostics_last_step_equal = True

    for column in common_columns:
        tolerance = sampled_metric_abs_tolerance(column)
        deltas: list[float] = []
        for step in shared_steps:
            left_value = _maybe_float(left[step].get(column))
            right_value = _maybe_float(right[step].get(column))
            if left_value is None or right_value is None:
                continue
            deltas.append(abs(left_value - right_value))

        if not deltas:
            continue

        max_abs = max(deltas)
        mean_abs = sum(deltas) / float(len(deltas))
        within_contract = tolerance is None or max_abs <= float(tolerance)
        columns[column] = {
            "n": int(len(deltas)),
            "max_abs": float(max_abs),
            "mean_abs": float(mean_abs),
            "tolerance": None if tolerance is None else float(tolerance),
            "within_contract": bool(within_contract),
        }
        if tolerance is not None and not within_contract:
            sampled_failures.append(column)

        if column.endswith("_theta_corr_deg"):
            diagnostics_theta_max_abs_diff = (
                max_abs
                if diagnostics_theta_max_abs_diff is None
                else max(float(diagnostics_theta_max_abs_diff), float(max_abs))
            )
        elif column == "polarisation_updates":
            diagnostics_updates_equal = diagnostics_updates_equal and max_abs == 0.0
        elif column == "last_polarisation_update_step":
            diagnostics_last_step_equal = diagnostics_last_step_equal and max_abs == 0.0

    diagnostics_failures = diagnostics_contract_failures(
        theta_max_abs_diff=None if diagnostics_theta_max_abs_diff is None else math.radians(diagnostics_theta_max_abs_diff),
        updates_equal=diagnostics_updates_equal,
        last_step_equal=diagnostics_last_step_equal,
    )
    return {
        "shared_steps": int(len(shared_steps)),
        "columns": columns,
        "tolerance_contract": {
            "sampled_metrics": {
                "name": SAMPLED_METRIC_PARITY_CONTRACT_NAME,
                "values": sampled_metric_parity_contract_dict(),
                "failures": sampled_failures,
                "within_contract": len(sampled_failures) == 0,
            },
            "diagnostics": {
                "name": DIAGNOSTICS_PARITY_CONTRACT_NAME,
                "values": diagnostics_parity_contract_dict(),
                "failures": diagnostics_failures,
                "within_contract": len(diagnostics_failures) == 0,
            },
        },
    }


def _run_sampling_scenario(
    args: argparse.Namespace,
    *,
    backend: str,
    platform_name: str | None,
) -> tuple[list[Dict[str, object]], dict[str, object]]:
    system, simulation, scaas_groups = build_simulation(args, backend=str(backend), platform_name=platform_name)
    return _sample_existing_simulation(
        args,
        system=system,
        simulation=simulation,
        scaas_groups=scaas_groups,
        backend=str(backend),
        platform_name=platform_name,
    )


def _sample_existing_simulation(
    args: argparse.Namespace,
    *,
    system: EVBSystem,
    simulation: app.Simulation,
    scaas_groups: Mapping[str, int],
    backend: str,
    platform_name: str | None,
) -> tuple[list[Dict[str, object]], dict[str, object]]:
    runtime = system._scaas_runtime
    if runtime is None:
        raise RuntimeError("SCAAS runtime is missing after enablement.")

    if args.warmup_steps > 0:
        simulation.step(int(args.warmup_steps))

    records: list[Dict[str, object]] = []
    remaining = int(args.steps)
    progressed = 0
    while remaining > 0:
        advance = min(int(args.sample_interval), remaining)
        simulation.step(advance)
        remaining -= advance
        progressed += advance

        records.append(
            _sample_current_row(
                system=system,
                simulation=simulation,
                scaas_groups=scaas_groups,
                runtime=runtime,
                step=progressed,
            )
        )

    summary = _build_sampling_summary(
        args,
        system=system,
        simulation=simulation,
        records=records,
        scaas_groups=scaas_groups,
        backend=str(backend),
        platform_name=platform_name,
    )
    return records, summary


def _build_sampling_summary(
    args: argparse.Namespace,
    *,
    system: EVBSystem,
    simulation: app.Simulation,
    records: Sequence[Mapping[str, object]],
    scaas_groups: Mapping[str, int],
    backend: str,
    platform_name: str | None,
) -> dict[str, object]:
    summary: Dict[str, object] = {
        "config": {
            "state_a": str(args.state_a),
            "state_b": str(args.state_b),
            "backend": str(backend),
            "platform": platform_name,
            "radius_angstrom": float(args.radius_angstrom),
            "center_nm": None if args.center is None else [float(x) for x in args.center],
            "temperature_k": float(args.temperature_k),
            "friction_ps": float(args.friction_ps),
            "timestep_fs": float(args.timestep_fs),
            "integrator_kind": str(args.integrator_kind),
            "random_seed": int(args.random_seed),
            "warmup_steps": int(args.warmup_steps),
            "steps": int(args.steps),
            "sample_interval": int(args.sample_interval),
            "precision": args.precision,
            "auto_build_forces": args.auto_build_forces == "on",
            "polarisation": args.polarisation == "on",
            "charge_correction": args.charge_correction == "on",
            "pol_update_steps": int(args.pol_update_steps),
        },
        "samples": len(records),
        "diagnostics": dict(system.get_scaas_diagnostics(simulation)),
        "force_groups": dict(scaas_groups),
        "means": {},
    }

    if records:
        numeric_keys = [key for key in records[0].keys() if key != "step"]
        means: Dict[str, float] = {}
        for key in numeric_keys:
            values = [_maybe_float(row.get(key)) for row in records]
            filtered = [value for value in values if value is not None]
            if not filtered:
                continue
            means[key] = float(sum(filtered) / float(len(filtered)))
        summary["means"] = means
    return summary


def _sample_current_row(
    *,
    system: EVBSystem,
    simulation: app.Simulation,
    scaas_groups: Mapping[str, int],
    runtime,
    step: int,
) -> Dict[str, object]:
    state_all = simulation.context.getState(getPositions=True, getEnergy=True, getVelocities=True)
    positions_nm = state_all.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    potential_kj = float(state_all.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))
    kinetic_kj = float(state_all.getKineticEnergy().value_in_unit(unit.kilojoules_per_mole))

    radial_kj = group_energy_kj(simulation.context, scaas_groups.get("scaas_solvent_radial"))
    shell_fix_kj = group_energy_kj(simulation.context, scaas_groups.get("scaas_shell_fix"))
    polar_kj = group_energy_kj(simulation.context, scaas_groups.get("scaas_polarisation"))

    diagnostics = dict(system.get_scaas_diagnostics(simulation))
    shell_metrics = compute_shell_observables(
        positions_nm=positions_nm,
        center_nm=runtime.config.center_nm,
        molecules=runtime.solvent_molecules,
        shells=runtime.shells,
    )

    row: Dict[str, object] = {
        "step": int(step),
        "potential_kj_mol": potential_kj,
        "kinetic_kj_mol": kinetic_kj,
        "total_kj_mol": potential_kj + kinetic_kj,
        "scaas_radial_kj_mol": radial_kj,
        "scaas_shell_fix_kj_mol": shell_fix_kj,
        "scaas_polarisation_kj_mol": polar_kj,
        "scaas_total_components_kj_mol": radial_kj + shell_fix_kj + polar_kj,
        "polarisation_updates": int(diagnostics.get("polarisation_updates", 0)),
        "last_polarisation_update_step": int(_maybe_float(diagnostics.get("last_polarisation_update_step")) or -1),
    }

    theta_corr = diagnostics.get("theta_corr")
    if isinstance(theta_corr, Sequence):
        for idx, value in enumerate(theta_corr, start=1):
            value_float = _maybe_float(value)
            if value_float is None:
                continue
            row[f"shell_{idx}_theta_corr_deg"] = value_float * 180.0 / math.pi

    row.update(shell_metrics)
    return row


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


def _sample_live_frame(
    system: EVBSystem,
    simulation: app.Simulation,
    *,
    lambda_sequence: Sequence[float],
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
    coefficients = tuple(float(value) for value in lambda_sequence[:-1])
    effective_energy = float(system._effective_energy_from_state_energies(lambda_sequence, state_energies))
    reaction_coordinate = float(system._reaction_coordinate_from_state_energies(coefficients, state_energies))
    diagnostics = dict(system.get_scaas_diagnostics(simulation))
    return {
        "step": int(simulation.currentStep),
        "positions_nm": positions_nm,
        "velocities_nm_ps": velocities_nm_ps,
        "forces_kj_mol_nm": forces_kj_mol_nm,
        "potential_energy_kj_mol": potential_energy_kj_mol,
        "effective_energy_kj_mol": effective_energy,
        "reaction_coordinate_kj_mol": reaction_coordinate,
        "diagnostics": diagnostics,
    }


def _frame_difference(left: Mapping[str, object], right: Mapping[str, object]) -> dict[str, object]:
    left_diag = dict(left.get("diagnostics", {}))
    right_diag = dict(right.get("diagnostics", {}))
    left_theta = [float(value) for value in left_diag.get("theta_corr", ())]
    right_theta = [float(value) for value in right_diag.get("theta_corr", ())]
    position_stats = _vector_diff_stats(left.get("positions_nm", ()), right.get("positions_nm", ()))
    velocity_stats = _vector_diff_stats(left.get("velocities_nm_ps", ()), right.get("velocities_nm_ps", ()))
    force_stats = _vector_diff_stats(left.get("forces_kj_mol_nm", ()), right.get("forces_kj_mol_nm", ()))
    return {
        "step": int(left.get("step", 0)),
        "position_shape_equal": bool(position_stats["shape_equal"]),
        "position_component_max_abs_diff_nm": position_stats["component_max_abs_diff"],
        "velocity_shape_equal": bool(velocity_stats["shape_equal"]),
        "velocity_component_max_abs_diff_nm_ps": velocity_stats["component_max_abs_diff"],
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
        "effective_energy_abs_diff_kj_mol": _scalar_abs_diff(
            left.get("effective_energy_kj_mol"),
            right.get("effective_energy_kj_mol"),
        ),
        "reaction_coordinate_abs_diff_kj_mol": _scalar_abs_diff(
            left.get("reaction_coordinate_kj_mol"),
            right.get("reaction_coordinate_kj_mol"),
        ),
        "theta_corr_max_abs_diff": _max_abs_diff(left_theta, right_theta),
        "theta_corr_mean_abs_diff": _mean_abs_diff(left_theta, right_theta),
        "polarisation_updates_equal": int(left_diag.get("polarisation_updates", 0))
        == int(right_diag.get("polarisation_updates", 0)),
        "last_polarisation_update_step_equal": left_diag.get("last_polarisation_update_step")
        == right_diag.get("last_polarisation_update_step"),
    }


def summarize_lockstep_frame_differences(frames: Sequence[Mapping[str, object]]) -> dict[str, object]:
    def _first_divergent_frame(
        rows: Sequence[Mapping[str, object]],
    ) -> dict[str, object] | None:
        for frame in rows:
            failures = lockstep_contract_failures(frame, SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT)
            if not failures:
                continue
            payload = dict(frame)
            payload["failures"] = list(failures)
            return payload
        return None

    if not frames:
        summary = {
            "frame_count": 0,
            "position_component_max_abs_diff_nm": _stats(()),
            "velocity_component_max_abs_diff_nm_ps": _stats(()),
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
            "position_shape_equal_all": True,
            "velocity_shape_equal_all": True,
            "force_shape_equal_all": True,
            "polarisation_updates_equal_all": True,
            "last_polarisation_update_step_equal_all": True,
            "final_frame": None,
            "first_divergent_frame": None,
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
        "position_component_max_abs_diff_nm": _stats(_collect("position_component_max_abs_diff_nm")),
        "velocity_component_max_abs_diff_nm_ps": _stats(_collect("velocity_component_max_abs_diff_nm_ps")),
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
        "position_shape_equal_all": all(bool(frame.get("position_shape_equal", False)) for frame in frames),
        "velocity_shape_equal_all": all(bool(frame.get("velocity_shape_equal", False)) for frame in frames),
        "force_shape_equal_all": all(bool(frame.get("force_shape_equal", False)) for frame in frames),
        "polarisation_updates_equal_all": all(bool(frame.get("polarisation_updates_equal", False)) for frame in frames),
        "last_polarisation_update_step_equal_all": all(
            bool(frame.get("last_polarisation_update_step_equal", False)) for frame in frames
        ),
        "final_frame": dict(frames[-1]),
        "first_divergent_frame": _first_divergent_frame(frames),
    }
    failures = frame_summary_contract_failures(summary, SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT)
    summary["tolerance_contract"] = {
        "name": CUDA_LOCKSTEP_TOLERANCE_CONTRACT_NAME,
        "values": cuda_lockstep_tolerance_contract_dict(),
        "failures": failures,
        "within_contract": len(failures) == 0,
    }
    return summary


def _platform_labels_for_matrix(args: argparse.Namespace) -> list[str | None]:
    labels = _parse_csv_tokens(args.matrix_platforms)
    if labels:
        return [str(label) for label in labels]
    if args.platform is not None:
        return [str(args.platform)]
    return [None]


def _select_reference_platform(platforms: Sequence[str | None]) -> str | None:
    if not platforms:
        raise ValueError("At least one platform label is required.")
    for platform_name in platforms:
        if platform_name is not None and str(platform_name).strip().lower() == "reference":
            return platform_name
    return platforms[0]


def resolve_matrix_execution_mode(
    args: argparse.Namespace,
    *,
    matrix_mode: bool,
) -> str:
    requested = str(getattr(args, "matrix_execution_mode", "auto")).strip().lower()
    if not matrix_mode:
        return "independent"
    if requested in {"independent", "shared_start", "lockstep"}:
        return requested
    if str(args.integrator_kind).strip().lower() == "verlet":
        return "lockstep"
    return "independent"


def _retarget_shell_fix_reference_positions(
    *,
    system: EVBSystem,
    simulation: app.Simulation,
    positions,
) -> None:
    runtime = system._scaas_runtime
    if runtime is None or runtime.shell_fix_force is None:
        return
    force = runtime.shell_fix_force
    for particle_index in range(force.getNumParticles()):
        atom_index, parameters = force.getParticleParameters(particle_index)
        reference = positions[int(atom_index)]
        preserved = [float(value) for value in parameters]
        if len(preserved) != 4:
            raise RuntimeError("Unexpected SCAAS shell-fix particle parameter layout.")
        force.setParticleParameters(
            particle_index,
            atom_index,
            (
                float(reference.x),
                float(reference.y),
                float(reference.z),
                preserved[3],
            ),
        )
    force.updateParametersInContext(simulation.context)


def _synchronize_shared_start_from_state(
    *,
    source_state: openmm.State,
    target_system: EVBSystem,
    target_simulation: app.Simulation,
) -> None:
    positions = source_state.getPositions(asNumpy=False)
    velocities = source_state.getVelocities(asNumpy=False)
    target_simulation.context.setPositions(positions)
    target_simulation.context.setVelocities(velocities)
    _retarget_shell_fix_reference_positions(system=target_system, simulation=target_simulation, positions=positions)
    target_system.attach_scaas(target_simulation, initialize=True)


def _run_shared_start_matrix_platform(
    args: argparse.Namespace,
    *,
    reference_platform_name: str | None,
    candidate_platform_name: str | None,
    backend: str,
) -> tuple[dict[str, dict[str, object]], list[dict[str, object]]]:
    reference_label = "auto" if reference_platform_name is None else str(reference_platform_name)
    candidate_label = "auto" if candidate_platform_name is None else str(candidate_platform_name)
    scenarios: dict[str, dict[str, object]] = {}
    comparisons: list[dict[str, object]] = []
    reference_system, reference_simulation, reference_groups = build_simulation(
        args,
        backend=backend,
        platform_name=reference_platform_name,
    )
    shared_start_state = reference_simulation.context.getState(getPositions=True, getVelocities=True)
    reference_records, reference_summary = _sample_existing_simulation(
        args,
        system=reference_system,
        simulation=reference_simulation,
        scaas_groups=reference_groups,
        backend=backend,
        platform_name=reference_platform_name,
    )
    reference_summary["matrix_execution_mode"] = "shared_start"
    reference_summary["shared_start_role"] = "reference"
    reference_summary["reference_platform"] = reference_label
    scenarios[f"{reference_label}:{backend}"] = {
        "records": reference_records,
        "summary": reference_summary,
    }

    candidate_system, candidate_simulation, candidate_groups = build_simulation(
        args,
        backend=backend,
        platform_name=candidate_platform_name,
    )
    _synchronize_shared_start_from_state(
        source_state=shared_start_state,
        target_system=candidate_system,
        target_simulation=candidate_simulation,
    )
    candidate_records, candidate_summary = _sample_existing_simulation(
        args,
        system=candidate_system,
        simulation=candidate_simulation,
        scaas_groups=candidate_groups,
        backend=backend,
        platform_name=candidate_platform_name,
    )
    candidate_summary["matrix_execution_mode"] = "shared_start"
    candidate_summary["shared_start_role"] = "candidate"
    candidate_summary["reference_platform"] = reference_label
    scenarios[f"{candidate_label}:{backend}"] = {
        "records": candidate_records,
        "summary": candidate_summary,
    }
    comparison = compare_sampled_records(reference_records, candidate_records)
    comparisons.append(
        {
            "backend": backend,
            "reference_platform": reference_label,
            "candidate_platform": candidate_label,
            "matrix_execution_mode": "shared_start",
            "comparison": comparison,
        }
    )
    return scenarios, comparisons


def _run_lockstep_matrix_platform(
    args: argparse.Namespace,
    *,
    reference_platform_name: str | None,
    candidate_platform_name: str | None,
    backend: str,
) -> tuple[dict[str, dict[str, object]], list[dict[str, object]]]:
    reference_label = "auto" if reference_platform_name is None else str(reference_platform_name)
    candidate_label = "auto" if candidate_platform_name is None else str(candidate_platform_name)
    scenarios: dict[str, dict[str, object]] = {}
    comparisons: list[dict[str, object]] = []
    reference_system, reference_simulation, reference_groups = build_simulation(
        args,
        backend=backend,
        platform_name=reference_platform_name,
    )
    lambda_sequence = tuple(
        float(reference_system._context_lambda_snapshot(reference_simulation.context)[state_name])
        for state_name in reference_system.state_names
    )
    shared_start_state = reference_simulation.context.getState(getPositions=True, getVelocities=True)
    candidate_system, candidate_simulation, candidate_groups = build_simulation(
        args,
        backend=backend,
        platform_name=candidate_platform_name,
    )
    _synchronize_shared_start_from_state(
        source_state=shared_start_state,
        target_system=candidate_system,
        target_simulation=candidate_simulation,
    )

    if args.warmup_steps > 0:
        reference_simulation.step(int(args.warmup_steps))
        candidate_simulation.step(int(args.warmup_steps))

    reference_records: list[Dict[str, object]] = []
    candidate_records: list[Dict[str, object]] = []
    frame_differences: list[dict[str, object]] = []
    remaining = int(args.steps)
    progressed = 0
    while remaining > 0:
        advance = min(int(args.sample_interval), remaining)
        reference_simulation.step(advance)
        candidate_simulation.step(advance)
        remaining -= advance
        progressed += advance
        reference_records.append(
            _sample_current_row(
                system=reference_system,
                simulation=reference_simulation,
                scaas_groups=reference_groups,
                runtime=reference_system._scaas_runtime,
                step=progressed,
            )
        )
        candidate_records.append(
            _sample_current_row(
                system=candidate_system,
                simulation=candidate_simulation,
                scaas_groups=candidate_groups,
                runtime=candidate_system._scaas_runtime,
                step=progressed,
            )
        )
        reference_frame = _sample_live_frame(reference_system, reference_simulation, lambda_sequence=lambda_sequence)
        candidate_frame = _sample_live_frame(candidate_system, candidate_simulation, lambda_sequence=lambda_sequence)
        frame_differences.append(_frame_difference(reference_frame, candidate_frame))

    reference_summary = _build_sampling_summary(
        args,
        system=reference_system,
        simulation=reference_simulation,
        records=reference_records,
        scaas_groups=reference_groups,
        backend=backend,
        platform_name=reference_platform_name,
    )
    reference_summary["matrix_execution_mode"] = "lockstep"
    reference_summary["shared_start_role"] = "reference"
    reference_summary["reference_platform"] = reference_label
    scenarios[f"{reference_label}:{backend}"] = {
        "records": reference_records,
        "summary": reference_summary,
    }

    candidate_summary = _build_sampling_summary(
        args,
        system=candidate_system,
        simulation=candidate_simulation,
        records=candidate_records,
        scaas_groups=candidate_groups,
        backend=backend,
        platform_name=candidate_platform_name,
    )
    candidate_summary["matrix_execution_mode"] = "lockstep"
    candidate_summary["shared_start_role"] = "candidate"
    candidate_summary["reference_platform"] = reference_label
    scenarios[f"{candidate_label}:{backend}"] = {
        "records": candidate_records,
        "summary": candidate_summary,
    }

    comparisons.append(
        {
            "backend": backend,
            "reference_platform": reference_label,
            "candidate_platform": candidate_label,
            "matrix_execution_mode": "lockstep",
            "comparison": summarize_lockstep_frame_differences(frame_differences),
        }
    )
    return scenarios, comparisons


def main() -> None:
    args = parse_args()
    if args.steps <= 0:
        raise ValueError("--steps must be > 0.")
    if args.sample_interval <= 0:
        raise ValueError("--sample-interval must be > 0.")
    platforms = _platform_labels_for_matrix(args)
    backend = str(args.backend)
    matrix_mode = len(platforms) > 1 or args.matrix_platforms is not None
    matrix_execution_mode = resolve_matrix_execution_mode(args, matrix_mode=matrix_mode)

    if matrix_mode:
        scenarios: dict[str, dict[str, object]] = {}
        comparisons: list[dict[str, object]] = []
        reference_platform = _select_reference_platform(platforms)
        reference_label = "auto" if reference_platform is None else str(reference_platform)
        if len(platforms) == 1:
            records, summary = _run_sampling_scenario(args, backend=backend, platform_name=reference_platform)
            summary["matrix_execution_mode"] = str(matrix_execution_mode)
            summary["reference_platform"] = reference_label
            scenarios[f"{reference_label}:{backend}"] = {"records": records, "summary": summary}
        else:
            if matrix_execution_mode == "independent":
                platform_records: dict[str, Sequence[Mapping[str, object]]] = {}
                for platform_name in platforms:
                    label = "auto" if platform_name is None else str(platform_name)
                    records, summary = _run_sampling_scenario(args, backend=backend, platform_name=platform_name)
                    summary["matrix_execution_mode"] = "independent"
                    summary["reference_platform"] = reference_label
                    scenarios[f"{label}:{backend}"] = {
                        "records": records,
                        "summary": summary,
                    }
                    platform_records[label] = records
                for platform_name in platforms:
                    label = "auto" if platform_name is None else str(platform_name)
                    if label == reference_label:
                        continue
                    comparison = compare_sampled_records(platform_records[reference_label], platform_records[label])
                    comparison_record = {
                        "backend": backend,
                        "reference_platform": reference_label,
                        "candidate_platform": label,
                        "matrix_execution_mode": "independent",
                        "comparison": comparison,
                    }
                    comparisons.append(comparison_record)
                    print(
                        f"{reference_label} vs {label} | "
                        f"mode=independent "
                        f"sampled_within_contract={comparison['tolerance_contract']['sampled_metrics']['within_contract']} "
                        f"diagnostics_within_contract={comparison['tolerance_contract']['diagnostics']['within_contract']}"
                    )
            else:
                for platform_name in platforms:
                    label = "auto" if platform_name is None else str(platform_name)
                    if label == reference_label:
                        continue
                    if matrix_execution_mode == "lockstep":
                        platform_scenarios, platform_comparisons = _run_lockstep_matrix_platform(
                            args,
                            reference_platform_name=reference_platform,
                            candidate_platform_name=platform_name,
                            backend=backend,
                        )
                        scenarios.update(platform_scenarios)
                        comparisons.extend(platform_comparisons)
                        for comparison_record in platform_comparisons:
                            comparison = comparison_record["comparison"]
                            print(
                                f"{comparison_record['reference_platform']} vs {comparison_record['candidate_platform']} | "
                                f"mode=lockstep "
                                f"within_contract={comparison['tolerance_contract']['within_contract']}"
                            )
                    else:
                        platform_scenarios, platform_comparisons = _run_shared_start_matrix_platform(
                            args,
                            reference_platform_name=reference_platform,
                            candidate_platform_name=platform_name,
                            backend=backend,
                        )
                        scenarios.update(platform_scenarios)
                        comparisons.extend(platform_comparisons)
                        for comparison_record in platform_comparisons:
                            comparison = comparison_record["comparison"]
                            print(
                                f"{comparison_record['reference_platform']} vs {comparison_record['candidate_platform']} | "
                                f"mode=shared_start "
                                f"sampled_within_contract={comparison['tolerance_contract']['sampled_metrics']['within_contract']} "
                                f"diagnostics_within_contract={comparison['tolerance_contract']['diagnostics']['within_contract']}"
                            )

        summary = {
            "mode": "parity_matrix",
            "config": {
                "backend": backend,
                "reference_platform": reference_label,
                "platforms": ["auto" if value is None else str(value) for value in platforms],
                "matrix_execution_mode": str(matrix_execution_mode),
                "integrator_kind": str(args.integrator_kind),
                "random_seed": int(args.random_seed),
                "radius_angstrom": float(args.radius_angstrom),
                "temperature_k": float(args.temperature_k),
                "friction_ps": float(args.friction_ps),
                "timestep_fs": float(args.timestep_fs),
                "warmup_steps": int(args.warmup_steps),
                "steps": int(args.steps),
                "sample_interval": int(args.sample_interval),
                "precision": args.precision,
                "auto_build_forces": args.auto_build_forces == "on",
                "polarisation": args.polarisation == "on",
                "charge_correction": args.charge_correction == "on",
                "pol_update_steps": int(args.pol_update_steps),
            },
            "tolerance_contract": {
                "sampled_metrics": {
                    "name": SAMPLED_METRIC_PARITY_CONTRACT_NAME,
                    "values": sampled_metric_parity_contract_dict(),
                },
                "diagnostics": {
                    "name": DIAGNOSTICS_PARITY_CONTRACT_NAME,
                    "values": diagnostics_parity_contract_dict(),
                },
            },
            "scenarios": scenarios,
            "comparisons": comparisons,
        }
    else:
        records, summary = _run_sampling_scenario(args, backend=str(args.backend), platform_name=args.platform)

        if args.output_csv is not None:
            output_csv = Path(args.output_csv)
            write_records_csv(output_csv, records)
            print(f"Wrote sampled SCAAS metrics to {output_csv}")

        if args.reference_csv is not None:
            comparison = compare_with_reference(records, Path(args.reference_csv))
            summary["reference_comparison"] = comparison
            columns = comparison.get("columns", {})
            if isinstance(columns, Mapping) and columns:
                ranked = sorted(
                    ((name, stats.get("rmse", float("nan"))) for name, stats in columns.items()),
                    key=lambda item: float(item[1]),
                )
                print("\nReference comparison (RMSE):")
                for name, rmse in ranked[:20]:
                    print(f"  {name}: {rmse:.6g}")
            else:
                warning = comparison.get("warning")
                if warning:
                    print(f"\nReference comparison warning: {warning}")

    if args.summary_json is not None:
        summary_path = Path(args.summary_json)
        summary_path.parent.mkdir(parents=True, exist_ok=True)
        summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        print(f"Wrote summary JSON to {summary_path}")


if __name__ == "__main__":
    main()
