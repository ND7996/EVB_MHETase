#!/usr/bin/env python3
"""Profile SCAAS per-step update-path bottlenecks for the cpp backend."""

from __future__ import annotations

import argparse
import json
import statistics
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Dict, Mapping, Sequence

import openmm
from openmm import app, unit

from evbopenmm import EVBSystem


@dataclass(frozen=True)
class RepeatProfile:
    backend: str
    wall_seconds: float
    report_calls: int
    compute_ns: int
    set_bond_parameters_ns: int
    globals_upload_ns: int
    posq_download_ns: int
    posq_unpack_ns: int
    param_pack_ns: int
    update_parameters_in_context_ns: int
    total_report_ns: int
    residual_report_ns: int
    reporter_share_of_wall: float


@dataclass(frozen=True)
class ScenarioProfile:
    backend: str
    repeats: int
    warmup_steps: int
    benchmark_steps: int
    mean_wall_seconds: float
    mean_report_calls: float
    mean_compute_ns: float
    mean_set_bond_parameters_ns: float
    mean_globals_upload_ns: float
    mean_posq_download_ns: float
    mean_posq_unpack_ns: float
    mean_param_pack_ns: float
    mean_update_parameters_in_context_ns: float
    mean_total_report_ns: float
    mean_reporter_share_of_wall: float
    mean_compute_fraction_of_report: float
    mean_set_bond_fraction_of_report: float
    mean_globals_upload_fraction_of_report: float
    mean_posq_download_fraction_of_report: float
    mean_posq_unpack_fraction_of_report: float
    mean_param_pack_fraction_of_report: float
    mean_update_context_fraction_of_report: float
    mean_residual_fraction_of_report: float


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--state-a", required=True, help="Path to first EVB state PDB.")
    parser.add_argument("--state-b", required=True, help="Path to second EVB state PDB.")
    parser.add_argument(
        "--state-a-name",
        default="state_a",
        help="Logical name assigned to --state-a (used in --atom-mapping references).",
    )
    parser.add_argument(
        "--state-b-name",
        default="state_b",
        help="Logical name assigned to --state-b (used in --atom-mapping references).",
    )
    parser.add_argument("--radius-angstrom", type=float, required=True, help="SCAAS solvent radius (A).")
    parser.add_argument(
        "--prepare-scaas-sphere",
        choices=("on", "off"),
        default="on",
        help="Run solvate_scaas_sphere_states(...) before enabling SCAAS.",
    )
    parser.add_argument(
        "--sphere-reference-state",
        default=None,
        help="Reference state name used for sphere solvation (defaults to --state-a-name).",
    )
    parser.add_argument(
        "--sphere-buffer-angstrom",
        type=float,
        default=2.0,
        help="Sphere buffer (A) used when --prepare-scaas-sphere=on.",
    )
    parser.add_argument("--center", type=float, nargs=3, default=None, metavar=("X", "Y", "Z"), help="SCAAS center (nm).")
    parser.add_argument("--temperature-k", type=float, default=300.0)
    parser.add_argument("--friction-ps", type=float, default=5.0)
    parser.add_argument("--timestep-fs", type=float, default=1.0)
    parser.add_argument("--warmup-steps", type=int, default=500)
    parser.add_argument("--steps", type=int, default=2000)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--pol-update-steps", type=int, default=100)
    parser.add_argument(
        "--backend",
        choices=("cpp",),
        default="cpp",
        help="Backend used for profiling. The tooling surface is cpp-only.",
    )
    parser.add_argument("--platform", default=None, help="OpenMM platform (CPU/OpenCL/CUDA/Reference).")
    parser.add_argument("--precision", default=None, help="OpenMM Precision property for CUDA/OpenCL.")
    parser.add_argument(
        "--auto-build-forces",
        choices=("on", "off"),
        default="on",
        help="Build EVB bonded/nonbonded forces before profiling.",
    )
    parser.add_argument("--output-json", default=None, help="Optional JSON output path.")
    parser.add_argument(
        "--atom-mapping",
        action="append",
        default=[],
        metavar="LEFT=RIGHT",
        help=(
            "Optional EVB atom mapping entry. Format: "
            "state:chain:resid:atom=state:chain:resid:atom. Can be repeated."
        ),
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
    return parser.parse_args()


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
                raise ValueError(
                    f"Invalid atom reference '{text}'. Expected state:chain:resid:atom."
                )
            return (pieces[0], pieces[1], int(pieces[2]), pieces[3])

        left = _parse_ref(left_raw)
        right = _parse_ref(right_raw)
        parsed[left] = right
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


def resolve_platform(name: str | None, precision: str | None) -> tuple[openmm.Platform | None, Mapping[str, str] | None]:
    if name is None:
        return None, None
    platform = openmm.Platform.getPlatformByName(str(name))
    properties: Dict[str, str] = {}
    if precision is not None and str(name).upper() in {"CUDA", "OPENCL"}:
        properties["Precision"] = str(precision)
    return platform, properties or None


def select_state_indicator_lambdas(n_states: int) -> Sequence[float] | float:
    if n_states < 2:
        raise ValueError("Profiling requires at least two EVB states.")
    values = [0.0 for _ in range(n_states - 1)]
    values[0] = 1.0
    if len(values) == 1:
        return values[0]
    return values


def build_simulation(
    *,
    state_a: str,
    state_b: str,
    state_a_name: str,
    state_b_name: str,
    auto_build_forces: bool,
    backend: str,
    atom_mapping: Mapping[tuple[str, str, int, str], tuple[str, str, int, str]] | None,
    ligand_charges: Mapping[str, float] | None,
    ligand_sdf_files: Mapping[str, Path] | None,
    radius_angstrom: float,
    center_nm: Sequence[float] | None,
    prepare_scaas_sphere: bool,
    sphere_reference_state: str | None,
    sphere_buffer_angstrom: float,
    temperature_k: float,
    friction_ps: float,
    timestep_fs: float,
    pol_update_steps: int,
    platform: openmm.Platform | None,
    platform_properties: Mapping[str, str] | None,
) -> tuple[EVBSystem, app.Simulation]:
    state_map = {
        str(state_a_name): str(state_a),
        str(state_b_name): str(state_b),
    }
    system = EVBSystem(
        state_map,
        auto_build_forces=auto_build_forces,
        atom_mapping=atom_mapping,
        ligand_charges=ligand_charges,
        ligand_sdf_files=ligand_sdf_files,
    )
    resolved_center_nm = None if center_nm is None else tuple(float(x) for x in center_nm)
    if prepare_scaas_sphere:
        reference_state = str(sphere_reference_state or state_a_name)
        solvation = system.solvate_scaas_sphere_states(
            solvent_radius_angstrom=float(radius_angstrom),
            reference_state=reference_state,
            sphere_buffer_angstrom=float(sphere_buffer_angstrom),
            neutralize=False,
            ionic_strength=None,
        )
        if resolved_center_nm is None:
            resolved_center_nm = tuple(float(x) for x in solvation["sphere_center_nm"])

    kwargs: Dict[str, object] = {
        "solvent_radius_angstrom": float(radius_angstrom),
        "polarisation": True,
        "charge_correction": True,
        "pol_update_steps": int(pol_update_steps),
        "backend": str(backend),
    }
    if resolved_center_nm is not None:
        kwargs["center"] = resolved_center_nm
    system.enable_scaas(**kwargs)

    if system._evb_system_source_state is None or system._evb_system_scaffold is None:
        raise RuntimeError("EVB scaffold not initialized.")
    topology = system._modellers[system._evb_system_source_state].topology
    integrator = openmm.LangevinMiddleIntegrator(
        float(temperature_k) * unit.kelvin,
        float(friction_ps) / unit.picosecond,
        float(timestep_fs) * unit.femtoseconds,
    )
    if platform is None:
        simulation = app.Simulation(topology, system._evb_system_scaffold, integrator)
    else:
        simulation = app.Simulation(topology, system._evb_system_scaffold, integrator, platform, dict(platform_properties or {}))

    simulation.context.setPositions(system.evb_initial_positions)
    lambdas = select_state_indicator_lambdas(len(system.state_names))
    system.set_state_lambdas(simulation, lambdas)
    system.attach_scaas(simulation, initialize=True)
    simulation.context.setVelocitiesToTemperature(float(temperature_k) * unit.kelvin)
    return system, simulation


def _profiling_payload(system: EVBSystem, simulation: app.Simulation) -> Dict[str, float]:
    diagnostics = dict(system.get_scaas_diagnostics(simulation))
    profile = diagnostics.get("profiling")
    if not isinstance(profile, Mapping):
        return {
            "report_calls": 0.0,
            "compute_ns_total": 0.0,
            "set_bond_parameters_ns_total": 0.0,
            "globals_upload_ns_total": 0.0,
            "posq_download_ns_total": 0.0,
            "posq_unpack_ns_total": 0.0,
            "param_pack_ns_total": 0.0,
            "update_parameters_in_context_ns_total": 0.0,
            "total_report_ns": 0.0,
        }
    return {
        "report_calls": float(profile.get("report_calls", 0.0)),
        "compute_ns_total": float(profile.get("compute_ns_total", 0.0)),
        "set_bond_parameters_ns_total": float(profile.get("set_bond_parameters_ns_total", 0.0)),
        "globals_upload_ns_total": float(profile.get("globals_upload_ns_total", 0.0)),
        "posq_download_ns_total": float(profile.get("posq_download_ns_total", 0.0)),
        "posq_unpack_ns_total": float(profile.get("posq_unpack_ns_total", 0.0)),
        "param_pack_ns_total": float(profile.get("param_pack_ns_total", 0.0)),
        "update_parameters_in_context_ns_total": float(profile.get("update_parameters_in_context_ns_total", 0.0)),
        "total_report_ns": float(profile.get("total_report_ns", 0.0)),
    }


def _delta(after: Mapping[str, float], before: Mapping[str, float], key: str) -> float:
    return float(after.get(key, 0.0)) - float(before.get(key, 0.0))


def run_repeat(
    *,
    backend: str,
    warmup_steps: int,
    steps: int,
    state_a: str,
    state_b: str,
    state_a_name: str,
    state_b_name: str,
    auto_build_forces: bool,
    atom_mapping: Mapping[tuple[str, str, int, str], tuple[str, str, int, str]] | None,
    ligand_charges: Mapping[str, float] | None,
    ligand_sdf_files: Mapping[str, Path] | None,
    radius_angstrom: float,
    center_nm: Sequence[float] | None,
    prepare_scaas_sphere: bool,
    sphere_reference_state: str | None,
    sphere_buffer_angstrom: float,
    temperature_k: float,
    friction_ps: float,
    timestep_fs: float,
    pol_update_steps: int,
    platform: openmm.Platform | None,
    platform_properties: Mapping[str, str] | None,
) -> RepeatProfile:
    system, simulation = build_simulation(
        state_a=state_a,
        state_b=state_b,
        state_a_name=state_a_name,
        state_b_name=state_b_name,
        auto_build_forces=auto_build_forces,
        backend=backend,
        atom_mapping=atom_mapping,
        ligand_charges=ligand_charges,
        ligand_sdf_files=ligand_sdf_files,
        radius_angstrom=radius_angstrom,
        center_nm=center_nm,
        prepare_scaas_sphere=prepare_scaas_sphere,
        sphere_reference_state=sphere_reference_state,
        sphere_buffer_angstrom=sphere_buffer_angstrom,
        temperature_k=temperature_k,
        friction_ps=friction_ps,
        timestep_fs=timestep_fs,
        pol_update_steps=pol_update_steps,
        platform=platform,
        platform_properties=platform_properties,
    )

    if warmup_steps > 0:
        simulation.step(int(warmup_steps))
    before = _profiling_payload(system, simulation)

    t0 = time.perf_counter()
    simulation.step(int(steps))
    wall_seconds = time.perf_counter() - t0
    after = _profiling_payload(system, simulation)

    report_calls = int(round(_delta(after, before, "report_calls")))
    compute_ns = int(round(_delta(after, before, "compute_ns_total")))
    set_ns = int(round(_delta(after, before, "set_bond_parameters_ns_total")))
    globals_upload_ns = int(round(_delta(after, before, "globals_upload_ns_total")))
    posq_download_ns = int(round(_delta(after, before, "posq_download_ns_total")))
    posq_unpack_ns = int(round(_delta(after, before, "posq_unpack_ns_total")))
    param_pack_ns = int(round(_delta(after, before, "param_pack_ns_total")))
    update_ns = int(round(_delta(after, before, "update_parameters_in_context_ns_total")))
    total_report_ns = int(round(_delta(after, before, "total_report_ns")))
    residual_ns = int(
        total_report_ns
        - compute_ns
        - set_ns
        - globals_upload_ns
        - posq_download_ns
        - posq_unpack_ns
        - param_pack_ns
        - update_ns
    )
    share = float(total_report_ns) / (wall_seconds * 1.0e9) if wall_seconds > 0.0 else 0.0

    return RepeatProfile(
        backend=str(backend),
        wall_seconds=float(wall_seconds),
        report_calls=report_calls,
        compute_ns=compute_ns,
        set_bond_parameters_ns=set_ns,
        globals_upload_ns=globals_upload_ns,
        posq_download_ns=posq_download_ns,
        posq_unpack_ns=posq_unpack_ns,
        param_pack_ns=param_pack_ns,
        update_parameters_in_context_ns=update_ns,
        total_report_ns=total_report_ns,
        residual_report_ns=residual_ns,
        reporter_share_of_wall=share,
    )


def summarize(backend: str, repeats: Sequence[RepeatProfile], warmup_steps: int, steps: int) -> ScenarioProfile:
    if not repeats:
        raise ValueError("No repeats available.")
    wall = [row.wall_seconds for row in repeats]
    calls = [float(row.report_calls) for row in repeats]
    comp = [float(row.compute_ns) for row in repeats]
    setp = [float(row.set_bond_parameters_ns) for row in repeats]
    glup = [float(row.globals_upload_ns) for row in repeats]
    pdl = [float(row.posq_download_ns) for row in repeats]
    punpack = [float(row.posq_unpack_ns) for row in repeats]
    ppack = [float(row.param_pack_ns) for row in repeats]
    upd = [float(row.update_parameters_in_context_ns) for row in repeats]
    total = [float(row.total_report_ns) for row in repeats]
    share = [float(row.reporter_share_of_wall) for row in repeats]

    frac_comp: list[float] = []
    frac_set: list[float] = []
    frac_glup: list[float] = []
    frac_pdl: list[float] = []
    frac_punpack: list[float] = []
    frac_ppack: list[float] = []
    frac_upd: list[float] = []
    frac_res: list[float] = []
    for row in repeats:
        denom = float(row.total_report_ns) if row.total_report_ns > 0 else 1.0
        frac_comp.append(float(row.compute_ns) / denom if row.total_report_ns > 0 else 0.0)
        frac_set.append(float(row.set_bond_parameters_ns) / denom if row.total_report_ns > 0 else 0.0)
        frac_glup.append(float(row.globals_upload_ns) / denom if row.total_report_ns > 0 else 0.0)
        frac_pdl.append(float(row.posq_download_ns) / denom if row.total_report_ns > 0 else 0.0)
        frac_punpack.append(float(row.posq_unpack_ns) / denom if row.total_report_ns > 0 else 0.0)
        frac_ppack.append(float(row.param_pack_ns) / denom if row.total_report_ns > 0 else 0.0)
        frac_upd.append(float(row.update_parameters_in_context_ns) / denom if row.total_report_ns > 0 else 0.0)
        frac_res.append(float(row.residual_report_ns) / denom if row.total_report_ns > 0 else 0.0)

    return ScenarioProfile(
        backend=str(backend),
        repeats=len(repeats),
        warmup_steps=int(warmup_steps),
        benchmark_steps=int(steps),
        mean_wall_seconds=statistics.mean(wall),
        mean_report_calls=statistics.mean(calls),
        mean_compute_ns=statistics.mean(comp),
        mean_set_bond_parameters_ns=statistics.mean(setp),
        mean_globals_upload_ns=statistics.mean(glup),
        mean_posq_download_ns=statistics.mean(pdl),
        mean_posq_unpack_ns=statistics.mean(punpack),
        mean_param_pack_ns=statistics.mean(ppack),
        mean_update_parameters_in_context_ns=statistics.mean(upd),
        mean_total_report_ns=statistics.mean(total),
        mean_reporter_share_of_wall=statistics.mean(share),
        mean_compute_fraction_of_report=statistics.mean(frac_comp),
        mean_set_bond_fraction_of_report=statistics.mean(frac_set),
        mean_globals_upload_fraction_of_report=statistics.mean(frac_glup),
        mean_posq_download_fraction_of_report=statistics.mean(frac_pdl),
        mean_posq_unpack_fraction_of_report=statistics.mean(frac_punpack),
        mean_param_pack_fraction_of_report=statistics.mean(frac_ppack),
        mean_update_context_fraction_of_report=statistics.mean(frac_upd),
        mean_residual_fraction_of_report=statistics.mean(frac_res),
    )


def print_summary(summary: ScenarioProfile) -> None:
    print(f"\n[{summary.backend}]")
    print(f"wall: {summary.mean_wall_seconds:.6f} s | report_calls: {summary.mean_report_calls:.1f}")
    print(
        "reporter share of wall: "
        f"{100.0 * summary.mean_reporter_share_of_wall:.2f}% "
        f"(total_report_ns={summary.mean_total_report_ns:.1f})"
    )
    print(
        "within reporter: "
        f"compute={100.0 * summary.mean_compute_fraction_of_report:.1f}% | "
        f"setBond={100.0 * summary.mean_set_bond_fraction_of_report:.1f}% | "
        f"globals={100.0 * summary.mean_globals_upload_fraction_of_report:.1f}% | "
        f"posqDL={100.0 * summary.mean_posq_download_fraction_of_report:.1f}% | "
        f"posqUnpack={100.0 * summary.mean_posq_unpack_fraction_of_report:.1f}% | "
        f"paramPack={100.0 * summary.mean_param_pack_fraction_of_report:.1f}% | "
        f"updateContext={100.0 * summary.mean_update_context_fraction_of_report:.1f}% | "
        f"residual={100.0 * summary.mean_residual_fraction_of_report:.1f}%"
    )


def main() -> None:
    args = parse_args()
    platform, platform_properties = resolve_platform(args.platform, args.precision)
    auto_build_forces = args.auto_build_forces == "on"
    atom_mapping = parse_atom_mapping(args.atom_mapping)
    ligand_charges = parse_ligand_charges(args.ligand_charge)
    ligand_sdf_files = parse_ligand_sdf(args.ligand_sdf)
    backends = (str(args.backend),)

    all_summaries: list[ScenarioProfile] = []
    all_rows: dict[str, list[RepeatProfile]] = {}

    for backend in backends:
        rows: list[RepeatProfile] = []
        print(f"\nRunning backend={backend}")
        for rep in range(int(args.repeats)):
            row = run_repeat(
                backend=backend,
                warmup_steps=int(args.warmup_steps),
                steps=int(args.steps),
                state_a=str(args.state_a),
                state_b=str(args.state_b),
                state_a_name=str(args.state_a_name),
                state_b_name=str(args.state_b_name),
                auto_build_forces=bool(auto_build_forces),
                atom_mapping=atom_mapping,
                ligand_charges=ligand_charges,
                ligand_sdf_files=ligand_sdf_files,
                radius_angstrom=float(args.radius_angstrom),
                center_nm=args.center,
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
            rows.append(row)
            print(
                f"  repeat {rep + 1}/{args.repeats}: wall={row.wall_seconds:.6f}s "
                f"report_calls={row.report_calls} reporter_share={100.0 * row.reporter_share_of_wall:.2f}%"
            )
        summary = summarize(backend=backend, repeats=rows, warmup_steps=int(args.warmup_steps), steps=int(args.steps))
        print_summary(summary)
        all_summaries.append(summary)
        all_rows[backend] = rows

    if args.output_json is not None:
        payload = {
            "config": {
                "state_a": str(args.state_a),
                "state_b": str(args.state_b),
                "state_a_name": str(args.state_a_name),
                "state_b_name": str(args.state_b_name),
                "radius_angstrom": float(args.radius_angstrom),
                "prepare_scaas_sphere": bool(args.prepare_scaas_sphere == "on"),
                "sphere_reference_state": str(args.sphere_reference_state)
                if args.sphere_reference_state is not None
                else None,
                "sphere_buffer_angstrom": float(args.sphere_buffer_angstrom),
                "center_nm": None if args.center is None else [float(x) for x in args.center],
                "temperature_k": float(args.temperature_k),
                "friction_ps": float(args.friction_ps),
                "timestep_fs": float(args.timestep_fs),
                "warmup_steps": int(args.warmup_steps),
                "steps": int(args.steps),
                "repeats": int(args.repeats),
                "pol_update_steps": int(args.pol_update_steps),
                "backend": str(args.backend),
                "platform": args.platform,
                "precision": args.precision,
                "auto_build_forces": bool(auto_build_forces),
                "atom_mapping_count": 0 if atom_mapping is None else len(atom_mapping),
                "ligand_charges": None if ligand_charges is None else {k: float(v) for k, v in ligand_charges.items()},
                "ligand_sdf_files": None
                if ligand_sdf_files is None
                else {k: str(v) for k, v in ligand_sdf_files.items()},
            },
            "summary": [asdict(item) for item in all_summaries],
            "repeats": {key: [asdict(item) for item in rows] for key, rows in all_rows.items()},
        }
        output_path = Path(args.output_json)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        print(f"\nWrote profiling summary to {output_path}")


if __name__ == "__main__":
    main()
