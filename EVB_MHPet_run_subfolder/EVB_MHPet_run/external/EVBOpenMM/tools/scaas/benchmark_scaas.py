#!/usr/bin/env python3
"""Benchmark EVB baseline vs SCAAS-enabled throughput."""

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
class ScenarioResult:
    label: str
    repeats: int
    warmup_steps: int
    benchmark_steps: int
    mean_seconds: float
    stdev_seconds: float
    mean_steps_per_second: float
    stdev_steps_per_second: float
    mean_ns_per_day: float
    stdev_ns_per_day: float


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--state-a", required=True, help="Path to first EVB state PDB.")
    parser.add_argument("--state-b", required=True, help="Path to second EVB state PDB.")
    parser.add_argument("--radius-angstrom", type=float, required=True, help="SCAAS solvent radius (A).")
    parser.add_argument("--center", type=float, nargs=3, default=None, metavar=("X", "Y", "Z"), help="SCAAS center (nm).")
    parser.add_argument("--temperature-k", type=float, default=300.0)
    parser.add_argument("--friction-ps", type=float, default=5.0)
    parser.add_argument("--timestep-fs", type=float, default=1.0)
    parser.add_argument("--warmup-steps", type=int, default=1000)
    parser.add_argument("--steps", type=int, default=10000)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--platform", default=None, help="OpenMM platform (CPU/OpenCL/CUDA/Reference).")
    parser.add_argument("--precision", default=None, help="OpenMM Precision property for CUDA/OpenCL.")
    parser.add_argument(
        "--auto-build-forces",
        choices=("on", "off"),
        default="on",
        help="Build EVB bonded/nonbonded forces before benchmarking.",
    )
    parser.add_argument("--output-json", default=None, help="Optional JSON output path.")
    return parser.parse_args()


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
        raise ValueError("EVB benchmark requires at least two states.")
    values = [0.0 for _ in range(n_states - 1)]
    values[0] = 1.0
    if len(values) == 1:
        return values[0]
    return values


def build_simulation(
    *,
    state_a: str,
    state_b: str,
    auto_build_forces: bool,
    with_scaas: bool,
    polarisation: bool,
    radius_angstrom: float,
    center_nm: Sequence[float] | None,
    temperature_k: float,
    friction_ps: float,
    timestep_fs: float,
    platform: openmm.Platform | None,
    platform_properties: Mapping[str, str] | None,
) -> tuple[EVBSystem, app.Simulation]:
    system = EVBSystem(
        {"state_a": state_a, "state_b": state_b},
        auto_build_forces=auto_build_forces,
    )

    if with_scaas:
        kwargs: Dict[str, object] = {
            "solvent_radius_angstrom": float(radius_angstrom),
            "polarisation": bool(polarisation),
        }
        if center_nm is not None:
            kwargs["center"] = tuple(float(x) for x in center_nm)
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
    if with_scaas:
        system.attach_scaas(simulation, initialize=True)
    simulation.context.setVelocitiesToTemperature(float(temperature_k) * unit.kelvin)
    return system, simulation


def summarize_scenario(label: str, times_seconds: Sequence[float], steps: int, timestep_fs: float, warmup_steps: int) -> ScenarioResult:
    if not times_seconds:
        raise ValueError("No timings were collected.")

    steps_per_second = [float(steps) / elapsed for elapsed in times_seconds]
    ns_per_day = [
        (float(steps) * float(timestep_fs) / 1.0e6) * (86400.0 / elapsed)
        for elapsed in times_seconds
    ]

    if len(times_seconds) == 1:
        stdev_time = 0.0
        stdev_sps = 0.0
        stdev_nspd = 0.0
    else:
        stdev_time = statistics.stdev(times_seconds)
        stdev_sps = statistics.stdev(steps_per_second)
        stdev_nspd = statistics.stdev(ns_per_day)

    return ScenarioResult(
        label=label,
        repeats=len(times_seconds),
        warmup_steps=int(warmup_steps),
        benchmark_steps=int(steps),
        mean_seconds=statistics.mean(times_seconds),
        stdev_seconds=stdev_time,
        mean_steps_per_second=statistics.mean(steps_per_second),
        stdev_steps_per_second=stdev_sps,
        mean_ns_per_day=statistics.mean(ns_per_day),
        stdev_ns_per_day=stdev_nspd,
    )


def run_scenario(
    *,
    label: str,
    repeats: int,
    warmup_steps: int,
    steps: int,
    timestep_fs: float,
    state_a: str,
    state_b: str,
    auto_build_forces: bool,
    with_scaas: bool,
    polarisation: bool,
    radius_angstrom: float,
    center_nm: Sequence[float] | None,
    temperature_k: float,
    friction_ps: float,
    platform: openmm.Platform | None,
    platform_properties: Mapping[str, str] | None,
) -> ScenarioResult:
    times_seconds: list[float] = []

    for rep in range(int(repeats)):
        _, simulation = build_simulation(
            state_a=state_a,
            state_b=state_b,
            auto_build_forces=auto_build_forces,
            with_scaas=with_scaas,
            polarisation=polarisation,
            radius_angstrom=radius_angstrom,
            center_nm=center_nm,
            temperature_k=temperature_k,
            friction_ps=friction_ps,
            timestep_fs=timestep_fs,
            platform=platform,
            platform_properties=platform_properties,
        )

        if warmup_steps > 0:
            simulation.step(int(warmup_steps))

        t0 = time.perf_counter()
        simulation.step(int(steps))
        elapsed = time.perf_counter() - t0
        times_seconds.append(elapsed)
        print(f"[{label}] repeat {rep + 1}/{repeats}: {elapsed:.6f} s")

    return summarize_scenario(
        label=label,
        times_seconds=times_seconds,
        steps=steps,
        timestep_fs=timestep_fs,
        warmup_steps=warmup_steps,
    )


def print_table(results: Sequence[ScenarioResult]) -> None:
    headers = ("scenario", "mean_s", "steps/s", "ns/day")
    print("\n" + " | ".join(headers))
    print("-|-|-|-")
    for result in results:
        print(
            f"{result.label} | "
            f"{result.mean_seconds:.6f} +/- {result.stdev_seconds:.6f} | "
            f"{result.mean_steps_per_second:.1f} +/- {result.stdev_steps_per_second:.1f} | "
            f"{result.mean_ns_per_day:.3f} +/- {result.stdev_ns_per_day:.3f}"
        )


def main() -> None:
    args = parse_args()
    platform, platform_properties = resolve_platform(args.platform, args.precision)
    auto_build_forces = args.auto_build_forces == "on"

    scenarios = (
        ("baseline", False, False),
        ("scaas_radial", True, False),
        ("scaas_full", True, True),
    )

    results: list[ScenarioResult] = []
    for label, with_scaas, polarisation in scenarios:
        result = run_scenario(
            label=label,
            repeats=int(args.repeats),
            warmup_steps=int(args.warmup_steps),
            steps=int(args.steps),
            timestep_fs=float(args.timestep_fs),
            state_a=str(args.state_a),
            state_b=str(args.state_b),
            auto_build_forces=auto_build_forces,
            with_scaas=with_scaas,
            polarisation=polarisation,
            radius_angstrom=float(args.radius_angstrom),
            center_nm=args.center,
            temperature_k=float(args.temperature_k),
            friction_ps=float(args.friction_ps),
            platform=platform,
            platform_properties=platform_properties,
        )
        results.append(result)

    print_table(results)

    if args.output_json is not None:
        payload = {
            "config": {
                "state_a": str(args.state_a),
                "state_b": str(args.state_b),
                "radius_angstrom": float(args.radius_angstrom),
                "center_nm": None if args.center is None else [float(x) for x in args.center],
                "temperature_k": float(args.temperature_k),
                "friction_ps": float(args.friction_ps),
                "timestep_fs": float(args.timestep_fs),
                "warmup_steps": int(args.warmup_steps),
                "steps": int(args.steps),
                "repeats": int(args.repeats),
                "platform": args.platform,
                "precision": args.precision,
                "auto_build_forces": bool(auto_build_forces),
            },
            "results": [asdict(result) for result in results],
        }
        output_path = Path(args.output_json)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        print(f"\nWrote benchmark summary to {output_path}")


if __name__ == "__main__":
    main()
