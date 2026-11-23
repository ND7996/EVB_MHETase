#!/usr/bin/env python3
"""Scale-gate benchmark for SCAAS CUDA device-update kernel (default vs opt-in)."""

from __future__ import annotations

import argparse
import importlib.util
import json
import os
import sys
from contextlib import contextmanager
from dataclasses import asdict
from pathlib import Path
from typing import Iterator, Mapping, Sequence

from openmm import unit
from evbopenmm.scaas_contract import (
    DIAGNOSTICS_PARITY_CONTRACT_NAME,
    SCAAS_DIAGNOSTICS_PARITY_CONTRACT,
    diagnostics_contract_failures,
    diagnostics_parity_contract_dict,
)

LEGACY_OPTIN_ENV_FLAG = "EVBOPENMM_SCAAS_EXPERIMENTAL_DEVICE_UPDATE"
DISABLE_ENV_FLAG = "EVBOPENMM_SCAAS_DISABLE_DEVICE_UPDATE"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--state-a", required=True, help="Path to first EVB state PDB.")
    parser.add_argument("--state-b", required=True, help="Path to second EVB state PDB.")
    parser.add_argument("--state-a-name", default="state_a")
    parser.add_argument("--state-b-name", default="state_b")
    parser.add_argument(
        "--radii-angstrom",
        default="18,22,26,30",
        help="Comma-separated SCAAS radii in angstrom.",
    )
    parser.add_argument("--temperature-k", type=float, default=300.0)
    parser.add_argument("--friction-ps", type=float, default=5.0)
    parser.add_argument("--timestep-fs", type=float, default=1.0)
    parser.add_argument("--warmup-steps", type=int, default=50)
    parser.add_argument("--steps", type=int, default=150)
    parser.add_argument("--repeats", type=int, default=2)
    parser.add_argument(
        "--parity-steps",
        type=int,
        default=120,
        help="Parity trajectory length; keep this above --pol-update-steps to exercise theta_corr updates.",
    )
    parser.add_argument("--parity-seed", type=int, default=20260306)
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


def parse_radii(text: str) -> list[float]:
    values: list[float] = []
    for token in str(text).split(","):
        item = token.strip()
        if not item:
            continue
        values.append(float(item))
    if not values:
        raise ValueError("At least one radius must be provided.")
    return values


@contextmanager
def device_update_mode(opt_in: bool) -> Iterator[None]:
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


def run_cpp_profile_for_radius(
    profile_mod,
    *,
    radius_angstrom: float,
    optin: bool,
    repeats: int,
    warmup_steps: int,
    steps: int,
    state_a: str,
    state_b: str,
    state_a_name: str,
    state_b_name: str,
    auto_build_forces: bool,
    atom_mapping,
    ligand_charges,
    ligand_sdf_files,
    prepare_scaas_sphere: bool,
    sphere_reference_state: str | None,
    sphere_buffer_angstrom: float,
    temperature_k: float,
    friction_ps: float,
    timestep_fs: float,
    pol_update_steps: int,
    platform,
    platform_properties,
):
    rows = []
    with device_update_mode(optin):
        for _ in range(int(repeats)):
            row = profile_mod.run_repeat(
                backend="cpp",
                warmup_steps=int(warmup_steps),
                steps=int(steps),
                state_a=str(state_a),
                state_b=str(state_b),
                state_a_name=str(state_a_name),
                state_b_name=str(state_b_name),
                auto_build_forces=bool(auto_build_forces),
                atom_mapping=atom_mapping,
                ligand_charges=ligand_charges,
                ligand_sdf_files=ligand_sdf_files,
                radius_angstrom=float(radius_angstrom),
                center_nm=None,
                prepare_scaas_sphere=bool(prepare_scaas_sphere),
                sphere_reference_state=sphere_reference_state,
                sphere_buffer_angstrom=float(sphere_buffer_angstrom),
                temperature_k=float(temperature_k),
                friction_ps=float(friction_ps),
                timestep_fs=float(timestep_fs),
                pol_update_steps=int(pol_update_steps),
                platform=platform,
                platform_properties=platform_properties,
            )
            rows.append(row)
    summary = profile_mod.summarize("cpp", rows, int(warmup_steps), int(steps))
    return summary


def run_cpp_parity_for_radius(
    profile_mod,
    *,
    radius_angstrom: float,
    optin: bool,
    parity_steps: int,
    parity_seed: int,
    state_a: str,
    state_b: str,
    state_a_name: str,
    state_b_name: str,
    auto_build_forces: bool,
    atom_mapping,
    ligand_charges,
    ligand_sdf_files,
    prepare_scaas_sphere: bool,
    sphere_reference_state: str | None,
    sphere_buffer_angstrom: float,
    temperature_k: float,
    friction_ps: float,
    timestep_fs: float,
    pol_update_steps: int,
    platform,
    platform_properties,
) -> Mapping[str, object]:
    with device_update_mode(optin):
        system, simulation = profile_mod.build_simulation(
            state_a=str(state_a),
            state_b=str(state_b),
            state_a_name=str(state_a_name),
            state_b_name=str(state_b_name),
            auto_build_forces=bool(auto_build_forces),
            backend="cpp",
            atom_mapping=atom_mapping,
            ligand_charges=ligand_charges,
            ligand_sdf_files=ligand_sdf_files,
            radius_angstrom=float(radius_angstrom),
            center_nm=None,
            prepare_scaas_sphere=bool(prepare_scaas_sphere),
            sphere_reference_state=sphere_reference_state,
            sphere_buffer_angstrom=float(sphere_buffer_angstrom),
            temperature_k=float(temperature_k),
            friction_ps=float(friction_ps),
            timestep_fs=float(timestep_fs),
            pol_update_steps=int(pol_update_steps),
            platform=platform,
            platform_properties=platform_properties,
        )
        integrator = simulation.integrator
        if hasattr(integrator, "setRandomNumberSeed"):
            integrator.setRandomNumberSeed(int(parity_seed))
        simulation.context.setVelocitiesToTemperature(float(temperature_k) * unit.kelvin, int(parity_seed))
        if int(parity_steps) > 0:
            simulation.step(int(parity_steps))
        diagnostics = dict(system.get_scaas_diagnostics(simulation))
        theta_corr_raw = diagnostics.get("theta_corr", ())
        theta_corr = [float(value) for value in theta_corr_raw] if theta_corr_raw is not None else []
        return {
            "polarisation_updates": int(diagnostics.get("polarisation_updates", 0)),
            "last_polarisation_update_step": diagnostics.get("last_polarisation_update_step"),
            "theta_corr": theta_corr,
        }


def compare_parity(default_diag: Mapping[str, object], optin_diag: Mapping[str, object]) -> Mapping[str, object]:
    default_theta = [float(v) for v in default_diag.get("theta_corr", [])]
    optin_theta = [float(v) for v in optin_diag.get("theta_corr", [])]
    comparable = len(default_theta) == len(optin_theta) and len(default_theta) > 0
    if comparable:
        max_abs = max(abs(a - b) for a, b in zip(default_theta, optin_theta))
        mean_abs = sum(abs(a - b) for a, b in zip(default_theta, optin_theta)) / float(len(default_theta))
    else:
        max_abs = None
        mean_abs = None
    failures = diagnostics_contract_failures(
        theta_max_abs_diff=max_abs,
        updates_equal=(
            int(default_diag.get("polarisation_updates", 0)) == int(optin_diag.get("polarisation_updates", 0))
        ),
        last_step_equal=(
            default_diag.get("last_polarisation_update_step") == optin_diag.get("last_polarisation_update_step")
        ),
        contract=SCAAS_DIAGNOSTICS_PARITY_CONTRACT,
    )
    return {
        "theta_size_default": len(default_theta),
        "theta_size_optin": len(optin_theta),
        "theta_max_abs_diff": max_abs,
        "theta_mean_abs_diff": mean_abs,
        "updates_equal": int(default_diag.get("polarisation_updates", 0))
        == int(optin_diag.get("polarisation_updates", 0)),
        "last_step_equal": default_diag.get("last_polarisation_update_step")
        == optin_diag.get("last_polarisation_update_step"),
        "tolerance_contract": {
            "name": DIAGNOSTICS_PARITY_CONTRACT_NAME,
            "values": diagnostics_parity_contract_dict(),
            "failures": failures,
            "within_contract": len(failures) == 0,
        },
    }


def main() -> None:
    args = parse_args()
    profile_mod = _load_profile_module()

    radii = parse_radii(args.radii_angstrom)
    platform, platform_properties = profile_mod.resolve_platform(args.platform, args.precision)
    atom_mapping = profile_mod.parse_atom_mapping(args.atom_mapping)
    ligand_charges = profile_mod.parse_ligand_charges(args.ligand_charge)
    ligand_sdf_files = profile_mod.parse_ligand_sdf(args.ligand_sdf)
    prepare_sphere = args.prepare_scaas_sphere == "on"
    auto_build_forces = args.auto_build_forces == "on"

    records: list[dict[str, object]] = []
    for radius in radii:
        print(f"\nRadius {radius:.2f} A")
        default_summary = run_cpp_profile_for_radius(
            profile_mod,
            radius_angstrom=radius,
            optin=False,
            repeats=int(args.repeats),
            warmup_steps=int(args.warmup_steps),
            steps=int(args.steps),
            state_a=args.state_a,
            state_b=args.state_b,
            state_a_name=args.state_a_name,
            state_b_name=args.state_b_name,
            auto_build_forces=auto_build_forces,
            atom_mapping=atom_mapping,
            ligand_charges=ligand_charges,
            ligand_sdf_files=ligand_sdf_files,
            prepare_scaas_sphere=prepare_sphere,
            sphere_reference_state=args.sphere_reference_state,
            sphere_buffer_angstrom=float(args.sphere_buffer_angstrom),
            temperature_k=float(args.temperature_k),
            friction_ps=float(args.friction_ps),
            timestep_fs=float(args.timestep_fs),
            pol_update_steps=int(args.pol_update_steps),
            platform=platform,
            platform_properties=platform_properties,
        )
        optin_summary = run_cpp_profile_for_radius(
            profile_mod,
            radius_angstrom=radius,
            optin=True,
            repeats=int(args.repeats),
            warmup_steps=int(args.warmup_steps),
            steps=int(args.steps),
            state_a=args.state_a,
            state_b=args.state_b,
            state_a_name=args.state_a_name,
            state_b_name=args.state_b_name,
            auto_build_forces=auto_build_forces,
            atom_mapping=atom_mapping,
            ligand_charges=ligand_charges,
            ligand_sdf_files=ligand_sdf_files,
            prepare_scaas_sphere=prepare_sphere,
            sphere_reference_state=args.sphere_reference_state,
            sphere_buffer_angstrom=float(args.sphere_buffer_angstrom),
            temperature_k=float(args.temperature_k),
            friction_ps=float(args.friction_ps),
            timestep_fs=float(args.timestep_fs),
            pol_update_steps=int(args.pol_update_steps),
            platform=platform,
            platform_properties=platform_properties,
        )
        default_parity = run_cpp_parity_for_radius(
            profile_mod,
            radius_angstrom=radius,
            optin=False,
            parity_steps=int(args.parity_steps),
            parity_seed=int(args.parity_seed),
            state_a=args.state_a,
            state_b=args.state_b,
            state_a_name=args.state_a_name,
            state_b_name=args.state_b_name,
            auto_build_forces=auto_build_forces,
            atom_mapping=atom_mapping,
            ligand_charges=ligand_charges,
            ligand_sdf_files=ligand_sdf_files,
            prepare_scaas_sphere=prepare_sphere,
            sphere_reference_state=args.sphere_reference_state,
            sphere_buffer_angstrom=float(args.sphere_buffer_angstrom),
            temperature_k=float(args.temperature_k),
            friction_ps=float(args.friction_ps),
            timestep_fs=float(args.timestep_fs),
            pol_update_steps=int(args.pol_update_steps),
            platform=platform,
            platform_properties=platform_properties,
        )
        optin_parity = run_cpp_parity_for_radius(
            profile_mod,
            radius_angstrom=radius,
            optin=True,
            parity_steps=int(args.parity_steps),
            parity_seed=int(args.parity_seed),
            state_a=args.state_a,
            state_b=args.state_b,
            state_a_name=args.state_a_name,
            state_b_name=args.state_b_name,
            auto_build_forces=auto_build_forces,
            atom_mapping=atom_mapping,
            ligand_charges=ligand_charges,
            ligand_sdf_files=ligand_sdf_files,
            prepare_scaas_sphere=prepare_sphere,
            sphere_reference_state=args.sphere_reference_state,
            sphere_buffer_angstrom=float(args.sphere_buffer_angstrom),
            temperature_k=float(args.temperature_k),
            friction_ps=float(args.friction_ps),
            timestep_fs=float(args.timestep_fs),
            pol_update_steps=int(args.pol_update_steps),
            platform=platform,
            platform_properties=platform_properties,
        )
        parity_cmp = compare_parity(default_parity, optin_parity)

        default_wall = float(default_summary.mean_wall_seconds)
        optin_wall = float(optin_summary.mean_wall_seconds)
        speedup = default_wall / optin_wall if optin_wall > 0.0 else 0.0

        print(
            f"  default={default_wall:.6f}s | opt-in={optin_wall:.6f}s | default/opt-in={speedup:.3f}x"
        )
        print(
            "  parity: "
            f"theta_max_abs_diff={parity_cmp['theta_max_abs_diff']} "
            f"updates_equal={parity_cmp['updates_equal']} "
            f"last_step_equal={parity_cmp['last_step_equal']}"
        )

        records.append(
            {
                "radius_angstrom": float(radius),
                "default": asdict(default_summary),
                "optin": asdict(optin_summary),
                "default_over_optin_speedup": speedup,
                "parity_default": default_parity,
                "parity_optin": optin_parity,
                "parity_comparison": parity_cmp,
            }
        )

    payload = {
        "config": {
            "state_a": str(args.state_a),
            "state_b": str(args.state_b),
            "state_a_name": str(args.state_a_name),
            "state_b_name": str(args.state_b_name),
            "radii_angstrom": [float(value) for value in radii],
            "temperature_k": float(args.temperature_k),
            "friction_ps": float(args.friction_ps),
            "timestep_fs": float(args.timestep_fs),
            "warmup_steps": int(args.warmup_steps),
            "steps": int(args.steps),
            "repeats": int(args.repeats),
            "parity_steps": int(args.parity_steps),
            "parity_seed": int(args.parity_seed),
            "pol_update_steps": int(args.pol_update_steps),
            "platform": str(args.platform),
            "precision": str(args.precision),
            "prepare_scaas_sphere": bool(prepare_sphere),
            "sphere_reference_state": args.sphere_reference_state,
            "sphere_buffer_angstrom": float(args.sphere_buffer_angstrom),
            "auto_build_forces": bool(auto_build_forces),
            "atom_mapping_count": 0 if atom_mapping is None else len(atom_mapping),
        },
        "records": records,
    }

    if args.output_json is not None:
        out_path = Path(args.output_json)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        print(f"\nWrote sweep report to {out_path}")


if __name__ == "__main__":
    main()
