#!/usr/bin/env python3
"""Run a cluster-friendly SCAAS simulation for validation studies."""

from __future__ import annotations

import argparse
import time
from pathlib import Path
import sys

import openmm
from openmm import unit

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

from _common import (  # noqa: E402
    ForceGroupEnergyReporter,
    SCAASDiagnosticsReporter,
    add_shared_parser_arguments,
    apply_validation_solute_center_restraint,
    attach_checkpoint_reporter,
    attach_coordinate_reporter,
    attach_state_reporter,
    build_evb_system,
    create_simulation,
    final_state_summary,
    geometric_center_nm,
    interval_steps,
    job_label_from_args,
    maybe_minimize,
    output_paths,
    resolve_analysis_center_nm,
    resolve_platform,
    resolve_state_inputs,
    save_checkpoint,
    validation_solute_atom_indices,
    write_json,
)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    add_shared_parser_arguments(parser)
    parser.add_argument("--radius-angstrom", type=float, required=True)
    parser.add_argument("--sphere-buffer-angstrom", type=float, default=2.0)
    parser.add_argument("--prepare-scaas-sphere", choices=("on", "off"), default="on")
    parser.add_argument("--polarisation", choices=("on", "off"), default="on")
    parser.add_argument("--charge-correction", choices=("on", "off"), default="on")
    parser.add_argument("--pol-update-steps", type=int, default=100)
    parser.add_argument("--shell-radius-fraction", type=float, default=0.85)
    parser.add_argument("--shell-force-kcal-mol-a2", type=float, default=10.0)
    parser.add_argument("--excluded-force-kcal-mol-a2", type=float, default=200.0)
    parser.add_argument("--radial-force-kcal-mol-a2", type=float, default=60.0)
    parser.add_argument(
        "--radial-wall-type",
        choices=("q6_morse", "flat_harmonic", "flat_exponential"),
        default="q6_morse",
    )
    parser.add_argument("--polarisation-force-kcal-mol-rad2", type=float, default=5.0)
    parser.add_argument("--morse-depth-kcal-mol", type=float, default=None)
    parser.add_argument("--morse-width-per-angstrom", type=float, default=None)
    parser.add_argument("--backend", choices=("cpp",), default="cpp")
    parser.add_argument(
        "--scaas-force-group-report",
        choices=("on", "off"),
        default="on",
        help="Write optional isolated SCAAS force-group energies during production.",
    )
    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()

    if float(args.radius_angstrom) <= 0.0:
        raise ValueError("--radius-angstrom must be > 0.")
    if float(args.production_ps) <= 0.0:
        raise ValueError("--production-ps must be > 0.")
    if float(args.equilibration_ps) < 0.0:
        raise ValueError("--equilibration-ps must be >= 0.")

    state_inputs = resolve_state_inputs(args)
    output_dir = Path(args.output_dir).expanduser().resolve()
    paths = output_paths(output_dir, include_scaas=True)
    platform, platform_properties = resolve_platform(args.platform, args.precision)

    evb_system = build_evb_system(args, state_inputs)
    requested_center_nm = resolve_analysis_center_nm(
        evb_system,
        reference_state=str(state_inputs["reference_state"]),
        system_kind=str(state_inputs["system_kind"]),
        center_mode=str(args.center_mode),
        center=args.center,
    )
    center_quantity = None
    if requested_center_nm is not None:
        center_quantity = openmm.Vec3(*requested_center_nm) * unit.nanometer

    solvation_summary = None
    resolved_center_nm = requested_center_nm
    if args.prepare_scaas_sphere == "on":
        kwargs = {
            "solvent_radius_angstrom": float(args.radius_angstrom),
            "reference_state": str(state_inputs["reference_state"]),
            "center": center_quantity,
            "model": str(args.water_model),
            "sphere_buffer_angstrom": float(args.sphere_buffer_angstrom),
            "neutralize": False,
            "ionic_strength": None,
        }
        solvation_summary = evb_system.solvate_scaas_sphere_states(**kwargs)
        resolved_center_nm = tuple(float(value) for value in solvation_summary["sphere_center_nm"])

    enable_kwargs = {
        "solvent_radius_angstrom": float(args.radius_angstrom),
        "temperature": float(args.temperature_k),
        "shell_radius_fraction": float(args.shell_radius_fraction),
        "shell_force_kcal_mol_a2": float(args.shell_force_kcal_mol_a2),
        "excluded_force_kcal_mol_a2": float(args.excluded_force_kcal_mol_a2),
        "radial_force_kcal_mol_a2": float(args.radial_force_kcal_mol_a2),
        "radial_wall_type": str(args.radial_wall_type),
        "polarisation_force_kcal_mol_rad2": float(args.polarisation_force_kcal_mol_rad2),
        "polarisation": args.polarisation == "on",
        "charge_correction": args.charge_correction == "on",
        "pol_update_steps": int(args.pol_update_steps),
        "backend": str(args.backend),
    }
    if resolved_center_nm is not None:
        enable_kwargs["center"] = openmm.Vec3(*resolved_center_nm) * unit.nanometer
    if args.morse_depth_kcal_mol is not None:
        enable_kwargs["morse_depth_kcal_mol"] = float(args.morse_depth_kcal_mol)
    if args.morse_width_per_angstrom is not None:
        enable_kwargs["morse_width_per_angstrom"] = float(args.morse_width_per_angstrom)

    scaas_summary = dict(evb_system.enable_scaas(**enable_kwargs))
    solute_center_restraint_summary = None
    if args.solute_center_restraint_kcal_mol_a2 is not None:
        solute_atom_indices = validation_solute_atom_indices(
            state_inputs,
            reference_state=str(state_inputs["reference_state"]),
        )
        if not solute_atom_indices:
            raise ValueError(
                "--solute-center-restraint-kcal-mol-a2 requires --system-kind=state_pair."
            )
        reference_positions = evb_system.states[str(state_inputs["reference_state"])].positions
        reference_center_nm = geometric_center_nm(reference_positions, solute_atom_indices)
        apply_validation_solute_center_restraint(
            evb_system._evb_system_scaffold,
            atom_indices=solute_atom_indices,
            reference_center_nm=reference_center_nm,
            force_constant_kcal_mol_a2=float(args.solute_center_restraint_kcal_mol_a2),
            uses_periodic_boundary_conditions=False,
            evb_system=evb_system,
        )
        solute_center_restraint_summary = {
            "enabled": True,
            "force_constant_kcal_mol_a2": float(args.solute_center_restraint_kcal_mol_a2),
            "atom_count": int(len(solute_atom_indices)),
            "reference_center_nm": reference_center_nm,
            "uses_periodic_boundary_conditions": False,
        }
    manifest = {
        "job_label": job_label_from_args(args, output_dir),
        "runner": "run_scaas_validation.py",
        "system_kind": state_inputs["system_kind"],
        "state_inputs": {
            "state_a": str(state_inputs["state_a"]),
            "state_b": str(state_inputs["state_b"]),
            "state_a_name": state_inputs["state_a_name"],
            "state_b_name": state_inputs["state_b_name"],
            "reference_state": state_inputs["reference_state"],
        },
        "analysis_center_nm": resolved_center_nm,
        "water_model": str(args.water_model),
        "radius_angstrom": float(args.radius_angstrom),
        "sphere_buffer_angstrom": float(args.sphere_buffer_angstrom),
        "prepare_scaas_sphere": args.prepare_scaas_sphere,
        "polarisation": str(args.polarisation),
        "charge_correction": str(args.charge_correction),
        "pol_update_steps": int(args.pol_update_steps),
        "platform": args.platform,
        "precision": args.precision,
        "temperature_k": float(args.temperature_k),
        "friction_ps": float(args.friction_ps),
        "timestep_fs": float(args.timestep_fs),
        "radial_wall_type": str(args.radial_wall_type),
        "polarisation_force_kcal_mol_rad2": float(args.polarisation_force_kcal_mol_rad2),
        "solute_center_restraint": solute_center_restraint_summary,
        "equilibration_ps": float(args.equilibration_ps),
        "production_ps": float(args.production_ps),
        "minimize_max_iterations": int(args.minimize_max_iterations),
        "seed": int(args.seed),
        "resume_from": None if args.resume_from is None else str(Path(args.resume_from).expanduser().resolve()),
        "solvation_summary": None if solvation_summary is None else dict(solvation_summary),
        "scaas_summary": scaas_summary,
        "outputs": {name: str(path) for name, path in paths.items()},
    }
    write_json(paths["manifest"], manifest)

    if args.dry_run or args.write_manifest_only:
        return 0

    simulation = create_simulation(
        evb_system,
        temperature_k=float(args.temperature_k),
        friction_ps=float(args.friction_ps),
        timestep_fs=float(args.timestep_fs),
        platform=platform,
        platform_properties=platform_properties,
        seed=int(args.seed),
        attach_scaas=True,
    )

    resume_from = None if args.resume_from is None else Path(args.resume_from).expanduser().resolve()
    if resume_from is not None:
        simulation.loadCheckpoint(str(resume_from))
    else:
        maybe_minimize(simulation, max_iterations=int(args.minimize_max_iterations))
        equilibration_steps = max(0, int(round((float(args.equilibration_ps) * 1000.0) / float(args.timestep_fs))))
        if equilibration_steps > 0:
            simulation.step(equilibration_steps)

    attach_coordinate_reporter(
        simulation,
        interval_ps=float(args.trajectory_interval_ps),
        dcd_path=paths["trajectory_dcd"],
        pdb_path=paths["trajectory_pdb"],
    )
    state_interval_steps = attach_state_reporter(
        simulation,
        csv_path=paths["state_csv"],
        interval_ps=float(args.state_report_interval_ps),
        include_volume=False,
    )
    attach_checkpoint_reporter(
        simulation,
        checkpoint_path=paths["checkpoint"],
        interval_ps=float(args.checkpoint_interval_ps),
    )

    diagnostics_reporter = SCAASDiagnosticsReporter(
        evb_system=evb_system,
        report_interval_steps=int(state_interval_steps),
        output_path=paths["scaas_diagnostics_csv"],
    )
    simulation.reporters.append(diagnostics_reporter)

    force_group_reporter = None
    if args.scaas_force_group_report == "on":
        force_group_interval_steps = interval_steps(simulation, float(args.state_report_interval_ps))
        if force_group_interval_steps is None:
            raise RuntimeError("Unable to resolve the SCAAS force-group report interval.")
        force_group_reporter = ForceGroupEnergyReporter(
            evb_system=evb_system,
            report_interval_steps=int(force_group_interval_steps),
            output_path=paths["scaas_force_groups_csv"],
        )
        simulation.reporters.append(force_group_reporter)

    production_steps = max(1, int(round((float(args.production_ps) * 1000.0) / float(args.timestep_fs))))
    t0 = time.perf_counter()
    try:
        simulation.step(production_steps)
    finally:
        diagnostics_reporter.close()
        if force_group_reporter is not None:
            force_group_reporter.close()

    save_checkpoint(simulation, paths["checkpoint"])
    summary = {
        "manifest": str(paths["manifest"]),
        "wall_seconds": time.perf_counter() - t0,
        "final_state": final_state_summary(simulation),
        "final_scaas_diagnostics": dict(evb_system.get_scaas_diagnostics(simulation)),
    }
    write_json(paths["summary"], summary)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
