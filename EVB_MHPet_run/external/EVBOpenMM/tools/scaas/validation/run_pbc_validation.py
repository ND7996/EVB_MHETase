#!/usr/bin/env python3
"""Run a cluster-friendly periodic reference simulation for SCAAS validation."""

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
    add_shared_parser_arguments,
    apply_validation_solute_center_restraint,
    attach_checkpoint_reporter,
    attach_coordinate_reporter,
    attach_state_reporter,
    build_evb_system,
    final_state_summary,
    geometric_center_nm,
    job_label_from_args,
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
    parser.add_argument(
        "--prepare-periodic-system",
        choices=("on", "off"),
        default="on",
        help="When 'off', use staged solvated periodic state inputs and serialized systems as-is.",
    )
    parser.add_argument("--padding-angstrom", type=float, default=12.0)
    parser.add_argument(
        "--box-size-angstrom",
        type=float,
        default=None,
        help="Optional cubic box edge length for the periodic reference system. When set, overrides --padding-angstrom.",
    )
    parser.add_argument("--pressure-bar", type=float, default=1.0)
    parser.add_argument("--nonbonded-cutoff-angstrom", type=float, default=10.0)
    parser.add_argument("--constraints", choices=("hbonds", "none"), default="hbonds")
    parser.add_argument("--rigid-water", choices=("on", "off"), default="on")
    parser.add_argument("--ewald-error-tolerance", type=float, default=1.0e-4)
    parser.add_argument(
        "--npt-equilibration-ps",
        type=float,
        default=None,
        help="Optional override for the periodic equilibration stage length.",
    )
    parser.add_argument(
        "--nvt-production-ps",
        type=float,
        default=None,
        help="Optional override for the periodic production stage length.",
    )
    return parser


def _stage_lengths_ps(args: argparse.Namespace) -> tuple[float, float]:
    equilibration_ps = float(args.equilibration_ps if args.npt_equilibration_ps is None else args.npt_equilibration_ps)
    production_ps = float(args.production_ps if args.nvt_production_ps is None else args.nvt_production_ps)
    if equilibration_ps < 0.0:
        raise ValueError("The PBC equilibration stage must be >= 0 ps.")
    if production_ps <= 0.0:
        raise ValueError("The PBC production stage must be > 0 ps.")
    return equilibration_ps, production_ps


def _solvation_kwargs(args: argparse.Namespace) -> dict[str, object]:
    if args.box_size_angstrom is not None:
        box_size_angstrom = float(args.box_size_angstrom)
        if box_size_angstrom <= 0.0:
            raise ValueError("--box-size-angstrom must be > 0 when provided.")
        return {
            "box_size": openmm.Vec3(box_size_angstrom, box_size_angstrom, box_size_angstrom) * unit.angstrom,
            "padding": None,
        }

    padding_angstrom = float(args.padding_angstrom)
    if padding_angstrom <= 0.0:
        raise ValueError("--padding-angstrom must be > 0 when --box-size-angstrom is not provided.")
    return {
        "box_size": None,
        "padding": padding_angstrom * unit.angstrom,
    }


def _reference_system_kwargs(args: argparse.Namespace) -> dict[str, object]:
    constraints = None if args.constraints == "none" else openmm.app.HBonds
    kwargs: dict[str, object] = {
        "nonbondedMethod": openmm.app.PME,
        "nonbondedCutoff": float(args.nonbonded_cutoff_angstrom) * unit.angstrom,
        "constraints": constraints,
        "rigidWater": args.rigid_water == "on",
        "ewaldErrorTolerance": float(args.ewald_error_tolerance),
    }
    return kwargs


def _reference_simulation(
    *,
    topology,
    system,
    positions,
    temperature_k: float,
    friction_ps: float,
    timestep_fs: float,
    platform,
    platform_properties,
    seed: int,
    box_vectors=None,
    velocities=None,
):
    integrator = openmm.LangevinMiddleIntegrator(
        float(temperature_k) * unit.kelvin,
        float(friction_ps) / unit.picosecond,
        float(timestep_fs) * unit.femtoseconds,
    )
    if hasattr(integrator, "setRandomNumberSeed"):
        integrator.setRandomNumberSeed(int(seed))
    if platform is None:
        simulation = openmm.app.Simulation(topology, system, integrator)
    else:
        simulation = openmm.app.Simulation(
            topology,
            system,
            integrator,
            platform,
            dict(platform_properties or {}),
        )
    simulation.context.setPositions(positions)
    if box_vectors is not None:
        simulation.context.setPeriodicBoxVectors(*box_vectors)
    if velocities is None:
        simulation.context.setVelocitiesToTemperature(float(temperature_k) * unit.kelvin, int(seed))
    else:
        simulation.context.setVelocities(velocities)
    return simulation


def _run_pbc_equilibration(
    *,
    topology,
    system,
    positions,
    equilibration_ps: float,
    pressure_bar: float,
    temperature_k: float,
    friction_ps: float,
    timestep_fs: float,
    platform,
    platform_properties,
    seed: int,
    minimize_max_iterations: int,
) -> tuple[tuple[openmm.Vec3, ...], tuple[openmm.Vec3, ...], tuple[openmm.Vec3, openmm.Vec3, openmm.Vec3] | None]:
    barostat = openmm.MonteCarloBarostat(
        float(pressure_bar) * unit.bar,
        float(temperature_k) * unit.kelvin,
    )
    barostat_index = system.addForce(barostat)
    try:
        simulation = _reference_simulation(
            topology=topology,
            system=system,
            positions=positions,
            temperature_k=temperature_k,
            friction_ps=friction_ps,
            timestep_fs=timestep_fs,
            platform=platform,
            platform_properties=platform_properties,
            seed=seed,
        )
        if int(minimize_max_iterations) > 0:
            simulation.minimizeEnergy(maxIterations=int(minimize_max_iterations))
        equilibration_steps = max(0, int(round((float(equilibration_ps) * 1000.0) / float(timestep_fs))))
        if equilibration_steps > 0:
            simulation.step(equilibration_steps)
        state = simulation.context.getState(getPositions=True, getVelocities=True, getEnergy=True)
        positions = tuple(state.getPositions(asNumpy=False))
        velocities = tuple(state.getVelocities(asNumpy=False))
        box_vectors = state.getPeriodicBoxVectors()
        return positions, velocities, box_vectors
    finally:
        system.removeForce(barostat_index)


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()

    state_inputs = resolve_state_inputs(args)
    output_dir = Path(args.output_dir).expanduser().resolve()
    paths = output_paths(output_dir, include_scaas=False)
    platform, platform_properties = resolve_platform(args.platform, args.precision)
    equilibration_ps, production_ps = _stage_lengths_ps(args)
    if args.prepare_periodic_system == "off" and not getattr(args, "prepared_state_system_xml", ()):
        raise ValueError(
            "--prepare-periodic-system=off requires at least one --prepared-state-system-xml entry."
        )

    evb_system = build_evb_system(args, state_inputs)
    analysis_center_nm = resolve_analysis_center_nm(
        evb_system,
        reference_state=str(state_inputs["reference_state"]),
        system_kind=str(state_inputs["system_kind"]),
        center_mode=str(args.center_mode),
        center=args.center,
    )
    reference_state = str(state_inputs["reference_state"])
    reference_system_kwargs = _reference_system_kwargs(args)
    solvation_summary = None
    if args.prepare_periodic_system == "on":
        solvation_kwargs = _solvation_kwargs(args)
        solvation_summary = evb_system.solvate_states(
            reference_state=reference_state,
            model=str(args.water_model),
            box_size=solvation_kwargs["box_size"],
            padding=solvation_kwargs["padding"],
            neutralize=False,
            ionic_strength=None,
        )
        reference_systems = evb_system.build_state_systems(**reference_system_kwargs)
    else:
        reference_systems = evb_system.build_state_systems()
    reference_system = reference_systems[reference_state]
    reference_topology = evb_system._modellers[reference_state].topology
    reference_positions = evb_system.states[reference_state].positions
    solute_center_restraint_summary = None
    if args.solute_center_restraint_kcal_mol_a2 is not None:
        solute_atom_indices = validation_solute_atom_indices(
            state_inputs,
            reference_state=reference_state,
        )
        if not solute_atom_indices:
            raise ValueError(
                "--solute-center-restraint-kcal-mol-a2 requires --system-kind=state_pair."
            )
        
        # Inject a massless anchor atom at the box center to avoid PBC discontinuities
        anchor_atom_index = reference_system.addParticle(0.0 * unit.dalton)
        for force in reference_system.getForces():
            if isinstance(force, openmm.NonbondedForce):
                force.addParticle(0.0, 1.0, 0.0)
                
        # Also add it to the topology to prevent ValueError on position count mismatch
        import openmm.app as app
        anchor_chain = reference_topology.addChain("X")
        anchor_res = reference_topology.addResidue("ANC", anchor_chain)
        reference_topology.addAtom("ANC", app.element.carbon, anchor_res)

        # Using 0.1 for Angstrom -> nm conversion
        box_size_nm = float(args.box_size_angstrom) * 0.1
        box_center_nm = [box_size_nm / 2.0] * 3
        
        # Append anchor position to the positions list
        new_positions = list(reference_positions)
        new_positions.append(openmm.Vec3(*box_center_nm) * unit.nanometers)
        reference_positions = unit.Quantity(new_positions, unit.nanometers)

        apply_validation_solute_center_restraint(
            reference_system,
            atom_indices=solute_atom_indices,
            anchor_atom_index=anchor_atom_index,
            force_constant_kcal_mol_a2=float(args.solute_center_restraint_kcal_mol_a2),
            uses_periodic_boundary_conditions=True,
            evb_system=evb_system,
        )
        solute_center_restraint_summary = {
            "enabled": True,
            "force_constant_kcal_mol_a2": float(args.solute_center_restraint_kcal_mol_a2),
            "atom_count": int(len(solute_atom_indices)),
            "anchor_atom_index": int(anchor_atom_index),
            "box_center_nm": box_center_nm,
            "uses_periodic_boundary_conditions": True,
        }

    manifest = {
        "job_label": job_label_from_args(args, output_dir),
        "runner": "run_pbc_validation.py",
        "reference_simulation_kind": "pure_state_periodic_reference",
        "system_kind": state_inputs["system_kind"],
        "state_inputs": {
            "state_a": str(state_inputs["state_a"]),
            "state_b": str(state_inputs["state_b"]),
            "state_a_name": state_inputs["state_a_name"],
            "state_b_name": state_inputs["state_b_name"],
            "reference_state": state_inputs["reference_state"],
        },
        "analysis_center_nm": analysis_center_nm,
        "water_model": str(args.water_model),
        "prepare_periodic_system": str(args.prepare_periodic_system),
        "padding_angstrom": None if args.box_size_angstrom is not None else float(args.padding_angstrom),
        "box_size_angstrom": None if args.box_size_angstrom is None else float(args.box_size_angstrom),
        "platform": args.platform,
        "precision": args.precision,
        "temperature_k": float(args.temperature_k),
        "friction_ps": float(args.friction_ps),
        "timestep_fs": float(args.timestep_fs),
        "pressure_bar": float(args.pressure_bar),
        "solute_center_restraint": solute_center_restraint_summary,
        "reference_system_kwargs": {
            "nonbondedMethod": "PME",
            "nonbondedCutoff_angstrom": float(args.nonbonded_cutoff_angstrom),
            "constraints": str(args.constraints),
            "rigidWater": args.rigid_water == "on",
            "ewaldErrorTolerance": float(args.ewald_error_tolerance),
        },
        "equilibration_ps": equilibration_ps,
        "production_ps": production_ps,
        "minimize_max_iterations": int(args.minimize_max_iterations),
        "seed": int(args.seed),
        "resume_from": None if args.resume_from is None else str(Path(args.resume_from).expanduser().resolve()),
        "solvation_summary": None if solvation_summary is None else dict(solvation_summary),
        "outputs": {name: str(path) for name, path in paths.items()},
    }
    write_json(paths["manifest"], manifest)

    if args.dry_run or args.write_manifest_only:
        return 0

    production_simulation = None
    resume_from = None if args.resume_from is None else Path(args.resume_from).expanduser().resolve()
    t0 = time.perf_counter()
    if resume_from is not None:
        production_simulation = _reference_simulation(
            topology=reference_topology,
            system=reference_system,
            positions=reference_positions,
            temperature_k=float(args.temperature_k),
            friction_ps=float(args.friction_ps),
            timestep_fs=float(args.timestep_fs),
            platform=platform,
            platform_properties=platform_properties,
            seed=int(args.seed),
        )
        production_simulation.loadCheckpoint(str(resume_from))
    else:
        positions = None
        velocities = None
        box_vectors = None
        if equilibration_ps > 0.0:
            positions, velocities, box_vectors = _run_pbc_equilibration(
                topology=reference_topology,
                system=reference_system,
                positions=reference_positions,
                equilibration_ps=equilibration_ps,
                pressure_bar=float(args.pressure_bar),
                temperature_k=float(args.temperature_k),
                friction_ps=float(args.friction_ps),
                timestep_fs=float(args.timestep_fs),
                platform=platform,
                platform_properties=platform_properties,
                seed=int(args.seed),
                minimize_max_iterations=int(args.minimize_max_iterations),
            )
        production_simulation = _reference_simulation(
            topology=reference_topology,
            system=reference_system,
            positions=reference_positions if positions is None else positions,
            temperature_k=float(args.temperature_k),
            friction_ps=float(args.friction_ps),
            timestep_fs=float(args.timestep_fs),
            platform=platform,
            platform_properties=platform_properties,
            seed=int(args.seed) + 1,
            box_vectors=box_vectors,
            velocities=velocities,
        )
        if positions is None and int(args.minimize_max_iterations) > 0:
            production_simulation.minimizeEnergy(maxIterations=int(args.minimize_max_iterations))

    attach_coordinate_reporter(
        production_simulation,
        interval_ps=float(args.trajectory_interval_ps),
        dcd_path=paths["trajectory_dcd"],
        pdb_path=paths["trajectory_pdb"],
    )
    attach_state_reporter(
        production_simulation,
        csv_path=paths["state_csv"],
        interval_ps=float(args.state_report_interval_ps),
        include_volume=True,
    )
    attach_checkpoint_reporter(
        production_simulation,
        checkpoint_path=paths["checkpoint"],
        interval_ps=float(args.checkpoint_interval_ps),
    )

    production_steps = max(1, int(round((production_ps * 1000.0) / float(args.timestep_fs))))
    production_simulation.step(production_steps)
    save_checkpoint(production_simulation, paths["checkpoint"])

    summary = {
        "manifest": str(paths["manifest"]),
        "wall_seconds": time.perf_counter() - t0,
        "final_state": final_state_summary(production_simulation),
    }
    write_json(paths["summary"], summary)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
