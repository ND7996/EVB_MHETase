"""Run one SN2 mapping-FEP/EVB-profile replica for a given (env, lane, seed).

This is the leaf script of the SN2 transferability study's Phase-0 and
Phase-1 pipelines. One invocation produces one replica's analysis dict.

The replica loads a **prepared bundle** built once locally by
``prepare_sn2_bundle.py`` so the cluster-side runtime needs only OpenMM
(plus ``evbopenmm``) — no openff-toolkit / rdkit / openmmforcefields. Pass
``--bundle-path /path/to/bundle/{gas,aqueous}`` to point at the matching
sub-bundle; the script reads ``parameter_bundle.json`` from there and (for
aqueous) ``scaas_metadata.json`` for the prep-time sphere center.

Output layout::

    <run_dir>/
        build_metadata.json     # env, lane, sphere radius, solvent count
        run_config.json         # sampling/equilibration/restraint settings
        analysis.pkl            # pickled analysis dict (input to CampaignAnalyzer)
        summary.json            # top-level numbers (dG_dagger, dG_0, n_windows)
        fep_windows.csv         # engine-written, per-window forward/reverse
        fep_edges.csv           # engine-written, per-edge Zwanzig
        umbrella_profile.csv    # engine-written, umbrella-weighted PMF per bin
        evb_profile.csv         # engine-written, mixed ground-state profile
        evb_thermochemistry.txt # engine-written, textual summary
        coordinates.dcd         # optional, only if --coord-interval-ps was set

All paths passed on the CLI are resolved relative to the current working
directory. Defaults are tuned for a light smoke run; production values come
from the sweep/phase-1 orchestrators.
"""

from __future__ import annotations

import argparse
import json
import pickle
import sys
from pathlib import Path

from types import MappingProxyType

import openmm
from openmm import app, unit

REPO_ROOT = Path(__file__).resolve().parents[2]
SRC = REPO_ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from build_sn2_system import (  # noqa: E402  (sys.path prepended above)
    SN2_MORSE_PARAMETERS,
    SN2_SOFTPAIR_PARAMETERS,
)
from evbopenmm import EVBSystem  # noqa: E402
from evbopenmm.prep import PreparedBundle  # noqa: E402


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Run one SN2 mapping-FEP/EVB-profile replica.")
    p.add_argument(
        "--environment",
        choices=["gas", "aqueous", "periodic"],
        required=True,
    )
    p.add_argument(
        "--run-dir",
        type=Path,
        required=True,
        help="Output directory for this single replica. Must not already contain analysis.pkl.",
    )
    p.add_argument("--seed", type=int, required=True)
    p.add_argument(
        "--bundle-path",
        type=Path,
        required=True,
        help=(
            "Path to the environment-specific PreparedBundle directory "
            "(e.g. /path/to/sn2_bundle/gas or .../aqueous). The replica reads "
            "parameter_bundle.json from here and -- for aqueous -- the sibling "
            "scaas_metadata.json for the prep-time sphere center."
        ),
    )

    # Lambda schedule.
    p.add_argument("--lambda-start", type=float, default=0.95)
    p.add_argument("--lambda-end", type=float, default=0.05)
    p.add_argument("--lambda-step", type=float, default=-0.02)

    # EVB coupling. These are the gas-fit parameters to be transferred to aqueous.
    p.add_argument("--alpha-kcal-mol", type=float, default=0.0)
    p.add_argument("--hij-kcal-mol", type=float, default=5.0)

    # Sampling.
    p.add_argument(
        "--production-steps",
        type=int,
        default=2000,
        help="MD steps sampled per lambda window (after equilibration).",
    )
    p.add_argument(
        "--equilibration-steps",
        type=int,
        default=200,
        help="MD steps discarded per lambda window before sampling.",
    )
    p.add_argument("--sample-interval", type=int, default=10)
    p.add_argument("--skip-samples", type=int, default=0)

    # Pre-equilibration (first-window warm-up with position restraints).
    # When > 0, we pass this as a single-stage schedule (one timestep, one
    # temperature) so the count maps 1:1 to wall time. When 0, pre-eq is
    # disabled. When < 0, fall back to the engine's default staged ramp
    # (0.5 fs @ 25 K -> 1.0 fs @ 300 K) -- use this for production.
    p.add_argument(
        "--pre-equilibration-steps",
        type=int,
        default=5000,
        help=(
            "Pre-equilibration MD steps before the first FEP window. "
            "Pass 0 to disable, -1 to use the engine default staged ramp."
        ),
    )
    p.add_argument(
        "--restraint-k-start-kcal-mol-per-a2",
        type=float,
        default=2.0,
        help="Initial position-restraint k on reactive atoms (kcal/mol/A^2).",
    )
    p.add_argument(
        "--restraint-k-end-kcal-mol-per-a2",
        type=float,
        default=0.0,
        help="Final position-restraint k (ramped linearly over pre-equilibration).",
    )

    # Production reactive-distance restraint (keeps the reactive complex intact so
    # the leaving/incoming ion can't dissociate at extreme lambda). On by default for
    # solvated runs; pass --reactive-restraint-rmax-a 0 to disable.
    p.add_argument("--reactive-restraint-rmax-a", type=float, default=3.2,
                   help="Flat-bottom cap on each reactive C-X distance (Angstrom). 0 disables.")
    p.add_argument("--reactive-restraint-k-kcal-mol-per-a2", type=float, default=10.0,
                   help="Flat-bottom force constant beyond rmax (kcal/mol/A^2).")

    # Integrator.
    p.add_argument("--temperature-k", type=float, default=300.0)
    p.add_argument("--timestep-fs", type=float, default=1.0)
    p.add_argument("--friction-ps", type=float, default=5.0)

    # Analysis.
    p.add_argument("--n-gap-bins", type=int, default=40)
    p.add_argument("--min-points-per-bin", type=int, default=5)

    # Trajectory output (off by default).
    p.add_argument("--coord-interval-ps", type=float, default=None)

    # Platform override; when not set, try CUDA then CPU then Reference.
    p.add_argument("--platform", type=str, default=None, choices=[None, "CUDA", "CPU", "Reference"])

    return p.parse_args()


def _finish_periodic_forces(evb: EVBSystem, pme_meta: dict) -> None:
    """Set periodic mode, stamp the box, and build the PME force surface.

    The periodic bundle is built with ``auto_build_forces=False`` (so the loader
    does not add CutoffNonPeriodic forces); here we replicate the canonical build
    order in periodic mode. Mirrors tools/sn2_pme_validation/build.py::_finish_forces.
    """
    cutoff_nm = float(pme_meta["nonbonded_cutoff_nm"])
    box = pme_meta["box_vectors_nm"]
    vectors = [openmm.Vec3(*row) for row in box] * unit.nanometer
    evb._boundary_mode = "periodic"
    evb._electrostatics_mode = pme_meta.get("electrostatics_mode", "per_state")
    evb._ewald_error_tolerance = float(pme_meta.get("ewald_error_tolerance", 5e-4))
    evb._evb_system_scaffold.setDefaultPeriodicBoxVectors(*vectors)

    evb.add_vdw_forces(mm_cutoff_distance=cutoff_nm, qm_cutoff_distance=cutoff_nm)
    evb.add_bond_forces()
    evb.add_angle_forces()
    evb.add_torsion_forces()
    evb.replace_reactive_bonds_with_morse(SN2_MORSE_PARAMETERS)
    evb.add_reactive_softpair_vdw_forces(
        soft_pair_parameters_by_atom_type=SN2_SOFTPAIR_PARAMETERS,
    )
    evb.add_state_dependent_onethree_exclusion_patches()


def _reactive_pair_indices(evb: EVBSystem) -> list[tuple[int, int]]:
    """Scaffold index pairs of the forming/breaking reactive bonds.

    Read from the reactive soft-pair CustomBondForces (each state's force lists the
    pairs not bonded in that state, so the union covers every reactive pair).
    """
    pairs: set[tuple[int, int]] = set()
    for rf in getattr(evb, "_state_specific_reactive_vdw_forces", {}).values():
        if isinstance(rf, openmm.CustomBondForce):
            for bi in range(rf.getNumBonds()):
                a, b, _p = rf.getBondParameters(bi)
                pairs.add((min(a, b), max(a, b)))
    return sorted(pairs)


def _add_reactive_distance_restraint(evb: EVBSystem, *, rmax_nm: float, k_kj_nm2: float) -> int:
    """Flat-bottom restraint capping each reactive pair distance.

    ``0.5*k*step(r-rmax)*(r-rmax)^2`` — zero (no bias) within the reactive range,
    penalising only dissociation beyond ``rmax``. Without this, at extreme lambda the
    inactive-state Morse is off and the soft-pair is repulsive, so the leaving/incoming
    ion drifts into solvent (6-10 A) and the FEP samples a free ion, not the reactive
    complex. Needed for solvated runs (in gas the ion-dipole well already binds them).
    """
    pairs = _reactive_pair_indices(evb)
    if not pairs:
        return 0
    force = openmm.CustomBondForce("0.5*k_react*step(r-rmax_react)*(r-rmax_react)^2")
    force.addGlobalParameter("k_react", float(k_kj_nm2))
    force.addGlobalParameter("rmax_react", float(rmax_nm))
    force.setUsesPeriodicBoundaryConditions(evb._boundary_mode == "periodic")
    for a, b in pairs:
        force.addBond(a, b, [])
    evb._evb_system_scaffold.addForce(force)
    return len(pairs)


def _select_platform(name: str | None) -> openmm.Platform | None:
    if name is not None:
        return openmm.Platform.getPlatformByName(name)
    for candidate in ("CUDA", "CPU", "Reference"):
        try:
            return openmm.Platform.getPlatformByName(candidate)
        except Exception:
            continue
    return None


def _make_simulation(
    topology: app.Topology,
    system: openmm.System,
    integrator: openmm.Integrator,
    platform: openmm.Platform | None,
) -> app.Simulation:
    if platform is None:
        return app.Simulation(topology, system, integrator)
    return app.Simulation(topology, system, integrator, platform)


def _picklable(value):
    """Recursively replace ``MappingProxyType`` with plain ``dict``.

    The analyzer wraps its nested per-state dicts in ``MappingProxyType``,
    which ``pickle`` cannot serialise. We walk the structure once and
    replace every proxy with a regular dict so the result round-trips.
    """
    if isinstance(value, MappingProxyType):
        return {key: _picklable(item) for key, item in value.items()}
    if isinstance(value, dict):
        return {key: _picklable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        converted = [_picklable(item) for item in value]
        return type(value)(converted) if isinstance(value, tuple) else converted
    return value


def _summarize_analysis(analysis: dict) -> dict:
    """Pick the handful of scalars CampaignAnalyzer downstream code cares about."""
    thermo = analysis.get("thermochemistry", {}) or {}
    fep = analysis.get("fep", {}) or {}
    summary = {
        "n_windows": len(analysis.get("window_summaries", []) or []),
        "dg_dagger_kcal_mol": thermo.get("dg_dagger_kcal_mol"),
        "dg0_kcal_mol": thermo.get("dg0_kcal_mol"),
        "forward_cumulative_last_kcal_mol": (
            fep.get("cumulative_forward_kcal_mol", [None])[-1]
            if fep.get("cumulative_forward_kcal_mol")
            else None
        ),
        "reverse_cumulative_first_kcal_mol": (
            fep.get("cumulative_reverse_kcal_mol", [None])[0]
            if fep.get("cumulative_reverse_kcal_mol")
            else None
        ),
        "warnings": list(thermo.get("warnings") or ()),
    }
    return summary


def main() -> None:
    args = parse_args()

    run_dir = args.run_dir.resolve()
    run_dir.mkdir(parents=True, exist_ok=True)
    analysis_path = run_dir / "analysis.pkl"
    if analysis_path.exists():
        raise FileExistsError(
            f"{analysis_path} already exists. Delete the run directory to rerun this replica."
        )

    bundle_dir = args.bundle_path.resolve()
    bundle_json = bundle_dir / "parameter_bundle.json"
    if not bundle_json.exists():
        raise FileNotFoundError(f"parameter_bundle.json not found under {bundle_dir}.")

    # Pass base_dir so relative paths in the bundle JSON resolve to the
    # actual on-disk location of the bundle (not the original /tmp/... path
    # baked in at local prep time).
    bundle = PreparedBundle.from_parameter_bundle_json(bundle_json, base_dir=bundle_dir)
    # Reactive soft-pair + Morse bond are built in to EVBSystem.__init__ when
    # reactive pairs exist. SN2-specific values come from build_sn2_system:
    # SOFTPAIR_PARAMETERS from ccl_cl.fep; MORSE_PARAMETERS are PLACEHOLDERS
    # that should be replaced with QM-derived values for production.
    evb = EVBSystem.from_prepared_bundle(
        bundle,
        softpair_parameters_by_atom_type=SN2_SOFTPAIR_PARAMETERS,
        reactive_morse_parameters=SN2_MORSE_PARAMETERS,
    )

    sphere_radius_angstrom: float | None = None
    sphere_center_nm: tuple[float, float, float] | None = None
    solvent_molecule_count: int | None = None
    if args.environment == "aqueous":
        scaas_meta_path = bundle_dir / "scaas_metadata.json"
        if not scaas_meta_path.exists():
            raise FileNotFoundError(
                f"scaas_metadata.json missing in {bundle_dir}; rebuild aqueous bundle."
            )
        scaas_meta = json.loads(scaas_meta_path.read_text())
        sphere_radius_angstrom = float(scaas_meta["sphere_radius_angstrom"])
        sphere_center_nm = tuple(float(x) for x in scaas_meta["sphere_center_nm"])
        center = openmm.Vec3(*sphere_center_nm) * unit.nanometer
        scaas_result = evb.enable_scaas(
            solvent_radius_angstrom=sphere_radius_angstrom,
            center=center,
            polarisation=True,
            charge_correction=True,
            pol_update_steps=100,
            backend="cpp",
        )
        solvent_molecule_count = int(scaas_result["solvent_molecule_count"])
    elif args.environment == "periodic":
        pme_meta_path = bundle_dir / "pme_metadata.json"
        if not pme_meta_path.exists():
            raise FileNotFoundError(
                f"pme_metadata.json missing in {bundle_dir}; rebuild periodic bundle."
            )
        pme_meta = json.loads(pme_meta_path.read_text())
        _finish_periodic_forces(evb, pme_meta)

    n_reactive_restrained = 0
    if args.reactive_restraint_rmax_a > 0.0:
        n_reactive_restrained = _add_reactive_distance_restraint(
            evb,
            rmax_nm=args.reactive_restraint_rmax_a / 10.0,
            k_kj_nm2=args.reactive_restraint_k_kcal_mol_per_a2 * 4.184 * 100.0,
        )
        print(f"[sn2.replica] reactive-distance restraint on {n_reactive_restrained} pair(s) "
              f"(rmax={args.reactive_restraint_rmax_a} A, k={args.reactive_restraint_k_kcal_mol_per_a2} kcal/mol/A^2)")

    (run_dir / "build_metadata.json").write_text(
        json.dumps(
            {
                "environment": args.environment,
                "bundle_path": str(bundle_dir),
                "sphere_radius_angstrom": sphere_radius_angstrom,
                "sphere_center_nm": list(sphere_center_nm) if sphere_center_nm else None,
                "solvent_molecule_count": solvent_molecule_count,
            },
            indent=2,
            sort_keys=True,
        )
    )

    # Build the simulation and seed positions.
    topology = evb._modellers[evb._evb_system_source_state].topology
    positions = evb.evb_initial_positions

    integrator = openmm.LangevinMiddleIntegrator(
        args.temperature_k * unit.kelvin,
        args.friction_ps / unit.picosecond,
        args.timestep_fs * unit.femtosecond,
    )
    integrator.setRandomNumberSeed(int(args.seed))
    platform = _select_platform(args.platform)
    sim = _make_simulation(topology, evb._evb_system_scaffold, integrator, platform)
    sim.context.setPositions(positions)
    evb.set_state_lambdas(sim, args.lambda_start)

    if args.environment == "aqueous":
        evb.attach_scaas(sim, initialize=True)

    sim.minimizeEnergy(maxIterations=200)

    coord_file = run_dir / "coordinates.dcd" if args.coord_interval_ps is not None else None
    coord_topology = run_dir / "coordinates.pdb" if args.coord_interval_ps is not None else None

    run_config = {
        "environment": args.environment,
        "seed": int(args.seed),
        "lambda_start": args.lambda_start,
        "lambda_end": args.lambda_end,
        "lambda_step": args.lambda_step,
        "alpha_kcal_mol": args.alpha_kcal_mol,
        "hij_kcal_mol": args.hij_kcal_mol,
        "production_steps": args.production_steps,
        "equilibration_steps": args.equilibration_steps,
        "sample_interval": args.sample_interval,
        "skip_samples": args.skip_samples,
        "pre_equilibration_steps": args.pre_equilibration_steps,
        "restraint_k_start_kcal_mol_per_a2": args.restraint_k_start_kcal_mol_per_a2,
        "restraint_k_end_kcal_mol_per_a2": args.restraint_k_end_kcal_mol_per_a2,
        "temperature_k": args.temperature_k,
        "timestep_fs": args.timestep_fs,
        "friction_ps": args.friction_ps,
        "bundle_path": str(bundle_dir),
        "sphere_radius_angstrom": sphere_radius_angstrom,
        "n_gap_bins": args.n_gap_bins,
        "min_points_per_bin": args.min_points_per_bin,
        "coord_interval_ps": args.coord_interval_ps,
        "platform": args.platform,
    }
    (run_dir / "run_config.json").write_text(json.dumps(run_config, indent=2, sort_keys=True))

    pre_eq_enabled = args.pre_equilibration_steps != 0
    if args.pre_equilibration_steps > 0:
        # Single-stage schedule so the user's step count maps 1:1 to wall time.
        pre_eq_steps_schedule = (int(args.pre_equilibration_steps),)
        pre_eq_timesteps_schedule = (args.timestep_fs * unit.femtosecond,)
        pre_eq_temperatures_schedule = (args.temperature_k * unit.kelvin,)
    else:
        # args.pre_equilibration_steps < 0 -- fall back to the engine's default
        # staged ramp (0.5 fs @ 25 K -> 1.0 fs @ 300 K).
        pre_eq_steps_schedule = None
        pre_eq_timesteps_schedule = None
        pre_eq_temperatures_schedule = None

    analysis = evb.run_mapping_fep_evb_profile(
        simulation=sim,
        lambda_start=args.lambda_start,
        lambda_end=args.lambda_end,
        lambda_step=args.lambda_step,
        equilibration_steps=args.equilibration_steps,
        production_steps=args.production_steps,
        sample_interval=args.sample_interval,
        skip_samples=args.skip_samples,
        n_gap_bins=args.n_gap_bins,
        min_points_per_bin=args.min_points_per_bin,
        alpha_kcal_mol=args.alpha_kcal_mol,
        hij_kcal_mol=args.hij_kcal_mol,
        temperature=args.temperature_k,
        timestep=args.timestep_fs,
        friction=args.friction_ps,
        random_seed=int(args.seed),
        output_directory=run_dir,
        coordinate_report_interval_ps=args.coord_interval_ps,
        coordinate_report_file=coord_file,
        coordinate_topology_file=coord_topology,
        pre_equilibration=pre_eq_enabled,
        pre_equilibration_steps=pre_eq_steps_schedule,
        pre_equilibration_timesteps=pre_eq_timesteps_schedule,
        pre_equilibration_temperatures=pre_eq_temperatures_schedule,
        pre_equilibration_lambda=args.lambda_start,
        pre_equilibration_random_seed=int(args.seed),
        pre_equilibration_solute_restraints=pre_eq_enabled,
        pre_equilibration_solute_restraint_k_start=(
            args.restraint_k_start_kcal_mol_per_a2
            * unit.kilocalorie_per_mole
            / unit.angstrom**2
        ),
        pre_equilibration_solute_restraint_k_end=(
            args.restraint_k_end_kcal_mol_per_a2
            * unit.kilocalorie_per_mole
            / unit.angstrom**2
        ),
        platform=platform,
    )

    with analysis_path.open("wb") as handle:
        pickle.dump(_picklable(analysis), handle)

    (run_dir / "summary.json").write_text(
        json.dumps(_summarize_analysis(analysis), indent=2, sort_keys=True, default=str)
    )

    print(f"[sn2.replica] env={args.environment} seed={args.seed}")
    print(f"[sn2.replica] run_dir={run_dir}")
    print(f"[sn2.replica] analysis.pkl written ({analysis_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
