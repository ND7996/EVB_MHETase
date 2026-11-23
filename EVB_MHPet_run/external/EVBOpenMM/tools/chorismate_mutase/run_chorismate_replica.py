"""Run one chorismate->prephenate EVB mapping-FEP replica (periodic PME water).

Leaf script of the chorismate calibration pipeline. Loads the periodic
PreparedBundle built locally by ``prepare_chorismate_bundle.py`` so the cluster
runtime needs only OpenMM(+CUDA) + ``evbopenmm`` -- no OpenFF.

One invocation = one (alpha, H12, seed) replica. The first cluster pass sweeps a
grid of (alpha, H12) to bracket the experimental targets:
``dG_dagger = 24.5``, ``dG_0 = -13.2`` kcal/mol.

Stability protocol (validated locally): 0.5 fs timestep, fine lambda step
(-0.02), per-window pre-equilibration with ramped solute position restraints, and
a flat-bottom reactive-distance restraint keeping the substrate intact at extreme
lambda.

Usage (cluster, openmm env)::

    python run_chorismate_replica.py --bundle-path bundle_periodic \
        --run-dir runs/a-94.7_h86.8_s1 --alpha-kcal-mol -94.7 --hij-kcal-mol 86.8 --seed 1
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import openmm
from openmm import app, unit

REPO_ROOT = Path(__file__).resolve().parents[2]
SRC = REPO_ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from evbopenmm import EVBSystem  # noqa: E402
from evbopenmm.prep import PreparedBundle  # noqa: E402

import chorismate_config as cfg  # noqa: E402


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Run one chorismate EVB mapping-FEP replica.")
    p.add_argument("--bundle-path", type=Path, required=True,
                   help="Periodic PreparedBundle directory (parameter_bundle.json + pme_metadata.json).")
    p.add_argument("--run-dir", type=Path, required=True)
    p.add_argument("--seed", type=int, default=1)

    # EVB coupling (the calibration knobs).
    p.add_argument("--alpha-kcal-mol", type=float, default=-94.7)
    p.add_argument("--hij-kcal-mol", type=float, default=86.8)

    # Lambda schedule -- fine step is the stability fix.
    p.add_argument("--lambda-start", type=float, default=1.0)
    p.add_argument("--lambda-end", type=float, default=0.0)
    p.add_argument("--lambda-step", type=float, default=-0.02)

    # Sampling.
    p.add_argument("--production-steps", type=int, default=20000)
    p.add_argument("--equilibration-steps", type=int, default=10000)  # 5 ps/window (1 ps under-equilibrated)
    p.add_argument("--sample-interval", type=int, default=100)
    p.add_argument("--skip-samples", type=int, default=0)
    p.add_argument("--n-gap-bins", type=int, default=40)
    p.add_argument("--min-points-per-bin", type=int, default=10)

    # Integrator.
    p.add_argument("--timestep-fs", type=float, default=0.5)
    p.add_argument("--temperature-k", type=float, default=300.0)
    p.add_argument("--friction-ps", type=float, default=1.0)
    p.add_argument("--platform", default="CUDA")
    p.add_argument("--save-trajectory-ps", type=float, default=2.0,
                   help="Continuous DCD across all lambda windows at this interval (the reactant->"
                        "product EVB reaction trajectory) -> coordinates.dcd. ON by default for "
                        "geometric analysis; pass 0 or a negative value to disable.")

    # Pre-equilibration with ramped solute position restraints.
    p.add_argument("--pre-equilibration-steps", type=int, default=20000)
    p.add_argument("--restraint-k-start-kcal-mol-per-a2", type=float, default=2.0)
    p.add_argument("--restraint-k-end-kcal-mol-per-a2", type=float, default=0.0)

    # One-sided reactive-distance wall (rmax = max(reactant,product distance)+margin, PER-PAIR).
    # ON by default (0.0 = auto per-pair). TWO INDEPENDENT stability mechanisms, both needed:
    #   (1) the graded heat-up fixes the pre-eq CRASHES (single-stage 300 K slam -> ~50% NaN);
    #   (2) THIS wall fixes the product-diabat-driven RAIL dissociation: at lambda<1 the 2-state
    #       product diabat's breaking-pair (C4-O3) interaction is purely repulsive and UNCAPPED,
    #       so nothing bounds the bond length and it runs to ~10 A (truncated reactant well ->
    #       barrierless replica). A stiffer Morse does NOT fix it (local de_sweep.py: still
    #       dissociates at De=150); the wall does (wall_test.py: 0/4, bond stays physical 1.5-1.8
    #       A, never engages the ~4 A cap -> no free-energy bias). A positive value forces a legacy
    #       uniform cap instead; a negative value disables the wall (only for diagnostics).
    p.add_argument("--reactive-restraint-rmax-a", type=float, default=0.0,
                   help="Per-pair reactive-distance wall. 0 = auto per-pair cap (default, ON); "
                        ">0 = uniform cap (A); <0 = OFF (diagnostics only).")
    p.add_argument("--reactive-restraint-margin-a", type=float, default=1.0,
                   help="Per-pair margin beyond max(reactant,product) distance (A).")
    p.add_argument("--reactive-restraint-k-kcal-mol-per-a2", type=float, default=100.0)
    return p.parse_args()


def _select_platform(name: str) -> openmm.Platform:
    try:
        return openmm.Platform.getPlatformByName(name)
    except Exception:
        return openmm.Platform.getPlatformByName("CPU")


def main() -> None:
    args = parse_args()
    run_dir: Path = args.run_dir
    run_dir.mkdir(parents=True, exist_ok=True)

    bundle_dir: Path = args.bundle_path
    bundle_json = bundle_dir / "parameter_bundle.json"
    if not bundle_json.exists():
        raise FileNotFoundError(f"parameter_bundle.json not found under {bundle_dir}.")
    pme_meta_path = bundle_dir / "pme_metadata.json"
    if not pme_meta_path.exists():
        raise FileNotFoundError(f"pme_metadata.json missing in {bundle_dir}; rebuild periodic bundle.")

    # base_dir so relative paths in the bundle JSON resolve to the on-disk location.
    bundle = PreparedBundle.from_parameter_bundle_json(bundle_json, base_dir=bundle_dir)
    evb = EVBSystem.from_prepared_bundle(
        bundle,
        softpair_parameters_by_atom_type=dict(cfg.SOFTPAIR_PARAMETERS),
        reactive_morse_parameters=cfg.morse_map(),
        reactive_residue_names={"SUB"},
    )

    pme_meta = json.loads(pme_meta_path.read_text())
    cfg.finish_periodic_forces(evb, pme_meta)

    n_reactive_restrained = 0
    if args.reactive_restraint_rmax_a >= 0.0:
        if args.reactive_restraint_rmax_a > 0.0:  # legacy uniform cap (explicit)
            n_reactive_restrained = cfg.add_reactive_distance_restraint(
                evb, rmax_nm=args.reactive_restraint_rmax_a / 10.0,
                k_kcal_mol_per_a2=args.reactive_restraint_k_kcal_mol_per_a2)
            mode = f"uniform rmax={args.reactive_restraint_rmax_a} A"
        else:  # auto per-pair: max(reactant,product)+margin
            n_reactive_restrained = cfg.add_reactive_distance_restraint(
                evb, k_kcal_mol_per_a2=args.reactive_restraint_k_kcal_mol_per_a2,
                margin_a=args.reactive_restraint_margin_a)
            mode = f"per-pair (margin {args.reactive_restraint_margin_a} A)"
        print(f"[cm.replica] reactive-distance wall on {n_reactive_restrained} pair(s), "
              f"{mode}, k={args.reactive_restraint_k_kcal_mol_per_a2} kcal/mol/A^2")

    topology = evb._modellers[evb._evb_system_source_state].topology
    integrator = openmm.LangevinMiddleIntegrator(
        args.temperature_k * unit.kelvin,
        args.friction_ps / unit.picosecond,
        args.timestep_fs * unit.femtosecond,
    )
    integrator.setRandomNumberSeed(int(args.seed))
    platform = _select_platform(args.platform)
    sim = app.Simulation(topology, evb._evb_system_scaffold, integrator, platform)
    sim.context.setPositions(evb.evb_initial_positions)
    evb.set_state_lambdas(sim, args.lambda_start)
    sim.minimizeEnergy(maxIterations=500)

    (run_dir / "run_config.json").write_text(json.dumps(vars(args), indent=2, sort_keys=True, default=str))
    print(f"[cm.replica] platform={args.platform} alpha={args.alpha_kcal_mol} H12={args.hij_kcal_mol} "
          f"seed={args.seed} windows~{int(1 / abs(args.lambda_step)) + 1}", flush=True)

    pre_eq = args.pre_equilibration_steps > 0
    # Graded heat-up: 50 -> 150 -> target K (NEVER slam minimize->target in one stage;
    # the single-stage 300 K pre-eq crashed ~50% of replicas). The solute restraint ramps
    # 2->0 across the stages, holding the solute while solvent heats, then releasing it.
    heat_temps_k = (50.0, 150.0, args.temperature_k)
    heat_steps = (4000, 4000, int(args.pre_equilibration_steps))  # 2 ps, 2 ps, then full final stage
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
        coordinate_report_interval_ps=(args.save_trajectory_ps if (args.save_trajectory_ps or 0) > 0 else None),
        coordinate_topology_file=(str(run_dir / "evb_topology.pdb") if (args.save_trajectory_ps or 0) > 0 else None),
        pre_equilibration=pre_eq,
        pre_equilibration_steps=heat_steps if pre_eq else None,
        pre_equilibration_timesteps=tuple(args.timestep_fs * unit.femtosecond for _ in heat_temps_k) if pre_eq else None,
        pre_equilibration_temperatures=tuple(t * unit.kelvin for t in heat_temps_k) if pre_eq else None,
        pre_equilibration_lambda=args.lambda_start,
        pre_equilibration_random_seed=int(args.seed),
        pre_equilibration_solute_restraints=pre_eq,
        pre_equilibration_solute_restraint_k_start=(
            args.restraint_k_start_kcal_mol_per_a2 * unit.kilocalorie_per_mole / unit.angstrom**2
        ),
        pre_equilibration_solute_restraint_k_end=(
            args.restraint_k_end_kcal_mol_per_a2 * unit.kilocalorie_per_mole / unit.angstrom**2
        ),
        platform=platform,
    )

    # Headline EVB results are top-level keys (lowercase 'dg_*'); fall back to
    # the thermochemistry sub-dict for older library builds. (Reading a mistyped
    # 'dG_dagger_kcal_mol' silently returned None and made every run look
    # barrierless -- the chorismate-campaign bug.)
    thermo = analysis.get("thermochemistry", {}) if isinstance(analysis, dict) else {}
    dG = analysis.get("dg_dagger_kcal_mol", thermo.get("dg_dagger_kcal_mol")) if isinstance(analysis, dict) else None
    dG0 = analysis.get("dg0_kcal_mol", thermo.get("dg0_kcal_mol")) if isinstance(analysis, dict) else None
    result = {
        "dG_dagger": dG, "dG_0": dG0,
        "alpha": args.alpha_kcal_mol, "hij": args.hij_kcal_mol, "seed": args.seed,
        "n_reactive_restrained": n_reactive_restrained,
    }
    (run_dir / "result.json").write_text(json.dumps(result, indent=2, default=str))
    print(f"[cm.replica] dG_dagger={dG} dG_0={dG0} kcal/mol  (targets 24.5 / -13.2)", flush=True)


if __name__ == "__main__":
    main()
