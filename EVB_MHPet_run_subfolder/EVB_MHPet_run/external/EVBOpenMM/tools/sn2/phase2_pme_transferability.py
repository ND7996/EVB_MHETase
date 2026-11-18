"""Phase 2: gas -> periodic-PME transferability matrix for the SN2 study.

Generates one Slurm submission script (``phase2_pme.sh``) via
``bsc_calculations.mn5.jobArrays`` covering the **gas** anchor plus the
**periodic-PME** box-size series. The EVB tenet under test: the gas-fit
(alpha, H12) transfer unchanged into the periodic-PME box and predict the
aqueous activation free energy (experiment ~26.5 kcal/mol), converged across
box sizes (the charged -1 system has a box-size-dependent finite-size term).

Bundles (build once locally with OpenFF; see prepare_sn2_bundle.py)::

    <bundle-root>/gas/                  # gas anchor (Rung 1 regression)
    <bundle-root>/periodic_pad1.2/      # PME box series (Rung 2)
    <bundle-root>/periodic_pad1.6/
    <bundle-root>/periodic_pad2.0/

Usage (MN5 login node or a local mirror with bsc_calculations)::

    python tools/sn2/phase2_pme_transferability.py \\
        --output-root outputs/sn2/phase2 \\
        --bundle-root /gpfs/projects/bsc72/mfloor/sn2_pme_campaign/bundles \\
        --n-replicas 5 --partition acc_bscls --time-hours 24 \\
        --hij-kcal-mol <FITTED> --alpha-kcal-mol 0.0
    # then on MN5: sbatch phase2_pme.sh

IMPORTANT: supply the (alpha, H12) from the *converged* gas fit
(fit_sn2_gas_parameters.py, target dG-dagger = 13.9 kcal/mol). The defaults are
placeholders -- a pre-fit pass will not reproduce experiment.
"""

from __future__ import annotations

import argparse
from pathlib import PurePosixPath

from _orchestrator import (
    DEFAULT_PYTHON_EXECUTABLE,
    periodic_series_specs,
    production_matrix_specs,
    submit_via_bsc_calculations,
)

SEED_BASE = 200_000


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output-root", type=PurePosixPath, required=True)
    p.add_argument("--bundle-root", type=PurePosixPath, required=True,
                   help="Parent of gas/ and periodic_pad*/ prepared bundles.")
    p.add_argument("--n-replicas", type=int, default=5)
    p.add_argument("--pme-paddings-nm", type=float, nargs="+", default=[1.2, 1.6, 2.0])
    p.add_argument("--include-gas", action="store_true", default=True,
                   help="Include the gas anchor cell (Rung 1). On by default.")
    p.add_argument("--no-gas", dest="include_gas", action="store_false")

    # Production knobs.
    p.add_argument("--production-ps-per-window", type=float, default=100.0)
    p.add_argument("--equilibration-ps", type=float, default=20.0,
                   help="One-time pre-equilibration before the first window.")
    p.add_argument("--per-window-equilibration-ps", type=float, default=50.0,
                   help="Per-window equilibration discarded before sampling. The solvated "
                        "charged SN2 needs tens of ps/window (Phase-0 lesson); the run_sn2_replica "
                        "default of 0.2 ps leaves the solvent un-equilibrated and the profile diverges.")
    p.add_argument("--restraint-k-kcal-mol-per-a2", type=float, default=0.5)
    p.add_argument("--timestep-fs", type=float, default=1.0)

    # Fitted EVB coupling (supply from the converged gas fit).
    p.add_argument("--alpha-kcal-mol", type=float, default=0.0)
    p.add_argument("--hij-kcal-mol", type=float, default=5.0)

    # Lambda schedule. Avoid the extremes 1.0/0.0: there the inactive-state Morse is
    # off and the soft-pair repulsive, so the reactive ion dissociates. 0.95->0.05.
    p.add_argument("--lambda-start", type=float, default=0.95)
    p.add_argument("--lambda-end", type=float, default=0.05)
    p.add_argument("--lambda-step", type=float, default=-0.02)

    # Production reactive-distance restraint (keeps the complex intact).
    p.add_argument("--reactive-restraint-rmax-a", type=float, default=3.2)
    p.add_argument("--reactive-restraint-k-kcal-mol-per-a2", type=float, default=10.0)

    # Gap-coordinate binning. The solvated gap spans ~600 kcal/mol, so 40 bins
    # (run_sn2_replica default) is too coarse; 100-200 resolves the PMF.
    p.add_argument("--n-gap-bins", type=int, default=150)
    p.add_argument("--min-points-per-bin", type=int, default=3)

    # Slurm.
    p.add_argument("--partition", default="acc_bscls", choices=["acc_bscls", "acc_debug"])
    p.add_argument("--time-hours", type=int, default=24)
    p.add_argument("--cpus-per-task", type=int, default=20)
    p.add_argument("--gpus", type=int, default=1)
    p.add_argument("--account", default="bsc72")
    p.add_argument("--pythonpath", action="append", default=[])
    p.add_argument("--group-jobs-by", type=int, default=1,
                   help="1 replica per array task (GPU contention / time-limit lesson).")
    p.add_argument("--python-executable", default=DEFAULT_PYTHON_EXECUTABLE)
    return p.parse_args()


def _ps_to_steps(ps: float, timestep_fs: float) -> int:
    return int(round(ps * 1000.0 / timestep_fs))


def main() -> None:
    args = parse_args()
    production_steps = _ps_to_steps(args.production_ps_per_window, args.timestep_fs)
    pre_equilibration_steps = _ps_to_steps(args.equilibration_ps, args.timestep_fs)
    per_window_equilibration_steps = _ps_to_steps(args.per_window_equilibration_ps, args.timestep_fs)

    fixed_overrides = (
        "--production-steps", str(production_steps),
        "--equilibration-steps", str(per_window_equilibration_steps),
        "--pre-equilibration-steps", str(pre_equilibration_steps),
        "--restraint-k-start-kcal-mol-per-a2", str(args.restraint_k_kcal_mol_per_a2),
        "--restraint-k-end-kcal-mol-per-a2", "0.0",
        "--timestep-fs", str(args.timestep_fs),
        "--alpha-kcal-mol", str(args.alpha_kcal_mol),
        "--hij-kcal-mol", str(args.hij_kcal_mol),
        "--lambda-start", str(args.lambda_start),
        "--lambda-end", str(args.lambda_end),
        "--lambda-step", str(args.lambda_step),
        "--reactive-restraint-rmax-a", str(args.reactive_restraint_rmax_a),
        "--reactive-restraint-k-kcal-mol-per-a2", str(args.reactive_restraint_k_kcal_mol_per_a2),
        "--n-gap-bins", str(args.n_gap_bins),
        "--min-points-per-bin", str(args.min_points_per_bin),
    )

    specs = []
    if args.include_gas:
        specs += production_matrix_specs(
            output_root_rel=args.output_root,
            bundle_root_rel=args.bundle_root,
            environments=("gas",),
            n_replicas=args.n_replicas,
            seed_base=SEED_BASE,
            fixed_overrides=fixed_overrides,
            python_executable=args.python_executable,
        )
    specs += periodic_series_specs(
        output_root_rel=args.output_root,
        bundle_root_rel=args.bundle_root,
        paddings_nm=args.pme_paddings_nm,
        n_replicas=args.n_replicas,
        seed_base=SEED_BASE,
        fixed_overrides=fixed_overrides,
        python_executable=args.python_executable,
    )

    submit_via_bsc_calculations(
        specs=specs,
        script_name="phase2_pme.sh",
        job_name="sn2-pme",
        partition=args.partition,
        time_hours=args.time_hours,
        gpus=args.gpus,
        cpus_per_task=args.cpus_per_task,
        account=args.account,
        pythonpath=args.pythonpath or None,
        group_jobs_by=args.group_jobs_by,
    )


if __name__ == "__main__":
    main()
