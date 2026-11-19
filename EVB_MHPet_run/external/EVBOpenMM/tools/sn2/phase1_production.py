"""Phase 1 production matrix for the SN2 transferability study.

Generates one Slurm submission script (``phase1_production.sh``) via
``bsc_calculations.mn5.jobArrays`` covering the gas + aqueous environments
at the Phase-0-chosen protocol values. The reactive soft-pair is now
unconditional in the EVBSystem build, so the per-FF lane axis is deferred
until a non-OpenFF parameter source (e.g. OPLS) is actually wired up; the
two cells per replica below correspond to environments only.

Usage (run on MN5 login node or a local mirror with ``bsc_calculations``)::

    python tools/sn2/phase1_production.py \\
        --output-root outputs/sn2/phase1 \\
        --bundle-root /gpfs/.../sn2_bundle \\
        --n-replicas 30 \\
        --partition acc_bscls --time-hours 48 \\
        --hij-kcal-mol 5.0 --alpha-kcal-mol 0.0

    # then on MN5:
    sbatch phase1_production.sh

The fitted ``(alpha, H12)`` pair is a single choice used across both
environments (the transferability claim: gas-fit parameters predict aqueous
without refitting). Leave defaults for a pre-fit pass.
"""

from __future__ import annotations

import argparse
from pathlib import PurePosixPath

from _orchestrator import (
    DEFAULT_PYTHON_EXECUTABLE,
    production_matrix_specs,
    submit_via_bsc_calculations,
)

ENVIRONMENTS = ("gas", "aqueous")

SEED_BASE = 100_000


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output-root", type=PurePosixPath, required=True)
    p.add_argument(
        "--bundle-root",
        type=PurePosixPath,
        required=True,
        help="Parent of the gas/ and aqueous/ prepared bundles. See prepare_sn2_bundle.py.",
    )
    p.add_argument("--n-replicas", type=int, default=30)

    # Production knobs chosen from Phase 0. Defaults match rule-of-thumb floors.
    p.add_argument("--production-ps-per-window", type=float, default=100.0)
    p.add_argument("--equilibration-ps", type=float, default=10_000.0)
    p.add_argument("--restraint-k-kcal-mol-per-a2", type=float, default=0.5)
    p.add_argument("--timestep-fs", type=float, default=1.0)

    # Fitted EVB coupling.
    p.add_argument("--alpha-kcal-mol", type=float, default=0.0)
    p.add_argument("--hij-kcal-mol", type=float, default=5.0)

    # Lambda schedule (protocol: 51 equally spaced, step -0.02).
    p.add_argument("--lambda-start", type=float, default=1.0)
    p.add_argument("--lambda-end", type=float, default=0.0)
    p.add_argument("--lambda-step", type=float, default=-0.02)

    # Slurm.
    p.add_argument("--partition", default="acc_bscls", choices=["acc_bscls", "acc_debug"])
    p.add_argument("--time-hours", type=int, default=48)
    p.add_argument("--cpus-per-task", type=int, default=8)
    p.add_argument("--gpus", type=int, default=1)
    p.add_argument("--account", default="bsc72")
    p.add_argument("--pythonpath", action="append", default=[])
    p.add_argument("--group-jobs-by", type=int, default=None)
    p.add_argument(
        "--python-executable",
        default=DEFAULT_PYTHON_EXECUTABLE,
        help=(
            "Absolute path to python with openmm + evbopenmm installed. "
            "Defaults to the BSC openmm_cuda env path."
        ),
    )

    return p.parse_args()


def _ps_to_steps(ps: float, timestep_fs: float) -> int:
    return int(round(ps * 1000.0 / timestep_fs))


def main() -> None:
    args = parse_args()

    production_steps = _ps_to_steps(args.production_ps_per_window, args.timestep_fs)
    pre_equilibration_steps = _ps_to_steps(args.equilibration_ps, args.timestep_fs)

    fixed_overrides = (
        "--production-steps", str(production_steps),
        "--pre-equilibration-steps", str(pre_equilibration_steps),
        "--restraint-k-start-kcal-mol-per-a2", str(args.restraint_k_kcal_mol_per_a2),
        "--restraint-k-end-kcal-mol-per-a2", "0.0",
        "--timestep-fs", str(args.timestep_fs),
        "--alpha-kcal-mol", str(args.alpha_kcal_mol),
        "--hij-kcal-mol", str(args.hij_kcal_mol),
        "--lambda-start", str(args.lambda_start),
        "--lambda-end", str(args.lambda_end),
        "--lambda-step", str(args.lambda_step),
    )

    specs = production_matrix_specs(
        output_root_rel=args.output_root,
        bundle_root_rel=args.bundle_root,
        environments=ENVIRONMENTS,
        n_replicas=args.n_replicas,
        seed_base=SEED_BASE,
        fixed_overrides=fixed_overrides,
        python_executable=args.python_executable,
    )

    submit_via_bsc_calculations(
        specs=specs,
        script_name="phase1_production.sh",
        job_name="sn2-p1",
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
