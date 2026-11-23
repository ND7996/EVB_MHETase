"""Phase 0 convergence sweeps for the SN2 transferability study.

Generates three Slurm submission scripts (one per sweep) via
``bsc_calculations.mn5.jobArrays``. Intended to be run on an MN5 login node
(or a local mirror that has ``bsc_calculations`` installed) from the repo
root::

    python tools/sn2/phase0_sweeps.py \\
        --output-root outputs/sn2/phase0 \\
        --bundle-root /gpfs/.../sn2_bundle \\
        --partition acc_bscls --time-hours 24

Then on MN5::

    sbatch phase0_sweep_A.sh
    sbatch phase0_sweep_B.sh
    sbatch phase0_sweep_C.sh

All sweeps run on the aqueous cell with 5 replicas per point, per
``docs/sn2_transferability_study.md`` section 4. The reactive soft-pair
is now part of the base EVBSystem build (Q6-parity default), so there is
no per-lane axis at this stage of the study.
"""

from __future__ import annotations

import argparse
from pathlib import PurePosixPath

from _orchestrator import (
    DEFAULT_PYTHON_EXECUTABLE,
    ReplicaSpec,
    submit_via_bsc_calculations,
    sweep_specs,
)

# Protocol values from docs/sn2_transferability_study.md section 4.
SWEEP_A_PRODUCTION_PS = (1, 10, 50, 100, 300)
SWEEP_B_EQUILIBRATION_PS = (500, 2000, 10000, 20000)  # 0.5, 2, 10, 20 ns
SWEEP_C_RESTRAINT_K = (0.1, 0.5, 1.0, 3.0)  # kcal/mol/A^2

N_REPLICAS_PER_POINT = 5
SEED_BASE = 1000

PHASE0_ENVIRONMENT = "aqueous"

TIMESTEP_FS = 1.0


def _ps_to_steps(ps: float) -> int:
    return int(round(ps * 1000.0 / TIMESTEP_FS))


def sweep_a(output_root: PurePosixPath, bundle_root: PurePosixPath, python_executable: str) -> list[ReplicaSpec]:
    """Sweep A: production sampling time per window."""
    return sweep_specs(
        output_root_rel=output_root / "sweep_A_sampling",
        bundle_root_rel=bundle_root,
        environment=PHASE0_ENVIRONMENT,
        scan_flag="--production-steps",
        scan_values=tuple(_ps_to_steps(ps) for ps in SWEEP_A_PRODUCTION_PS),
        n_replicas=N_REPLICAS_PER_POINT,
        seed_base=SEED_BASE,
        fixed_overrides=(
            "--pre-equilibration-steps", str(_ps_to_steps(10_000)),  # 10 ns floor
            "--restraint-k-start-kcal-mol-per-a2", "0.5",
            "--restraint-k-end-kcal-mol-per-a2", "0.0",
        ),
        python_executable=python_executable,
    )


def sweep_b(output_root: PurePosixPath, bundle_root: PurePosixPath, python_executable: str) -> list[ReplicaSpec]:
    """Sweep B: equilibration length before window 1."""
    return sweep_specs(
        output_root_rel=output_root / "sweep_B_equilibration",
        bundle_root_rel=bundle_root,
        environment=PHASE0_ENVIRONMENT,
        scan_flag="--pre-equilibration-steps",
        scan_values=tuple(_ps_to_steps(ps) for ps in SWEEP_B_EQUILIBRATION_PS),
        n_replicas=N_REPLICAS_PER_POINT,
        seed_base=SEED_BASE + 10_000,
        fixed_overrides=(
            "--production-steps", str(_ps_to_steps(100)),  # 100 ps floor
            "--restraint-k-start-kcal-mol-per-a2", "0.5",
            "--restraint-k-end-kcal-mol-per-a2", "0.0",
        ),
        python_executable=python_executable,
    )


def sweep_c(output_root: PurePosixPath, bundle_root: PurePosixPath, python_executable: str) -> list[ReplicaSpec]:
    """Sweep C: position-restraint spring constant on reactive atoms."""
    return sweep_specs(
        output_root_rel=output_root / "sweep_C_restraint_k",
        bundle_root_rel=bundle_root,
        environment=PHASE0_ENVIRONMENT,
        scan_flag="--restraint-k-start-kcal-mol-per-a2",
        scan_values=SWEEP_C_RESTRAINT_K,
        n_replicas=N_REPLICAS_PER_POINT,
        seed_base=SEED_BASE + 20_000,
        fixed_overrides=(
            "--production-steps", str(_ps_to_steps(100)),
            "--pre-equilibration-steps", str(_ps_to_steps(10_000)),
            "--restraint-k-end-kcal-mol-per-a2", "0.0",
        ),
        python_executable=python_executable,
    )


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--output-root",
        type=PurePosixPath,
        required=True,
        help="Replica output root, **relative to repo root**. Written inside each job.",
    )
    p.add_argument(
        "--bundle-root",
        type=PurePosixPath,
        required=True,
        help=(
            "Path to the parent of the prepared bundle subdirs (gas/ and aqueous/). "
            "Each generated command appends '<env>' to this path for --bundle-path. "
            "Build via tools/sn2/prepare_sn2_bundle.py before running this script."
        ),
    )
    p.add_argument("--partition", default="acc_bscls", choices=["acc_bscls", "acc_debug"])
    p.add_argument("--time-hours", type=int, default=24)
    p.add_argument("--cpus-per-task", type=int, default=8)
    p.add_argument("--gpus", type=int, default=1)
    p.add_argument("--account", default="bsc72")
    p.add_argument(
        "--pythonpath",
        action="append",
        default=[],
        help="Extra PYTHONPATH entries to propagate into the Slurm job (repeatable).",
    )
    p.add_argument(
        "--group-jobs-by",
        type=int,
        default=None,
        help="Group N replicas per array task (useful when queued-task caps bite).",
    )
    p.add_argument(
        "--python-executable",
        default=DEFAULT_PYTHON_EXECUTABLE,
        help=(
            "Absolute path to python with openmm + evbopenmm installed. "
            "Defaults to the BSC openmm_cuda env path. Compute nodes don't "
            "source ``.bashrc``, so we can't rely on PATH-based python."
        ),
    )
    return p.parse_args()


def main() -> None:
    args = parse_args()

    sweeps: dict[str, list[ReplicaSpec]] = {
        "A": sweep_a(args.output_root, args.bundle_root, args.python_executable),
        "B": sweep_b(args.output_root, args.bundle_root, args.python_executable),
        "C": sweep_c(args.output_root, args.bundle_root, args.python_executable),
    }

    for name, specs in sweeps.items():
        submit_via_bsc_calculations(
            specs=specs,
            script_name=f"phase0_sweep_{name}.sh",
            job_name=f"sn2-p0-{name}",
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
