"""Emit the MN5-gp Slurm array for the SN2 ORCA QM reference.

Reads ``runs/run_dirs.txt`` (written by build_qm_inputs.py) and produces one
array task per run dir via ``bsc_calculations.mn5.jobArrays(program='orca')``.
Each task cd's into its run dir (anchored to $SLURM_SUBMIT_DIR) and runs ORCA.

Submit from the staged directory on MN5 (the parent of runs/):
    sbatch run_qm_reference.sh
Smoke first (1-2 cheap jobs) with --jobs-range, e.g. gas_ch3cl / gas_ts.
"""
from __future__ import annotations

import argparse
from pathlib import Path


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--runs-dir", type=Path, default=Path("tools/sn2/qm_reference/runs"))
    p.add_argument("--script-name", default="tools/sn2/qm_reference/run_qm_reference.sh")
    p.add_argument("--partition", default="gp_bscls", choices=["gp_bscls", "gp_debug"])
    p.add_argument("--nprocs", type=int, default=8,
                   help="ORCA %pal nprocs == number of MPI ranks == Slurm --ntasks. "
                        "ORCA is pure-MPI, so each rank is its own task (1 cpu/task); "
                        "ntasks=1+cpus-per-task=N makes OpenMPI see only 1 slot -> GTOInt abort.")
    p.add_argument("--time-hours", type=int, default=24)
    p.add_argument("--only", nargs="*", default=None,
                   help="Subset of run-dir names (e.g. gas_ch3cl gas_ts) for a smoke.")
    args = p.parse_args()

    run_dirs = (args.runs_dir / "run_dirs.txt").read_text().split()
    if args.only:
        run_dirs = [d for d in run_dirs if d in set(args.only)]
        if not run_dirs:
            raise SystemExit(f"--only matched no run dirs; available: {run_dirs}")

    # Anchor to $SLURM_SUBMIT_DIR/runs/<dir> (relative paths only, per house rules).
    # run.sh chains the separate ORCA stages (opt -> dlpno [-> irc]) as independent
    # processes -- ORCA $new_job inheritance makes a single stacked input unusable.
    jobs = [f"cd ${{SLURM_SUBMIT_DIR}}/runs/{d} && bash run.sh"
            for d in run_dirs]

    from bsc_calculations import mn5
    mn5.jobArrays(
        jobs=jobs,
        script_name=args.script_name,
        job_name="sn2_qm",
        program="orca",
        partition=args.partition,
        ntasks=args.nprocs,
        time=args.time_hours,
        group_jobs_by=1,
        account="bsc72",
    )
    print(f"[qm_ref] wrote {args.script_name} with {len(jobs)} ORCA jobs:")
    for d in run_dirs:
        print(f"  - {d}")


if __name__ == "__main__":
    main()
