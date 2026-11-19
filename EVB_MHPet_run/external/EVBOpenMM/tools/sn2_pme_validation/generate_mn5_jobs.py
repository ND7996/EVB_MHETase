#!/usr/bin/env python3
"""Generate the MN5-ACC SLURM array for the SN2 gas-vs-PME validation.

One array task = one (mode, replica). Honors the MN5 pipeline conventions:
absolute env-python (no source-activate in batch), 1 replica per task
(group_jobs_by=1), cpus_per_task>=20 on acc, 1 GPU per task. Uses
bsc_calculations.mn5 — never a hand-rolled #SBATCH header.

Run locally to emit ``run_validation.sh``, then rsync the tools/sn2_pme_validation
directory (and the QM morse JSON) to /gpfs/projects/bsc72/mfloor/ and submit.
The cluster env must provide evbopenmm + openmm(+CUDA); the OpenFF parameter cache
under the tutorial outputs avoids OpenFF at runtime if complete.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]


def build_jobs(env_python: str, qm_json: str | None, output_dir: str, n_replicas: int, modes: list[str]) -> list[str]:
    jobs: list[str] = []
    qm_arg = f" --qm-json {qm_json}" if qm_json else ""
    for mode in modes:
        for rep in range(n_replicas):
            jobs.append(
                f"{env_python} run_window.py --mode {mode} --replica {rep} "
                f"--output-dir {output_dir}{qm_arg}"
            )
    return jobs


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--env-python", required=True,
                   help="Absolute path to the cluster env python (evbopenmm+openmm+CUDA).")
    p.add_argument("--qm-json", default=None, help="Morse fitter JSON (relative to run dir).")
    p.add_argument("--output-dir", default="profiles")
    p.add_argument("--n-replicas", type=int, default=5)
    p.add_argument("--bsc-calculations", default="/home/martin/repos/bsc_calculations",
                   help="Path to bsc_calculations for local script generation.")
    p.add_argument("--time-h", type=int, default=24)
    args = p.parse_args()

    sys.path.insert(0, args.bsc_calculations)
    from bsc_calculations import mn5  # noqa: E402

    # Import the config's mode list without pulling in openmm-heavy build deps.
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from config import DEFAULT  # noqa: E402

    jobs = build_jobs(
        env_python=args.env_python,
        qm_json=args.qm_json,
        output_dir=args.output_dir,
        n_replicas=args.n_replicas,
        modes=DEFAULT.modes,
    )

    mn5.jobArrays(
        jobs,
        script_name="run_validation.sh",
        job_name="sn2_evb_val",
        partition="acc_bscls",
        account="bsc72",
        gpus=1,
        cpus_per_task=20,
        time=(args.time_h, 0),
        group_jobs_by=1,   # 1 replica per array task (GPU contention / time-limit lesson)
    )
    print(f"[generate_mn5_jobs] wrote run_validation.sh with {len(jobs)} tasks "
          f"({len(DEFAULT.modes)} modes x {args.n_replicas} replicas).")


if __name__ == "__main__":
    main()
