"""Emit the MN5-gp Slurm array for the chorismate->prephenate QM reference (Stage A).
Mirrors tools/sn2/qm_reference/make_slurm.py. One array task per run dir; each
cd's into runs_stageA/<dir> (anchored to $SLURM_SUBMIT_DIR) and runs ORCA via run.sh.
Submit from the staged dir on MN5:  sbatch run_cm_qm_stageA.sh"""
from __future__ import annotations
import argparse
from pathlib import Path

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--runs-dir", type=Path, default=Path("runs_stageA"))
    p.add_argument("--script-name", default="run_cm_qm_stageA.sh")
    p.add_argument("--partition", default="gp_bscls", choices=["gp_bscls", "gp_debug"])
    p.add_argument("--nprocs", type=int, default=16)   # == ORCA %pal nprocs == Slurm ntasks (pure-MPI)
    p.add_argument("--time-hours", type=int, default=24)
    p.add_argument("--only", nargs="*", default=None)
    a = p.parse_args()
    dirs = (a.runs_dir / "run_dirs.txt").read_text().split()
    if a.only:
        dirs = [d for d in dirs if d in set(a.only)] or SystemExit("--only matched nothing")
    jobs = [f"cd ${{SLURM_SUBMIT_DIR}}/{a.runs_dir.name}/{d} && bash run.sh" for d in dirs]
    from bsc_calculations import mn5
    mn5.jobArrays(jobs=jobs, script_name=a.script_name, job_name="cm_qm",
                  program="orca", partition=a.partition, ntasks=a.nprocs,
                  time=a.time_hours, group_jobs_by=1, account="bsc72")
    print(f"[cm_qm] wrote {a.script_name} with {len(jobs)} ORCA jobs: {dirs}")

if __name__ == "__main__":
    main()
