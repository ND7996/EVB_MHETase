"""Replica-spec builder shared by Phase-0 and Phase-1 scripts.

All scripts target MareNostrum-5 ACC and submit jobs via
``bsc_calculations.mn5.jobArrays``. There is no local execution path.

The orchestrators:

1. Build a list of command strings (one per replica), each of which is a
   complete ``python tools/sn2/run_sn2_replica.py ...`` invocation
   with paths **relative to the repo root**. The submission script is
   expected to be launched from the repo root on MN5.
2. Hand the command list to ``bsc_calculations.mn5.jobArrays`` with
   ``program="openmm"`` (which auto-activates the BSC openmm_cuda env and
   loads the right modules).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import PurePosixPath
from typing import Iterable, Literal, Sequence

Environment = Literal["gas", "aqueous", "periodic"]

# Path to the replica script, **relative to the repo root** -- preserved
# verbatim in the emitted Slurm commands (MN5 may use a different FS root).
REPLICA_SCRIPT_REL = PurePosixPath("tools/sn2/run_sn2_replica.py")

# Default python interpreter for Slurm-launched replicas. Must be an
# absolute path to a python that has openmm + evbopenmm installed,
# because compute nodes don't source ``.bashrc`` and ``source activate``
# inside the bsc_calculations-generated Slurm preamble silently leaves
# the system python on PATH. The BSC openmm_cuda env path is the right
# default for MN5; override with ``--python-executable`` for other envs.
DEFAULT_PYTHON_EXECUTABLE = "/gpfs/projects/bsc72/conda_envs/openmm_cuda/bin/python"


@dataclass(frozen=True)
class ReplicaSpec:
    run_dir_rel: PurePosixPath
    environment: Environment
    seed: int
    bundle_root: PurePosixPath
    overrides: tuple[str, ...] = field(default_factory=tuple)
    python_executable: str = DEFAULT_PYTHON_EXECUTABLE
    # Bundle sub-directory under ``bundle_root``. Defaults to ``environment`` (gas,
    # aqueous), but the periodic env has one bundle per box size
    # (``periodic_pad1.2`` ...), so the subdir is decoupled from the --environment
    # value passed to run_sn2_replica.
    bundle_subdir: str | None = None

    def to_command(self) -> str:
        """Render the replica as a single-line shell command (relative paths)."""
        bundle_path = self.bundle_root / (self.bundle_subdir or self.environment)
        parts: list[str] = [
            self.python_executable,
            str(REPLICA_SCRIPT_REL),
            "--environment",
            self.environment,
            "--bundle-path",
            str(bundle_path),
            "--run-dir",
            str(self.run_dir_rel),
            "--seed",
            str(self.seed),
            *self.overrides,
        ]
        return " ".join(parts)


def sweep_specs(
    *,
    output_root_rel: PurePosixPath,
    bundle_root_rel: PurePosixPath,
    environment: Environment,
    scan_flag: str,
    scan_values: Iterable[float | int],
    n_replicas: int,
    seed_base: int,
    fixed_overrides: Sequence[str] = (),
    python_executable: str = DEFAULT_PYTHON_EXECUTABLE,
) -> list[ReplicaSpec]:
    """Build replica specs for a one-knob convergence scan.

    Directory layout (relative to run-time cwd, typically repo root on MN5)::

        output_root_rel / sweep_{flag}_{value} / rep_{NNN} /
    """
    specs: list[ReplicaSpec] = []
    flag_label = scan_flag.lstrip("-").replace("--", "")
    for value in scan_values:
        value_label = str(value).replace(".", "p")
        point_root = output_root_rel / f"sweep_{flag_label}_{value_label}"
        for replica_index in range(n_replicas):
            specs.append(
                ReplicaSpec(
                    run_dir_rel=point_root / f"rep_{replica_index:03d}",
                    environment=environment,
                    seed=seed_base + replica_index,
                    bundle_root=bundle_root_rel,
                    overrides=tuple(fixed_overrides) + (scan_flag, str(value)),
                    python_executable=python_executable,
                )
            )
    return specs


def production_matrix_specs(
    *,
    output_root_rel: PurePosixPath,
    bundle_root_rel: PurePosixPath,
    environments: Sequence[Environment],
    n_replicas: int,
    seed_base: int,
    fixed_overrides: Sequence[str] = (),
    python_executable: str = DEFAULT_PYTHON_EXECUTABLE,
) -> list[ReplicaSpec]:
    """Build replica specs for production -- one cell per environment.

    Directory layout::

        output_root_rel / env_{env} / rep_{NNN} /
    """
    specs: list[ReplicaSpec] = []
    for environment in environments:
        cell_root = output_root_rel / f"env_{environment}"
        for replica_index in range(n_replicas):
            specs.append(
                ReplicaSpec(
                    run_dir_rel=cell_root / f"rep_{replica_index:03d}",
                    environment=environment,
                    seed=seed_base + replica_index,
                    bundle_root=bundle_root_rel,
                    overrides=tuple(fixed_overrides),
                    python_executable=python_executable,
                )
            )
    return specs


def periodic_series_specs(
    *,
    output_root_rel: PurePosixPath,
    bundle_root_rel: PurePosixPath,
    paddings_nm: Sequence[float],
    n_replicas: int,
    seed_base: int,
    fixed_overrides: Sequence[str] = (),
    python_executable: str = DEFAULT_PYTHON_EXECUTABLE,
) -> list[ReplicaSpec]:
    """Build replica specs for the periodic-PME box-size series.

    One bundle per padding (``periodic_pad{p}``), all run with --environment periodic.
    Directory layout::

        output_root_rel / pme_pad{p} / rep_{NNN} /
    """
    specs: list[ReplicaSpec] = []
    for padding in paddings_nm:
        value_label = f"{padding:.1f}"
        subdir = f"periodic_pad{value_label}"
        cell_root = output_root_rel / f"pme_pad{value_label.replace('.', 'p')}"
        for replica_index in range(n_replicas):
            specs.append(
                ReplicaSpec(
                    run_dir_rel=cell_root / f"rep_{replica_index:03d}",
                    environment="periodic",
                    seed=seed_base + replica_index,
                    bundle_root=bundle_root_rel,
                    bundle_subdir=subdir,
                    overrides=tuple(fixed_overrides),
                    python_executable=python_executable,
                )
            )
    return specs


def submit_via_bsc_calculations(
    *,
    specs: Sequence[ReplicaSpec],
    script_name: str,
    job_name: str,
    partition: str,
    time_hours: int,
    gpus: int = 1,
    cpus_per_task: int = 8,
    account: str = "bsc72",
    pythonpath: Sequence[str] | None = None,
    group_jobs_by: int | None = None,
) -> None:
    """Write an MN5 Slurm submission script via ``bsc_calculations.mn5.jobArrays``.

    Parameters mirror the subset of ``jobArrays`` knobs that matter here.
    ``program="openmm"`` is hard-coded so the BSC openmm_cuda conda env and
    matching cuda module are loaded automatically.
    """
    try:
        from bsc_calculations import mn5
    except ImportError as exc:  # pragma: no cover -- MN5 login nodes have this.
        raise ImportError(
            "bsc_calculations not available. Run this script in an environment "
            "with bsc_calculations installed (e.g. on MN5 or in the MN5-mirror "
            "local env)."
        ) from exc

    commands = [spec.to_command() for spec in specs]
    mn5.jobArrays(
        jobs=commands,
        script_name=script_name,
        job_name=job_name,
        program="openmm",
        partition=partition,
        time=time_hours,
        gpus=gpus,
        cpus_per_task=cpus_per_task,
        account=account,
        pythonpath=list(pythonpath) if pythonpath else None,
        group_jobs_by=group_jobs_by,
    )
    print(f"[sn2.orch] wrote {script_name} with {len(commands)} jobs")
