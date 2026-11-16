# Longer MHETase simulations on a cluster

This folder extends the **new lab Gaussian/Amber classical endpoint route** in `WT_OpenMM_Start`. The supplied enzyme is MHETase, not a PETase. The existing tests established finite energies/forces and 0.05 ps restrained execution for R and P; they did not establish equilibration or reactive EVB readiness.

## What the cluster needs

- A shared checkout of this repository, including the lab `.lib`/`.frcmod`/Gaussian inputs and `inputs/coordinates/`. Generated Systems are recreated there, not pulled from Git.
- The `mhetase-lab-openmm` environment from `../environment_lab.yml`: Python 3.12, OpenMM 8.4, NumPy, ParmEd, NetworkX and Biopython. No Gaussian, AmberTools or Voth compiler is required to run these supplied classical parameters.
- For the GPU template: one supported NVIDIA GPU, a compatible driver and an OpenMM CUDA platform that can create a Context on a compute node. Follow the cluster's module/runtime instructions. CPU mode works too, but requires editing the JSON platform and removing the GPU resource directive.
- Shared storage for both prepared endpoints, DCD/energy files and checkpoints. Keep generated `runs/` outside Git. A trajectory frame for all 84,829 atoms is about 1 MB before filesystem overhead.
- The site's scheduler, account, partition and wall-time limits. The supplied job is a **SLURM template**; adapt its account/partition and `--gpus` directive (some sites use `--gres=gpu:1`). For PBS/LSF, translate the resource directives and submission-directory variable.

## Review before extending the simulation

Confirm calcium treatment with the lab: supplied structures omit calcium present in 6QZ4. Review intended pH, TPA/His protonation and fragment-charge provenance; the Gaussian logs show MK/ESP, not a documented subsequent RESP fit. Inspect the geometry and bounded-minimization results. See [the audit](../docs/LAB_GAUSSIAN_AMBER_AUDIT.md).

A longer run with the current restraints is a **restrained stability pilot**. Scientific production needs an appropriate, checked relaxation/heating/equilibration protocol, decisions about restraint release and ensemble/box treatment, and independent replicas. Do not infer equilibrium simply from finite energies or a longer trajectory.

## Submit a 10 ps restrained GPU pilot

On the cluster, from the repository root, install the environment once on a node where package installation is allowed:

```bash
cd WT_OpenMM_Start
conda env create -f environment_lab.yml
conda activate mhetase-lab-openmm
```

If already installed, activate it. Edit the scheduler resource directives in `cluster/lab_endpoint.slurm`, then submit **from `WT_OpenMM_Start`**:

```bash
sbatch --export=ALL,MHETASE_PYTHON="$(command -v python)" cluster/lab_endpoint.slurm
```

The job prepares both endpoints if `runs/lab_cluster_10ps/` does not exist, then runs R using `cluster/lab_10ps.json`: at most 2,000 minimizer iterations, 40,000 steps at 0.25 fs = **10 ps**, 300 K, heavy-solute restraints of 1,000 kJ/mol/nm². It does not extend the earlier 0.05 ps trajectory; it initializes a fresh run. The minimization cap does not demonstrate convergence. The default 24-hour request is an allocation template, not a runtime guarantee; benchmark on the actual GPU.

For P, after preparation has completed:

```bash
sbatch --export=ALL,MHETASE_PYTHON="$(command -v python)",MHETASE_STATE=P cluster/lab_endpoint.slurm
```

Do not launch two jobs into the same endpoint output directory. For a new experiment, export a new `MHETASE_RUN_DIR` (for example `runs/lab_cluster_10ps_02`) at submission. Preserve incomplete output folders for inspection. The script stops if an existing preparation is incomplete or the endpoint's `short_run/` already exists.

Monitor with `squeue -u "$USER"`, the scheduler log `slurm-mhetase-lab-JOBID.out`, and the growing endpoint `energy.csv`. Successful output is under `runs/lab_cluster_10ps/solvated/R/short_run/` (or P): `trajectory.dcd`, `energy.csv`, `final.pdb`, `checkpoint.chk`, `summary.json`. Load that endpoint's `solvated/R/start.pdb` as the DCD topology. Check forces, temperature, geometry and timing before increasing duration.

## Which parameters change the length?

Edit **`cluster/lab_10ps.json`**, not the archived Amber/Psi4 configurations. The schema name is retained for compatibility with the current classical runner.

| Desired nominal MD time | `steps` at 0.25 fs |
|---|---:|
| 1 ps | 4,000 |
| 10 ps (supplied pilot) | 40,000 |
| 100 ps | 400,000 |
| 1 ns | 4,000,000 |
| 10 ns | 40,000,000 |

`report_interval` controls DCD/CSV frequency in steps: 1,000 means every 0.25 ps. Increase it for long runs to control storage. `minimize_max_iterations` controls only the minimization budget. Keep `timestep_fs` at or below 0.25 for the current flexible-water candidate; do not jump to 2 fs without rebuilding and validating a compatible constraint/integration model. Changing `seed` gives new initial velocities; repeated independent calculations require distinct output roots. R/P are different chemical states, not two replicas of one state.

## Wall-time limits and continuation: current limitation

**The current runner saves its checkpoint only at successful completion and has no resume/load-checkpoint command.** DCD/CSV may be partial after a timeout, but submitting again does not continue from them. The template therefore supports a fresh, bounded pilot; it is not a multi-job production driver. Request enough time for the pilot based on a benchmark.

Before multi-day/ns production, implement and validate periodic checkpoints, a restart command, segmented trajectory/energy output and configuration/System/platform compatibility checks. A continuation must preserve velocities, integrator state, step/time and the same restrained System; it must not repeat minimization or reinitialize velocities. OpenMM binary checkpoints require a compatible OpenMM version and platform/hardware. Use a portable State plus a documented reinitialization protocol if migrating hardware; that is not an exact checkpoint continuation. See [OpenMM checkpoints](https://docs.openmm.org/latest/userguide/application/02_running_sims.html#saving-simulation-progress-and-results).

## What remains for MHETase EVB/FEP?

Longer classical MD does **not** enable reactive EVB automatically. Still needed: validated reaction-state/proton-relay geometries and charge balance; consistent reactive bonded/soft-pair and nonbonded treatment; same-model reference energies/calibration for H12 and alpha; and a validated mapping/FEP runner with overlap, independent replicas and analysis. Endpoint Gaussian ESP jobs do not supply an activation reference. Do not reuse the Kemp or water coupling/offset values for this enzyme.

The job template has been checked for shell syntax and runner/config compatibility here; no cluster scheduler or GPU job was submitted from this workspace.
