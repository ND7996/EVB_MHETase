# MHETase lab practical

Install before the session, from `WT_OpenMM_Start`:

```bash
conda env create -f environment_lab.yml
conda activate mhetase-lab-openmm
python scripts/lab_openmm.py --mode audit
python scripts/lab_openmm.py --mode prepare
```

Preparation creates `runs/lab_gaussian_start/` once. Preserve it; for a fresh repeat choose a new `--output-dir` consistently for prepare/check/run.

## Audit and inspect (0–10 minutes)

Read the audit: STP 25 versus STM 27, TPA 17 versus the excluded 18-atom XYZ, MK/ESP provenance, full R/P mapping and missing calcium. Why does a valid Gaussian job not establish RESP provenance or an EVB activation reference?

## Check execution (10–15 minutes)

```bash
python scripts/lab_openmm.py --mode check --state R
```

This minimizes for at most 20 iterations and runs 20 steps × 0.1 fs = 0.002 ps. Results go to `runs/lab_gaussian_start/solvated/R/initial_check/`. It is a bounded software check.

## Short run and outputs (15–25 minutes)

```bash
python scripts/lab_openmm.py --mode run --state R
python -m json.tool runs/lab_gaussian_start/solvated/R/short_run/summary.json
```

Run mode uses 200 maximum minimizer iterations then 200 steps × 0.25 fs = 0.05 ps. Inspect `energy.csv`, `final.pdb` and `trajectory.dcd` in `short_run/`; load `solvated/R/start.pdb` as the DCD topology. Energy, forces and positions must remain finite. This duration cannot establish equilibration; minimization convergence is not established. Check residual forces and geometry before increasing steps or releasing restraints. For P, substitute `--state P`; default is both, sequentially.

## Discuss (25–30 minutes)

What model changes are needed for the His relay? Which reference data determine H12/alpha? Why can calcium/protonation or charge provenance matter even when MD runs? Compare with the Kemp two-replica SD/SEM exercise, keeping that enzyme's parameters separate.

Timing depends on hardware. Use the compact executed checks in `WT_OpenMM_Start/docs/lab_executed_checks.json` if the live calculation exceeds the practical slot. Large trajectories remain outside Git.
