# MHETase: lab Gaussian/Amber inputs in OpenMM

This is **MHETase deacylation**, not PETase. The current route uses the newly supplied lab Gaussian logs, `STP/STM/TPA.lib` and `.frcmod` files with Amber ff14SB/TIP3P. The older prebuilt Psi4/RESP route is documented separately in [the archived endpoint instructions](docs/ARCHIVED_PSI4_ENDPOINT_README.md); do not mix its Systems with this route.

## Run a short classical setup check

From this folder:

```bash
conda env create -f environment_lab.yml
conda activate mhetase-lab-openmm
python scripts/lab_openmm.py --mode audit
python scripts/lab_openmm.py --mode prepare
python scripts/lab_openmm.py --mode check
python scripts/lab_openmm.py --mode run
```

Activate the environment without recreating it if it already exists. `prepare` creates both endpoints and their shared solvent once; prior output directories are preserved. For a repeated preparation, pass a new `--output-dir runs/lab_attempt_02` consistently to prepare/check/run. `--state R` or `--state P` runs one endpoint; default is both.

The new Systems contain **84,829 particles each**, PME, a 9.613 nm periodic box and 10 Na+ ions. The supplied 8,091-atom dry endpoints are retained, with an explicit full R/P index map. Charges are neutral to the rounding precision of the supplied libraries. Generated files are under ignored `runs/lab_gaussian_start/`; source inputs remain unchanged.

The `run` settings are in [templates/lab_amber_short.json](templates/lab_amber_short.json): 200 bounded minimization iterations, then **200 steps × 0.25 fs = 0.05 ps**, 300 K, strong heavy-solute restraints, one CPU thread. This is an initialization/timing check. For duration, change `steps` (4,000 steps = 1 ps at 0.25 fs) and `report_interval` controls saved frames. Review minimization and geometry before extending. It is not equilibrium sampling or reactive EVB/FEP.

Outputs per endpoint: `initial_check/` and `short_run/`, each with `trajectory.dcd`, `energy.csv`, `final.pdb`, `checkpoint.chk` and `summary.json`. Use that endpoint's `start.pdb` as its DCD topology. Each new run is independently initialized, not a checkpoint continuation.

## What was checked and run

Both R and P passed local template/force coverage, charge/mass mapping and shared-solvent checks, then completed the 0.05 ps restrained OpenMM test with finite energies/forces. See [the lab audit](docs/LAB_GAUSSIAN_AMBER_AUDIT.md) and compact [executed checks](docs/lab_executed_checks.json). This confirms software execution, not parameter accuracy or convergence.

Important model review remains: the supplied P3 structures omit calcium present in 6QZ4; confirm the intended calcium treatment with the lab. The logs demonstrate MK/ESP calculations, **not a documented subsequent RESP fit**. The 18-atom `03_TPA.opt.xyz` is inconsistent with the 17-atom Gaussian job and is excluded. Full reactive EVB requires a validated reaction-state model, protonation/charge balance, reactive terms and reference calibration; endpoint Gaussian geometries and charges alone do not supply these.

## Longer runs on a cluster

See [cluster/README.md](cluster/README.md) for installation/resources, review items, a SLURM GPU job and a 10 ps restrained pilot configuration. It identifies the duration/reporting parameters, output files, checkpoint/resume limitations, and the remaining requirements for reactive EVB/FEP. The cluster template has not been submitted to a scheduler here.
