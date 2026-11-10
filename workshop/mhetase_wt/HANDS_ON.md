# MHETase short WT hands-on

Complete installation before the workshop. From the repository root:

```bash
cd /home/hp/nayanika/github/EVB_MHETase
git pull --no-rebase
cd WT_OpenMM_Start
conda env create -f environment.yml
conda activate mhetase-wt-short
```

If the environment already exists, only activate it. Check the installation:

```bash
python -c "import openmm, numpy; print(openmm.__version__); print([openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())])"
```

## 1. Audit (5 minutes)

```bash
python scripts/run_wt_short.py --mode audit
```

Find `classical_endpoint_inputs_passed: true`, `pairs: 84679`, `common_ions: 10`, and zero net endpoint charges. Why is `particle_index_order_identical` false? Why is `evb_ready` false even though the classical audit passes?

## 2. Run a timing test (10-minute slot)

```bash
python scripts/run_wt_short.py --mode run --state R --steps 20 --minimize-iterations 20 --output-dir runs/workshop_timing --run
```

Twenty steps at 0.5 fs is **0.01 ps**. The 20-iteration minimization is deliberately bounded; this is an execution/timing check, not finished relaxation. Progress pauses during minimization are expected. Inspect `runs/workshop_timing/R/run_summary.json` for finite-energy checks and `md_seconds_per_step`. Very short runs may not reach the 100-step trajectory/CSV reporting interval; final PDB/state/checkpoint files are still written.

If runtime permits, start the default 1 ps test:

```bash
python scripts/run_wt_short.py --mode run --state R --output-dir runs/workshop_short --run
```

The default continues 200 maximum PME minimizer iterations, then 2,000 MD steps with solute-heavy-atom restraints. It may continue after the hands-on slot on slower machines. Do not rerun into an existing endpoint directory; choose a new `--output-dir`.

## 3. Inspect outputs (5 minutes)

```bash
python -m json.tool runs/workshop_timing/R/run_summary.json
```

Open `final.pdb` in your lab's molecular viewer. For the longer run, inspect `trace.csv` and load `trajectory.dcd` with `minimized.pdb`. Check energies, temperature, protein/ligand geometry and whether anything has distorted. `completed_finite_short_test` means exactly that; it does not mean equilibrated, production-ready or chemically validated.

## 4. Product and parameter discussion (5 minutes)

The product is included. Run it independently when ready:

```bash
python scripts/run_wt_short.py --mode run --state P --output-dir runs/workshop_short --run
```

Identify the entries still unset in `amber_lane/p3_evb_parameter_record_AMBER_candidate.json`: soft-pair C/a, QM cutoff, state offset and coupling. None is needed for this conventional endpoint test. Classical R/P energy differences alone are not a reaction free energy or an EVB barrier.

## Water bridge

Keep using the [water practical](../evb_lab/HANDS_ON.md) for the Voth two-water reference fit and conditional PMF, and [old_water](../../old_water/README.md) for the compiler-free illustrative model. Their couplings/reactive terms must not be copied into MHETase.

## Optional follow-on: provisional reactive mapping-FEP

This is a separate software execution exercise, not the physical enzyme EVB result. From `WT_OpenMM_Start` with the environment active:

```bash
python -m pip install -e /home/hp/nayanika/github/EVBOpenMM
python scripts/run_wt_evb_trial.py --mode fep --allow-provisional --run
```

Three windows, 90 total steps at 0.25 fs, 12 samples. The supplied soft-pair/cutoff defaults and Morse candidates are unfitted. The repaired adapter restores nonshared constrained bonds and the native water angle; it does not validate His528 relay chemistry. Inspect `runs/evb_trial/trial_summary.json` and `raw_mapping.json`; no barrier is produced. See [the WT guide](../../WT_OpenMM_Start/README.md) for details. Allow for setup, force-field reconstruction and minimization time even for tiny dynamics budgets.
