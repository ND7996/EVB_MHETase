# MHETase two-step EVBOpenMM workflow

This folder contains inputs and scripts for MHETase **deacylation**:

**R (acyl-enzyme, AEI) → I (tetrahedral intermediate, TI2) → P (products).**

Step 1 samples water attack and intermediate formation; step 2 samples intermediate collapse and product formation. These are two events within deacylation. The workflow can build, equilibrate, sample, analyse and fit each leg. **There is no validated, converged two-step EVB result yet.**

## 1. Working directory and installation

Run all commands from the directory containing this README and `scripts/`. On the current laptop:

```bash
cd /home/hp/nayanika/github/EVB_MHETase/EVB_MHPet_run
```

For a new environment:

```bash
conda env create -f environment.yml
conda activate mhpet-two-step
```

If the environment already exists, update it instead:

```bash
conda env update -f environment.yml
conda activate mhpet-two-step
```

EVBOpenMM is included in `external/EVBOpenMM/` at pinned revision `dedf301`. No private GitHub login or separate installation is needed. The environment supplies OpenMM, NumPy, SciPy, ParmEd, NetworkX, Biopython, PyMBAR and Matplotlib.

Check the NVIDIA driver and OpenMM platform before starting:

```bash
nvidia-smi
python scripts/check_environment.py --platform CUDA
```

Continue only when the CUDA check passes. If `nvidia-smi` works but OpenMM only lists CPU/Reference, inspect the CUDA plugin errors:

```bash
python -c "import openmm; print(openmm.Platform.getPluginLoadFailures())"
```

For the current laptop's driver reporting CUDA 13.2, avoid a newer CUDA 13.5 runtime. A compatible Conda selection to try is:

```bash
conda install -c conda-forge "openmm=8.4.*" "cuda-version=12.8"
python scripts/check_environment.py --platform CUDA
```

The reported driver CUDA version is a compatibility limit, not proof that the Conda runtime or OpenMM plugin works. On a cluster, use a GPU allocation with a compatible driver. CPU/Reference checks are useful for troubleshooting; they do not verify CUDA or provide practical full-system sampling speed.

## 2. Inputs and local calculation folders

| Folder | Purpose |
|---|---|
| `scripts/` | Preparation, equilibration, sampling, fitting and plotting |
| `configs/` | Reactive parameter records and other settings |
| `structures/` | Prepared R/I/P inputs and maps, with checksum manifest |
| `external/EVBOpenMM/` | Bundled EVBOpenMM source |
| `runs/classical/` | Active local calculation files and results |
| `proposal/` | Current project proposal and remaining work |

The newly uploaded top-level `solvated/` and `evb_inputs/` folders are additional supplied files. **The documented runners use `runs/classical/solvated/` and `runs/classical/evb_inputs/`, not those top-level folders.** Use the restoration command below to populate the expected layout from the checksummed prepared inputs.

`runs/` is ignored by Git. It is created locally and normally does not appear on GitHub. `git pull` updates source files; it does not download your local calculations. Back up `runs/` separately. Stay in `EVB_MHPet_run/` when executing commands; do not change directory into `runs/`.

For a fresh calculation layout:

```bash
python scripts/restore_prepared_structures.py
python scripts/build_two_leg_scaffolds.py --leg 1
python scripts/build_two_leg_scaffolds.py --leg 2
```

Restoration refuses to overwrite an existing `runs/classical/solvated/`. If it is already present, keep it and continue from the next unfinished stage. Existing scaffold/output directories may also be preserved or rejected by individual scripts; read the message rather than deleting results. To rebuild from lab inputs instead, use `bash scripts/prepare_all.sh CUDA` in a separate fresh checkout/layout; see [GPU guide](RUN_ON_GPU.md).

## 3. Test both steps on the GPU

```bash
bash scripts/run_step.sh 1 smoke CUDA
bash scripts/run_step.sh 2 smoke CUDA
```

These tiny runs check execution and finite energies. They are not usable for fitting and do not establish stability. Inspect the geometry and energies, then increase stress-test duration progressively before committing to long sampling. Smoke output directories must be fresh.

## 4. Step 1: R → I

Run each command after inspecting the preceding stage:

```bash
bash scripts/run_step.sh 1 equil CUDA 3
bash scripts/run_step.sh 1 sample CUDA 3
bash scripts/run_step.sh 1 analyze CUDA 3
bash scripts/run_step.sh 1 plot CUDA 3
```

This equilibrates three R starts and samples three mapping replicas. Review temperature, density, reactive-site distances, energy stability and sampling diagnostics. The plot can show sampling diagnostics before a fit exists.

Only after reviewing those checks and the reference targets:

```bash
bash scripts/run_step.sh 1 fit CUDA 3
bash scripts/run_step.sh 1 plot CUDA 3
```

## 5. Step 2: I → P

```bash
bash scripts/run_step.sh 2 equil CUDA 3
bash scripts/run_step.sh 2 sample CUDA 3
bash scripts/run_step.sh 2 analyze CUDA 3
bash scripts/run_step.sh 2 plot CUDA 3
```

This equilibrates three I starts. After reviewing the diagnostics and reference targets:

```bash
bash scripts/run_step.sh 2 fit CUDA 3
bash scripts/run_step.sh 2 plot CUDA 3
```

Replicas run sequentially in each wrapper command. Always specify `3` for the normal fitting route: the wrapper otherwise defaults to two replicas and selects diagnostic fitting. Three replicas are a minimum gate, not proof of convergence. The fit matches enzyme reference targets; it is not an independent prediction of those barriers.

## 6. Simulation length and longer runs

Defaults are defined by command-line arguments in `scripts/equilibrate_state.py` and `scripts/run_leg_mapping_fep.py`:

| Setting | Default |
|---|---|
| Temperature | 303.15 K |
| Timestep | 0.25 fs |
| Endpoint equilibration | Five 20 ps heating stages, then 500 ps NPT per replica |
| Mapping windows | 51, from λ = 1 to 0 |
| Equilibration per window | 10,000 steps = 2.5 ps |
| Production per window | 80,000 steps = 20 ps |
| Energy-gap sample interval | 10 steps |

To increase mapping equilibration to 10 ps and production to 100 ps per window, use these commands **instead of the default sample commands**, with fresh output directories:

```bash
SAMPLE_ARGS="--equil-steps 40000 --prod-steps 400000" bash scripts/run_step.sh 1 sample CUDA 3
SAMPLE_ARGS="--equil-steps 40000 --prod-steps 400000" bash scripts/run_step.sh 2 sample CUDA 3
```

`SAMPLE_ARGS` also accepts `--lambda-points` or `--lambda-schedule`. Add windows where measured overlap is poor. For longer endpoint equilibration, use the explicit `equilibrate_state.py` commands and `--heat-steps`/`--npt-steps` described in [RUN_ON_GPU.md](RUN_ON_GPU.md); `SAMPLE_ARGS` affects sampling only. Time in ps = steps × timestep in fs / 1000. Wall time depends on the GPU; no overnight completion is guaranteed.

Changing settings does not resume an existing calculation. Automatic interrupted-run recovery of unsaved mapping records is not implemented. Preserve old runs and use a separate checkout/layout or the explicit `--run-dir`/`--out` options for a new experiment.

## 7. Results and trajectories

| Output | Location under `runs/classical/` |
|---|---|
| Equilibrated starts | `eq/R_rep1/`, `eq/I_rep1/`, etc. |
| Step 1 replicas | `leg1_R_I_fep/replica1/`, `replica2/`, `replica3/` |
| Step 2 replicas | `leg2_I_P_fep/replica1/`, `replica2/`, `replica3/` |
| Sampling diagnostics | `leg1_sampling_diagnostics.json`, `leg2_sampling_diagnostics.json` |
| Fits | `leg1_fit.json`, `leg2_fit.json` |
| Figures | `plots/leg1.png`, `plots/leg1.svg`, and corresponding `leg2` files |

Each sampled replica writes `records.pkl`, `run_summary.json`, `sampling_diagnostics.json`, `energies.csv`, `trajectory.dcd` and `checkpoint.chk`. DCD reporting is every 1,000 steps; checkpoints are every 10,000 steps and at completion. Very short smoke runs may finish before reporter intervals. Mapping records are saved after all windows, so a checkpoint alone does not recover unsaved energy records. These are OpenMM outputs, not Q `.en` files.

Use `runs/classical/evb_inputs/R.cif` as the step-1 trajectory topology and `I.cif` for step 2. DCD inspection helps check geometry; it does not by itself demonstrate a reaction free-energy barrier. Load only your own trusted pickle records for analysis.

## 8. Scientific status and remaining work

Prepared R/I/P states contain 84,829 particles each, shared solvent and ten Na+ ions; atom maps are bijective and charges are conserved to rounding. The provisional I uses HIE486/ASH450. Both scaffolds have five reactive pairs and periodic PME. These construction checks do not validate the reaction model.

The [Pinto target record](reference/pinto2021_targets.json) records a step-1 barrier of 19.35 ± 0.15 kcal/mol, a step-2 barrier of 1.86 ± 0.08 kcal/mol relative to TI2, and an overall reaction free energy of −10.46 ± 0.04 kcal/mol. The TI2 level (about +11.36 kcal/mol) is figure-derived; step 2's reaction energy is derived from it. These are supplied literature transcriptions with source/reading qualifications, not measured outputs of this workflow. See [sources](reference/SOURCES.md) and the [proposal](proposal/PROPOSAL.md).

Before a physical two-step result can be claimed:

- Validate TI2 geometry/protonation and transferred reactive parameters; several Morse/soft-pair terms are chemical analogues. TS3/TS4 coordinate references are absent.
- Establish GPU stability, adequate equilibration, window overlap, decorrelation and independent-replica agreement.
- Review reference data and calibrate α (state energy shift) and H12 (coupling), with the calibration route documented. Enzyme-target fitting reproduces chosen targets; an aqueous-reference model is not supplied.
- Resolve the shared-intermediate Hamiltonian mismatch before combining the two legs. An endpoint energy offset is not a sampled free-energy correction.

The level-assembly tool is conditional bookkeeping, not a validated combined profile; no production assembly command is recommended here. `two_step_protocol.py --mode fep` remains a separate readiness gate and intentionally refuses an unvalidated model. The provisional sampling route above uses `run_leg_mapping_fep.py`. Calcium is excluded from this model's chosen scope.

[Detailed GPU workflow](RUN_ON_GPU.md) · [Mechanism/protocol](PROTOCOL.md) · [Structure comparison](docs/PINTO_STRUCTURE_CHECK.md) · [Proposal](proposal/PROPOSAL.md)

## Plot the activation barrier with the reactant set to zero

For an existing completed replica, rerun its parameter scan (no new dynamics):

```bash
python scripts/scan_alpha_h12.py --leg 1 runs/classical/leg1_R_I_fep/replica1 --out plots/leg1_scan
python scripts/scan_alpha_h12.py --leg 2 runs/classical/leg2_I_P_fep/replica1 --out plots/leg2_scan
```

The scan now also saves `plots/leg1_scan_profile.png` and `plots/leg2_scan_profile.png`, with SVG, CSV and JSON copies. The reactant minimum is zero: AEI for step 1 and TI2 for step 2. The transition-state height above it is the positive activation barrier. Products may have negative relative free energy. This is a constant reference shift; it does not change the calculated barrier or fit. Step 1's unresolved bins remain gaps and its barrier is labelled unvalidated. These commands require the local sampling records and prepared runtime inputs; the old composite PNG alone cannot supply exact numerical profile values. They overwrite the named scan figures/reports, so use a different `--out` prefix to retain an earlier scan.
