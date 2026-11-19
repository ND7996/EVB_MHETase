# GPU diagnostic workflow

Run from `/home/hp/nayanika/github/EVB_MHETase/EVB_MHPet_run` after the setup commands in [README.md](README.md). These commands develop and test the model; they do not constitute a validated production protocol. Preserve each output directory and use a new name for another attempt.

## EVBOpenMM (vendored, found automatically)

The pinned EVBOpenMM source (revision `dedf301eb9b0021a4be200327cea53f5b7f034c6`) is included in `external/EVBOpenMM/`, with a checksum manifest. Every script locates it itself (`scripts/evbopenmm_locator.py`): `$EVBOPENMM_SRC` if set, otherwise `external/EVBOpenMM/src`, otherwise `../EVBOpenMM/src`. No `git clone` or `pip install` of EVBOpenMM is needed; it needs only `openmm` and `numpy` from the conda environment.

```bash
cd /home/hp/nayanika/github/EVB_MHETase/EVB_MHPet_run
conda env create -f environment.yml
conda activate mhpet-two-step
python scripts/check_environment.py --platform CUDA     # verifies imports, vendored EVBOpenMM checksums, CUDA vs Reference energies
```

CUDA requires a compatible NVIDIA GPU/driver; the CPU test does not verify your CUDA installation. `check_environment.py` tests representative force types, not full-system GPU equivalence. To use a different EVBOpenMM checkout, `export EVBOPENMM_SRC=/path/to/EVBOpenMM/src`; the checksum test is then replaced by a git-revision check.

## Prepared structures

`structures/` holds the prepared R (AEI), I (TI2) and P states (84,829 particles each, shared solvent and ten Na+), their index maps and audits, with SHA-256 manifest. Either rebuild everything (`bash scripts/prepare_all.sh CUDA`) or restore it byte-identically:

```bash
python scripts/restore_prepared_structures.py     # fills runs/classical/solvated, I_input, maps (verifies hashes first)
```

## Build both scaffolds and smoke-test both legs

```bash
python scripts/build_two_leg_scaffolds.py --leg 1
python scripts/build_two_leg_scaffolds.py --leg 2
python scripts/equilibrate_state.py --state R --seed 11 --platform CUDA --smoke --out runs/classical/eq/R_smoke
python scripts/equilibrate_state.py --state I --seed 21 --platform CUDA --smoke --out runs/classical/eq/I_smoke
python scripts/run_leg_mapping_fep.py --leg 1 --platform CUDA --smoke --lambda-points 2 --equil-steps 10 --prod-steps 20 --sample-interval 2 --out runs/classical/smoke_leg1
python scripts/run_leg_mapping_fep.py --leg 2 --platform CUDA --smoke --lambda-points 2 --equil-steps 10 --prod-steps 20 --sample-interval 2 --out runs/classical/smoke_leg2
```

Smoke outputs are explicitly excluded from fitting. Check energies, forces and reactive-site geometries; a finite short run is not a stability demonstration. Before a long run, increase the stress-test length progressively on both legs and test timestep sensitivity. The flexible-bond default is 0.25 fs; no constraints/HMR acceleration is validated.

## Equilibrate three independent starts per leg

```bash
for replica in 1 2 3; do
  python scripts/equilibrate_state.py --state R --seed "$((10+replica))" --platform CUDA --out "runs/classical/eq/R_rep${replica}"
  python scripts/equilibrate_state.py --state I --seed "$((20+replica))" --platform CUDA --out "runs/classical/eq/I_rep${replica}"
done
```

Defaults: five 20 ps NVT heating stages followed by 500 ps NPT with staged restraint removal, at 0.25 fs. The barostat is disabled by frequency during heating, then activated at 1 bar. Check the output `energies.csv`, density, aligned solute RMSD, active-site distances and remaining solvent overlaps before accepting a start. The summary records raw unaligned displacement; it is not an RMSD plateau or a convergence certificate. A completed summary and matching System/geometry hashes are required by the sampler; scientific review is still needed.

To change durations, use `--heat-steps` (per stage), `--npt-steps` (divisible by four) and `--timestep-fs`. Time in ps = steps × timestep in fs / 1000. The normal diagnostic gate requires ≥10 ps/heating stage and ≥200 ps NPT; these are minimum heuristics, not a convergence criterion.

## Mapping-FEP

```bash
for replica in 1 2 3; do
  python scripts/run_leg_mapping_fep.py --leg 1 --replica "$replica" --seed "$((100+replica))" --platform CUDA --start-geometry "runs/classical/eq/R_rep${replica}/equilibrated.cif" --equilibrated-start
  python scripts/run_leg_mapping_fep.py --leg 2 --replica "$replica" --seed "$((200+replica))" --platform CUDA --start-geometry "runs/classical/eq/I_rep${replica}/equilibrated.cif" --equilibrated-start
done
```

Defaults: **51 windows**, 10,000 equilibration and 80,000 production steps/window at 0.25 fs (2.5/20 ps), sampling every 10 steps. Longer example: append `--equil-steps 40000 --prod-steps 400000` (10/100 ps per window). `--lambda-points` sets a uniform schedule; `--lambda-schedule '1,...,0'` accepts an explicit strictly descending schedule. Do not type literal `...` in a schedule. Increase density where measured gap overlap is poor, not merely where λ looks close to 0.5.

Each replica writes `records.pkl`, `run_summary.json`, `sampling_diagnostics.json`, periodic `energies.csv`, `trajectory.dcd` (every 1,000 steps) and `checkpoint.chk` (every 10,000 steps and at completion). Use the first state's `runs/classical/evb_inputs/{R,I}.cif` as trajectory topology. Very short smoke runs may finish before a trajectory/energy reporter interval. Records are written only after all windows; automatic interrupted-run resume is **not implemented**, and checkpoints alone do not recover unsaved per-frame energy records.

Inspect raw coverage and neighbour gap-histogram overlap. The fitter applies minimum gates; neither those gates nor densely correlated saved frames establish convergence. Forward/reverse work/uncertainty and autocorrelation analysis remain additional requirements. NPT starts may have different volumes; the scaffold omits long-range dispersion correction, so energy-zero/volume dependence must be reviewed before combining fits across boxes.

## Additional sampling diagnostics

For completed, non-smoke records, update the environment with `conda env update -f environment.yml` to install PyMBAR, then run:

```bash
python scripts/analyze_mapping_sampling.py runs/classical/leg1_R_I_fep/replica1 runs/classical/leg1_R_I_fep/replica2 runs/classical/leg1_R_I_fep/replica3 --out runs/classical/leg1_sampling_diagnostics.json
python scripts/analyze_mapping_sampling.py runs/classical/leg2_I_P_fep/replica1 runs/classical/leg2_I_P_fep/replica2 runs/classical/leg2_I_P_fep/replica3 --out runs/classical/leg2_sampling_diagnostics.json
```

These add MBAR/BAR, work-direction and gap-decorrelation checks. Review any flags before fitting; passing them does not establish convergence or cover slow orthogonal modes. Only load records generated by your own local sampler. The normal fitter's existing gates remain separate from these additional diagnostics.

## Fit each leg only after reviewing reference targets

```bash
python scripts/fit_leg_alpha_h12.py --leg 1 --acknowledge-enzyme-target-fit runs/classical/leg1_R_I_fep/replica1 runs/classical/leg1_R_I_fep/replica2 runs/classical/leg1_R_I_fep/replica3
python scripts/fit_leg_alpha_h12.py --leg 2 --acknowledge-enzyme-target-fit runs/classical/leg2_I_P_fep/replica1 runs/classical/leg2_I_P_fep/replica2 runs/classical/leg2_I_P_fep/replica3
```

Review `reference/pinto2021_targets.json` first: the new paper transcriptions are not independently verified in this review; the reaction free energies include figure-reading uncertainty and correlated derived values. The acknowledgement records the enzyme-target calibration choice. An aqueous-reference calibration is not provided.

The fitter rejects duplicate directories/seeds, incompatible models, non-finite/truncated data and smoke outputs. Normal fitting additionally requires three separate equilibrated starts, minimum duration/windows and heuristic raw-gap overlap/coverage. It reports optimizer/target/profile failures and a parameter-range check (2 kcal/mol); this is not a confidence interval. `--diagnostic` relaxes the replica-count/duration/coverage gates and labels its results; it cannot make smoke data or wrong-model data acceptable. Only load your own locally produced pickle files.

No validated joint R→I→P profile is generated by these commands. α is an energy shift and H12 an off-diagonal coupling, not the activation barrier. Both legs must use a consistent I energy origin, including reactive/dispersion conventions, before their reaction free energies can be added.

## Conditional two-leg level arithmetic

`assemble_two_leg_profile.py` now provides level bookkeeping and replica SD/SEM, but it is not a validated joint-profile calculation. Do not apply the supplied shared-I endpoint energy offset to a reaction free energy. The reported geometry-dependent I mismatch first needs matched Hamiltonians or an appropriate sampled free-energy correction. See [the revision review](docs/REVIEW_CLAUDE_REVISION2_2026-11-17.md) before using the assembly tool; no production assembly command is recommended yet.

## Optional source-PDF verification

These checks need your actual source PDFs and optional document tools:

```bash
conda install -c conda-forge pymupdf pillow
python scripts/run_paper_verification.py --main /path/to/cs1c02444.pdf --si /path/to/cs1c02444_si_001.pdf --esi /path/to/c6ob00060f1.pdf --out-dir runs/paper_verification_01
```

Replace the PDF paths. A fresh output directory is required; reports include file hashes and selected parser/figure checks. If `--esi` is omitted, the parameter-source PDF remains unverified. Passing selected pattern checks is not full semantic or physical-model validation.

## Experimental scaffold-only alternative

The following opts into near-equilibrium native-matched Morse parameters and preserves separate scaffold files:

```bash
python scripts/build_two_leg_scaffolds.py --leg 1 --params configs/reactive_parameters_native_consistent_v1.json --output runs/classical/leg1_R_I_native_experimental.xml
python scripts/build_two_leg_scaffolds.py --leg 2 --params configs/reactive_parameters_native_consistent_v1.json --output runs/classical/leg2_I_P_native_experimental.xml
```

This is a build-only experiment, not a change to the reviewed default sampler/fitter. Do not combine these scaffold results with default-model FEP records. A validated parameter selection/fingerprinting route for sampling this variant is not yet implemented. The shared-I Hamiltonian is not proven consistent by native-curvature matching. No post-hoc Gaussian-probe offset should be applied to a barrier or reaction free energy.
