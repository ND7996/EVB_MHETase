# MHETase: two-step deacylation with EVBOpenMM

This folder contains the lab Amber inputs and a **provisional two-event EVB workflow**: AEI (R) → tetrahedral intermediate TI2 (I) → products (P). The intermediate builder and both mapping-FEP drivers are implemented. **There is no calibrated or converged MHETase EVB result yet.**

The uploaded Claude handoff has been merged and reviewed: 45 tests pass (one real-PDF check is skipped), both CPU mapping smoke tests complete, and both scaffolds rebuild. See [the review](docs/REVIEW_2026-11-17.md), [protocol](PROTOCOL.md), [proposal](proposal/PROPOSAL.md), and [GPU commands](RUN_ON_GPU.md). Supplied historical reports remain under `docs/`; newly run checks are distinguished in `docs/review_2026-11-17/`.

## Start here: the active run folder

All commands in this README, [RUN_STEPS.md](RUN_STEPS.md) and [RUN_ON_GPU.md](RUN_ON_GPU.md) run from:

```bash
cd /home/hp/nayanika/github/EVB_MHETase/EVB_MHPet_run
```

Keep your terminal in this folder when running the commands. It contains `scripts/`, `configs/`, `structures/`, `external/` and `environment.yml`.

### Where calculations are saved

`runs/` is the local calculation folder **inside `EVB_MHPet_run/`**. The scripts create it as needed. It is ignored by Git because it contains generated calculation files and results, so it normally does not appear on GitHub and is not included in `git pull`.

```text
EVB_MHPet_run/                 ← run commands here
├── scripts/                   Python scripts and shell runners
├── configs/                   calculation settings
├── structures/                prepared input structures supplied with GitHub
├── external/                  bundled EVBOpenMM
└── runs/classical/            local calculation files and results
    ├── solvated/              restored R, I and P states
    ├── eq/                    equilibrated starting states
    ├── leg1_R_I_fep/           step 1 sampling, separated by replica
    ├── leg2_I_P_fep/           step 2 sampling, separated by replica
    └── plots/                 generated figures
```

On your laptop, the calculation folder is therefore:
`/home/hp/nayanika/github/EVB_MHETase/EVB_MHPet_run/runs/classical/`.

**Do not change directory into `runs/` to execute the documented commands.** For example, `python scripts/check_environment.py` is run from `EVB_MHPet_run/`, and the runners write their outputs under `runs/classical/`. Back up `runs/` separately: pushing source changes to GitHub does not back up these calculations.

For an already installed environment:

```bash
conda activate mhpet-two-step
python scripts/check_environment.py --platform CUDA
```

For the two reaction steps, continue with **[RUN_STEPS.md](RUN_STEPS.md)**. For preflight details, prepared-state restoration, equilibration and sampling settings, use **[RUN_ON_GPU.md](RUN_ON_GPU.md)**. On another machine, replace only the initial `cd` path with that machine's checkout location; the script/config paths stay relative.

## Fourth update: EVBOpenMM integrated, structures committed

- **EVBOpenMM** (pinned revision `dedf301`) is vendored in `external/EVBOpenMM/` with a checksum manifest; every script finds it through `scripts/evbopenmm_locator.py` (`$EVBOPENMM_SRC`, then `external/EVBOpenMM/src`, then `../EVBOpenMM/src`). `python scripts/check_environment.py` verifies it. See [RUN_ON_GPU.md](RUN_ON_GPU.md).
- **Prepared structures**: R (AEI), I (TI2), P for both steps are in [`structures/`](structures/README.md) with hashes; restore with `scripts/restore_prepared_structures.py` or rebuild with `scripts/prepare_all.sh`.
- [Our R and I against Pinto's reported geometries](docs/PINTO_STRUCTURE_CHECK.md): R matches Pinto's AEI within about 2 SD; the classical I has shorter C-O single bonds than Pinto's TI2. Pinto publishes no coordinates.
- Later assessment, calibration-route options and a draft author data request: `docs/claude_revision4/`. Reviewed runtime code and the default (literature) parameter record are unchanged.

## What is available

- Classical R/I/P builders, shared solvent and ten Na+ ions: **84,829 particles per state**, neutral to rounding, with bijective maps and equal mapped masses.
- A provisional TI2 microstate: **HIE486 + ASH450**. His HD1 moves to Asp HD2; the other transferred proton moves from water H2 to His HE2 and finally Ser HG. The intermediate is constructed from a transformed path snapshot, not a validated QM/MM TI2 geometry.
- Two EVBOpenMM scaffolds, each with five reactive pairs, Amber Lorentz–Berthelot mixing and periodic PME. The carbonyl/bond-order and transferred reactive terms still need physical validation.
- Literature-derived Morse/soft-pair candidates; several are analogues from an OPLS epoxide-hydrolase model, not validated Amber MHETase parameters. Literature transfer does **not** establish that further QM/reference validation is unnecessary.
- Preparation, bounded relaxation, NVT/NPT equilibration, mapping sampling and per-replica target fitting scripts, with checks for atom order, finite data, run identity and replica duplication.

Pinto et al. (2021) describe deacylation as water attack to a transient tetrahedral intermediate, followed by collapse and TPA release. The proposal uses their event-specific profile: the reported rate-limiting barrier is 19.35 ± 0.15 kcal/mol; the roughly 1.86 ± 0.08 kcal/mol collapse barrier is a reading from the plotted profile. The corresponding event reaction energies and overall reaction energy are also figure-derived and remain provisional; see [the target record](reference/pinto2021_targets.json). Platero-Rochart et al. (2023) instead used steered DFTB3/MM dynamics with coupled water-attack and Ser–acyl-cleavage distances and reported a single overall barrier of 18.22 kcal/mol. They did not report separate barriers for the two events and did not identify a tetrahedral intermediate along their global path. We use Pinto for the two event-specific references; the Platero-Rochart value is an overall comparison only. Neither value sets EVB coupling or Morse parameters.

## Install and prepare

After pulling the repository, enter `/home/hp/nayanika/github/EVB_MHETase/EVB_MHPet_run`. For a new environment and the prepared-state route:

```bash
cd /home/hp/nayanika/github/EVB_MHETase/EVB_MHPet_run
conda env create -f environment.yml
conda activate mhpet-two-step
python scripts/check_environment.py --platform CUDA
python scripts/restore_prepared_structures.py
```

If the environment already exists, skip its creation and activate it. Run the restoration command only for a fresh calculation layout. If `runs/classical/solvated/` already exists, the restoration script stops to preserve it; continue with the next unfinished stage in [RUN_STEPS.md](RUN_STEPS.md). Do not delete existing calculations to repeat setup. For rebuilding from lab inputs instead of restoring the committed states, use `bash scripts/prepare_all.sh CUDA` in a fresh run layout. Bounded relaxation is 200 steps × 0.25 fs = **0.05 ps**, not equilibration.

For EVBOpenMM installation, GPU preflight, both-event smoke checks, equilibration, sampling and fitting, follow **[RUN_ON_GPU.md](RUN_ON_GPU.md)**. Start with smoke tests on your GPU; this review had only CPU/Reference platforms. Durations and window counts are diagnostic starting choices, not validated production settings.

## What is still needed

1. Verify the target transcriptions from the article PDF and review TI2 geometry/protonation and transferred reactive parameters. TS3/TS4 Cartesian references are absent; they are useful for path validation, though EVB window sampling does not itself require a TS PDB.
2. Run GPU preflight and both-event stability checks, then meaningful equilibration with density/energy/site-geometry monitoring.
3. Sample at least three independently equilibrated replicas per event, establish window overlap, decorrelation, forward/reverse consistency and adequate effective sample sizes.
4. Fit α/H12 with a documented reference route. Enzyme-profile fitting reproduces chosen enzyme targets and is not an independent prediction. An aqueous-reference route requires a separate aqueous model and appropriate reference data.
5. Validate the fitted profiles and align their shared-I energy origin before assembling the overall profile. Conditional level bookkeeping is implemented; physical joint-profile validation and long-run/restart support remain pending.

`two_step_protocol.py --mode fep` remains the **validated-production readiness gate** and intentionally refuses. The provisional diagnostic sampler is `run_leg_mapping_fep.py`; changing a readiness flag does not validate the model.

Calcium remains excluded by the chosen model scope. The one-step lane elsewhere is untouched. Generated Systems, trajectories, checkpoints and records stay under ignored `runs/`; only inputs, code and small audit reports are committed.

The third Claude handoff was selectively integrated: source-PDF provenance/table parsing and an experimental opt-in scaffold parameter variant were retained. Reviewed runtime fixes and default sampling parameters remain in place; no unsupported offset correction was adopted. See [the merge review](docs/REVIEW_CLAUDE_REVISION3_MERGE.md) and the optional sections in [RUN_ON_GPU.md](RUN_ON_GPU.md).
