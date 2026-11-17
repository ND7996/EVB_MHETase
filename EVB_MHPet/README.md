# MHETase: two-step deacylation with EVBOpenMM

This folder contains the lab Amber inputs and a **provisional two-leg EVB workflow**: AEI (R) → tetrahedral intermediate TI2 (I) → products (P). The intermediate builder and both mapping-FEP drivers are implemented. **There is no calibrated or converged MHETase EVB result yet.**

The uploaded Claude handoff has been merged and reviewed: 42 tests pass, both CPU mapping smoke tests complete, and both scaffolds rebuild. See [the review](docs/REVIEW_2026-11-17.md), [protocol](PROTOCOL.md), [proposal](proposal/PROPOSAL.md), and [GPU commands](RUN_ON_GPU.md). Supplied historical reports remain under `docs/`; newly run checks are distinguished in `docs/review_2026-11-17/`.

## Second handoff update

Additional sampling-quality analysis and conditional two-leg level assembly tools are now available. The shared-I offset arithmetic was corrected; a physical joint profile still requires resolving the intermediate Hamiltonian mismatch. New source-verification/geometry reports are labelled as supplied evidence. See [the second review](docs/REVIEW_CLAUDE_REVISION2_2026-11-17.md). The older reviewed runners, canonical targets and MHETase-only proposal were preserved.

## What is available

- Classical R/I/P builders, shared solvent and ten Na+ ions: **84,829 particles per state**, neutral to rounding, with bijective maps and equal mapped masses.
- A provisional TI2 microstate: **HIE486 + ASH450**. His HD1 moves to Asp HD2; the other transferred proton moves from water H2 to His HE2 and finally Ser HG. The intermediate is constructed from a transformed path snapshot, not a validated QM/MM TI2 geometry.
- Two EVBOpenMM scaffolds, each with five reactive pairs, Amber Lorentz–Berthelot mixing and periodic PME. The carbonyl/bond-order and transferred reactive terms still need physical validation.
- Literature-derived Morse/soft-pair candidates; several are analogues from an OPLS epoxide-hydrolase model, not validated Amber MHETase parameters. Literature transfer does **not** establish that further QM/reference validation is unnecessary.
- Preparation, bounded relaxation, NVT/NPT equilibration, mapping sampling and per-replica target fitting scripts, with checks for atom order, finite data, run identity and replica duplication.

The new numerical reference record reports 19.35 and 1.86 kcal/mol local barriers, approximately +11.36 and −21.82 kcal/mol leg reaction free energies, and −10.46 kcal/mol overall. **The new main-text/figure transcriptions were supplied in the handoff and are not independently verified in this review.** Figure-derived and derived numbers are labelled in [the target record](reference/pinto2021_targets.json). The article PDF was not in the ZIP and retrieval returned HTTP 403.

## Install and prepare

Run from this folder after pulling the repository:

```bash
conda env create -f environment.yml
conda activate mhpet-two-step
python scripts/two_step_protocol.py --mode audit
python -m unittest discover -s tests -v
python scripts/two_step_protocol.py --mode prepare --run
python scripts/relax_state.py --state R --platform CPU
python scripts/relax_state.py --state P --platform CPU
python scripts/build_provisional_I.py
python scripts/relax_state.py --state I --platform CPU
```

Preparation preserves existing `runs/classical` directories. Use a fresh checkout/worktree for a clean rebuild; do not delete previous results just to rerun these commands. The intermediate builder currently uses this default directory. Bounded relaxation is 200 steps × 0.25 fs = **0.05 ps**, not equilibration.

For EVBOpenMM installation, GPU preflight, both-leg smoke checks, equilibration, sampling and fitting, follow **[RUN_ON_GPU.md](RUN_ON_GPU.md)**. Start with smoke tests on your GPU; this review had only CPU/Reference platforms. Durations and window counts are diagnostic starting choices, not validated production settings.

## What is still needed

1. Verify the target transcriptions from the article PDF and review TI2 geometry/protonation and transferred reactive parameters. TS3/TS4 Cartesian references are absent; they are useful for path validation, though EVB window sampling does not itself require a TS PDB.
2. Run GPU preflight and both-leg stability checks, then meaningful equilibration with density/energy/site-geometry monitoring.
3. Sample at least three independently equilibrated replicas per leg, establish window overlap, decorrelation, forward/reverse consistency and adequate effective sample sizes.
4. Fit α/H12 with a documented reference route. Enzyme-profile fitting reproduces chosen enzyme targets and is not an independent prediction. An aqueous-reference route requires a separate aqueous model and appropriate reference data.
5. Validate the fitted profiles and align their shared-I energy origin before assembling the overall profile. Conditional level bookkeeping is implemented; physical joint-profile validation and long-run/restart support remain pending.

`two_step_protocol.py --mode fep` remains the **validated-production readiness gate** and intentionally refuses. The provisional diagnostic sampler is `run_leg_mapping_fep.py`; changing a readiness flag does not validate the model.

Calcium remains excluded by the chosen model scope. The one-step lane elsewhere is untouched. Generated Systems, trajectories, checkpoints and records stay under ignored `runs/`; only inputs, code and small audit reports are committed.
