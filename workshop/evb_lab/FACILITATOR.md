# Instructor checklist and answer key

## Session structure

**30-minute talk + 30-minute practical.** Slides 1–24 are the talk; 25–29 are appendix material. Installation and native compilation, if requested, are pre-work. The live workflow uses the original staged water_protocol.py commands, now Voth by default. Complete the native build before class so its fit stage uses the cache.

- Verify the working Conda environment and quick command on the teaching machines.
- Run `calibrate_voth_water.py` beforehand so its native reference build is cached. Missing build tools can be installed with Conda's `cxx-compiler`, `make` and `git` packages.
- Pre-open `HANDS_ON.md`, `configs/voth_water_scan.json`, the calibration JSON, saved image and source/scope record.
- Use separate output folders per pair; repeated quick commands number their own folders.
- Use the five-minute fallback rule: inspect saved data instead of spending the class on installation.

## What changed scientifically

The main example now uses native Voth EVB3.2 coefficients/equations in a two-water OpenMM restriction. Coupling is geometry dependent; the calibration fits its amplitude to native energies and independently checks forces. This is not the earlier constant-coupling scan or an empirical fit to 3 kcal/mol. The old toy backend requires --model legacy explicitly; its outputs cannot be mixed with the new model. The current staged FEP is a conditional fixed-framework Voth test with coupling-assisted mapping and MBAR, not a flexible/bulk-water simulation.

Actual reference recovery: 15 training energies, 12 perturbed held-out configurations, forces never fitted, five extra relaxed checkpoints. Amplitude −21.064268 kcal/mol, common energy origin numerically zero, state offset exactly zero. Held-out maximum errors ~4.6e−14 kcal/mol and ~5.3e−13 kcal mol−1 Å−1 establish implementation agreement, not physical uncertainty.

Native calibration uses a documented patch restoring a legacy cut-pair initializer for a single isolated complex; the upstream gas-mode warning remains. The complete native bulk example also ran a 100-step execution control before that patch, not a statistical/transport validation. Full bulk OpenMM and experimental spectra remain unvalidated.

## Answer key

| Question | Expected answer |
| --- | --- |
| What is EVB? | A reactive Hamiltonian mixing alternative bonding descriptions. |
| What is Q here? | The Q molecular dynamics/free-energy package, not shorthand for a quantum electronic-structure calculation. |
| Does OpenMM alone provide EVB chemistry? | No; a force model and sampling/analysis implementation are needed. |
| What are R/P in the cluster? | Diabatic bond graphs, not proof of separate physical metastable basins. |
| Which atom moves? | H2, between O1 and O2; total charge +1. |
| What does delta=0 mean? | Equal O–H distances. It can be a minimum rather than a TS. |
| Why is H12 not the fitted amplitude alone? | The amplitude multiplies O–O/proton-position functions. |
| What was actually fitted? | An amplitude and common energy zero against native potential energies; no target barrier and no state-offset adjustment. |
| Why use held-out forces? | They independently test gradients and units rather than merely matching a few energies. |
| What does the 0.27 nm height mean? | A ~2.542 kcal/mol constrained potential difference, not a universal water activation free energy. |
| Why is the 0.30 nm value much larger? | It is a different stretched O–O slice of the same model. Geometry/constraints matter. |
| Which file changes current Voth MD length? | `configs/voth_fep.json`; steps are per window/replica. |
| Which file changes optimizer starts? | `configs/voth_fit.json`; these are native-energy starts, not chosen barriers. |
| Which file changes the separate static scan? | `configs/voth_water_scan.json`; no MD time. |
| Does a denser grid mean longer MD? | No. The current demo performs coordinate optimization, not dynamics. |
| Which file changes legacy FEP length? | The file explicitly passed to legacy FEP with `--config`, normally `configs/trial_fep.json`. |
| Does a smaller sample interval add dynamics? | No; it saves more correlated frames. |
| Is the full Voth bulk model now ported? | No. The two-water restriction lacks dynamic solvent-state search and environmental terms. |
| Can the water parameters be used in MHETase? | No. Enzyme chemistry/reference preparation is separate. |

## Recorded coordinate-scan results

| Fixed O–O | Center relative to slice minimum |
| --- | ---: |
| 0.24 nm | 0; locally convex shared-proton center |
| 0.27 nm | 2.542 kcal/mol; locally concave center |
| 0.30 nm | 18.225 kcal/mol; locally concave center |

All 183 spectator minimizations met the recorded criteria and none activated its generous coordinate bounds. Minima lie inside the selected grids. Curves are classical constrained potentials, not PMFs, spectra or nuclear-quantum proton distributions.

## Transfer to enzyme studies

The transferable procedure is chemical definition → documented potential → native/reference energy-force checks → appropriate sampling → uncertainty and interpretation. PETase and MHETase are distinct. This repository's WT MHETase deacylation inputs remain candidates, with geometry/forces, ion/electrostatics, improper warnings, reactive terms and reaction-path validation unresolved. Do not give participants enzyme production commands as a ready next step.

Ask each pair to report model identity, reference-calibration evidence, one constraint affecting its profile, and one missing physical validation. A low numerical barrier alone is not a successful answer.

## Staged pilot and fit-start exercise

Use the exact seven-stage sequence in HANDS_ON.md, with --run for relaxation/FEP/fitting and --open for the final profile. The tested 21-window pilot had 16,800 records, 39 resolved bins with no internal gaps, overlap ~0.104, no extra-state violations and no active wall. Only H2 moves in the declared fixed framework. All 15 native fit starts recovered the same amplitude. Those are numerical screens, not independent repeatability: one seed and correlated frames remain. The standalone relaxed potential slices and the sampled energy-gap PMF are different observables; do not equate their heights or estimate rates from biased window trajectories.
