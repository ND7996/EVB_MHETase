# MHETase deacylation with OpenMM and EVB

This repository contains the wild-type MHETase deacylation project, atom-mapped endpoint structures, OpenMM inputs, an Amber parameter lane, the water software trial, and project documents.

## Start here

Read [`WT_OpenMM_Start/README.md`](WT_OpenMM_Start/README.md) for Linux installation, EVBOpenMM setup, and the step-by-step workflow. The supplied endpoint candidate and its full parameter record are in [`WT_OpenMM_Start/amber_lane/README.md`](WT_OpenMM_Start/amber_lane/README.md).

The current three-week WT deacylation proposal is [WT_OpenMM_Start/project_docs/MHETase_project_proposal_updated.docx](WT_OpenMM_Start/project_docs/MHETase_project_proposal_updated.docx).

## Current readiness

Matched R and P OpenMM Systems are now supplied in the separate Amber lane (ff14SB protein, TIP3P water, GAFF2/Psi4-RESP modified residues). Static checks confirmed that the Systems deserialize, each contains 84,699 particles, the explicit atom map is bijective, mapped masses agree, and both endpoint net charges are −10 e. The files remain candidate inputs: the starting structures have very large force diagnostics, there are no explicit neutralizing ions, and two aromatic improper warnings need review.

The four reactive Morse triplets are gas-phase first-pass candidates. The EVB record still lacks soft-pair values and cutoffs; α and H12 have not been fitted. The MHETase adapter has an Amber14/Lorentz–Berthelot route, but no EVB scaffold or reaction simulation has been built. Do not start production MD, mapping-FEP, or EVB sampling until the geometry, ion setup, force-field warnings, and reactive parameter record are resolved.

The literature values 18.22 kcal/mol for the steered-work barrier and +2.6 ± 0.07 kcal/mol for the separate QM/MM reaction free energy are comparison targets, not Morse or coupling parameters.

## Folders

- `WT_OpenMM_Start/` — project workflow, coordinates, atom maps, scripts, parameter records and proposal.
- `WT_OpenMM_Start/amber_lane/` — compressed OpenMM Systems, force-field/QM provenance, candidate reactive terms, and static audit tools.
- `Water_Bond_EVB_Test/` — Voth-reference-calibrated two-water H5O2+ restriction in OpenMM, with native energy/force checks and the original prepare/relax/FEP/diagnose/fit/profile command style. Its sampled PMF is conditional on a fixed named-proton framework. Full bulk-water/experimental validation is separate; the old toy FEP workflow remains historical. Historical autoionization results are separate.

The endpoint XMLs are stored compressed to keep the GitHub checkout small. Linux decompression and static-audit commands are in the Amber-lane README. Large generated working systems, environments, trajectories and analysis outputs belong under the ignored `WT_OpenMM_Start/runs/` folder.

## Laboratory workshop

A [30-minute EVB/OpenMM/Q presentation and 30-minute practical](workshop/evb_lab/README.md) includes an editable PowerPoint, PDF, speaker notes, installation instructions, exact longer-run settings, saved-result fallback and the current water/enzyme limitations.

The updated proposal includes the [water-validation revision and new diagnostic figure](WT_OpenMM_Start/project_docs/WATER_VALIDATION_REVISION.md), distinguishing native-reference calibration from experimental and full bulk-water validation.

The previous compiler-free, illustrative seven-atom water test is preserved separately in [old_water](old_water/README.md).
