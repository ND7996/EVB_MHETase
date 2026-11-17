# MHETase deacylation with OpenMM and EVB

This repository contains the wild-type MHETase deacylation project, atom-mapped endpoint structures, OpenMM inputs, an Amber parameter lane, the water software trial, and project documents.

## Start here

Read [`WT_OpenMM_Start/README.md`](WT_OpenMM_Start/README.md) for Linux installation, EVBOpenMM setup, and the step-by-step workflow. The supplied endpoint candidate and its full parameter record are in [`WT_OpenMM_Start/amber_lane/README.md`](WT_OpenMM_Start/amber_lane/README.md).

The proposal with links to the public Kemp workshop is [MHETase_project_proposal_updated_with_Kemp_EVB_Workshop.docx](WT_OpenMM_Start/project_docs/MHETase_project_proposal_updated_with_Kemp_EVB_Workshop.docx).

## Current readiness

The active Amber v2 lane contains both wild-type MHETase endpoint structures and complete classical OpenMM Systems: **84,679 mapped particles**, explicit solvent, **10 Na+**, and neutral charge in both states. A [short restrained classical endpoint run](WT_OpenMM_Start/README.md) now uses Conda, OpenMM and NumPy, with no Voth compiler or parameter-generation installation. Starting coordinates are partially minimized; the runner continues PME minimization before a default **1 ps** NVT test.

A separate **explicitly provisional three-window mapping-FEP execution test** is now available in the WT guide. Physical **EVB/FEP parameterization remains unfinished**: fitted C/O/H soft-pair values, a validated QM-region cutoff, fitted α/H12 and reaction-path validation remain incomplete. The exploratory adapter repairs ion mapping and native constrained bonds/angles; the older gated adapter is unchanged. Classical smoke dynamics does not produce a reaction barrier. Historical 84,699-particle unneutralized candidates remain separate from the active v2 inputs.

The 18.22 kcal/mol value is Platero-Rochart et al.’s overall steered DFTB3/MM barrier for deacylation. Pinto et al. provide the two-event reference profile used in the proposal: 19.35 ± 0.15 kcal/mol for the rate-limiting water-attack event and an approximately 1.86 kcal/mol collapse barrier read from their plotted profile. Knott et al.’s +2.6 ± 0.07 kcal/mol value is a separate overall reaction free energy. These values have different meanings and none directly sets Morse or EVB coupling parameters.

## Folders

- `WT_OpenMM_Start/` — project workflow, coordinates, atom maps, scripts, parameter records and proposal.
- `WT_OpenMM_Start/amber_lane/` — compressed OpenMM Systems, force-field/QM provenance, candidate reactive terms, and static audit tools.
- `Water_Bond_EVB_Test/` — Voth-reference-calibrated two-water H5O2+ restriction in OpenMM, with native energy/force checks and the original prepare/relax/FEP/diagnose/fit/profile command style. Its sampled PMF is conditional on a fixed named-proton framework. Full bulk-water/experimental validation is separate; the old toy FEP workflow remains historical. Historical autoionization results are separate.

The endpoint XMLs are stored compressed to keep the GitHub checkout small. Linux decompression and static-audit commands are in the Amber-lane README. Large generated working systems, environments, trajectories and analysis outputs belong under the ignored `WT_OpenMM_Start/runs/` folder.

## Laboratory workshop

The [EVB/OpenMM/Q laboratory workshop](workshop/evb_lab/README.md) includes a short introduction, a hands-on practical, installation instructions, longer-run settings, saved-result fallback and current water/enzyme limitations.

The updated proposal includes the [water-validation revision and new diagnostic figure](WT_OpenMM_Start/project_docs/WATER_VALIDATION_REVISION.md), distinguishing native-reference calibration from experimental and full bulk-water validation.

Archived water plots and coupling-sensitivity case studies are in [old_water/case_studies](old_water/case_studies/README.md). The [case-by-case compilation](old_water/case_studies/COUPLING_SCAN_COMPILATION.md) shows 11 fixed-coupling reanalyses with profile barriers from 16.36 to 3.06 kcal/mol; these illustrate parameter sensitivity, not independent simulations or physical calibration. The scan manifest hashes do not match the raw record and model files currently present, so the archived profiles have not been independently reproduced. These cases are separate from the Kemp workshop and the current Voth-reference workflow in [Water_Bond_EVB_Test](Water_Bond_EVB_Test/README.md).

A separate [MHETase WT workshop](workshop/mhetase_wt/README.md) adds the enzyme input audit and short classical endpoint practical alongside the existing water workshop. New endpoint run results stay in ignored `WT_OpenMM_Start/runs/`.

## Kemp elimination paper and workshop

The [public Kemp EVB workshop](https://github.com/ND7996/Kemp-EVB-Workshop) is a separate repository from this MHETase project. Its site now follows three parts: **What is EVB?**, **What has Kemp shown?**, and **Try it**. The page includes browser-based exercises and an optional short OpenMM/EVBOpenMM calculation for Linux. The slide deck and presentation page have been removed; the reaction scheme and participant worksheet remain. The site is published from the Kemp workshop repository, which contains the public teaching materials only.
