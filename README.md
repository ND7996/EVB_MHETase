# MHETase deacylation with OpenMM and EVB

This repository contains the structures, atom maps, parameterization evidence, scripts, and project documents for studying the water-driven deacylation step of wild-type MHETase.

## Start here

Use the [WT OpenMM/EVB project guide](WT_OpenMM_Start/README.md), then follow its single [detailed Linux workflow](WT_OpenMM_Start/docs/P3_OPENMM_EVB_LINUX_WORKFLOW.md). The workflow starts with software installation and continues through endpoint preparation, EVB construction, sampling, fitting, and validation.

The project uses OpenMM with EVBOpenMM as a separate source checkout. Runtime output is kept under `WT_OpenMM_Start/runs/` and excluded from Git. The current scope is wild-type deacylation; the guide identifies the remaining force-field and reference-data decisions needed before production calculations.

## Energetic comparison targets

The primary barrier comparison is 18.22 kcal/mol, and the selected reaction free-energy comparison is +2.6 ± 0.07 kcal/mol. They come from different studies and estimators and are used as separate calibration targets; neither is an EVB coupling parameter. The Knott same-study barrier of 19.8 ± 0.10 kcal/mol is a separate comparison.
