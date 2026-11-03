# MHETase P3 deacylation EVB preparation

This repository contains structural audits, parameter-source inventories, OpenMM/EVBOpenMM input-preparation scripts, and handoff guides for modeling MHETase deacylation from the P3 structures.

## Current status

The P3 structural mapping and many parameter-source audits are prepared. The **production R/P OpenMM Systems and scientifically validated EVB model are not yet built**. Product TPA charges/parameters, a consistent disulfide parameter treatment, method-matched path evidence, and fitted EVB reactive terms remain open. Candidate parameters and audit-only Systems are labeled as such in the reports.

Start with:

- [`mhetase_openmm_inputs/current_status_and_next_steps.md`](mhetase_openmm_inputs/current_status_and_next_steps.md) — project status and remaining gates
- [`mhetase_openmm_inputs/P3_OPENMM_BUILD_AND_RUN_GUIDE.md`](mhetase_openmm_inputs/P3_OPENMM_BUILD_AND_RUN_GUIDE.md) — staged OpenMM preparation workflow
- [`mhetase_openmm_inputs/P3_TWO_STATE_MECHANISM_FEASIBILITY.md`](mhetase_openmm_inputs/P3_TWO_STATE_MECHANISM_FEASIBILITY.md) — paper scope, mechanism limits, and EVBOpenMM implementation audit
- [`GITHUB_UPLOAD_READINESS.md`](GITHUB_UPLOAD_READINESS.md) — repository-size and large-file plan

## Local software environment

The environment definitions and setup scripts are in `parameterization_toolchain/`. After creating the local environment, activate it in PowerShell with:

```powershell
. .\parameterization_toolchain\use_mhetase_evb_tools.ps1
```

The installed environments and package caches under `parameterization_toolchain/.local_tools/` are intentionally excluded from Git and can be recreated from the included definitions.

## Large author archive

The 1.6 GB raw Pedro-group MD archive remains on the local workstation and is excluded from Git to keep the repository compact. Its provenance and checksum are recorded in `mhetase_openmm_inputs/external_reference/PLATERO_ROCHART_SMD_INPUT_AUDIT.md`. The author deposit is available at [Zenodo record 10.5281/zenodo.13149215](https://zenodo.org/records/13149215). The smaller reaction-input archive, extracted inputs, papers, audit reports, and project-generated structures remain in the repository.

## GitHub notes

The root `.gitignore` excludes local software caches, Python caches, the named raw archive, and `timer.dat`. The GPX-style directory tree contains navigable copies of key MHETase inputs and documents. Review `git status --short` before committing. No files have been staged or pushed.

## GPX-style working layout

A navigable MHETase working-tree layout adapted from GPX6 is documented in [Ptase/README_GPX_STYLE_LAYOUT.md](Ptase/README_GPX_STYLE_LAYOUT.md). It preserves the P3/OpenMM scope and distinguishes candidate from production inputs.
