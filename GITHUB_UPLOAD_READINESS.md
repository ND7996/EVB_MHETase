# GitHub upload readiness

Updated: 3 November 2026

## Size plan

The repository is prepared to keep source code, project documentation, small structures, parameter/audit inputs, and reproducible environment definitions in ordinary Git. GitHub currently blocks regular Git files above 100 MiB, enforces a 2 GB push limit, and recommends keeping a repository ideally below 1 GB. See [GitHub repository limits](https://docs.github.com/en/repositories/creating-and-managing-repositories/repository-limits) and [GitHub large-file guidance](https://docs.github.com/en/repositories/working-with-files/managing-large-files/about-large-files-on-github).

Two local-only items dominate the current disk footprint:

- `parameterization_toolchain/.local_tools/` is about 10 GB of installed Windows environments and package caches. It is ignored. The environment YAML files, activation scripts, setup notes and installation records remain available to recreate the tools.
- `mhetase_openmm_inputs/external_reference/Pedro_2023_MD_SMD_data.tar.bz2` is about 1.6 GB. It is ignored because its contents are archived source data; the local literature audit documents the archive provenance, checksum and inventory, and the smaller reaction-input archive plus extracted project files remain available separately.

These files remain on this computer. `.gitignore` only prevents new Git additions; it does not delete local files. No current project source, small structure, paper, audit, parameter candidate, or setup document is ignored by these rules.

The current uploadable working-tree snapshot is about **190.8 MiB across 415 files before Git compression**, with no individual file at or above 50 MiB. The largest eligible file is the 32.2 MB audit-only R System XML. This is comfortably below GitHub's repository recommendation and per-file warning threshold. Recheck after adding new trajectories or other run outputs.

## What to review before committing

- The current branch is `main` and has an `origin` remote. No files have been staged or pushed as part of this preparation.
- The working tree has project files waiting to be added. Review `git status --short` before selecting files for a commit.
- `Group_Meeting_29_10_revised.docx` appears as deleted relative to the current commit, while newer meeting documents are untracked. Confirm that replacement is intentional before committing that deletion.
- Review the new `.gitignore` using `git check-ignore -v <path>` if a file appears missing from `git status`.
- Git LFS is installed, but is not needed for the current upload plan because the oversized raw archive is excluded and project artifacts are small enough for ordinary Git. Keep future trajectories and other generated bulk outside the repository unless they are specifically needed and an LFS/storage plan is chosen.
- A filename scan found no obvious credential/private-key filenames. This is not a content-level secret scan; inspect credentials before publishing a public repository.

## Current project status

This repository contains preparation scripts, P3 structural and parameter audits, source papers/inputs, and run guides. The production P3 R/P OpenMM Systems and a scientifically validated EVB model are not complete. Keep the project status documents explicit about candidate versus approved parameters and do not present audit-only XML files as production Systems.
