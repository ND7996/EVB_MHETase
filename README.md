# MHETase WT OpenMM / EVB project

This repository is organized around one project folder: [`WT_OpenMM_Start`](WT_OpenMM_Start/README.md). It contains the P3-native shared-solvent reactant/product candidates, source coordinates, parameter-source evidence, OpenMM/EVBOpenMM input scripts, templates, the updated proposal and handoff documents.

## Start here

Read [`WT_OpenMM_Start/README.md`](WT_OpenMM_Start/README.md). It explains the workflow and current readiness. The files are preparation materials; production R/P OpenMM Systems and a fitted, validated EVB model have **not** been built or run. OpenMM relaxation, FEP and EVB production have not been run.

The project uses OpenMM with the separate EVBOpenMM checkout at `D:\EVBOpenMM`. Local parameterization tools are kept outside this GitHub project folder; their small setup manifests are copied into the project. Do not commit local environments, caches, author MD archives or unrelated Amber artifacts.

The primary barrier comparison target is 18.22 kcal/mol. The reaction free-energy target (+2.6 ± 0.07 kcal/mol) is separate. Neither value directly determines the EVB coupling or should be forced into an off-diagonal parameter.
