# MHETase WT OpenMM/EVB project

This folder contains the P3-native structures, atom maps, parameterization evidence, OpenMM/EVBOpenMM scripts, configuration templates, and project documents for the wild-type MHETase deacylation study.

## Start here

Follow the single detailed [Linux EVB workflow](docs/P3_OPENMM_EVB_LINUX_WORKFLOW.md). It explains the required and optional software, external parameter/reference inputs, and installation from a clean Linux setup, then covers endpoint preparation, parameter checks, scaffold construction, relaxation, mapping FEP, calibration, and validation.

The project studies the overall water-driven deacylation event using reactant and product endpoints. It is scoped to wild type; mutants are outside the current three-week plan. The workflow uses OpenMM and the separate EVBOpenMM source checkout. It does not use Q/Qtools.

## Project status

The structural candidates, atom mapping, scripts, and templates are prepared. The next research tasks are to establish compatible complete R/P force fields, build and review both endpoint Systems, assemble mapped reference data, and then fit and evaluate the EVB model. The workflow explains the readiness checks at each stage.

## Contents

- `P3_outputs/solvation_candidate/` and `inputs/coordinates/` — P3 shared-solvent coordinates, maps, and geometry references.
- `P3_MHETase/`, `inputs/forcefield_sources/`, and `mhetase_openmm_inputs/` — source structures, force-field evidence, and reactive-region audits.
- `scripts/` and `templates/` — OpenMM/EVBOpenMM tools and their working-input templates.
- `docs/` and `project_docs/` — mechanism, atom ledger, parameter handoffs, proposal, and group-meeting materials.
- `parameterization_toolchain/` — Linux environment definitions and installation planning notes.

Generated working configurations, Systems, trajectories, and analysis products belong under `runs/`. That directory is ignored by Git so large run outputs are not added to the repository.
