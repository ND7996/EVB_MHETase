# Wild-type MHETase OpenMM starter set

This is the one project folder to use inside `D:\MHETase`. The rest of the repository root contains Git metadata, its `.gitignore`, and this short entry-point README. The OpenMM project uses the P3-native shared-solvent R/P candidate pair and models the single overall WT deacylation event. No mutant set is part of the current three-week scope.

## Readiness

This is a prepared project, **not a complete/run-ready EVB model**. The candidate coordinates, map, source structures, parameter evidence, input scripts, templates and task documents are included. The production endpoint OpenMM Systems, fully reviewed product/disulfide parameters, mapped QM/MM path reference data, fitted EVB record, and audited production scaffold remain to be completed. No endpoint relaxation, FEP, MD or EVB production sampling has been run.

## Workflow

1. Read `docs/current_status_and_next_steps.md`, `docs/MHETASE_EVBOPENMM_FULL_SYSTEM_WORKFLOW.md`, `docs/P3_TWO_STATE_MECHANISM_FEASIBILITY.md`, and `project_docs/P3_OPENMM_BUILD_AND_RUN_GUIDE.md`.
2. Inspect `inputs/coordinates/` and `docs/reaction_state_atom_ledger.md`. The shared-solvent coordinates contain 84,699 particles; do not mix these with the paper-derived Amber system.
3. Resolve the compatible protein, disulfide, TPA-product and regenerated Ser parameters. Candidate files are evidence only, not approved parameters.
4. Build and validate both endpoint OpenMM Systems, then generate/map the path reference data and fit EVB parameters. The 18.22 kcal/mol activation barrier and +2.6 ± 0.07 kcal/mol reaction free energy are separate comparison targets; do not set the EVB coupling equal to either target.
5. Only after the recorded gates pass, configure and run endpoint relaxation/FEP and EVB sampling with the included gated scripts and templates.

## Included layout

- `inputs/coordinates/`, `P3_outputs/solvation_candidate/` — P3 R/P candidate structures and mapping files.
- `P3_MHETase/`, `inputs/forcefield_sources/`, `mhetase_openmm_inputs/` — starting structure, parameter sources and reactive-region audits.
- `scripts/`, `templates/` — OpenMM / EVBOpenMM builders, helpers, configs and run drivers.
- `docs/`, `project_docs/` — status, mechanism/atom mapping, technical handoffs, build guides, proposal and group-meeting brief.
- `parameterization_toolchain/` — small environment definitions and local-tool setup notes only.

## External prerequisites

OpenMM is the molecular dynamics engine. The EVB extension source is expected at `D:\EVBOpenMM\src` (or set `EVBOPENMM_SRC`). Local parameterization tool installations and Conda caches are deliberately outside this folder and excluded from GitHub. Review `parameterization_toolchain/` for environment files and setup instructions.

The project does not use Q. No production model has been generated and no simulations have been run. See `docs/current_status_and_next_steps.md` for the open technical gates and the next tasks.
