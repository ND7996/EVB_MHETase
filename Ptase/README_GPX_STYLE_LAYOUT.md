# GPX-style project layout for MHETase

This repository follows the working-folder pattern used in `GPX6`: `input`, `prep_scripts`, `prep_structures`, `parameters`, `analysis_scripts`, `cluster_scripts`, `manuscript_files`, and `docker`. Project-specific branches are adapted for P3 MHETase. GPX6-only human/mouse, selenium, QDyn, and submission-review materials are not copied as if they applied here.

## Folder map

- `input/fep/` — OpenMM mapping/FEP planning templates. They are gated and are not ready to run before production endpoint Systems and reviewed fit inputs exist.
- `input/relax/` — endpoint preparation and relaxation templates.
- `input/evb/` — atom mapping/build and parameter-fit templates.
- `prep_scripts/` — P3 endpoint builders and OpenMM/EVB preparation scripts copied from `mhetase_openmm_inputs/`; audit utilities are kept under `analysis_scripts/`.
- `prep_structures/P3_WT/` — P3 structures and atom-mapped reactant/product endpoints, plus a `shared_solvent_coordinate_candidates/` set. Candidate product/solvent coordinates are not parameterized production systems.
- `prep_structures/S131G/` — reserved for mutant-specific structures; no mutant endpoint has been generated here yet.
- Source structure and mechanism papers are stored once in `manuscript_files/literature/`.
- `parameters/P3_OPLS_AAM/` — P3 force-field source and acyl-reactant FFLD output. No complete production R/P System pair is included.
- `parameters/product_state_candidates/` — product-parameter handoffs and audits; these remain candidates, not approved parameters.
- `parameters/paper_Amber_reference/` — separate Amber-family reference System. Do not mix it with P3/OPLS EVB diabats.
- `analysis_scripts/alignment/` — static structural, atom-map, connectivity, and parameter-source audits, with duplicate reports removed.
- `analysis_scripts/P3_WT/` — mechanism, relay, reaction-path, and literature comparison reports.
- `analysis_scripts/S131G/` — reserved for matched mutant analysis.
- `analysis_scripts/parameter_audits/` — the canonical copies of product-state, charge, reactive-term, disulfide, and parameter-provenance checks.
- `analysis_scripts/Scripts_to_generate_figures/` — reserved for project analysis figures.
- `cluster_scripts/OpenMM/` — build-only P3 adapter; no production runner is included because the model is not ready to run.
- `manuscript_files/` — proposal, group-meeting material, literature copies, and a `Figures/` source-assets folder.
- `docker/` — reserved. Current setup uses the environment files and scripts under `parameterization_toolchain/`; no Docker image has been prepared.

## Source of truth and status

Detailed workflow and current blockers remain in `mhetase_openmm_inputs/` and root `P3_OPENMM_EVB_BUILD_HANDOFF.md`. This layout is a navigable copy of key inputs, not a second independent model. The calibrated EVB model is **not built**, and no production MD/FEP was run. Read root `MHETase_EVB_MODEL_BUILD_STATUS.md` before building or sampling.


