# MHETase P3 EVB project

This folder organizes the MHETase P3 project using the working-folder pattern from GPX6. The goal is to prepare, validate, and eventually run an EVB model of the water-driven deacylation step in OpenMM.

## Current status

The atom mapping, candidate endpoint coordinates, static structure audits, build adapter, and input templates are prepared. The production reactant and product OpenMM Systems are **not** ready, and the EVB model is **not yet built or calibrated**. No production MD or FEP has been run. The product-state TPA/reactive-site parameters, consistent disulfide treatment, matched reaction-path reference data, and fitted EVB terms are still required.

Do not start production dynamics until the endpoint systems and EVB model pass the checks below. A candidate PDB, parameter handoff, or serialized force scaffold by itself is not evidence that the model is chemically valid.

## Step-by-step path to a production run

### 1. Read the project handoff and current status

Start with the detailed [P3 build handoff](../P3_OPENMM_EVB_BUILD_HANDOFF.md), the [P3 OpenMM build and run guide](../P3_OPENMM_BUILD_AND_RUN_GUIDE.md), and the [current model status](../MHETase_EVB_MODEL_BUILD_STATUS.md). The [folder map](README_GPX_STYLE_LAYOUT.md) explains where the organized copies are located. The technical source files remain in `../mhetase_openmm_inputs/`.

### 2. Confirm the chemical endpoints and atom mapping

Review `prep_structures/P3_WT/` and its mapping/audit files. Confirm the reactant (R) and product (P) atom identities, the forming and breaking bonds, the transferred hydrogen, and the endpoint protonation states for Ser225, His528, Asp492, and TPA. Confirm how the proposed water–His528–Ser225 proton relay and carbonyl C1–O2 valence change will be represented. The endpoint structures are candidates; this review must agree with the intended EVB state definitions before parameterization proceeds.

**Gate:** an atom-mapped R-to-P chemical specification with reviewed hydrogen and protonation assignments.

### 3. Complete compatible R and P OpenMM systems

Prepare both endpoints with the same force-field lineage, solvent and ion model, atom list/order, particle masses, constraints, and nonbonded settings. The P state needs suitable TPA and changed reactive-site parameters. Resolve the P3 disulfide terms and total charge. Keep the separate Amber reference system in `parameters/paper_Amber_reference/` separate; do not mix it with P3/OPLS EVB states.

**Gate:** complete, matched R and P OpenMM Systems with documented parameter provenance and no unresolved reactive-site or topology terms.

### 4. Audit and check endpoint stability

Run the structural and parameter audits in `analysis_scripts/` and follow the checks in the P3 build guide. Verify atom mapping, bonds, charges, exclusions, constraints, solvent, and endpoint geometry. Check that each endpoint can be instantiated and remains stable under the agreed preparation protocol. Fix any mismatch before EVB assembly.

**Gate:** R and P pass the same-system compatibility checks and endpoint stability checks.

### 5. Obtain or prepare reaction-path reference data

Assemble atom-mapped quantum or QM/MM reference structures and energies for reactant, product, and the reaction region. The path must cover water attack, Ser225 cleavage, the His528 proton relay, and the carbonyl C1–O2 valence change. Document the electronic-structure method, environment, protonation, charge, boundary/link atoms, restraints, and uncertainty so the data are suitable for this model.

The published 18.22 kcal/mol steered-work estimate and the published QM/MM free-energy profile are comparison targets. They do not, by themselves, supply the matched point-by-point reference data or EVB parameter values needed for fitting.

**Gate:** a reviewed, method-consistent reference set that spans the intended chemistry.

### 6. Fit and test the EVB parameters

Use the reference data to fit the reactive bond terms, soft-core treatment, relative state energy, and state coupling. Record the data source and units for every parameter. Test parameter sensitivity and check whether the adiabatic EVB path reproduces the intended chemistry without inventing a stable intermediate unsupported by the reference path.

**Gate:** a completed, reviewed fit record that passes endpoint, path-chemistry, and sensitivity checks.

### 7. Build and audit the EVB force scaffold

Use the P3-specific adapter in `cluster_scripts/OpenMM/` with the audited R/P systems and reviewed fit record. Follow the build-only instructions in the handoff and P3 guide. Inspect the serialized scaffold and its metadata for atom order, mapped reactive pairs, force-field consistency, and expected EVB terms. Successful file generation alone does not validate the model.

**Gate:** the force scaffold passes static and mechanistic audits. No production run script is provided yet because the required systems and fit record are incomplete.

### 8. Run short validation pilots

After the scaffold passes review, run small, controlled validation jobs using the agreed restraints and sampling scheme. Check that energies remain stable, endpoints behave correctly, the reaction region is sampled, and independent pilot replicas tell a consistent story. Examine reaction-coordinate geometry, proton relay, and C1–O2 distances rather than relying only on total energy.

**Gate:** pilot runs are stable, chemically interpretable, reproducible enough to justify production, and meet predefined convergence criteria.

### 9. Freeze the production protocol

Before launching production, document the sampling method, lambda/reaction-coordinate schedule, restraints, temperature, timestep, equilibration, replica count, data saved, analysis steps, uncertainty method, and stopping/convergence criteria. Choose these based on the validated model and pilots. The paper's steered-MD settings are not automatically EVB settings.

**Gate:** the protocol and analysis plan are reviewed, and the exact production inputs are archived.

### 10. Run wild type, analyze, then consider S131G

Run the validated wild-type production calculation first. Analyze the free-energy profile, barrier, reaction free energy, uncertainty, convergence, and atom-level path geometry. Compare with literature values while respecting the differences in methods. Only after wild type passes validation should the matched S131G model be prepared and run with the same protocol.

**Production is ready only when all earlier gates pass.** If a gate fails, stop at that stage, record the missing or inconsistent input, and fix it before scaling up.

## Documents to start with

- [Revised proposal](manuscript_files/proposal/MHETase_project_proposal_revised.docx)
- [Group-meeting brief](manuscript_files/proposal/Group_Meeting_29_10_with_importance.docx)

## Folder map

- `input/fep/`, `input/relax/`, `input/evb/` — stage-specific templates; these are not production-ready inputs.
- `prep_scripts/` — structure preparation, mapping, and build scripts; audit utilities and reports are kept under `analysis_scripts/`.
- `prep_structures/P3_WT/` — P3 wild-type inputs and endpoint candidates, including the shared-solvent coordinate candidate. Source papers are kept once under `manuscript_files/literature/`.
- `prep_structures/S131G/` — reserved; a mutant endpoint has not yet been prepared.
- `parameters/` — P3/OPLS source, product parameter candidates, and a separate Amber reference route.
- `analysis_scripts/` — structural, mechanistic, and parameter audits.
- `cluster_scripts/OpenMM/` — P3 build-only adapter; production runner scripts are not yet available.
- `manuscript_files/` — the revised proposal, current group-meeting brief, selected papers, and paper figure assets.
- `docker/` — reserved; use the reproducible environment definitions and setup files in `../parameterization_toolchain/`.

