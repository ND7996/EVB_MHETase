> **Route notice:** This document describes the separate Amber/GAFF preparation route and contains legacy assumptions. For the requested P3 structures with the checked-out `D:\EVBOpenMM` source, follow `D:\MHETase\P3_OPENMM_BUILD_AND_RUN_GUIDE.md` and `P3_OPENMM_EVB_STEP_BY_STEP.md`. Do not combine this document's Amber Systems with the P3 FFLD/OPLS adapter.

# MHETase EVB/OpenMM: step-by-step build and use guide

## Purpose and current state

This folder is a build kit for the concerted overall deacylation hypothesis: two diabatic endpoints, R (acyl-Ser225–TPA ester + attacking water) and P (released TPA + regenerated Ser225). The intended net endpoint changes are:

1. Break Ser225 O1–C1; form water O–C1 (P atom names Ser OG and TPA OH).
2. Break water O–H2; form Ser O1–H2 (P Ser names OG–HG).

His528 is neutral in both endpoint structures. Its transient acceptance/donation of H2 is part of the paper's proposed path, but it is not a fifth endpoint bond change in this two-state construction. The EVB path must be checked against the His relay and C1–O2 tetrahedral/oxyanion valence region before claiming it reproduces the paper mechanism.

**Current build status:** the full 73,608-atom R/P coordinate map and R OpenMM System are available. The P coordinate graph passes structural checks. There is no P OpenMM System XML or fitted EVB parameter record, so the final EVB force System is not yet buildable. No molecular dynamics, mapping FEP, or free-energy profile has been run.

## Folder roles and model choice

- `D:\EVBOpenMM\src\evbopenmm` is the code checkout used by this project. The adapter discovers this checkout directly or through `EVBOPENMM_SRC`.
- `D:\MHETase\mhetase_openmm_inputs` contains the project-specific builder, parameter record template, preflight checks, and relaxation/FEP/analyze input templates.
- `D:\MHETase\mhetase_paper_amber_R.pdb` plus `mhetase_paper_amber_R_system.xml` are the solvent-complete author-derived R state (73,608 particles). The candidate full P coordinates are `mhetase_product_geometry_candidate.pdb`.
- `D:\MHETase\P3_MHETase\initial_structure.pdb` and `intermedia_structure.pdb` are the supplied P3 R-like and partially transformed structures.
- `mhetase_P3_reactant_endpoint.pdb`, `mhetase_P3_product_endpoint_candidate.pdb`, `mhetase_P3_R_to_P_mapping.json.gz`, and `mhetase_P3_product_endpoint_audit.json` are a P3-frame, 8,091-particle structural cross-check. It has one catalytic water and no bulk solvent; it is **not** a production EVB environment and does not have a product System.

Do not use the 8,091-particle P3 OPLS-AA/M audit System as one EVB diabat beside the 73,608-particle Amber R System. The force fields, particle counts and solvent environments differ. The main build path in this package is the solvent-complete paper-derived Amber R/P pair; the P3 files support structure mapping and mechanism checks. A P3-only OPLS route would require both endpoint Systems to be rebuilt consistently and bulk solvent added.

## Step 1 — Prepare the Python environment for the checkout

Use an environment with OpenMM 8.2 or newer and NumPy. This workstation's tested interpreter is shown below; substitute the lab machine's interpreter if different.

```powershell
$python = 'C:\Users\Nayanika\miniconda3\envs\quimica-echem\python.exe'
$env:EVBOPENMM_SRC = 'D:\EVBOpenMM\src'
$env:PYTHONPATH = "$env:EVBOPENMM_SRC;$env:PYTHONPATH"
& $python -c "import openmm, evbopenmm; print('OpenMM', openmm.__version__); print('EVBOpenMM', evbopenmm.__file__)"
```

The EVBOpenMM repository is imported from the local checkout; it need not be copied into this project folder. Keep the repository version/commit noted in the run record. The project adapter also tries `D:\EVBOpenMM\src` if `EVBOPENMM_SRC` is unset.

## Step 2 — Check the current structural inputs

```powershell
& $python 'D:\MHETase\mhetase_openmm_inputs\audit_mhetase_product_state_chemistry.py'
```

Current expected output is **structural PASS / System NOT_READY**, with exit code 2. This means the atom map, 17-atom TPA/11-atom Ser inventory, water removal, endpoint bond changes and distal TPA-core connectivity pass, but the product force parameters cannot be checked until the P XML exists. This script is a static audit and does not create an OpenMM Context.

The P3-frame coordinate audit is recorded in `mhetase_P3_product_endpoint_audit.json`. It reports 8,091 mapped atoms and an R-to-P3 alignment RMSD of approximately 0.109 Å over 4,135 protein heavy atoms. Treat its product geometry as a mapped coordinate candidate only.

To regenerate those static P3-frame inputs from the current product candidate and P3 start structure:

```powershell
& $python 'D:\MHETase\build_p3_product_endpoint_geometry.py'
```

This writes the P3-frame R/P coordinate PDBs, an 8,091-pair map and an audit JSON in `D:\MHETase`. It rebuilds coordinates/topology only; the R/P force-field Systems are separate inputs.

## Step 3 — Generate a product-state force field and System

Use a force-field route consistent with the solvent-complete R state. The paper reports ff19SB protein and GAFF/AMBER atom types with RESP charges for the acylated reactant, but it does not supply released-TPA/regenerated-Ser product parameters. Product parameters must be generated and documented.

Required product-state decisions and outputs:

1. Confirm TPA protonation (candidate TPA net charge −1), Ser225 neutral hydroxyl, His528 neutral tautomer, and the assignment of both water hydrogens.
2. Derive product TPA atom types, charges, bonded terms, Lennard-Jones values and 1–4 scaling with a stated method; preserve equivalent treatment of the terminal carboxylate O3/O4 unless evidence supports an asymmetry.
3. Use Ser225 parameters from the same compatible protein force-field family, including peptide-boundary and CMAP terms.
4. Assemble the complete P state with 73,608 particles in the P PDB order, matched atom identities/elements/masses and unchanged solvent/protein parameters. Record every intended change to bonds, angles, torsions, constraints, exceptions and 1–2/1–3/1–4 exclusions.
5. Serialize the product state at:

```text
D:\MHETase\mhetase_product_geometry_candidate_system.xml
```

The P3 `SMT_param.log` is reactant-only; `SMT2param.ffld11` has a fatal Lewis-structure assignment failure. The local environment currently lacks AmberTools executables, OpenFF Toolkit, OpenMMForceFields, ParmEd and Schrödinger `ffld_server`. Do not substitute the P3 OPLS parameters into the Amber R System.

Detailed parameter handoff: `product_state_parameterization_plan.md`, `tpa_product_parameterization_input.json`, `tpa_product_O3_negative_3D.sdf`, `tpa_product_O4_negative_3D.sdf`, and `forcefield_parameter_provenance_reconciliation.md`.

## Step 4 — Audit both diabatic Systems

After creating the P XML, run:

```powershell
& $python 'D:\MHETase\mhetase_openmm_inputs\audit_mhetase_product_state_chemistry.py'
& $python 'D:\MHETase\mhetase_openmm_inputs\audit_rp_particle_systems.py'
```

The first checks product fragment and reactive-bond chemistry, P TPA and Ser charge sums, R/P total charge, mapped particle masses, unchanged-region nonbonded terms and required reactive harmonic bonds. The second checks full map coverage, particle counts, masses, constraints and mapped particle parameters. Resolve every reported mismatch; do not weaken tolerances simply to obtain a pass. Then complete the broader bonded-force and exclusion audit in `preflight_checklist.md` and `evb_topology_fidelity_audit.md`.

These are static checks. A pass does not prove the EVB surface or paper mechanism.

## Step 5 — Establish reaction-path references before filling EVB parameters

Prepare atom-mapped QM/MM reference geometries and energies along the overall reaction. The reference set must cover R-like, transition-region and P-like structures and include the His528–H2 relay plus the C1–O2 valence change. Record electronic method, embedding, protonation, QM charge/multiplicity, link atoms and uncertainty.

A blocked working record exists at `evb_parameter_fit_record.json`, alongside the clean `evb_parameter_fit_record.template.json`. Fill the working record only from reviewed reference data; its current null parameter values are intentional. It requires, for each of the four atom pairs, `r0_nm`, `de_kj_mol`, and `alpha_per_nm`; C/O/H soft-pair parameters; nonbonded cutoffs; source-data IDs; and documented checks. The R/P offset and coupling must be calibrated against the reference surface and endpoint free energy. The paper's 18.22 kcal/mol steered-work barrier and steering spring constant are comparison/context values, not Morse or coupling parameters.

Do not mark `validation.status` as `reviewed_validated` until the mechanism, fit residuals, uncertainty and parameter sensitivity have actually been reviewed. The loader intentionally rejects null, guessed, or unreviewed values.

## Step 6 — Build and serialize the EVB force System (build only)

Once the P XML and reviewed fit record exist, build the EVB scaffold:

```powershell
& $python 'D:\MHETase\mhetase_openmm_inputs\build_mhetase_evb_cli.py' `
  --parameters 'D:\MHETase\mhetase_openmm_inputs\evb_parameter_fit_record.json' `
  --output-system 'D:\MHETase\mhetase_evb_scaffold.xml'
```

The command loads the two audited endpoint Systems and full R→P map, sets the candidate 38-explicit-atom EVB QM partition, validates each diabat's bonded terms/exclusions, adds the four reactive Morse/soft-pair and state-dependent exclusion forces, and serializes the scaffold. It does **not** create a Context, evaluate energies, minimize, or run dynamics. Reconcile the 38/39 explicit-atom/link-cap accounting before claiming the paper's exact QM region.

After serialization, inspect particle/force inventories, global parameters, force groups, mapped reactive-pair indices and state-specific exclusions against the builder record. The standard `EVBSystem` scaffold is not evidence that the EVB profile is calibrated.

## Step 7 — Prepare endpoint relaxation (`genrelax` analogue)

The full-system OpenMM driver, reference template and blocked working configuration are already prepared:

- `mhetase_endpoint_relaxation_run.py`
- `mhetase_endpoint_relaxation_run.template.json` (reference template)
- `mhetase_endpoint_relaxation_run.json` (blocked working copy)

The working-copy status is `blocked_pending_product_system_and_protocol_review`. It contains the full R inputs and a placeholder P System path, but the P System does not exist. Ensemble, stage durations, pressure choice, output locations and platform still require protocol review. The driver requires the working configuration marked `reviewed_ready` and an explicit `--run` flag before it creates an OpenMM Context or performs minimization/MD. Do not run it until the P System and structural/force audits pass. The auxiliary water geometry restraint and flexible reactive O-H bonds also require a reviewed timestep and constraint policy.

## Step 8 — Prepare mapping FEP (`genfep` analogue) and analyze

The full-system mapping-FEP runner, reference template and blocked working configuration are prepared:

- `mhetase_mapping_fep_run.py`
- `mhetase_mapping_fep_run.template.json` (reference template)
- `mhetase_mapping_fep_run.json` (blocked working copy)

The working copy is blocked until the complete audited P System and a reviewed EVB fit record exist. It includes the complete R/P atom-map path, candidate 38-atom force-partition input, output location and a provisional 11-window lambda grid. Temperature, timestep, friction, per-window step counts, sampling interval, seeds and platform remain unset. The runner requires `reviewed_ready` and `--run` to sample. Do not treat this lambda schedule as validated or execute it before P-system, reactive-force and parameter-calibration gates pass.

Mapping lambda mixes endpoint Hamiltonians; it is not a chemical distance. Adjacent-window energy-gap overlap and block stability are sampling diagnostics, not proof that the enzyme reaction profile is correct. Calibrate/analyze the EVB adiabatic profile separately against method-matched reference data, and report barrier, reaction free energy, uncertainty, parameter sensitivity and His-relay/tetrahedral-region mechanism checks.

## Step 9 — Mutants and five-week work sequence

Start with WT and complete the endpoint/System/reference/EVB gates first. Then build Ser131Gly as a separate sequence/structure/parameter set, preserving the same choices and diagnostics. Compare the chemistry-conditioned barrier and the frequency of near-attack water geometries, and separate a chemical effect from altered water positioning.

A realistic five-week order is: (1) endpoint chemistry, QM region and parameter-source decision; (2) generate product parameters/System and audits; (3) generate/curate reaction-path references and build the force scaffold; (4) endpoint preparation and FEP driver/pilot readiness; (5) WT diagnostics, then mutant preparation if the WT gates pass. The schedule is conditional on obtaining the missing Amber/GAFF/RESP and reference-data capabilities early; it does not promise a validated mutant comparison within five weeks.

## Source files in this folder

See `README.md` for the complete artifact inventory. The concise status is `D:\MHETase\MHETase_EVB_MODEL_BUILD_STATUS.md`; static endpoint chemistry is in `p_state_chemistry_validation.md` and `.json`; the P3 coordinate-only cross-check is in `mhetase_P3_product_endpoint_audit.json`.


