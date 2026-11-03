# P3 MHETase EVB/OpenMM: build status and exact use sequence

Target checkout: D:\EVBOpenMM (Python source package D:\EVBOpenMM\src\evbopenmm)
Project inputs: D:\MHETase\P3_MHETase
Prepared files: D:\MHETase\mhetase_openmm_inputs
Scope: preparation/build instructions only. No OpenMM Context, minimization, MD, mapping-FEP, or reaction sampling was run to create this handoff.

## What this project is building

The proposed baseline is a two-state EVB model for the overall MHETase deacylation change, using P3 structure files and a common, source-verified P3 FFLD-derived OPLS-AA parameterization in both endpoint states. The available FFLD log identifies version 4.1.0 and says OPLSAA, but does not establish exact parameter-set identity with EVBOpenMM OPLS-AA/M. The current audit-only R System also combines FFLD terms with a separate CYX patch and is not a production diabat. State R is the acyl-Ser–TPA ester plus attacking water. State P is regenerated Ser plus free TPA. The endpoint atom map assigns the water oxygen to the TPA hydroxyl oxygen, water H1 to its hydroxyl hydrogen, and water H2 to Ser OG/HG.

Four net endpoint bond changes are expected:

1. break C1–Ser O1;
2. break water O–H2;
3. form C1–water O;
4. form Ser O1–H2.

This endpoint list does not itself encode the transient His528–H proton bond, and it does not guarantee the tetrahedral C1–O2 valence change. The P3 intermediate coordinates are a partially transformed snapshot, not a validated intermediate minimum or transition state. Therefore the correct initial claim is “two-state R-to-P EVB hypothesis”; mechanism fidelity must be demonstrated against atom-mapped QM/MM reference data. Do not silently add a third state or claim concertedness from simultaneous steering alone.

## What is actually ready

- Dry mapped P3 R/P structures (8,091 solute atoms) plus full shared-solvent R/P coordinate candidates (84,699 atoms each).
- A complete dry R-to-P atom correspondence and a water-extended 84,699-atom map; the latter preserves the dry map and identity-maps 25,536 shared TIP3P waters.
- A 38-atom EVB partition candidate; confirm the paper’s reported QM-region count and link-cap convention before calling this a replication.
- A build-only adapter, build_p3_mhetase_evb.py, written against the checked-out EVBSystem API.
- Static audits and an audit-only R System candidate.
- The current project-local runtime audit records Python 3.12.16, OpenMM 8.6.1, and EVBOpenMM imported from the checkout source. This is a software/API check only, not a production System or energy validation.

The following production inputs are still missing, so a complete calibrated EVB Hamiltonian is not yet built:

- production R and P OpenMM System XMLs with an agreed, compatible force field and solvent treatment;
- validated P-state TPA/Ser parameters, including charges and changed bonded terms;
- a reviewed solution for the R-only water H1–H2 geometry term (it must not be mistaken for a fifth chemical Morse pair);
- atom-mapped reference energies/path data for all four bond changes, the His proton relay, and the C1–O2 tetrahedral/oxyanion region;
- fitted four-pair Morse terms, soft-pair parameters, relative state offset, and coupling, with provenance, sensitivity, and held-out checks;
- gated endpoint-relaxation and direct-API mapping-FEP runners with input templates. These are P3-specific scripts, not stock workflow manifests; default configurations remain blocked pending review.

The audit-only R XML is not a production diabat: it has no bulk solvent, and its charge/parameter provenance still has unresolved terms. It must not be substituted into EVB or dynamics.

## Use the actual OpenMM checkout

Use PowerShell. Activate the isolated project environment in each fresh terminal (not the legacy `quimica-echem` environment):

    . 'D:\MHETase\parameterization_toolchain\use_mhetase_evb_tools.ps1'
    $python = (Get-Command python).Source
    $env:EVBOPENMM_SRC = 'D:\EVBOpenMM\src'
    & $python -c "import openmm, evbopenmm; print('OpenMM', openmm.__version__); print('EVBOpenMM', evbopenmm.__file__)"

The required import location is D:\EVBOpenMM\src\evbopenmm. If it points elsewhere, stop and correct PYTHONPATH; otherwise the checked-out source APIs may not be the ones used.

Run the static preparation/audit script only when you want to regenerate the coordinate candidate and audit-only R file:

    Set-Location 'D:\MHETase\mhetase_openmm_inputs'
    .\p3_static_prep.ps1

This is a static preparation step. It does not run minimization or sampling. Review the JSON and Markdown audit outputs it names before continuing.

## Exact build order

### Step 1 — Freeze the structural and chemical definition

Review these files:

- D:\MHETase\mhetase_P3_product_endpoint_audit.json
- D:\MHETase\P3_outputs\solvation_candidate\mhetase_P3_R_to_P_solvated_coordinate_map.json.gz (full 84,699-atom map for the solvated candidate structures)
- D:\MHETase\mhetase_openmm_inputs\p3_relay_atom_map_audit.json
- D:\MHETase\mhetase_openmm_inputs\p3_path_geometry_audit.json
- D:\MHETase\mhetase_openmm_inputs\qm_region_P3_candidate.json
- D:\MHETase\mhetase_openmm_inputs\reaction_state_atom_ledger.md

Confirm TPA protonation, His486/His528 tautomer/protonation, transferred-proton identity, treatment of the one catalytic water, and QM/link-atom counting with the project supervisor. The mapped P coordinate candidate is not a minimized or force-field-validated product.

### Step 2 — Create matched R and P endpoint systems

Parameterize both endpoints using one documented P3-compatible force-field route. Record force-field files and versions, protonation, water/ion model, charges, and every patch. Add a physically justified solvent/ion environment and use a common box and nonbonded protocol if explicit solvent is selected.

For each state, the System particle order must match that state’s own PDB order; the cross-state map handles correspondence between different orders. Build both systems with the same mapped particle inventory and corresponding masses. Serialize them as:

- D:\MHETase\mhetase_P3_R_system.xml
- D:\MHETase\mhetase_P3_P_system.xml

Before proceeding, audit each XML against its own PDB: particle count/order, masses, charges, bonds, angles, proper/improper torsions, constraints, force terms, exceptions, and 1–2/1–3/1–4 exclusions. Confirm mapped R/P identity and mass agreement. Resolve the water H1–H2 geometry term explicitly so it remains an endpoint geometry term rather than being misclassified as reactive chemistry.

Current stop: the required production XMLs and validated product parameters are absent. The audit-only R XML is not acceptable for sampling.

The static P3 FFLD converter (`build_p3_system_from_ffld.py`) defaults to `NoCutoff` for dry audit Systems. To feed its output to `extend_p3_dry_system_with_shared_tip3p.py`, explicitly provide a reviewed `--periodic-cutoff-nm`; this selects PME electrostatics and periodic geometric-LJ forces and rejects a cutoff larger than half the shortest input box vector. There is no guessed cutoff default. The chosen cutoff must also fit the 9.613 nm shared-solvent box (maximum 4.8065 nm). Water extension still adds no ions, so the reconciled endpoint charge and ion model remain a production gate.

### Step 3 — Generate method-matched reference data

Obtain or calculate a reference set in the same atom mapping and environment that spans R-like, reaction-region, and P-like configurations. It must include energies/forces or dissociation scans adequate to fit the reactive pairs and must check:

- water O–C1 approach and C1–Ser O1 cleavage;
- water-H transfer through His528/His486 to Ser225/Ser183;
- loss of C1=O2 carbonyl character and the tetrahedral/oxyanion region;
- endpoint energy difference.

The Pedro JCIM paper’s steered-work barrier is a comparison target; it is not a source for EVB Morse, soft-pair, offset, or coupling parameters. The OpenMM set_qm_atoms selection partitions the EVB force model; it does not run DFTB3 or QM/MM.

### Step 4 — Fit and review the EVB record

Fill p3_evb_parameter_fit_record.template.json only from the documented reference set. The record must contain these fitted inputs:

- one r0_nm, de_kj_mol, and alpha_per_nm set for each of the four mapped reactive pairs;
- the chosen and fitted soft-pair treatment for the participating C/O/H atoms;
- state-specific nonbonded cutoff values consistent with both state Systems;
- the R/P energy offset, coupling value and coupling form;
- reference-data identifiers, fitting procedure, uncertainty, independent validation, sensitivity checks, and mechanism-fidelity evidence. The P3 builder requires structured pass records for two-state path fidelity, the His528 proton relay, tetrahedral C1–O2 valence, and parameter sensitivity, each with cited evidence files. A separate `validation.mechanism_path_validation` record must also cite method-matched path/energy evidence, verify all six mapped observables (water O–H2, His NE2–H2, Ser O–H2, C1–attacking O, C1–leaving O1, and C1–O2), document acceptance criteria and reviewer, and explicitly support the two-state model; the current P3 structure checkpoint does not pass this gate.

Do not copy generic tutorial values or use the paper’s 18.22 kcal/mol steered-work estimate as an EVB parameter. Keep the four net endpoint reactive pairs fixed unless a reviewed topology/mechanism audit justifies changing the state model.

### Step 5 — Build the EVB force scaffold (build-only)

Once the preceding inputs are complete, use the project adapter:

    Set-Location 'D:\MHETase\mhetase_openmm_inputs'
    & $python '.\build_p3_mhetase_evb.py' --r-pdb 'D:\MHETase\P3_outputs\solvation_candidate\mhetase_P3_R_solvated_coordinates_candidate.pdb' --p-pdb 'D:\MHETase\P3_outputs\solvation_candidate\mhetase_P3_P_solvated_coordinates_candidate.pdb' --r-system 'D:\MHETase\mhetase_P3_R_system.xml' --p-system 'D:\MHETase\mhetase_P3_P_system.xml' --mapping 'D:\MHETase\P3_outputs\solvation_candidate\mhetase_P3_R_to_P_solvated_coordinate_map.json.gz' --qm-region '.\qm_region_P3_candidate.json' --parameters '.\p3_evb_parameter_fit_record.json' --output 'D:\MHETase\mhetase_P3_evb_scaffold.xml'

The adapter defaults now point to the audited solvated coordinate candidates and extended map, and it rejects a dry 8,091-atom mapping. Before scaffold assembly it requires 84,699 particles in each PDB and endpoint System, complete one-to-one atom-reference coverage, and equal mapped masses. These guards do not replace the missing production endpoint Systems or force-field provenance audit.

This adapter uses the checkout EVBSystem directly. It selects the EVBOpenMM OPLS-AA/M preset for geometric LJ handling, while endpoint Systems must carry a separately established, consistent P3 FFLD-derived OPLS-AA parameter source. It checks the mapped topology and four reactive pairs, applies the fitted Morse/soft-pair definitions and exclusion patches, then serializes a force scaffold and metadata. It does not create an OpenMM Context, minimize, or run MD/FEP. The calibration record’s state offset/coupling are metadata for subsequent profile analysis; they are not encoded as an OpenMM force in the scaffold XML.

### Step 6 — Endpoint relaxation and FEP: required OpenMM implementation

The checkout’s stock workflow manifests reconstruct systems from a prepare result. Do not feed the P3 plan JSONs to the stock workflow and do not run stock prepare on these audited state files: it would parameterize from the PDB path instead of preserving the externally audited prebuilt systems and the custom P3 build sequence.

The checkout’s two-state API provides EVBSystem.run_mapping_fep_evb_profile(...). The project wrapper p3_mapping_fep_run.py now loads the P3 builder, endpoint Systems, atom map, QM partition, and reviewed parameter record before calling that API. Its companion template contains an 11-window, 0.1-spaced initial grid proposal, not a validated schedule. The template is blocked and the runner requires --run and status=reviewed_ready. Mapping lambda mixes Hamiltonians; it is not a chemical distance or the paper’s two-coordinate reaction path.

Endpoint relaxation is separate: p3_endpoint_relaxation_run.py handles one pure state at a time from its PDB and System XML, with staged positional restraints. Its template proposes 300 K, 0.5 fs, 1/ps friction and a restraint ladder, but leaves ensemble and stage durations unfilled pending review. It requires bulk water and periodic boundaries by default, so current unhydrated P3 structures fail its readiness gate. This is not the stock EVB workflow.

The P3 mapping-FEP runner is prepared to write per-replica geometry CSV, raw diabatic-energy JSON, and a full-coordinate DCD with its R-topology PDB. DCD frames share the geometry reporter's cumulative step cadence so selected structures can be recovered for later path review. A distance record or DCD trajectory is not by itself evidence of His protonation or C1–O2 bond order.

The scripts and input contracts now exist, but there is no accepted launch configuration: production Systems, product parameters, fitted EVB terms and mechanism evidence are missing; relaxation ensemble/durations and FEP sampling lengths/seeds also need review. Fill templates only after those inputs are resolved. Use the runners only with reviewed copies, status=reviewed_ready, and explicit --run. Do not set that status while required fields are blank.

### Exact OpenMM runner commands (future use after the gates pass)

Set the checkout environment as shown above. Run each endpoint independently:

    & $python '.\p3_endpoint_relaxation_run.py' --config '.\p3_endpoint_relaxation_run.template.json' --state R --run
    & $python '.\p3_endpoint_relaxation_run.py' --config '.\p3_endpoint_relaxation_run.template.json' --state P --run

For mapping FEP:

    & $python '.\p3_mapping_fep_run.py' --config '.\p3_mapping_fep_run.template.json' --run

These are gated future commands, not instructions to run now. First fill and review all required fields, and change the template status only after every scientific and technical gate passes. The endpoint runner checks particle count, periodic boundaries and bulk-water count. The FEP runner builds the P3 EVB scaffold before sampling. The present configurations remain blocked.
## Five-week Erasmus work plan

| Week | Main work | Exit evidence |
|---|---|---|
| 1 | Confirm the P3 R/P atom identities, protonation, transferred H identity, QM/link-atom count, and OPLS-AA/M provenance. Reconcile the reactant FFLD bond graph and disulfides; obtain a valid product-state parameterization route. | Reviewed reaction-state ledger and provenance decision; R/P parameter files can be generated with one documented method. If not, secure the missing parameterization tool or approved parameter source before proceeding. |
| 2 | Build and solvate matched R and P OpenMM Systems. Audit each XML against its own PDB, then compare mapped masses, charge accounting, force inventories, constraints, and exclusions. | Production R/P System XMLs pass topology and nonbonded audits; box and solvent model are documented. |
| 3 | Obtain atom-mapped reference data spanning reactant, reaction region, proton relay, tetrahedral C1–O2 valence change, and product. Fit and sensitivity-test Morse and soft-pair terms plus the state offset and coupling. | A provenance-backed parameter record passes independent/path-level mechanism checks. If the two-state model misses the relay/valence region, document that result and request a reviewed state-model change rather than claiming fidelity. |
| 4 | Build and inspect the force scaffold. Independently relax R and P with the P3 OpenMM endpoint runner, then review endpoint stability. Prepare a short mapping-FEP pilot only if every preceding gate passes. | Audited scaffold; stable endpoint structures; pilot windows show finite energies and useful adjacent-window overlap. |
| 5 | Extend independent replicas and sampling based on the pilot, quantify uncertainty and parameter sensitivity, compare the EVB path with references, and prepare Ser131Gly (P3 Ser89Gly) only if wild type passes. | WT mechanism/fidelity and convergence report; mutant comparison only if its matched structure and parameters are ready. |

This is a gated plan, not a promise that every stage can be completed in five weeks. The current missing product parameters and atom-mapped reference surface are critical-path items. Do not make up EVB constants or proceed to sampling to preserve the calendar.
## Short execution checklist

1. Confirm checkout import path and P3 endpoint/map chemistry.
2. Resolve protonation, water treatment, and QM partition definition.
3. Parameterize and audit matched production R/P Systems.
4. Generate mechanism-resolving mapped reference data.
5. Fit/review the four Morse terms, soft-pair model, offset, coupling, and sensitivity.
6. Build and inspect the force scaffold with the P3 adapter.
7. Implement independent pure-state endpoint relaxation and verify both ensembles.
8. Use the gated prebuilt-System P3 FEP runner after relaxation, then review lambda overlap and independent replicas.
9. Compare the calibrated EVB profile and sampled structures with reference path evidence; only then evaluate Ser131Gly/Ser89Gly.

Current disposition: the structure/map and static audits are prepared, and gated OpenMM endpoint-relaxation and mapping-FEP runners now exist. The full EVB Hamiltonian and launch-ready calculations are still blocked by missing production R/P Systems, product parameters, mechanism-resolving references, fitted EVB terms, and completed protocol review. No minimization, MD, or FEP was run.

## Product TPA parameterization inputs prepared

The product fragment now has two unrun Gaussian inputs in `D:\MHETase\mhetase_openmm_inputs`: `TPA_product_O3_RHF_RESP.gjf` and `TPA_product_O4_RHF_RESP.gjf`. They use the mapped 17-atom TPA monoanion (formal charge −1) and the two localized O3/O4 resonance starting forms. Each input stages B3LYP/6-31+G(d) optimization followed by RHF/6-31G(d,p) Merz–Kollman ESP generation, matching the QM levels described for the paper's reactant substrate as closely as the product-fragment task permits. The ESP must still be fitted to RESP charges; it does not itself produce RESP or GAFF parameters.

These Gaussian/RESP/GAFF2 inputs belong to a separate Amber-family alternative, not the active P3-native OPLS-AA/M adapter. Do not pass GAFF2/Amber parameters or Systems to `build_p3_mhetase_evb.py`. The active P3 route needs a validated OPLS-AA/M product parameterization for TPA and regenerated Ser plus compatible production OPLS R/P Systems. The failed `SMT2param.ffld11` is not such a parameter set, and no validated OPLS product parameterizer is installed here. If the Amber alternative is selected instead, construct both diabats consistently through the Amber-specific builder and do not use the P3 OPLS adapter.

`TPA_PRODUCT_PARAMETERIZATION_HANDOFF.md` gives the atom order and full follow-up sequence. The current environment lacks Gaussian, AmberTools and OpenFF, so these are input-preparation artifacts only. No QM or parameterization calculations were run, and no product System or EVB constants are supplied by these files.


### Route-integrity guard

The P3 adapter accepts only a fit record declaring a source-verified P3 FFLD-derived OPLS-AA route in both R and P; never mix with paper Amber systems. Its calibration provenance must identify the exact endpoint parameter source/version. Its prebuilt-System conversion also requires the checkout's geometric-LJ CustomNonbondedForce, so standard Amber Systems fail this geometric-OPLS conversion contract. The preset is a backend force-handling choice, not evidence of FFLD parameter provenance. The separate 73,608-particle paper-derived Amber workflow is documented independently and is not an input to this P3 adapter. This is a static guard; no build or simulation was run after the edit.


### P3 water topology vs the separate Amber route

The P3 `SMT_param.log` defines the attacking water with two O–H harmonic stretches (O8089–H8090 and O8089–H8091) and one H–O–H angle. It has no H8090–H8091 harmonic stretch. Therefore the P3 FFLD R/P endpoint topology should yield the four net chemical reactive pairs guarded by `P3MHETaseEVBSystem`; the extra H1–H2 R-only harmonic pair documented in `evb_topology_fidelity_audit.md` belongs to the separate paper-derived Amber System and must not be transferred into or assumed for P3 OPLS. The current P3 R candidate still needs full parameter-source reconciliation and bulk solvent before production use.





### Source-backed local TPA acid-group candidate (preparation only)

A follow-up audit found a useful but incomplete local GROMACS OPLS-AA/M candidate for the P-state acid atoms C1/O2/OH/HH. The source includes a benzoic-acid carbon type and class-based bond, angle and aromatic-acid torsion records for the local COOH geometry. The four candidate atom charges sum to +0.115 e, so ring charges must be included; the complete −1 e TPA charge vector remains absent. The source has not been fully reconciled with the P3 FFLD 4.1.0 assignment and EVBOpenMM 1–4/exclusion conventions. Keep this as a candidate only; it is not accepted by the production P3 builder. See `p3_opls_aam_benzoic_acid_transfer_audit.md/.json` and the copied audit source under `opls_aam_source\oplsaam.ff`.

The follow-up type-map audit found no direct mapping from the GROMACS candidate classes C/O_3/OH/HO into the inspected EVBOpenMM OPLS-AA/M XML classes. The standard-Ser comparison also has two sigma, two epsilon and ten proper-torsion mismatches. Do not feed this acid candidate directly into the P3 builder; see `p3_opls_acid_candidate_evbopenmm_compatibility.md`.
