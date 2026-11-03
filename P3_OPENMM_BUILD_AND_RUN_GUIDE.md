# P3 MHETase EVB/OpenMM: build guide and input handoff

**Target:** the P3 structure set and the EVB/OpenMM source checkout in `D:\EVBOpenMM`. This is not the separate Amber-family workflow in the repository. The preparation package is `D:\MHETase\mhetase_openmm_inputs`. This guide describes the actual code and inputs present; it does not claim a calibrated EVB model exists.

## What is already prepared

- P3 R and mapped P-coordinate candidates and their atom map are at the `D:\MHETase` root. P is a geometry/topology candidate, not a relaxed product state.
- Static audit scripts/reports, the P3-specific EVB adapter, and guarded OpenMM relaxation/FEP runners are in `mhetase_openmm_inputs`.
- A coordinate-only shared solvent pair is under `P3_outputs\solvation_candidate`; the paired water coordinates are mapped, but no production water/ion force-field Systems are provided.
- An audit-only unhydrated R System exists under `mhetase_openmm_inputs\p3_unhydrated_R_candidate`. It is not an EVB diabat.
- The parameter-transfer ledger, R reactive-term audits, product TPA geometry handoff, and His relay atom map are preparation aids. None is a P-state force field or an EVB fit.
- Pedro-group JCIM article/SI audits and the mechanism feasibility note are under `mhetase_openmm_inputs\external_reference` and `P3_TWO_STATE_MECHANISM_FEASIBILITY.md`.

**Not built:** production R/P OpenMM System XMLs with consistent, source-verified parameters; a method-matched reaction reference set; fitted/reviewed EVB parameters; or the calibrated EVB force scaffold. The relaxation/FEP templates remain blocked. No QM, minimization, MD, or FEP was run.

## Use the requested OpenMM checkout

In PowerShell, select the existing Python environment and ensure imports come from the checkout (not another installed `evbopenmm`):

```powershell
$python = 'C:\Users\Nayanika\miniconda3\envs\quimica-echem\python.exe'
$env:EVBOPENMM_SRC = 'D:\EVBOpenMM\src'
$env:PYTHONPATH = "$env:EVBOPENMM_SRC;$env:PYTHONPATH"
& $python -c "import openmm, evbopenmm; print('OpenMM', openmm.__version__); print('EVBOpenMM', evbopenmm.__file__)"
```

The verified environment imports OpenMM 8.5.1 and `evbopenmm` from `D:\EVBOpenMM\src\evbopenmm`. Keep this source path for the P3 adapter and runner scripts. The checkout revision inspected for this handoff is `dedf301eb9b0021a4be200327cea53f5b7f034c6` (clean working tree at inspection). The P3-specific driver uses direct OpenMM/EVBOpenMM Python APIs; do not use the generic `prepare` workflow to rebuild these prebuilt P3 Systems. Do not mix the P3 FFLD/OPLS route with the distinct Amber Systems.

## Reaction mapping used by the current two-endpoint adapter

P3 local residue numbering differs from the paper: the acylated Ser225 is `SMT 183`; His528 is `HIS 486`; the attacking water is `HOH 562` in the filtered endpoint (source label `HOH 616`). The R→P endpoint map encodes four net reactive pairs:

1. Break `SMT183:C1–O1` (the acyl-enzyme ester).
2. Form `SMT183:C1–HOH562:O` (water oxygen becomes product TPA hydroxyl `OH`).
3. Break `HOH562:O–H2`.
4. Form `SMT183:O1–HOH562:H2` (the leaving Ser oxygen becomes `OG–HG`).

The paper's chemical picture includes water activation by His528, proton delivery to Ser225, C1 attack, C1–O1 cleavage, and a tetrahedral/oxyanion region involving C1–O2. The P3 endpoints only encode the net R/P bond changes above; the His proton relay is a transient path event and C1–O2 changes valence along the reaction. The current adapter has exactly four endpoint-derived Morse pairs. It does not explicitly make the transient His–H bond a fifth pair. Validate against path/reference data that the chosen two-state EVB surface actually represents these features; if it fails, the current two-state representation is inadequate. The P3 partially transformed snapshot is not by itself a transition state or a proven intermediate minimum.

The requested two-observable calibration fits the P3 state offset α and constant coupling H12 jointly to a barrier and reaction free-energy target after the endpoint Systems and reactive Morse/soft-pair terms are fixed. The user-selected primary pair is 18.22 kcal/mol from Pedro et al.'s QM/MM sMD/Jarzynski barrier and +2.6 kcal/mol from Knott et al.'s QM/MM umbrella reaction free energy. These targets have different estimators/protocols and must be labelled as a mixed-source pair; Knott's matched-study pair (19.8 ± 0.10 and +2.6 ± 0.07 kcal/mol) remains a separate comparison. Do not assign either target directly to α or H12. The Pedro paper does not provide a ready-made P3 EVB parameter file.

## Ordered build workflow

### 1. Reproduce/read the static structural handoff

Review the existing outputs before changing inputs:

- `mhetase_P3_reactant_endpoint.pdb`
- `mhetase_P3_product_endpoint_candidate.pdb`
- `mhetase_P3_R_to_P_mapping.json.gz`
- `mhetase_openmm_inputs\reaction_state_atom_ledger.md`
- `mhetase_openmm_inputs\p3_source_endpoint_alignment_audit.json`
- `mhetase_openmm_inputs\p3_relay_atom_map_audit.json`
- `mhetase_openmm_inputs\p3_path_geometry_audit.json`

To regenerate static structural/audit artifacts (this does not run dynamics), the supplied script is:

```powershell
& 'D:\MHETase\mhetase_openmm_inputs\p3_static_prep.ps1'
```

The static preparation does not create production endpoint Systems, energy profiles, or fit values. Confirm that any regenerated outputs agree with reviewed copies before relying on them.

### 2. Establish a single, auditable force-field route for both endpoints

This is the first scientific build gate. Resolve and document the exact parameter provenance/version for the existing P3 FFLD-derived OPLS-AA terms, disulfide/CYX patch, whole-system charge, product protonation, solvent and ions. The current R candidate combines unresolved sources; the P product parameter file `SMT2param.ffld11` is invalid. Do not bypass the strict converter or silently copy changed-chemistry parameters from R.

Use these static aids to assemble/reconcile inputs:

- `audit_p3_ffld_log.py`, `build_p3_reactive_region_ffld_terms.py`: source R terms and topology reconciliation.
- `p3_parameter_transfer_ledger.json`: mapped R parameter inventory; reuse entries are conditional, not approved parameters.
- `build_p3_tpa_ffld_handoff.py` and `p3_TPA_product_*_geometry.sdf`: P3-coordinate ligand geometry/topology handoff only.
- `TPA_PRODUCT_PARAMETERIZATION_HANDOFF.md`: required TPA/product-Ser parameter records and provenance.
- `audit_p3_cyx_patch.py`, `p3_cyx_reference_system.xml`: traceable disulfide patch source and term/charge comparisons.
- `product_state_parameterization_plan.md`, `forcefield_parameter_provenance_reconciliation.md`.

**Route boundary for product parameters:** `TPA_RESP_GAFF2_INPUT_HANDOFF.md` and `TPA_parameterization_P3_geometry\QM_RESP_NO_RUN_WORKFLOW.md` describe an Amber-family RESP/GAFF2 route, even though their ligand geometry comes from P3. Do not insert those charges/terms into the active P3 FFLD/OPLS endpoint Systems. For this P3-native route, the accepted future product input is an audited, complete FFLD assignment from a source compatible with the selected R parameter lineage. `SMT2param.ffld11` is not such an assignment, and the local EVBOpenMM parser reads FFLD output but does not generate it. The prepared 17-atom P3 SDF, `audit_future_p3_tpa_ffld_output.py`, and `build_p3_tpa_parameter_bundle_from_ffld.py` provide the geometry input, fail-closed post-assignment checker, and hash-checked bundle packager; the generator/source compatibility gate remains open.

Required before production XMLs: complete R and P force-field terms (charges, LJ, bonded terms, 1–4 terms and exclusions), identical mapped particle inventory/order and masses, identical compatible explicit water/ion model and periodic box, reconciled total charges, validated endpoint topology. The shared-solvent PDBs are coordinates only. EVBOpenMM `solvate_states()` is not a proven safe replacement for building these preparameterized states because it rebuilds from force-field templates and may drop custom bonded terms.

**Deliverables at this gate:**

- `D:\MHETase\mhetase_P3_R_system.xml` and matching reviewed R coordinate file.
- `D:\MHETase\mhetase_P3_P_system.xml` and matching reviewed P coordinate file.
- Per-state parameter provenance/build reports and an R/P atom, charge, mass, topology, exception, box and force-term comparison.

Do not label the existing audit-only R XML as either deliverable.

### 3. Fix the two α/H12 calibration targets and keep path validation separate

The fit scope for the Hamiltonian calibration is exactly two parameters, α (R/P state offset) and constant H12 (off-diagonal coupling), and exactly two scalar targets: the QM/MM activation barrier and reaction free energy. The current target input is `p3_alpha_h12_calibration.template.json`: it records the user-selected 18.22 kcal/mol Pedro sMD/Jarzynski barrier and +2.6 kcal/mol Knott QM/MM umbrella reaction free energy, with their different source methods stated explicitly. The Pedro supporting information does not report a product-minus-reactant reaction free energy; do not attribute +2.6 to Pedro. The 19.8 ± 0.10 kcal/mol Knott barrier is a same-study comparison.

α/H12 are fitted by post-processing the saved raw mapping-FEP diabatic samples; the FEP runner writes `mapping_fep_raw_energy_records.json` per replica. No extra path energies are calibration targets. The endpoint force fields and four reactive Morse/soft-pair terms must already be fixed before sampling. Separately, use the P3 intermediate and the papers to validate whether the fitted two-state path follows the His528 relay and C1–O2 valence change. That is a mechanism-fidelity check, not an added numeric fit target.

Relevant files: `p3_alpha_h12_calibration.template.json`, `fit_p3_alpha_h12_from_two_targets.py`, `qm_reference_data_audit.md`, `external_reference\KNOTT_PNAS_SI_AUDIT.md`, `external_reference\p3_literature_validation_targets.json`, `P3_TWO_STATE_MECHANISM_FEASIBILITY.md`, and the Pedro reference audits. The Knott SI reports a 39-atom QM region (charge −2); the deposited Pedro `qmmm.in` explicitly masks 38 atoms and the P3 map is also 38 atoms. The exact discrepancy/link-atom convention still needs review; do not add an atom by guess. An EVB `set_qm_atoms` partition is bookkeeping for the EVB force construction; it does not perform a QM calculation.

#### Raw-window provenance and alpha/H12 handoff

The P3 sampler writes `mapping_fep_raw_energy_records.json` alongside the lambda-tagged reaction-geometry CSV. Each raw record now includes the integer `sampling_seed`, SHA-256 hashes for the R/P coordinate and System files, atom map, QM-region input, fixed EVB parameter record, run config and serialized scaffold, plus the OpenMM version and imported EVBOpenMM module path. The postprocessor `fit_p3_alpha_h12_from_two_targets.py` refuses records without this provenance, rejects duplicate seeds, and requires all replicas to have identical model/input hashes before it compares alpha/H12 candidates. Thus a parameter fit cannot silently combine replicas from different endpoint or reactive-force models. This is a static workflow change; no sampling or fitting has been run.


**Deliverables:** a versioned reference dataset and protocol manifest, plus a written decision that the two-state four-pair representation reproduces the mechanism or a revised reaction-state representation if it does not.

### 4. Prepare the fixed reactive-force parameters

The blocked working copy `p3_evb_parameter_fit_record.json` is present beside its template. First fix and cite the four reactive Morse records (`r0_nm`, `de_kj_mol`, `alpha_per_nm`), C/O/H soft-pair values, nonbonded cutoffs, and endpoint Systems from traceable sources. These are not determined by the two thermodynamic targets. Set the record status to `reactive_parameters_ready` only after those fixed reactive inputs and their provenance have been reviewed. Then the pre-calibration builder can construct the scaffold for raw FEP sampling while α/H12 remain null.

Keep α/H12 null until the raw mapping-FEP replicas are complete. The fit record remains `reactive_parameters_ready` for the pre-calibration sampling stage; do not mark it `reviewed_validated` yet. Do not replace missing reactive force-field parameters with estimates.

### 5. Build the pre-calibration EVB force scaffold (static serialization only)

When the production Systems and reviewed fixed reactive parameters exist, run with `--precalibration`:

```powershell
& $python 'D:\MHETase\mhetase_openmm_inputs\build_p3_mhetase_evb.py' `
  --r-pdb 'D:\MHETase\mhetase_P3_reactant_endpoint.pdb' `
  --p-pdb 'D:\MHETase\mhetase_P3_product_endpoint_candidate.pdb' `
  --r-system 'D:\MHETase\mhetase_P3_R_system.xml' `
  --p-system 'D:\MHETase\mhetase_P3_P_system.xml' `
  --mapping 'D:\MHETase\mhetase_P3_R_to_P_mapping.json.gz' `
  --qm-region 'D:\MHETase\mhetase_openmm_inputs\qm_region_P3_candidate.json' `
  --parameters 'D:\MHETase\mhetase_openmm_inputs\p3_evb_parameter_fit_record.json' `
  --output 'D:\MHETase\mhetase_P3_evb_scaffold.xml' `
  --precalibration
```

This calls the checkout's `EVBSystem`, OPLS geometric-LJ handling, reactive-pair construction and topology checks. In pre-calibration mode it permits α/H12 to remain null but still requires complete, cited reactive Morse/soft-pair and endpoint parameters. It writes a force-scaffold XML and metadata only; it creates no Context and runs no energy or simulation. The FEP runner also uses this mode before alpha/H12 are fitted. After calibration and mechanism review, rerun the builder without `--precalibration` to serialize the final reviewed scaffold.

### 6. Prepare independent pure-state relaxation inputs (`genrelax` intent)

Use `p3_endpoint_relaxation_run.json` and `p3_endpoint_relaxation_run.py`, not Q/Qtools. The working JSON is blocked until the production systems exist; update R and P to their audited coordinate/System files. An experienced reviewer must set ensemble (NVT/NPT), pressure if NPT, stage lengths, platform, seeds and output locations. Current temperature/timestep/friction/restraints are proposed controls only, not validated values; stage lengths/ensemble are intentionally null.

Command shape (only after review; this performs minimization/MD):

```powershell
& $python 'D:\MHETase\mhetase_openmm_inputs\p3_endpoint_relaxation_run.py' --config 'D:\MHETase\mhetase_openmm_inputs\p3_endpoint_relaxation_run.json' --state R --run
& $python 'D:\MHETase\mhetase_openmm_inputs\p3_endpoint_relaxation_run.py' --config 'D:\MHETase\mhetase_openmm_inputs\p3_endpoint_relaxation_run.json' --state P --run
```

The runner requires `status: reviewed_ready` and explicit `--run`; it independently checks files, atom count, periodicity and water count. It applies staged positional restraints and writes relaxed coordinates, System XMLs, states and a summary. It is not safe to run with the existing audit-only R candidate.

### 7. Prepare mapping-FEP inputs (`genfep` intent)

After both endpoint relaxations pass, edit the blocked working file `p3_mapping_fep_run.json`. Set the relaxed endpoint files, `reactive_parameters_ready` record, paths, number of windows, temperature, timestep, friction, equilibration/production steps, sample interval, bin settings, independent seeds, platform and output directory. The supplied 11-window schedule is only a pilot proposal; validate overlap and convergence. The mapping lambda changes Hamiltonian weights, not the chemical reaction coordinate.

Command shape (only after scientific and protocol review; this performs sampling):

```powershell
& $python 'D:\MHETase\mhetase_openmm_inputs\p3_mapping_fep_run.py' --config 'D:\MHETase\mhetase_openmm_inputs\p3_mapping_fep_run.json' --run
```

The runner checks production files, atom counts, periodicity, water minimum, equal box, lambda windows, pre-calibration parameter record and unique seeds, then calls the checkout's `collect_mapping_fep_samples` and mapping-FEP analyzer without requiring α/H12 values. Each replica writes both `mapping_fep_raw_energy_records.json` (raw two-state energies for α/H12 re-analysis) and `reaction_geometry_samples.csv`, with lambda/window/phase labels and six distances (C1–water O, C1–Ser O1, water O–H2, His NE2–H2, Ser O1–H2, and C1–O2) at the same steps as the FEP samples. The runner requires the per-window equilibration and production step counts to be multiples of `sample_interval_steps`, so geometry rows align with the energy samples; discard the tagged equilibration rows for production analysis. This compact reporter avoids saving every coordinate of the solvated system. Review the C1–water O and C1–Ser O1 distributions against the two-coordinate paper surface, and inspect whether the H2/His and C1–O2 geometry follows the expected relay/oxyanion path. These are mechanism diagnostics; the current OpenMM profile is still binned along the diabatic energy gap, not a 2D PMF in the two bond distances. Compare independent replicas, window overlap, block convergence, barrier/reaction free energy and uncertainty. Do not read a lambda profile alone as proof of the paper's mechanism.

### 8. Fit α/H12 to the two targets and finalize the model record

After the raw FEP replicas exist, set reviewed alpha and H12 search arrays in `p3_alpha_h12_calibration.json` and run the post-processing fit (no new dynamics):

```powershell
$records = @(
  'D:\MHETase\P3_outputs\mapping_fep\replica_101\mapping_fep_raw_energy_records.json',
  'D:\MHETase\P3_outputs\mapping_fep\replica_202\mapping_fep_raw_energy_records.json'
)
& $python 'D:\MHETase\mhetase_openmm_inputs\fit_p3_alpha_h12_from_two_targets.py' `
  --config 'D:\MHETase\mhetase_openmm_inputs\p3_alpha_h12_calibration.json' `
  --records $records
```

Review the grid residuals, replica SEMs, fit uniqueness, basin resolution, and target provenance. The output is a candidate fit, not an automatic approval. Copy the selected α/H12 and target IDs into the parameter record, conduct separate His-relay/C1–O2 path-fidelity and sensitivity review, and only then mark `reviewed_validated` and build the final scaffold without `--precalibration`.

### 9. Mutant comparison and five-week project sequence

Only after wild-type gates pass, mutate Ser131 (P3 local `SER 89`) to Gly, rebuild and audit both endpoint states consistently, and compare reaction-conditioned barrier and near-attack water geometry/population. Preserve all other model settings and quantify uncertainty. Do not interpret the mutant until WT parameters and mechanism pass review.

| Week | Work | Exit condition |
|---|---|---|
| 1 | Lock R/P atom/proton map; resolve QM/link convention; choose traceable OPLS, solvent and ion parameter route; define reference protocol. | Written, reviewable parameter/reference plan. |
| 2 | Build/reconcile R and P force-field data and explicit solvent Systems. | Both Systems pass identity, charge, force and box audits. |
| 3 | Fix reactive force terms and endpoint systems; prepare raw FEP and two-target α/H12 calibration inputs. | Audited fixed parameters and reproducible raw sample workflow. |
| 4 | Relax R/P and collect independent raw mapping-FEP replicas after gates pass; fit only α/H12 to the two targets. | Stable endpoints, adequate overlap, candidate two-target fit. |
| 5 | Validate path fidelity/sensitivity, finalize WT scaffold, and prepare Ser131Gly only if WT passes. | Reviewed WT model and interpretable mutant comparison, or documented blocker. |

These are milestones, not a guarantee: force-field provenance and reference QM/MM work are the critical dependencies. If they cannot be resolved in time, use week 5 for a documented model-readiness result rather than presenting guessed EVB parameters as a mechanism.

## Input inventory / what to open first

1. This guide: `D:\MHETase\P3_OPENMM_BUILD_AND_RUN_GUIDE.md`.
2. Detailed mechanism and parameters: `D:\MHETase\mhetase_openmm_inputs\MHETASE_P3_OPENMM_EVB_RUNBOOK.md`.
3. P3 build order and all audits: `D:\MHETase\mhetase_openmm_inputs\P3_OPENMM_EVB_STEP_BY_STEP.md`.
4. Current blockers: `D:\MHETase\mhetase_openmm_inputs\current_status_and_next_steps.md` and `D:\MHETase\MHETase_EVB_MODEL_BUILD_STATUS.md`.
5. P3 runner/config files: `p3_endpoint_relaxation_run.py`, `p3_endpoint_relaxation_run.json` (blocked working input) and template, `p3_mapping_fep_run.py`, `p3_reaction_geometry_reporter.py`, `p3_mapping_fep_run.json` (blocked working input) and template; each raw FEP replica is retained for post-hoc α/H12 fitting.
6. EVB builder/fit schema: `build_p3_mhetase_evb.py`, `p3_evb_parameter_fit_record.json` (blank/unreviewed working input) and template, `p3_alpha_h12_calibration.template.json`, and `fit_p3_alpha_h12_from_two_targets.py`.

**Start point today:** inspect/review the prepared map and audits; then address the R/P parameterization and reference-data gates. The files are wired to the requested OpenMM checkout, but there are not yet complete production model inputs to run EVB. Do not switch to the unrelated Amber route to make the scripts appear runnable.



### Refined R disulfide reconciliation evidence

See `mhetase_openmm_inputs\p3_disulfide_charge_reconciliation.md/.json` for pairwise evidence. In the P3 FFLD log, each of the ten disulfide-linked cysteines is represented with an RS− sulfur charge of −0.9 e; the EVBOpenMM OPLS-AA/M CYX source changes the residue charge by +1.0 e, or +10.0 e across five pairs. This is a charge-state diagnosis, not a complete patch. Its local comparison also has 5 CYX-only S–S bonds, 10 CYX-only angles, 60 CYX-only torsion signatures, 50 bond-value changes and 60 torsion-value changes. Reconcile these with the FFLD source and recompute full-system charge/ions before R serialization.

The new complete-residue charge sum confirms each linked 10-atom CYS record in the P3 FFLD log sums to −1.000 e, whereas the OPLS-AA/M CYX reference sums to 0.000 e. Taken literally, the ten FFLD residues contribute −10 e where the CYX reference contributes 0 e. This confirms a substantial disulfide charge-state/source mismatch; it does not justify adding +1 e to each residue without a consistent parameter rebuild.

#### Mechanism-fidelity gates for the two-state four-pair approximation

The P3 adapter has two endpoint states and four net reactive Morse pairs. Neither endpoint is a protonated-His state, and His528 NE2–H is not an explicit reactive pair; C1–O2 also has no separate reactive pair. Consequently, fitting α/H12 to the 18.22 kcal/mol barrier and +2.6 kcal/mol reaction free energy does not prove the atomic path. A final mechanism review must separately pass (1) two-state path fidelity, (2) water→His528→Ser183 proton relay, (3) transient His528 protonation-state response and return to endpoint HID, and (4) C1–O2 tetrahedral/oxyanion valence. A short NE2–H distance alone cannot establish a protonated-His microstate. If the two-state representation fails these references, revise the diabatic-state or reactive-coordinate representation before making the paper-mechanism claim. The parameter record and adapter now enforce these four gates; pre-calibration scaffolds remain explicitly unvalidated.

## EVBOpenMM parameter source map and cutoff constraint

See `mhetase_openmm_inputs\EVBOPENMM_PARAMETER_SOURCE_MAP.md/.json` for the four reactive Morse triples, soft-pair equation/defaults, α/H12 fit data requirements, lambda semantics and staged FEP settings. The Morse dissociation parameters must come from bond curves or Q6 `.fep` references; the reported global barrier is not enough to derive them. The generic soft-pair defaults are source-recorded but have not been adopted for P3.

The current coordinate box is 9.613 nm per side, giving a periodic cutoff ceiling of 4.8065 nm. The EVBOpenMM function signature’s QM cutoff default is 9.9 nm, so it cannot be used with this box. In periodic mode, electrostatics are computed by state-specific PME while these cutoffs govern finite-range nonbonded channels. The P3 fit record leaves cutoffs null until a box-compatible, reference-consistent choice is approved.

## P3 reactive-bond Morse scan preparation

The mapped scan plan is `mhetase_openmm_inputs\p3_morse_dissociation_scan_plan.md` plus its JSON template. It maps the four bond scans to their R or P bonded endpoint and records the three fit outputs (r0, De, alpha) and required method/geometry metadata. All four atom maps pass against the project R→P mapping. No input deck is generated until the QM-region count, link-atom boundaries, embedding and paper-consistent scan method are resolved. The EVBOpenMM CH3Cl C–Cl example is only a workflow example; its Morse values are unrelated.
