# P3-native MHETase EVB/OpenMM: build and handoff guide

## What this route is

This route uses the P3 `initial_structure.pdb` / `intermedia_structure.pdb` project, P3-frame R/P coordinate candidates, the 8,091-atom dry-solute map (and its 84,699-atom shared-solvent extension), and the checked-out package at `D:\EVBOpenMM`. The intended route is the same source-verified P3 FFLD-derived OPLS-AA parameter set in **both** states. SMT_param.log reports Schrödinger FFLD 4.1.0 and OPLSAA, but the precise parameter-set provenance is unknown. EVBOpenMM OPLS-AA/M backend is used for geometric LJ processing; this alone does not establish endpoint parameter identity. The existing audit-only R System also combines FFLD with a separate CYX correction and cannot serve as the production R diabat. The Pedro paper used Amber20/ff19SB with GAFF/RESP for the modified substrate and DFTB3 for QM/MM steering. This P3 FFLD/OPLS + EVB route is therefore a distinct, method-changed model inspired by its P3 structures and reaction path, not a literal reproduction of the paper's force-field/QM-MM calculation. The paper-derived 73,608-particle Amber system is a separate route; never place one Amber state and one P3/OPLS state in the same EVB Hamiltonian.

The files `mhetase_P3_reactant_endpoint.pdb` and `mhetase_P3_product_endpoint_candidate.pdb` encode a mapped net R→P endpoint hypothesis. They contain 8,091 atoms each (protein, acyl-enzyme/product, and one catalytic water; no bulk solvent). The current P coordinates are a structural construction, not a relaxed or parameterized product. `intermedia_structure.pdb` is a partially transformed geometry, not a proven stable intermediate.

## Exact endpoint changes and atom identities

P3 uses local residue numbering: Ser225 is `SMT 183`; His528 is `HIS 486` in the supplied P3 PDB; HD1 is present and HE2 absent; the attacking water in the filtered P3 R structure is residue `HOH 562`. The original `P3_MHETase\initial_structure.pdb` calls this same water `HOH 616`; a static identity audit confirms all 8,091 atoms retain exact names, elements, order, and coordinates in the filtered R endpoint, where only the residue label is 562. See `p3_source_endpoint_alignment_audit.json`.

| Change | R atom pair | P identity | Meaning |
|---|---|---|---|
| Break | `SMT183:C1–O1` | `TPA Z1:C1` / `SER183:OG` | Sever acyl ester to Ser |
| Form | `HOH562:O–H2` | `TPA Z1:OH` / `SER183:HG` | H2 ends on regenerated Ser; water O becomes TPA hydroxyl O |
| Form | `SMT183:C1–HOH562:O` | `TPA Z1:C1–OH` | Water attacks acyl carbon |
| Break | `SMT183:O1–HOH562:H2` | `SER183:OG–HG` | Ser hydroxyl restored |

H1 remains on the TPA-derived OH. His486/His528 is neutral in the endpoint candidate; the paper's transient water→His→Ser relay is not encoded as a separate endpoint bond change. Therefore the two-state EVB surface must be checked against reference path data for the transient His–H bond and carbonyl C1–O2 tetrahedral/oxyanion valence change. The endpoint representation alone does not prove that mechanism.

## Use the project OpenMM code

Activate the prepared environment, which exposes the existing EVBOpenMM source checkout:

```powershell
. 'D:\MHETase\parameterization_toolchain\use_mhetase_evb_tools.ps1'
$env:EVBOPENMM_SRC = 'D:\EVBOpenMM\src'
python -c "import openmm, evbopenmm; print(openmm.__version__); print(evbopenmm.__file__)"
```

The program that consumes the future P3 systems is `build_p3_mhetase_evb.py`. It is deliberately fail-closed: it requires two audited P3 FFLD-derived OPLS-AA systems with the exact same verified parameter source/version and an independently reviewed P3 fit record. It restores OPLS geometric LJ parameters to the `NonbondedForce` representation EVBOpenMM reads, requests the geometric combining rule, checks the P3 map and four reactive pairs, sets the 38-atom partition candidate, audits the diabats, and writes an EVB force-scaffold XML plus metadata JSON. The metadata records calibrated state offset/coupling for later profile/FEP use; those values are not simulation settings encoded in the force XML. It does not make a Context or run MD/FEP.
**Runtime compatibility checked 3 November 2026:** the newly installed Python 3.12.16 environment imports OpenMM 8.6.1 and `evbopenmm` directly from `D:\EVBOpenMM\src\evbopenmm`. Static signature inspection confirms that the `EVBSystem` constructor accepts the prebuilt-state, atom-mapping, reactive-Morse and soft-pair arguments used by the P3 builder, and that `collect_mapping_fep_samples` accepts the parameters used by the P3 runner. The adapter passes `mm_cutoff_distance` and `qm_cutoff_distance` through its supported keyword interface. No endpoint System, OpenMM Context, energy or simulation was created. This is import/API-shape evidence only; the production R/P Systems and fitted EVB values remain missing.

## Build sequence

### 1. Confirm the structural inputs

The static build command that created the mapped P3 coordinates is:

```powershell
& $python 'D:\MHETase\build_p3_product_endpoint_geometry.py'
```

Review `mhetase_P3_product_endpoint_audit.json`, `mhetase_P3_R_to_P_mapping.json.gz`, and `qm_region_P3_candidate.json`. The product graph and atom map pass structural checks; this is not a product force field.

### 2. Parameterize both endpoint states with the same P3/OPLS route

Before system construction, create exact-coordinate ligand handoff files from the P3 product endpoint:

    & $python 'D:\MHETase\mhetase_openmm_inputs\build_p3_tpa_ffld_handoff.py'

This writes p3_TPA_product_O3_negative_geometry.sdf and p3_TPA_product_O4_negative_geometry.sdf plus p3_TPA_product_geometry_handoff_audit.json. The script checks atom-name/element correspondence and 17-atom, formal-charge -1 read-back, then replaces conformer coordinates with those in mhetase_P3_product_endpoint_candidate.pdb. It only makes geometry/topology handoff files. It does not run FFLD, assign atom types/charges/bonded terms, or construct an OpenMM System. If later running Gaussian or FFLD from these P3-coordinate files, regenerate the corresponding decks and preserve the complete logs; existing decks were made from earlier SDF coordinates.

Required outputs (not currently present):

- Production `mhetase_P3_R_system.xml` (not ready; an audit-only candidate exists below)
- `mhetase_P3_P_system.xml`
An audit-only R System candidate is now in `mhetase_openmm_inputs\p3_unhydrated_R_candidate\mhetase_P3_unhydrated_R_audit_system.xml`. It has 8,091 particles and passes internal graph, charge, exception, and EVBOpenMM LJ-flattening checks. It includes the catalytic water but no bulk solvent; it mixes the P3 FFLD file with a separate CYS2 source and has unresolved CYS2 torsion/backbone parameter and net-charge provenance. It is useful for continuing static work, but it is not the production R diabat and must not be used for EVB sampling.

Both must use the same verified OPLS-AA parameter source/version, water/ion model, nonbonded settings, protonation, atom inventory and particle masses. The exact source is a prerequisite, not currently established. The existing R `SMT_param.log` parses through the `D:\EVBOpenMM\src\evbopenmm\parameterizer\opls.py` parser (8,091 atoms; 8,199 stretches, 14,731 bends, 21,536 proper torsions and 1,771 impropers), but it is not an OpenMM System XML. The supplied `initial.mae` has the exact same 8,199-edge graph as FFLD. The original `initial_structure.pdb` parser finds 8,178 bonds, missing 25 bonds inside untemplated modified `SMT183` plus the CYS182–SMT183 peptide boundary; all 26 are in MAE/FFLD. The active `mhetase_P3_reactant_endpoint.pdb` has 8,204 edges: it includes every FFLD edge plus the five disulfides. Those five S–S edges are absent from MAE and FFLD, and their force-field terms/charges remain unresolved; do not drop them to make the graph match. A previous audit incorrectly concluded that the checkout had no disulfide patch because it checked only `opls-aam.xml`. The checkout also contains `opls-aam-patches.xml` with a `CYX` residue template and the original `regenerate/top_opls_aam.inp` `DISU` patch plus `par_opls_aam.inp` terms. A static 100-particle reference System for the five CYX pairs has now been built from the checked-out force field (95 bonds, including five S–S bonds). Its CYX side-chain charges are CB +0.0975 e, each beta H +0.06 e, SG −0.2175 e; the P3 log instead assigns CB −0.3 e, beta H +0.1 e and SG −0.9 e. Applying the source charges would shift the full-system charge by +10 e, so the resulting net charge must be independently checked. Side-chain LJ values agree, but the FFLD and CYX bonded terms do not fully agree: within the ten CYS residues, 60 torsion terms have common atom identities but different parameter values, while 60 CYX terms are absent from the FFLD representation. The CYX template also assigns zero LJ to backbone N–H where the FFLD log gives a small nonzero value, another source-version difference to resolve. Thus the CYX source gives a traceable parameter source. A mixed-source System has now been serialized solely as an audit candidate; it remains ineligible as an EVB diabat until the full affected-term and charge reconciliation is complete. See `p3_cyx_reference_system.xml`, `p3_cyx_reference_system.json`, and `p3_cyx_patch_audit.json`; see also `p3_mae_ffld_topology_comparison.md` for the ordered-atom and graph comparison. The older `audit_p3_opls_disulfide_support.py` / report missed the patch and is superseded on the existence of CYX; retain the new term-level mismatches as open gates.

### Shared solvent coordinate candidate (prepared; Systems still need integration)

The original P3 endpoints remain dry, but a shared-solvent coordinate candidate has now been prepared with OpenMM. Recreate it after setting the checkout environment:

```powershell
& $python 'D:\MHETase\mhetase_openmm_inputs\prepare_p3_shared_solvent_coordinates.py'
& $python 'D:\MHETase\mhetase_openmm_inputs\audit_p3_shared_solvent_coordinates.py'
```

The outputs are `P3_outputs\solvation_candidate\mhetase_P3_R_solvated_coordinates_candidate.pdb`, the matching P PDB, `mhetase_P3_R_to_P_solvated_coordinate_map.json.gz`, and the read-back audit report. OpenMM placed a common TIP3P-coordinate block once on R, filtered water oxygen overlaps against both endpoint structures using mapped R FFLD van der Waals radii plus a 0.01 nm clearance margin, and appended identical water references/coordinates and a cubic 9.613 nm box to P. The audit confirms 84,699 atoms/map rows per endpoint, 25,536 three-site waters, identical water coordinates/box, and zero water-oxygen overlaps after PDB round-trip under that radius criterion. Waters are divided across chains W/X/Y to respect PDB residue-number limits. His486's PDB residue label is HIS, with HD1 and no HE2: its atom inventory corresponds to neutral delta-protonated HID, the tautomer reported in the paper. The helper ForceField and temporary System were discarded; these files are coordinates only, with no ions and no production water parameters.

Run `audit_p3_histidine_relay_microstate.py` for a reproducible R/I/P histidine audit. It verifies the endpoints' HIS label/HD1/no-HE2 atom inventory (neutral delta-protonated HID chemistry) and the deposited path snapshot's `HIP486` with both HD1 and HE2. The three-state atom map assigns the mobile proton as R `HOH562:H2` → snapshot `HIP486:HE2` → P `SER183:HG`. See `p3_histidine_relay_microstate_audit.md`. This proves mapped structural identity only. The current EVB input remains a two-endpoint/four-net-pair representation; it does not explicitly include the transient `NE2–H2` bond. Therefore the “two-state concerted” model remains a hypothesis until its fitted surface reproduces this relay and the carbonyl `C1–O2` valence change against method-matched path references. If it cannot, revise the state/EVB representation instead of claiming paper-mechanism reproduction.

The detailed code-to-mechanism check is `P3_TWO_STATE_MECHANISM_FEASIBILITY.md`. The article's two steered coordinates are heavy-atom distances; the deposited `qmmm.in` includes His in the QM region but defines no separate proton-transfer CV, and the trajectory frames/energies are unavailable here. The current P3 adapter enforces four endpoint-derived Morse pairs, so the proton relay is not explicitly a reactive pair. This is a validation gate, not a parameter choice.

Do not call `EVBSystem.solvate_states()` on future P3 prebuilt Systems without adapting and auditing that route. In the checked-out `D:\EVBOpenMM\src\evbopenmm\system.py`, `solvate_states()` uses a ForceField clone to add water, then clears the prebuilt-state flag and rebuilds per-state Systems from ForceField templates. Its `preserve_solute_parameters` option snapshots/restores solute nonbonded values and exceptions, not the complete custom bonded Systems. OpenMM `Modeller.addSolvent()` also calls `forcefield.createSystem()` on the full solute topology to estimate radii. Neither call currently provides a proven safe path for the P3 FFLD/CYX/modified-TPA Systems.

For input-interface development, `extend_p3_dry_system_with_shared_tip3p.py` now serializes the existing **audit-only** R System after appending the exact TIP3P charges, LJ, flexible O–H bonds, H–O–H angle, and intrawater exclusions from `D:\EVBOpenMM\src\evbopenmm\data\opls_aam\tip3p.xml`. Its read-back audit checks 84,699 particles, R atom-reference/order retention, water parameters and terms, and the 9.613 nm box. Output: `P3_outputs\solvation_candidate\mhetase_P3_R_shared_solvent_AUDIT_ONLY_system.xml`. This is a static assembly check only: the dry R source/charge problem remains, no ions were added, and FFLD-to-bundled-TIP3P cross-force-field compatibility remains unresolved. It is not a production endpoint or an EVB input. Do not point the relaxation or FEP templates at this audit XML.

The remaining solvent-System task is to add a validated common water/ion model and compatible solute-water cross terms to **both production endpoint Systems** without dropping any custom solute force, then audit water mapping, box vectors, whole-system charges, constraints, exclusions and LJ mixing. The P3 builder accepts the extended identity-mapped water rows, and relaxation/FEP readers accept PDB; those interfaces do not create the missing production Systems. The runners remain blocked until those Systems and EVB fit inputs exist. Do not independently solvate R and P; their solvent particles must remain one-to-one mapped.

The separate 40-atom `SMTparam.ffld11` file is parseable, but the corrected atom-order audit shows it is not either endpoint: mapped C1 has neighbors C2, O2, O1 and HC1; O2 also bears HO2; FFLD labels the mapped carbon as hemiacetal-like (type 195). It is not a valid reactant or product parameter set and is not an 8,091-atom System. `SMT2param.ffld11` has no valid atom-type table, so it cannot parameterize P. See `p3_small_fragment_parameter_audit.json`.

A new source-extraction audit is available as `extract_p3_ser_parameter_audit.py`, with outputs `p3_standard_ser_parameter_audit.json` and `.md`. It reads the P3 reactant FFLD records through the parser in `D:\EVBOpenMM\src`, checks all 39 standard Ser residues, and lists atom charges/LJ data plus internal and peptide-boundary bonded terms for SER42 (ALA41–SER42–ALA43). Product SER183 has the same 11 atom names and the standard Ser internal parameter signature. This is a useful audited starting inventory for rebuilding the product residue, but it does not supply product-state Ser OG/HG or TPA parameters: the SER42 boundary terms reflect ALA neighbors, and no parameters are copied across to the product without a type/connectivity match. No OpenMM System or energies are made by this extraction.

The full mapped atom handoff is `p3_parameter_transfer_ledger.json` with its summary in `p3_parameter_transfer_ledger.md`, generated by `build_p3_parameter_transfer_ledger.py`. It has one record for each of the 8,091 P atoms, its mapped R atom, and that R atom's parsed FFLD charge/type/LJ values. It marks the 28 TPA + regenerated Ser atoms for product-chemistry parameterization and 8,063 other atoms as *conditional reuse candidates*. The latter are not approved for transfer until exact force-field provenance and every changed bonded/exclusion term are reconciled. The raw R FFLD charge sum is −20.0028 e; the audit-only System is −10.0028 e after the declared +10 e CYX correction for ten disulfide-linked cysteines. This arithmetic is consistent with the patch, but the mixed-source CYX bonded/nonbonded treatment and intended P3 whole-system charge still require scientific reconciliation before production Systems are accepted.

Recreate these two static handoff reports after the checkout environment above is set:

```powershell
& $python 'D:\MHETase\mhetase_openmm_inputs\extract_p3_ser_parameter_audit.py'
& $python 'D:\MHETase\mhetase_openmm_inputs\build_p3_parameter_transfer_ledger.py'
```

Both commands parse existing structures/FFLD data only. They do not create an OpenMM System or run energies/sampling.

To list every R-state bonded record touching the 28 mapped product TPA/SER183 atoms, run:

```powershell
& $python 'D:\MHETase\mhetase_openmm_inputs\build_p3_reactive_region_ffld_terms.py'
```

The output `p3_reactive_region_ffld_term_audit.json` contains each R atom reference and native FFLD parameter. Its summary counts 29 bonds, 48 angles, 72 proper torsion records and 12 improper records; respectively 2, 8, 20 and 4 cross the product-fragment boundary. These are R references for term reconciliation, not P assignments.

Obtain valid product parameters for TPA-OH and regenerated Ser, including charges, OPLS atom types, bond/angle/proper/improper terms and intramolecular 1–4 exceptions; balance the endpoint charge and keep the environment identical. Do not derive missing P values by copying reactant values across a bond-order/protonation change without a documented parameterization method.

The endpoint XMLs must be serialized in the same particle order as their respective PDB. Audit particle count, mass, atom order, total charge, bonded terms, LJ/charges, water and state-specific exclusions. OPLS Systems passed to the builder must have geometric LJ restored into `NonbondedForce`; the builder calls EVBOpenMM's `flatten_opls_lj_to_nonbonded` utility on its in-memory deserialized copies. The unmodified FFLD converter intentionally remains strict. The active R endpoint PDB contains all 8,199 FFLD edges plus the five disulfides. A P3-specific R conversion must retain those five links, add/reconcile their source-consistent bonded/nonbonded terms and exclusions, and resolve the full-system charge before writing an XML. The 26 modified-residue/peptide edges are already present in the active R endpoint and match the MAE/FFLD graph.

Once the topology discrepancy is resolved, the included converter constructs a static OpenMM System from the complete FFLD tables, using EVBOpenMM's parser and OPLS/Desmond unit conventions:

```powershell
& $python 'D:\MHETase\mhetase_openmm_inputs\build_p3_system_from_ffld.py' `
  --pdb 'D:\MHETase\mhetase_P3_reactant_endpoint.pdb' `
  --ffld-log 'D:\MHETase\P3_MHETase\SMT_param.log' `
  --system-xml 'D:\MHETase\mhetase_P3_R_system.xml' `
  --report 'D:\MHETase\mhetase_openmm_inputs\p3_R_system_build_report.json'
```

The generic converter should still stop because the active R endpoint PDB contains five disulfide edges missing from the FFLD log. The 26 modified-SMT/peptide edges are already present and match the MAE/FFLD graph.
For a reproducible **audit-only** static R candidate using the packaged CYS2/disulfide patch, run:

```powershell
& $python 'D:\MHETase\mhetase_openmm_inputs\p3_unhydrated_R_candidate\build_mhetase_P3_unhydrated_R_audit.py'
& $python 'D:\MHETase\mhetase_openmm_inputs\p3_unhydrated_R_candidate\audit_p3_unhydrated_R_candidate.py'
```

The static audit confirms 8,204 bonds, 14,741 angles, 25,620 periodic torsions, 44,076 exclusions/exceptions, −10.0028 e total charge, and preservation of all 21,131 OPLS 1–4 LJ pairs through `flatten_opls_lj_to_nonbonded`. It deliberately reports `NOT_VALIDATED_FOR_EVB`: the system has no bulk solvent and the CYS2 terms/charge still require force-field-version reconciliation.
 The new CYX source reference identifies provenance-backed candidate terms for those disulfides, but they are not yet reconciled with the P3 FFLD values and charge state. The next build task is to implement and audit a single-source or fully reconciled merge for the five disulfides, while retaining the 26 MAE/FFLD-supported custom-residue/peptide bonds already present in the active R endpoint. For P, use the candidate product PDB and a successfully generated product FFLD log; the fatal `SMT2param.ffld11` is not acceptable. These conversion steps serialize static Systems only; they create no Context and calculate no energies.

### 3. Record the two α/H12 calibration targets; reserve mechanism evidence for validation

The requested fit has exactly two scalar calibration targets: the QM/MM activation barrier and reaction free energy. Use the working input `p3_alpha_h12_calibration.json`: 18.22 kcal/mol from Pedro et al.'s QM/MM sMD/Jarzynski barrier, paired with +2.6 kcal/mol from Knott et al.'s QM/MM umbrella reaction free energy. These are mixed-source/mixed-estimator targets by explicit choice. Pedro's supporting information has no reaction free-energy value; the matched Knott pair (19.8 ± 0.10 / +2.6 ± 0.07 kcal/mol) remains a separate comparison. Neither target is an α or H12 value.

The P3 intermediate and the literature's heavy-atom coordinates serve a different purpose: after calibration, check whether the two-state surface reproduces water→His486→Ser183 proton transfer and the C1–O2 valence change. This is mechanism-fidelity validation, not an additional numerical fit target. The article's QM-region accounting still differs (39 reported in the paper versus 38 explicit references in the deposited mask); do not invent a link atom.

### 4. Complete and review the fixed reactive force parameters

Complete `p3_evb_parameter_fit_record.json` with both audited endpoint systems' provenance and the fixed inputs needed before α/H12 fitting: four reactive Morse records (`r0_nm`, `de_kj_mol`, `alpha_per_nm`), C/O/H soft-pair parameters, nonbonded cutoffs, and reference IDs for each reactive-pair parameter. These are not determined by the barrier/reaction-free-energy pair. Set the record status to `reactive_parameters_ready` only after the fixed force terms and endpoint Systems are complete and reviewed. Keep `state_offset_kcal_mol` and `coupling_kcal_mol` null at this stage.

### 5. Build the pre-calibration scaffold

After the production R/P Systems and fixed reactive parameters pass their audits, serialize the scaffold with `--precalibration`:

```powershell
& $python 'D:\MHETase\mhetase_openmm_inputs\build_p3_mhetase_evb.py' `
  --r-system 'D:\MHETase\mhetase_P3_R_system.xml' `
  --p-system 'D:\MHETase\mhetase_P3_P_system.xml' `
  --parameters 'D:\MHETase\mhetase_openmm_inputs\p3_evb_parameter_fit_record.json' `
  --output 'D:\MHETase\mhetase_P3_evb_scaffold.xml' `
  --precalibration
```

This static build still checks atom mapping, topology, exclusions, QM partition, and all fixed reactive parameters. It permits α/H12 to remain null. The final build without `--precalibration` remains gated on the completed calibration and scientific review.

### 6. Relax endpoints and collect raw mapping-FEP records

Use the project runners, not Q/Qtools or stock `prepare`. Complete the blocked endpoint relaxation JSON and independently relax audited R/P systems. Then complete `p3_mapping_fep_run.json` with the relaxed endpoints, reviewed `reactive_parameters_ready` record, schedule, temperature, timestep, friction, sampling lengths, bins, seeds, platform, and output path. The mapping runner calls the checked-out `EVBSystem.collect_mapping_fep_samples()` and writes per replica:

- `mapping_fep_raw_energy_records.json` for post-hoc two-target α/H12 fitting;
- `reaction_geometry_samples.csv` for the two paper C–O distances, the His/Ser proton-relay distances, and C1–O2 path diagnostics;
- mapping-FEP overlap/profile summaries.

The FEP mapping potential does not require α/H12. The configured equilibration and production steps must be multiples of the geometry report interval. The saved energy data are diabatic FEP samples; the mapping-FEP profile is not the paper's two-dimensional distance PMF.

### 7. Fit α/H12 from the two targets and finalize the fit record

After at least two independent raw FEP replica files exist, supply reviewed search arrays in `p3_alpha_h12_calibration.json` and run:

```powershell
$records = @(
  'D:\MHETase\P3_outputs\mapping_fep\replica_101\mapping_fep_raw_energy_records.json',
  'D:\MHETase\P3_outputs\mapping_fep\replica_202\mapping_fep_raw_energy_records.json'
)
& $python 'D:\MHETase\mhetase_openmm_inputs\fit_p3_alpha_h12_from_two_targets.py' `
  --config 'D:\MHETase\mhetase_openmm_inputs\p3_alpha_h12_calibration.json' `
  --records $records
```

The script re-analyzes saved diabatic samples for candidate α/H12 pairs and ranks candidates by residuals to the activation barrier and reaction free energy; it performs no new dynamics. Review uniqueness, replica SEMs, basin resolution, residuals, and the mixed-method target provenance. Copy the candidate α/H12 and target IDs into the fit record, then separately review His-relay/C1–O2 path fidelity and parameter sensitivity. Mark `reviewed_validated` and run the final scaffold build without `--precalibration` only after those checks pass.

### 8. Mutants and the five-week order

Build Ser131Gly (P3 local SER89) only after the WT endpoint and mechanism checks pass. Keep the same force-field/calibration decisions and compare barrier plus near-attack water population with uncertainty.

| Week | Work | Exit gate |
|---|---|---|
| 1 | Lock the endpoint map, protonation/link-atom decisions, and traceable OPLS/solvent route. | Parameterization plan reviewed. |
| 2 | Build and audit production R/P systems and fixed reactive terms. | Matching particle/charge/topology/force audits pass. |
| 3 | Relax endpoints and collect independent raw mapping-FEP replicas if all gates pass. | Stable endpoints and adequate overlap. |
| 4 | Fit α/H12 to the two selected targets; inspect mechanism geometry and sensitivity. | Candidate fit with residuals and review evidence. |
| 5 | Finalize WT or prepare Ser131Gly if WT passes. | Reviewed WT model and mutant comparison, or documented blocker. |

## Current build status

The P3 mapped coordinate endpoints, map, and 38-reference partition candidate are present. The R and P OpenMM OPLS System XMLs and calibrated/reviewed P3 EVB parameter record are absent. Thus the **complete EVB force model cannot yet be built honestly**. No relaxation, FEP or reaction simulation has been run. See `MHETase_EVB_MODEL_BUILD_STATUS.md` and the audit documents for the exact missing inputs.

## Start here: exact OpenMM checkout and static preparation

This project is wired to the **source checkout** `D:\EVBOpenMM`, not to Q and not to a separate Amber workflow. In PowerShell, reproduce the checked static preparation with:

```powershell
& 'D:\MHETase\mhetase_openmm_inputs\p3_static_prep.ps1'
```

The script sets `EVBOPENMM_SRC=D:\EVBOpenMM\src`, imports OpenMM 8.6.1 / EVBOpenMM from that checkout, rebuilds the mapped P3 product-coordinate candidate, checks original-to-filtered R identity and FFLD ordering, serializes the **audit-only** P3 R OpenMM System, and runs its internal graph/charge/exception/OPLS-LJ-flattening checks. It then prepares and audits the shared-solvent coordinate pair, audits the His528 R/I/P proton identity, and refreshes the Ser, parameter-transfer and reactive-region FFLD reports. It does not create production R/P endpoint Systems, construct an EVB Context, calculate energies, minimize, or run MD/FEP. The last line reminds you that static audit passes are not scientific approval for EVB.

The static-preparation results currently live at:

- `D:\MHETase\mhetase_P3_product_endpoint_candidate.pdb`, `mhetase_P3_R_to_P_mapping.json.gz`, and `mhetase_P3_product_endpoint_audit.json` — mapped P3 coordinate/topology candidate; no product force field.
- `D:\MHETase\mhetase_openmm_inputs\p3_source_endpoint_alignment_audit.json` — the source and filtered R structures match in all 8,091 ordered atoms and coordinates; source water 616 is endpoint water 562.
- `D:\MHETase\mhetase_openmm_inputs\p3_unhydrated_R_candidate\mhetase_P3_unhydrated_R_audit_system.xml` and `p3_unhydrated_R_candidate_audit.json` — a static, unsolvated, mixed-source R candidate. Status is `PASS_INTERNAL_STATIC_CONSISTENCY__NOT_VALIDATED_FOR_EVB`, not production-ready.

## What to do after static preparation

Continue with the numbered P3 build sequence above. Static preparation has validated the coordinate/map handoff, not either production force field. The remaining critical gates are to reconcile the R FFLD/CYX bond and charge differences, obtain valid product OPLS parameters for TPA/regenerated Ser, build matched production R/P Systems with compatible solvent/ions, and source the four reactive Morse plus soft-pair parameters. Only then can the pre-calibration scaffold and raw mapping-FEP inputs be used.

### Which OpenMM commands apply

The project calls the checked out `D:\EVBOpenMM\src` API directly. Do not run stock `prepare` to rebuild these prebuilt P3 systems. The P3 endpoint relaxation and mapping-FEP runners are implemented in this package and require reviewed JSON plus explicit `--run`; their current JSON inputs remain blocked. The mapping-FEP runner saves raw diabatic samples for the two-observable alpha/H12 post-fit. No command in the guides has been run for minimization, energies, MD, FEP, or QM.

### P3 mechanism snapshot check

The static prep script also runs `audit_p3_path_geometry.py` and writes `p3_path_geometry_audit.json`. It reads the deposited P3 reactant-like and partially transformed structures. In the latter, C1–O1 is 1.749 Å, C1–water-derived OH is 1.874 Å, His NE2–HE2 is 1.010 Å, Ser O1–His HE2 is 2.038 Å, while C1–O2 remains 1.225 Å. This supports identifying the structure as a partially transformed relay snapshot, but it is not evidence on its own for a transition state, stable tetrahedral intermediate, concertedness, or a free-energy minimum. Keep it as a path-fidelity reference for later EVB comparison.

### Three-state atom identity and relay gate

`p3_static_prep.ps1` now calls `build_audit_p3_relay_map.py`. The machine-readable map is `p3_reactant_relay_product_atom_map.json.gz` and its audit is `p3_relay_atom_map_audit.json`. It maps all 8,091 atoms bijectively with matching elements across R, the deposited P3 partially transformed snapshot, and P. The critical nucleus path is R `HOH562:H2` -> snapshot `HIP486:HE2` -> P `SER183:HG`; water oxygen maps R `HOH562:O` -> snapshot `SMT183:OH` -> P `TPA Z1:OH`.

This is a structural identity result, not a three-state parameter set. The snapshot is not force-field-ready and its C1–O2 distance is still 1.225 Å. The current P3 adapter enforces exactly four net R/P Morse pairs; it does not add NE2–H2 because that bond is absent at both endpoints. Therefore the requested two-state model must be checked against reference data for the transient His protonation/NE2–H2 bond and C1–O2 tetrahedral valence. If those path features are not represented, the two-state model cannot be said to reproduce the same atomic mechanism; a revised state/force treatment would need explicit justification.

### Pedro-paper supporting files

The local `P3_MHETase\ci3c00772.pdf` is the 2023 Pedro-group JCIM article. Its associated SI is named `ci3c00772_si_001.pdf`; that file is not present in the supplied `D:\MHETase` tree. The article's online data statement says the solution topology, table log files and some training matrices are in the SI attachment. Those may help reconstruct the paper's Amber reactant/reference workflow, but cannot be treated as EVB parameter values. The supplied `mmc2.pdf` and `jz6c00308.pdf` are different PET-recycling/PETase papers, not the JCIM SI. Do not substitute them for it.



> **Full-system route notice:** For the main solvated MHETase EVB setup, use `D:\MHETase\MHETASE_EVBOPENMM_FULL_SYSTEM_WORKFLOW.md`. This P3-only guide covers the 8,091-atom structural subset and OPLS audit path; it is not the full 73,608-atom Amber-family EVB workflow.



**Important parameterizer boundary (static audit, 3 November 2026):** EVBOpenMM's `parse_ffld()` can ingest a completed `ffld_server` log and its OPLS patcher can apply those values to an OpenMM System; neither routine generates atom types or parameters. The current `SMT_param.log` R assignment parses, but `SMT2param.ffld11` fails because it has no assigned-type block and its source structure is not the mapped P product (25 atoms rather than 28). No `ffld_server` executable is on PATH. See `evbopenmm_ffld_pipeline_capability_audit.md/.json`. A valid product assignment must be generated from the mapped product chemistry under the same declared OPLS source, or both endpoints must be rebuilt and reconciled under a different common route.
