# Product-state parameterization plan (no parameters generated)

## Scope and evidence

The target P endpoint is the mapped structure in `mhetase_product_geometry_candidate.pdb`: free TPA and regenerated Ser225, with His528 neutral HID. The current file is geometry only. The reactant system XML is not a product force field.

The 2023 paper reports ff19SB for protein and GAFF/AMBER atom types plus RESP charges for the manually modified Ser225(TPA) reactant, with RESP derived at RHF/6-31G** on a geometry optimized at B3LYP/6-31+G*. This is a useful methodological precedent, but it does not provide validated released-TPA or product-state Ser parameters. Applying that workflow to the product fragments is a proposed extension and requires new calculations and validation.

## Parameterization route choices in EVBOpenMM

The checked-out EVBOpenMM code supports `ligand_sdf_files` by residue name and can accept separate SDFs per EVB state. Its OpenFF path also accepts explicit per-atom partial charges (`charge_method: "preset"` with a charge array, or charges embedded in the SDF) and checks both the RDKit formal charge and the partial-charge sum against `ligand_charges`. This gives two distinct routes:

| Route | What it supplies | Relation to the Pedro paper |
|---|---|---|
| Custom Amber/GAFF plus RESP product parameters, then audited prebuilt R/P OpenMM Systems | Keeps the intended Amber/GAFF/RESP parameter family; requires the product-specific charge/parameter workflow and a custom builder that loads those Systems. | Closest match to the paper's stated protein/substrate parameterization, but product parameters still need to be generated. |
| EVBOpenMM OpenFF/SMIRNOFF templates from state-specific SDFs | Can assign OpenFF bonded/LJ terms and either computed charges or supplied RESP charges. The SDF atom order must match the explicit charge array. | A different parameterization route; supplying RESP charges does **not** make its SMIRNOFF bonded/LJ terms GAFF. Report it as a force-field-method deviation and validate 1-4 scaling and cross-force-field compatibility. |

For the present work, do not silently choose the second route merely because it is available in the API. First decide the force-field target and document it. The P3 `SMT_param.log` and `SMTparam.ffld11` are Schrödinger FFLD/OPLS-AA outputs, whereas Pedro et al. report ff19SB protein with GAFF/AMBER types and RESP substrate charges, and the audited paper-derived R System is Amber-family. The P3 FFLD outputs are useful provenance for the P3 starting model but are not the paper’s GAFF/RESP parameters and must not be transferred directly into the Amber-family R/P Systems. Neither file parameterizes the released-TPA/regenerated-Ser product endpoint. The stock `EVBPreparation` wrapper exposes ligand SDF/charge inputs but not `prebuilt_state_systems`; using the existing audited R XML together with a separately built P XML therefore still needs a reviewed custom construction path.

## Product-state chemical assignment to verify

- Restore standard Ser225 side chain and its hydroxyl proton: R Ser ester oxygen O1 maps to P Ser OG, and water H2 maps to Ser HG.
- The former attacking water oxygen and its retained H1 become the TPA hydroxyl oxygen OH and proton HH.
- The second TPA carboxyl group remains in its deposited P3 protonation state. The expected product moiety from the net proton transfer is one COOH plus one COO− (net TPA charge −1), but verify atom inventory and protonation against the P3 structure and chosen solution pH before parameterization.
- His528 remains HID in R and P; Asp492 remains deprotonated. If these identities are changed, the endpoint charge and map must be revised before EVB construction.
- The deposited QM/MM model uses QM total charge −2 for the reactive region. The corresponding product-region formal charge is expected to remain −2 under the assignments above; independently recompute it from the explicit P atom/electron inventory.

## Concrete fragment input from the current P candidate

The product candidate PDB contains a 17-atom `TPA` fragment at chain Z/residue 1 and an 11-atom `SER` residue at chain 1/residue 183. This is a structural inventory for preparing parameterization inputs, not a claim that the P-state force field has been generated or validated.

| Product fragment atom names | Count | Mapping / role |
|---|---:|---|
| TPA: `C1`, `O2`, `C2`, `C3`, `H3`, `C4`, `H4`, `C5`, `C6`, `H6`, `C7`, `H7`, `C8`, `O3`, `O4`, `OH`, `HH` | 17 | `OH` is the former attacking water O (R serial 68233); `HH` is water H1 (68234); `C1` is R serial 2597; `O2` is 2598. `C1–OH` is the new ester-carbonyl hydrolysis product bond. |
| SER: `N`, `H`, `CA`, `HA`, `CB`, `HB2`, `HB3`, `OG`, `HG`, `C`, `O` | 11 | `OG` maps from acylated Ser O1 (R serial 2599); `HG` maps from water H2 (R serial 68235). |

The TPA PDB connectivity is consistent with the ring `C2–C3–C4–C5–C6–C7–C2`, substituents `C1` on C2 and `C8` on C5, and carboxyl oxygens `O2/OH` on C1 and `O3/O4` on C8. The input geometry has one proton on the former C1-bound water oxygen (`OH–HH`) and no proton on either O3/O4. This supports the *candidate* assignment of one COOH and one COO− group (net fragment charge −1), but formal charge, resonance-equivalent O3/O4 treatment, and the solution protonation state must be selected and documented before deriving parameters. If O3/O4 remain the deprotonated carboxylate, constrain them as symmetry-equivalent in the electrostatic charge fit (or document evidence for a justified asymmetric assignment); ensure the fragment charges sum to −1. The `C1` acid group is not symmetry-equivalent because OH carries `HH` while O2 is the carbonyl oxygen.

The unparameterized atom-index handoff is recorded in `tpa_product_parameterization_input.json`, including the PDB serial, R-state identity, candidate bond orders, and unresolved charge/parameter fields. Two original SDF topology/coordinate candidates are included, with O3- and O4-localized carboxylate resonance forms. RDKit 2026.03.2 strict parsing and sanitization pass for both; they have identical canonical SMILES, formal charge −1, and 3D coordinates. RDKit-normalized `_3D.sdf` derivatives preserve atom order, name mapping, graph and coordinates while marking the coordinates as 3D in the header. Neither candidate has been optimized, assigned partial charges, or parameterized; OpenFF parsing remains unchecked because OpenFF is unavailable in the current environment. Complete and verify the molecule graph in the selected parameterization tool before charge derivation. Do not infer atom types from PDB element columns, and do not treat the PDB `CONECT` block as force-field parameters. The EVB full-state map still governs the 73,608-particle R/P correspondence; this local fragment map is only for chemistry-specific parameter generation and auditing.

The EVBOpenMM SDF loader reads explicit hydrogens (`removeHs=False`), sanitizes the RDKit graph, and requires 3D coordinates. Its parameterizer validates the molecular formal charge against the `ligand_charges` entry and validates that supplied/computed partial charges sum to that charge. If a RESP charge array is later supplied, its order must match the SDF atom order in `tpa_product_parameterization_input.json`; test the O3/O4 symmetry/equivalent-charge behavior before building a residue template. RDKit parsing confirms the structure and atom order of the normalized SDF candidates. The OpenFF parser has not been run because OpenFF is unavailable in the current environment; this remains an interface/parameterization gate.

## Required parameterization work

1. Build a chemically explicit product topology for ordinary Ser225 and TPA with identical total particle inventory to R. Check all hydrogens, formal valences, bonds and atom names against the mapped product structure.
2. Parameterize TPA in the intended protonation state using a documented, internally consistent small-molecule force-field workflow. The paper's GAFF/RESP strategy is a precedent, not a source of product charges. Record the quantum method, optimized geometry, conformer choice, RESP restraints, total charge and atom-to-parameter mapping.
3. Use standard Ser parameters compatible with the chosen Amber/OpenMM force field for regenerated Ser225. The R System now supplies a static within-residue candidate: all 39 canonical Ser residues share identical atom mass/charge/LJ values and internal bonds, angles, torsions and exceptions; P candidate SER183 has the matching 11-atom inventory and matches the bundled Amber19 ff19SB `SER` residue template (single-residue match only; external boundaries ignored). See `standard_ser_template_candidate_from_R.json` and `ff19sb_ser_template_match.json`. This does not yet supply the CYS182–SER183–GLU184 peptide-boundary terms or the site-specific backbone CMAP terms. Do not retain the R-state covalent Ser–TPA atom types/charges for product atoms that have changed chemistry.
4. Preserve protein, solvent, ion and nonreactive TPA atom identities across states. Make a per-atom R/P audit table for mass, element, charge, Lennard-Jones sigma/epsilon, and atom type. Expected total system charge must match between endpoint diabats.
5. Build the P OpenMM `System` with the same 73,608 mapped particles and corresponding masses. Its particle order must match the P PDB topology; the R `System` must match the R PDB topology. R and P raw particle indices need not match because the complete atom-reference mapping defines cross-state identity. Audit every bond, angle, torsion, improper, CMAP, constraint, exception and 1–2/1–3/1–4 nonbonded classification affected by the four reaction bond changes.
6. Compare reactant and product parameter terms on unchanged regions. For changed chemistry, record all terms intentionally removed/replaced; do not silently copy or drop terms because their PDB atom names happen to match.
7. Only after P and R audits pass, use both endpoint Systems in the EVB construction. Fit reactive Morse terms and off-diagonal/state-energy parameters against validated QM reference data; those are separate from ordinary GAFF/ff19SB parameters.

## R-to-P parameter transfer policy

Use the audited atom map to decide parameter transfer by chemical identity, not by residue name or raw atom index.

| Region | P-state parameter treatment | Audit requirement |
|---|---|---|
| Unchanged protein, solvent and ions | Reuse the corresponding R charge, LJ and mass where element and chemical environment are unchanged. | Check one-to-one mapped identity; compare every reused value and preserve state-local PDB particle indexing. |
| His528 / Asp492 catalytic residues | Keep the documented HID / deprotonated Asp endpoint forms unless the chemistry model is explicitly revised. | Verify mapped atom inventory, proton placement, total endpoint charge, and any changed nearby bonded terms. His-mediated relay is path chemistry despite His being neutral in both endpoint diabats. |
| Regenerated Ser225 | Use a standard, compatible Ser template for the P topology; do not retain the acyl-Ser residue charges/types. | Audit backbone and sidechain terms, especially OG–HG and any bonded terms changed by the R-to-P residue conversion. |
| Entire TPA product fragment | Parameterize the product fragment as one molecule in the selected acid/monoanion state. Do not copy the R acyl-fragment RESP charges wholesale, even for ring atoms, because the substituent chemistry and charge distribution changed. | Sum fragment charge to the chosen formal value; constrain O3/O4 equivalence for the COO− group; preserve atom-index correspondence from `tpa_product_parameterization_input.json`. |
| Consumed attacking water O/H atoms | Keep the same nuclei and masses under the mapping, but assign P-state parameters from their new OH/TPA and Ser–HG chemical environments. Do not carry TIP3P charges/LJ blindly onto atoms now belonging to solute residues. | Confirm no water residue remains in P and each mapped nucleus has exactly one P-state residue/atom identity. |
| Four reacting pairs | Replace state-specific harmonic reactive bonds with EVB Morse terms for each pair wherever covalently bonded; apply the reviewed soft-pair and state-dependent exclusion treatment. | Verify pair identity, state connectivity, Morse reference, short-distance soft-pair energy and 1-2/1-3/1-4 classification. |

This policy does not assert that any parameter values have been transferred or generated. It defines what the later R/P comparison must classify as `reused`, `reparameterized`, or `EVB reactive term`, with a source and rationale for each entry.

## Explicitly not supplied here

No P-state RESP charges, GAFF atom types, bonded parameters, OpenMM XML, product-system energy, or parameter validation results are asserted in this plan. Do not fill these from the P3 OPLS-AA `SMT_param.log` / `SMTparam.ffld11`, the failed `SMT2param.ffld11`, or guessed charges. No parameter generation or simulation was performed to create this file.

## Ser183 candidate bundle prepared (3 November 2026)

A source-matched product Ser183 candidate is now consolidated in `p3_ser183_product_parameter_bundle_candidate.json/.md`. It contains the 11 standard Ser atom nonbonded candidates, 10 internal bonds, 15 internal angles, 18 internal propers, and 34 exact same-source boundary-term candidates (2 bonds, 8 angles, 20 propers, 4 impropers). The Ser partial-charge candidate sum is 0 e. This is not yet a P System: TPA atom-wise parameters and charges, new topology exceptions/1-4, global disulfide reconciliation and whole-System validation remain outstanding.

## Toolchain clarification (3 November 2026)

The OpenFF parser remains unchecked and OpenFF Recharge remains uninstalled. However, a parameter-generation route is now selected for future use: VeloxChem RESP with the pre-existing Chimera AmberTools GAFF2 utilities. See `TPA_RESP_GAFF2_INPUT_HANDOFF.md` for the exact atom order, O3/O4 equality indices, software locations, and commands. No QM/ESP, RESP, GAFF assignment, or OpenMM product-system construction has been run.

## Static RESP input geometry audit (3 November 2026)

`audit_tpa_resp_input_geometry.py` and its report show that both localized TPA SDFs match the 17-atom input map and P3 coordinates, and the mapped geometry agrees with the full P endpoint within 0.0011 Å. This validates only the staged structure and atom order, not the electronic state, RESP charges, GAFF2 terms, or product OpenMM System.

## Corrected source-term patch inventory (3 November 2026)

The full-system R source audit maps all 28 changed P-site atoms to R System particle indices and inventories every R bonded/CMAP/nonbonded-exception record touching them. Counts are 30 bonds, 47 angles, 97 proper torsions, 10 improper torsions, 2 CMAP torsions and 146 nonbonded exceptions. See `paper_R_local_site_force_provenance.md/.json` and the reproducible `audit_paper_R_local_site_force_provenance.py`. These exact values document the source-side patch boundary only; they are not product parameters and must not be copied to P without a chemical identity match and explicit exception review.

## Local R patch-boundary inventory

The R-side patch inventory shows that product construction must replace or review 28 internal bonds, 39 internal angles, 57 internal proper torsions and 6 internal impropers, plus 2 crossing bonds, 8 crossing angles, 40 crossing proper torsions, 4 crossing impropers and 2 CMAP terms. It also identifies 116 internal and 30 crossing nonbonded exceptions. These are counts of R records in the patch footprint, not product assignments. Detailed atom references and source parameters are in `paper_R_local_site_patch_boundary_audit.json` and `paper_R_local_torsion_classification.json`.


## R nonbonded-exception path classes

The 146 R nonbonded exceptions touching the changed-site patch classify cleanly by shortest covalent path: 30 1–2 pairs, 47 1–3 pairs and 69 1–4 pairs. Boundary-splitting counts are 2, 8 and 20 respectively; the remaining pairs are internal to the 28-atom patch. This is a source-side check; P exclusions/scaled 1–4 terms still need reconstruction from P connectivity. Detailed records are in `paper_R_local_exception_path_classification.json/.md`, generated by `classify_paper_R_local_exceptions.py`.

## PDB endpoint connectivity cross-check

The 73,608-atom mapped endpoint PDBs each parse to 51,876 covalent graph edges. Their mapped graph differs by the expected four reaction bonds only: C1–Ser O1 and water O–H2 are broken; C1–water O and Ser O1–H2 are formed. No nonlocal edge changes were found. The auxiliary R water H1–H2 harmonic geometry term is outside the PDB covalent graph and should remain excluded from the chemical Morse pair set. See `mapped_RP_covalent_graph_audit.md/.json`.


## Consolidated assembly contract

The machine-readable patch contract is `paper_R_to_P_local_patch_manifest.json` (human-readable companion `.md`). It is generated from the audited mapping and R-system force records, and deliberately stores all R parameters as provenance, with P assignments false. Use it as the exact input contract for a future deterministic P-system patcher once the product TPA and boundary parameters are reviewed.

## Deposited Amber atom-type source map

The full-system route now has a static atom-type source audit from the exact deposited prmtop: `paper_R_prmtop_local_atom_type_audit.md/.json`. It reconciles all 28 local atom mass/charge/LJ records to the R System and exposes the actual GAFF/protein/water type labels. Only unchanged-subgraph type/LJ values are candidates for reuse; charges and product hydroxyl parameters remain unassigned. The two HW atoms become different product chemical groups, so their water types are not reused.

## Graph-based term and exception disposition

The current patch contract now separates graph-retained R terms from broken topology patterns and the auxiliary water harmonic; see `paper_R_local_bonded_term_disposition.md/.json`. It also enumerates the 13 local exception pairs removed/reclassified and 13 added in P, with 133 shared pair identities and no shared class changes, in `paper_R_P_exception_connectivity_diff.md/.json`. This is still structural/parameter-source preparation: it does not approve R force constants for P or supply product exception values.
