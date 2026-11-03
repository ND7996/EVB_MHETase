# P3 product parameter recovery audit

**Status:** partial source candidates only; no product parameters are approved and no product OpenMM System exists.

## What can be recovered from the existing P3 FFLD source

The 17 mapped TPA atoms have an R-side atom/type inventory. Thirteen atoms (the ring and remote carboxylate portion) have atom-type/LJ and local-term transfer candidates. Their R partial charges remain unapproved for product TPA because the reactive C1 group and molecular charge distribution change. Four atoms require new product-group assignment: **C1, O2, OH and HH**. These comprise the new C1 carboxylic-acid group and water-derived hydroxyl atoms.

The same P3 FFLD log contains 39 ordinary Ser residues with one identical internal parameter signature. An 11-atom standard Ser candidate is available for regenerated Ser225. The 34 peptide-boundary terms around the modified R site are separately inventoried for review; they are not an independently validated P-site boundary assignment.

## Explicit R-source candidate values by TPA atom

These are copied from the P3 reactant FFLD inventory. They are shown to make the source auditable; they are **not** assigned to product TPA. Charges (q) are in e, sigma in angstrom, and epsilon in kcal/mol.

| P atom | R FFLD type | R q | R sigma | R epsilon | P disposition |
|---|---:|---:|---:|---:|---|
| C1 | 471 | 0.625 | 3.7500 | 0.1050 | New acid group required |
| O2 | 281 | -0.430 | 2.9600 | 0.2100 | New acid group required |
| C2 | 145 | -0.115 | 3.5500 | 0.0700 | Type/LJ/local-term transfer candidate; charge reassessment |
| C3 | 145 | -0.115 | 3.5500 | 0.0700 | Type/LJ/local-term transfer candidate; charge reassessment |
| H3 | 146 | 0.115 | 2.4200 | 0.0300 | Type/LJ/local-term transfer candidate; charge reassessment |
| C4 | 145 | -0.115 | 3.5500 | 0.0700 | Type/LJ/local-term transfer candidate; charge reassessment |
| H4 | 146 | 0.115 | 2.4200 | 0.0300 | Type/LJ/local-term transfer candidate; charge reassessment |
| C5 | 145 | -0.115 | 3.5500 | 0.0700 | Type/LJ/local-term transfer candidate; charge reassessment |
| C6 | 145 | -0.115 | 3.5500 | 0.0700 | Type/LJ/local-term transfer candidate; charge reassessment |
| H6 | 146 | 0.115 | 2.4200 | 0.0300 | Type/LJ/local-term transfer candidate; charge reassessment |
| C7 | 145 | -0.115 | 3.5500 | 0.0700 | Type/LJ/local-term transfer candidate; charge reassessment |
| H7 | 146 | 0.115 | 2.4200 | 0.0300 | Type/LJ/local-term transfer candidate; charge reassessment |
| C8 | 271 | 0.715 | 3.7500 | 0.1050 | Type/LJ/local-term transfer candidate; charge reassessment |
| O3 | 272 | -0.800 | 2.9600 | 0.2100 | Type/LJ/local-term transfer candidate; charge/resonance review |
| O4 | 272 | -0.800 | 2.9600 | 0.2100 | Type/LJ/local-term transfer candidate; charge/resonance review |
| OH | 133 | -0.820 | 3.1656 | 0.1554 | New acid/hydroxyl group required |
| HH | 134 | 0.410 | 0.0000 | 0.0000 | New acid/hydroxyl group required |

The 13 candidate atoms and four changed-group atoms sum to the 17 mapped TPA atoms. Every numeric value above is an R-source value; none is a reviewed product parameter. The Ser candidate is represented in full in the JSON ledger, including its 11 atom records and the 34 boundary terms flagged for review.

## Alternative acid-group analogue found

EVBOpenMM OPLS-AA/M includes an aliphatic protonated-glutamate COOH template with internal acid-group terms. The matching P3 product analogue audit records those values and their limits: it lacks the aromatic C145-C267 attachment bond/angles/torsion and belongs to a different force-field lineage. It cannot be merged into the current P3 FFLD model. See `p3_product_opls_aam_acid_analogue_audit.md/.json`.

## What is still unresolved

- Product TPA charge set and charge closure to −1, including O3/O4 resonance treatment.
- Product-specific C1–O2, C1–OH, OH–HH and surrounding bonded/torsion/1-4/exclusion terms.
- Full P3 Ser/TPA peptide-boundary interactions and whole-system charge.
- R-state FFLD graph and CYX/disulfide reconciliation and force-field lineage compatibility.
- Production R/P OpenMM Systems, reactive EVB terms, raw FEP samples and path fidelity.

The machine-readable index copies all 17 atom candidate records, the 11-atom Ser template candidate, and its boundary-term inventory from the source audits. It keeps the R values labeled as candidates and records **zero approved P-state atom records**.

**Disposition:** use this index to focus subsequent parameter recovery. Do not serialize it as a production P-state force field or use it to claim a complete EVB model.

Sources: `p3_tpa_parameter_transfer_candidate.json`, `p3_product_ser_same_source_parameter_candidate.json`, and `p3_product_reactive_site_parameter_coverage.json`.

## Correction: the legacy SMT2 FFLD input is not the P3 product

`p3_smt2_endpoint_identity_audit.json` compares the actual `P3_MHETase\smt2.pdb` input with the mapped P3 product PDB. The failed FFLD input has 25 atoms; mapped product TPA plus Ser183 has 28. Specifically, `smt2.pdb` lacks TPA `OH` and `HH` plus Ser183 `HG`, and retains the acyl C1–O1 bond (O1 maps to Ser OG). `SMT2param.ffld11` has no OPLS assignment block. This proves the failed attempt was made on an incomplete acyl-enzyme-like input, not on the mapped product. It does not identify the precise Lewis-structure parser defect and does not produce any P parameters. Regenerate a parameterization input from the mapped P-state atom inventory and explicit bond/proton map before a future FFLD attempt.

## Independent mapped-structure check with Open Babel (3 November 2026)

The newly installed Open Babel 3.2.1 CLI independently parses the O3- and O4-localized P-state TPA SDF inputs. Both contain 17 atoms and 17 bonds, have net formal charge −1, preserve the same fixed atom-name order and key product bonds, and canonicalize to the same molecular graph. The localized charge and C8–O3/C8–O4 bond orders swap as expected. This is a structure check only; it does not create product partial charges or OPLS parameters. See `audit_p3_tpa_openbabel_structure.py` and `p3_tpa_openbabel_structure_audit.md/.json`.

## Local R-to-P charge closure check (3 November 2026)

A read-only sum of the P3 FFLD charges gives SMT183(acyl-Ser/TPA) = −1.000000 e and the attacking HOH616 = 0.000000 e, for an R reactive-fragment total of −1 e across 28 atoms. The mapped P fragment contains 17-atom TPA with formal charge −1 and the 11-atom same-source standard-Ser candidate sums to approximately 0 e, also totaling −1 e across 28 atoms. This establishes the **net local charge-conservation target** for P parameterization; it does not establish TPA partial charges or approve the Ser boundary terms. Reproduce with `audit_p3_product_local_charge_conservation.py`; see the `.json` and `.md` results.

## Per-atom R-to-P charge ledger (3 November 2026)

The new 28-row ledger maps each product atom to its R FFLD source charge. It records both O3/O4 localized formal-charge patterns separately, leaves all 17 TPA product partial charges null, and labels the 11 same-source Ser partial-charge values as unapproved site candidates. The P TPA charge vector remains a required input and must sum to −1 e. See `p3_reactive_site_charge_transfer_ledger.md/.json` and its audit script.

## Product Ser peptide-boundary terms (3 November 2026)

The P3 FFLD dataset contains exact same-source candidate signatures for all 34 Cys182–Ser183–Glu184 boundary terms after mapping the modified R site to the ordinary Ser type. This includes 2 bonds, 8 angles, 20 propers and 4 impropers; the two proper torsions affected by the Ser Cβ type have exact same-source parameter vectors. This recovers the parameter records needed for the local Ser peptide boundary without borrowing from EVBOpenMM OPLS-AA/M. They remain candidate-only pending product graph, exception, disulfide and complete-System validation. See `p3_product_ser_boundary_term_recovery_audit.md/.json`.

## TPA unchanged-substructure term recovery (3 November 2026)

The P3 FFLD log supports same-source LJ candidates for the 13 unchanged TPA ring/remote-carboxylate atoms and exact term-signature candidates for 13 bonds, 19 angles, 24 proper torsions and 6 impropers wholly inside that unchanged region. The remaining acid-region inventory is 4 bonds, 6 angles, 10 propers and 2 impropers. This does not give a complete product force field: C1/O2/OH/HH parameters and all 17 atom-wise P TPA partial charges remain unassigned. FFLD atom types 145, 146 and 271 have multiple charges in the same log, so the R charges cannot be transferred by type alone. See `p3_tpa_unchanged_substructure_parameter_audit.md/.json`.

## New source-search result: product C1 carboxylic acid (3 November 2026)

A read-only parse of all 8,091 assigned atom records in `P3_MHETase\SMT_param.log` found 159 entries explicitly labelled as carboxylate atoms, but no assigned neutral COOH/carboxylic-acid atom records. The existing TPA C8–O3/O4 end has same-source carboxylate candidates; the new C1–O2/OH–HH end is a protonated acid group and cannot be completed by direct transfer from this R log. This is a bounded result about the current assigned log, not proof that the full FFLD library lacks acid parameters. The product group still needs a correctly mapped parameterization under a declared source. See `p3_ffld_tpa_acid_group_source_audit.md/.json` and the reproducible static parser `audit_p3_ffld_tpa_acid_group_source.py`.

## EVBOpenMM FFLD ingestion versus generation audit (3 November 2026)

The checked-out `evbopenmm.parameterizer.opls` parses and applies existing FFLD assignments; it does not run an atom-typing/parameter-generation engine. The existing R log parses (8,091 atoms and all reported bonded blocks). The legacy `SMT2param.ffld11` fails parsing because it has no `OPLSAA FORCE FIELD TYPE ASSIGNED` block, and its PDB input is not the mapped 28-atom product. See `evbopenmm_ffld_pipeline_capability_audit.md/.json` and `audit_evbopenmm_ffld_pipeline_capabilities.py`. Therefore the next gate is a valid product assignment from a compatible FFLD generator, or a declared rebuild of both endpoints under one alternative parameter source.

## Cross-source OPLS-AA/M benzoic-acid lead (3 November 2026)

A static audit of the local GROMACS OPLS-AA/M source found a **partial, source-backed candidate for the TPA C1 acid group**. The nonbonded type `opls_470` is labelled for benzoic-acid carbonyl carbon and maps to bonded class `C`. Candidate atom mapping is C1=`opls_470`, O2=`opls_269` (`O_3`), OH=`opls_268` (`OH`) and HH=`opls_270` (`HO`). The source has class-based candidate bonds C–CA, C–O3, C–OH and OH–HO; corresponding acid angles; and aromatic-acid proper torsions, including generic `X–CA–CA–X` for the ring-to-carbonyl edge.

The four acid-atom type charges sum to +0.115 e, so they do not form a standalone neutral-fragment charge vector; the ring atoms are part of the charge model. This does not provide the full −1 e TPA product charge set, equivalent O3/O4 treatment, or all product atom parameters. GROMACS OPLS-AA/M terms and conventions also remain to be reconciled with P3 FFLD 4.1.0 and EVBOpenMM exclusions/1–4 handling. Treat this as a candidate bundle only; it is not added to the production builder. Exact records and source hashes are in `p3_opls_aam_benzoic_acid_transfer_audit.json/.md`.

## EVBOpenMM direct type-map compatibility check (3 November 2026)

The acid candidate's GROMACS classes C/O_3/OH/HO have no direct mapping in the inspected EVBOpenMM `opls-aam.xml` classes. A separate one-residue standard-Ser comparison found matching charges, bonds and angles, but 2 sigma, 2 epsilon and 10 proper-torsion mismatches; it cannot establish ligand or full-protein identity. Therefore the GROMACS acid terms cannot be passed directly to the active P3 builder. Keep the candidate separate pending an explicit mapping or a complete consistently parameterized R/P route. See `p3_opls_acid_candidate_evbopenmm_compatibility.json/.md`.
