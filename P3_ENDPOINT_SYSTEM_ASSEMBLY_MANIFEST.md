# P3 endpoint System assembly contract

**Current status:** `ASSEMBLY_SPECIFIED__R_AND_P_PRODUCTION_SYSTEMS_NOT_AVAILABLE`. This is a verified specification, not a completed System.

## Coordinate inputs
- R: `D:\MHETase\P3_outputs\solvation_candidate\mhetase_P3_R_solvated_coordinates_candidate.pdb`
- P: `D:\MHETase\P3_outputs\solvation_candidate\mhetase_P3_P_solvated_coordinates_candidate.pdb`
- Mapping: `D:\MHETase\P3_outputs\solvation_candidate\mhetase_P3_R_to_P_solvated_coordinate_map.json.gz`
- Each coordinate set has 84,699 atoms. Static audit confirms a complete one-to-one mapping and shared solvent coordinates. They contain 25,536 added TIP3P water molecules but no production water/solute forces or ions.

## Required state systems

- R production System: `D:\MHETase\mhetase_P3_R_system.xml` — MISSING.
- P production System: `D:\MHETase\mhetase_P3_P_system.xml` — MISSING.
- The 8,091-atom dry R audit System is mixed-source and not production-ready. The 84,699-atom shared-solvent R XML is explicitly audit-only.

## Hard gates before EVB construction

1. exact R/P source and version declared and reconciled
2. same particle counts and mapped masses, atoms, and element identities
3. complete endpoint charges consistent with protonation and ions
4. all bonded terms, CMAP, constraints, exclusions, 1-4 terms and cross interactions inventoried
5. product Ser boundary terms and TPA charges/types/terms reviewed
6. nonbonded and box/periodicity settings identical or justified
7. reactive pairs detected exactly as four; H1-H2 water geometry remains auxiliary
8. serialize and deserialize each System XML; static force inventory and topology audit pass
9. QM/MM reaction-path references support one concerted R-to-P barrier, His528 relay and C1-O2 valence response
10. reactive Morse/soft-pair and alpha/H12 parameters fit and sensitivity reviewed

## Current parameter condition

- FFLD 4.1.0/OPLSAA is the P3 R source label. Its 8,199-edge graph exactly matches the supplied `initial.mae`. The active `mhetase_P3_reactant_endpoint.pdb` contains all FFLD edges plus five disulfide edges (8,204 total); those disulfides are absent from MAE and FFLD, and their force-field terms/charges remain unresolved. The 25 SMT internal bonds and CYS182–SMT183 peptide boundary missing from the original PDB parser graph are present in the active R endpoint. Do not omit the disulfides to force a graph match; see `mhetase_openmm_inputs/p3_mae_ffld_topology_comparison.md`.
- No product TPA parameter set exists; the 40-atom small FFLD fragment is not either endpoint, and the P3 TPA/Ser coverage ledger has zero approved P parameters.
- EVBOpenMM OPLS-AA/M cannot be treated as numerically identical to the P3 FFLD output based on the available Ser comparison.
- Do not combine the paper Amber R System with a P3 OPLS product System.

The machine-readable version records exact atom mappings, counts, pair definitions, paths and current existence flags. It does not assign force-field values.

## Mapped product local geometry input

The 28-atom P-state local geometry reference is recorded in the machine-readable assembly manifest under `structural_inputs.product_local_geometry_reference`: 17 TPA plus 11 Ser183 atoms with an accompanying R/P map. It is coordinate-only. Product parameters and the production P System remain missing.

The root JSON manifest is synchronized to the current project-local OpenMM 8.6.1 compatibility inspection; its runtime note explicitly states that no OpenMM System or Context was constructed. This version metadata does not validate or alter the force-field route.

## Mapped R/P endpoint bond changes

A static comparison of the active dry R and P endpoints confirms 8,091 atoms and 8,204 bonds in each. After applying the one-to-one atom map, the graph differs by exactly four reactive bonds: break C1–Ser O1 and attacking-water O–H2; form C1–attacking-water O and Ser O1–H2. All five disulfides are present in both endpoints and there are no mapped element mismatches. See `mhetase_openmm_inputs/p3_endpoint_bond_change_audit.md`. This confirms endpoint connectivity only; it does not validate a reaction path, parameter set, or EVB surface.

## Product bonded-term inventory

The machine-readable contract now links the product local term inventory. It counts 17 TPA bonds, 25 angles, 34 proper torsions and 8 candidate improper centers, alongside same-source Ser183 internal and R-site boundary candidate counts. These are required-term shapes and evidence counts only; no P-state force-field parameters have been assigned or approved.

## Local charge-closure invariant (3 November 2026)

The reactant reactive fragment `SMT183 + HOH616` sums to −1 e in the P3 FFLD assignment. Its mapped product `TPA + regenerated SER183` must also total −1 e across the same 28 atoms; the current TPA input provides only a formal charge and the Ser record is a candidate. This is a net-charge invariant, not an atom-wise product charge set. The machine-readable R/P JSON manifests now record it and link to `mhetase_openmm_inputs/p3_local_endpoint_charge_conservation_audit.json`.

## Per-atom reactive-site charge transfer ledger

The manifest now links an atom-by-atom 28-atom charge ledger. It records R FFLD source charges and maps each to the corresponding P atom. The 17 P TPA partial charges remain null; the 11 Ser values are labeled same-source candidates and still need site-boundary review. The file keeps O3/O4 formal-charge resonance alternatives separate from partial charges, so they cannot be mistaken for a parameter array. No P production charge set is ready yet.

## Ser183 peptide-boundary term recovery

A new type-signature audit found same-source P3 FFLD candidates for all 34 Cys182–Ser183–Glu184 boundary terms: 2 bonds, 8 angles, 20 propers and 4 impropers. Thirty-two signatures are unchanged from the R site; the two affected by the standard-Ser Cβ type each have a unique parameter vector in the same FFLD dataset. These are source-matched candidates, not production-approved terms. Product topology, exclusions, nonbonded exceptions, disulfides and the full P System still need validation. See `mhetase_openmm_inputs/p3_product_ser_boundary_term_recovery_audit.md/.json`.

## Product Ser183 parameter bundle candidate

The project now has a mapped candidate bundle for the 11-atom regenerated Ser183, with P3 FFLD nonbonded/internal terms and all 34 same-source peptide-boundary term candidates. The bundle is linked in the machine-readable assembly manifest. It remains a local parameter candidate: TPA parameters, endpoint exceptions/1-4, global disulfide reconciliation and a complete P System are still missing.

## TPA unchanged-substructure term coverage

The mapped TPA audit finds same-source candidates for the 13 unchanged ring/remote-carboxylate atoms’ LJ values and for 13 bonds, 19 angles, 24 propers and 6 impropers within that substructure. The remaining acid-region terms need product parameters: 4 bonds, 6 angles, 10 propers and 2 impropers. All 17 TPA product partial charges remain unassigned; same OPLS atom types can have different charges in the FFLD source. See `mhetase_openmm_inputs/p3_tpa_unchanged_substructure_parameter_audit.md/.json`.
