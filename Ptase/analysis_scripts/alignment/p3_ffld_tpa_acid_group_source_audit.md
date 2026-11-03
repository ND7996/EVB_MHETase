# P3 FFLD source audit for the missing TPA acid group

**Status:** `R_LOG_HAS_CARBOXYLATE_ASSIGNMENTS__NO_ASSIGNED_NEUTRAL_COOH_ANALOGUE`  
**Scope:** static parsing of assigned atom records in the existing reactant log; this is not a search of the full proprietary FFLD parameter library.

## Finding

The file contains 8,091 parsed assigned atom records. Of these, 159 are explicitly labelled as carboxylate atoms. They reduce to these unique source signatures:

| FFLD type | VDW symbol | Atom type | Charge (e) | Sigma (Å) | Epsilon (kcal/mol) | Assignment comment |
|---:|---|---|---:|---:|---:|---|
| 271 | C2 | CO3 | 0.7000 | 3.7500 | 0.1050 | C in C(=O)[O-] carboxylate |
| 271 | C2 | CO3 | 0.7150 | 3.7500 | 0.1050 | C in C(=O)[O-] carboxylate |
| 272 | O2 | O2Z | -0.8000 | 2.9600 | 0.2100 | O: O in C(=O)[O-] carboxylate |

No assigned atom comments matching a neutral COOH/carboxylic-acid motif were found in this R-state log (0 matching rows). The product has two different carboxyl groups: C8–O3/O4 is the carboxylate and has same-source R-side candidates; C1–O2/OH–HH is the new protonated acid and has no direct assigned analogue in this file. The R log therefore cannot by itself provide the product C1 group’s complete atom typing, partial charges, bonded terms, or exclusions.

This is a bounded negative result: the full FFLD parameter library may contain additional types, but the project’s current assigned `SMT_param.log` does not demonstrate them. The product acid still needs a correctly mapped parameterization from a declared route. Do not copy reactant ester or TIP3P water parameters onto C1/O2/OH/HH.

Input SHA-256: `e5f1c076bc324900adaab7bd53668ee50f7dd350872e1614dbebfa28f697cdfb`. Machine-readable details: `p3_ffld_tpa_acid_group_source_audit.json`.

No parameter assignment, QM, OpenMM System construction, energy calculation, or simulation was performed.
