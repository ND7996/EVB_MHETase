# P3 product local bonded-term inventory

Status: `TOPOLOGY_TERM_LIST_ENUMERATED__PARAMETERS_UNASSIGNED`.

This is a static topology inventory from the mapped product geometry inputs. It assigns no force-field values and creates no OpenMM System.

## TPA

- Charge: -1 e; atoms: 17.
- Bonds: 17; angles: 25; proper torsions: 34; candidate improper centers: 8.
- Full named lists are in the JSON. These terms still need validated parameters from the selected common R/P force-field lineage.
- The two localized carboxylate SDFs are graph-equivalent; a resonance-equivalent charge/parameter treatment remains necessary.

## Ser183 and peptide boundary

- Standard Ser same-source candidates: 10 bonds, 15 angles, 18 proper torsions, 0 impropers.
- R-site boundary records available for review: 2 bonds, 8 angles, 20 propers, 4 impropers.
- These are transfer candidates, not validated product terms; reconcile product Ser OG–HG, Cys182/Ser183/Glu184 connections, CMAP and 1-4/exclusion handling.

## Scope and limitations

This covers the 17-atom TPA graph and the 11-atom Ser183 candidate inventory only. It does not cover the rest of the enzyme, solvent, ions, disulfide corrections or full endpoint Systems. It does not infer missing parameters. No QM, OpenMM System/Context, energy or simulation was run.

Reproducible script: `audit_p3_product_local_term_inventory.py`.
