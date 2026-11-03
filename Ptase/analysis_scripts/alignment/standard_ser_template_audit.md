# Standard Ser template candidate from the audited R System

**Scope:** static extraction from the serialized R System; this is a parameter-source audit, not a product System or simulation.

## Result

The R topology contains 39 standard SER residues with the exact 11-atom inventory needed for regenerated Ser225. The P product candidate at chain 1 residue 183 has the same atom names and elements as standard Ser. Using R chain 1 residue 89 (P3 Ser89 / paper Ser131) as the reference, all 39 standard Ser residues match at the recorded precision for per-atom mass/charge/LJ parameters, all within-residue harmonic bonds, angles, periodic torsions, and within-residue nonbonded exceptions.

The reference residue has 10 internal bonds, 15 internal angles, 30 internal periodic torsion entries, and 43 within-residue nonbonded exceptions. The 11 atom records and these internal terms are saved in `standard_ser_template_candidate_from_R.json`.

## Reuse boundary

The reference Ser also participates in 2 cross-boundary bond terms, 8 cross-boundary angle terms, 44 cross-boundary torsion terms, and 3 backbone CMAP terms. Those terms involve neighboring residues; they cannot be copied as a free-standing Ser template without matching the product-site context. P must retain/rebuild the appropriate peptide connectivity and backbone CMAP terms, then pass the full bonded/exclusion audit.

OpenMM’s bundled Amber19 `protein.ff19SB.xml` recognizes P candidate SER183 as `SER` for its 11-atom inventory; a protein-only matcher check also matched all 561 protein residues to bundled templates. Water, ions and TPA were excluded, external-boundary force terms were not checked, and no System was created; see `ff19sb_ser_template_match.json` and `ff19sb_product_protein_template_audit.json`. That matcher check ignored external bonds. The paper-derived R `SMT183` residue has a different chemical environment and different nonbonded values for its common backbone/CB atoms; detailed R-SMT versus standard-Ser values are included in the JSON. Do not copy its acylated sidechain parameters to P. The Ser template supplies only the regenerated standard Ser parameters from the same serialized Amber-family System.

## Interpretation

This provides an exact, internally consistent source for the product Ser atom parameters and within-residue terms without using P3 OPLS-AA values. It reduces the unknown P-state parameter region but does not fill the TPA product fragment, peptide-boundary context, complete P System, four reactive Morse terms, soft-pair values, EVB state offset, or coupling. No parameter-generation route or EVB fit has been selected.

## Reproduction

Run `audit_standard_ser_template.py` with the project `quimica-echem` Python environment. The script deserializes the R XML and reads PDB topology only; it creates no Context and evaluates no force or energy.
