# Candidate ff19SB terms for the product-site protein context

**Status:** static candidate extraction from an OpenMM protein-only System. This is not the complete P-state System and has not been energy- or force-validated.

## What was done

The P product-coordinate candidate was reduced to its 561 standard protein residues (8,074 atoms), keeping its declared residue forms, chain connectivity and Cys182–Cys487 disulfide. The bundled `amber19-all.xml` and `amber19/tip3p.xml` matched all 561 protein residue templates, and `ForceField.createSystem(..., nonbondedMethod=NoCutoff, constraints=None)` created a protein-only 8,074-particle System. No water, ions, or TPA were included. No Context was created, and no minimization, energy, or force evaluation was performed.

The local candidate term extraction covers Cys182, Ser183, Glu184, adjacent backbone residues 181–185, and disulfide partner Cys487. It records 63 harmonic-bond entries, 116 harmonic-angle entries, 155 periodic-torsion entries, 10 CMAP torsion entries and 356 nonbonded exceptions involving at least one atom in that scope. These counts are for the stated multi-residue/disulfide scope, not just the Ser residue.

## Product-site CMAP terms identified

The generated ff19SB protein System contains these backbone CMAPs across the product site:

- Map index 2: the two backbone torsions span Cys182–Ser183–Glu184; this is the CMAP crossing the Ser183 N-terminal peptide boundary.
- Map index 7: the two backbone torsions span Ser183–Glu184–Gly185; this includes the Ser183 C-terminal peptide boundary.

Both entries include their full 24×24 energy grids and atom references in `ff19sb_product_site_context_terms_candidate.json`. The JSON also records the surrounding CMAPs and other local force terms, source PDB hash, force-field files, OpenMM version, particle and force counts, and limitations.

## Meaning and limits

This closes the earlier *candidate-generation* gap: product-context peptide terms and CMAPs can be generated from the installed ff19SB protein templates for this topology. A mapped term audit now shows broad bond, angle, torsion, and exception differences between that protein-only build and the paper-derived R System, so the generated system is not a drop-in P protein component. The 558/559 CMAP match and the one additional product-site CMAP are useful localized evidence, but the surrounding terms still require force-field provenance reconciliation and a consistent R/P construction route. They do not validate or parameterize TPA, solvent, ions, or the reactive residue’s state-dependent terms. The combined protein+TPA template check fails because Amber19 has no `TPA` residue template; product-fragment parameters are still required.

Do not copy these records directly into a full product System without a full mapped force-term, mass, charge, exception, and exclusion audit. They are from the bundled Amber19 ff19SB templates, while the existing R System is a paper-derived Amber-family System; exact parameter identity between the two has not been established.

## Reproduction

Run `build_ff19sb_product_site_context_audit.py` in the project `quimica-echem` Python environment. It builds only a protein-only OpenMM `System`, extracts selected force records, and writes `ff19sb_product_site_context_terms_candidate.json`. It does not create an OpenMM `Context` or evaluate energies or forces.
