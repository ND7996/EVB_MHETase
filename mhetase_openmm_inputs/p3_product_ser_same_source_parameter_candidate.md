# Same-source standard Ser parameter candidate

Status: `SAME_SOURCE_STANDARD_SER_TEMPLATE_EXTRACTED_REQUIRES_BOUNDARY_AND_FULL_SYSTEM_AUDIT`.

Extracted 39 canonical Ser residues from the P3 reactant FFLD log. Their internal parameter signatures are identical (1 unique signature(s)). This provides a same-source candidate for the product Ser side of the P state.

The nine shared backbone/sidechain atom names compared between the acylated SMT183 and ordinary Ser are identical for 6 atoms. The CB and its two hydrogens differ in the R acylated residue and must use the ordinary Ser values in P. Standard Ser OG/HG values and internal terms are included in the JSON.

The original FFLD log also contains 34 terms at the Cys182–SMT183 and SMT183–Glu184 peptide boundaries; these are listed for transfer review because the product backbone remains connected to the same neighbors.

This is not a full P-state parameterization. Product TPA parameters, product-state charge closure, complete boundary and nonbonded-exception audit, and cross-state compatibility remain unresolved. No OpenMM System or energy was generated. See the JSON for atom values and bonded-term records.
