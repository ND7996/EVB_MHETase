# P3 TPA product parameterization inputs

These two SDFs were extracted from the mapped 84,699-particle P3 product-coordinate candidate in `P3_outputs/solvation_candidate/mhetase_P3_P_solvated_coordinates_candidate.pdb` and reconstructed with the P3 atom names/order and explicit chemical connectivity. The bond graph was checked against the product PDB CONECT records and both SDFs were read back with RDKit.

- `TPA_product_O3_negative.sdf`: localized Lewis representation with O3 carrying formal charge −1 and C8=O4.
- `TPA_product_O4_negative.sdf`: resonance alternative with O4 carrying formal charge −1 and C8=O3.
- Both have 17 mapped atoms in the exact order `C1,O2,C2,C3,H3,C4,H4,C5,C6,H6,C7,H7,C8,O3,O4,OH,HH` and net formal charge −1 e.

The source coordinates are an active-site product geometry candidate, not a QM-optimized isolated ligand geometry. The two SDFs are structural inputs only. They contain no RESP charges, Lennard-Jones values, bonded force constants, 1–4 terms, or validated EVB Morse/soft-pair parameters.

## Parameter-source constraint

The active P3 route is a source-consistent P3 FFLD-derived OPLS family. The current machine has RDKit and Psi4, but lacks the P3 FFLD parameter generator; it also lacks OpenFF Toolkit/OpenMMForceFields. Amber-family tools can generate GAFF/RESP candidates, but those cannot be inserted into the P3 route without rebuilding both endpoints in one consistent Amber family and re-auditing the full model. Do not use a generic RDKit force field or OPLS-AA/M values as if they completed the P3 parameter set.

A compatible parameterization job must review the TPA protonation/resonance treatment, use a geometry/method appropriate for the chosen force-field charge model, preserve the atom map above, and output complete product charges (sum −1 e), bonded/nonbonded parameters, and 1–4/exclusion rules with generator version and raw logs. This still does not supply the full P OpenMM System or the four reactive EVB Morse terms.
