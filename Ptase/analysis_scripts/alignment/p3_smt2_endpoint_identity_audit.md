# SMT2 input identity audit against the mapped P3 product

**Status: SMT2_INPUT_NOT_MAPPED_P3_PRODUCT**

- `smt2.pdb`: 25 atoms.
- Mapped product: 17 TPA atoms + 11 Ser183 atoms = 28 local atoms.
- Missing TPA atoms: HH, OH.
- Missing Ser183 atoms: HG.
- In `smt2.pdb`, C1–O1 is present: True; O1–CB is present: True.
- `SMT2param.ffld11` has an OPLS assignment block: False.

The smt2 parameterization input is not the mapped product endpoint: it has 25 atoms, whereas mapped product TPA plus Ser183 has 28; TPA OH and HH and Ser HG are absent. Its O1 (Ser OG) remains bonded to both C1 and CB, preserving the acyl-enzyme C1-OG bond. SMT2param.ffld11 contains no assigned OPLS parameter block. Its failure therefore does not demonstrate that FFLD parameterization of the correctly mapped P3 product was attempted. It does not identify the exact FFLD Lewis-structure failure cause; it establishes that this input's atom inventory and connectivity are not product-state inputs.

This is an input identity/connectivity audit only; it does not generate product parameters.
