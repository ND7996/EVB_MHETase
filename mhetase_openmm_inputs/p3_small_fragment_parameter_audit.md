# Audit: the 40-atom SMT fragment is not an EVB endpoint

**Result:** `SMTparam.ffld11` parses, but it cannot supply the P3 R or P endpoint parameters. The audit is static: it checks PDB/FFLD atom-order identity, mapped connectivity, and FFLD atom/bond assignments. It creates no OpenMM System and runs no calculation.

## What the mapping shows

- The 40 atoms in `smt.pdb` align by element and order to the 40 FFLD records in `SMTparam.ffld11`.
- Mapped C1 has four bonded neighbors: C2, O2, O1 and HC1. O2 is also bonded to HO2.
- The FFLD record corresponding to mapped C1 is C10/type 195, comment `C(HCO2): (hemi-)acetal/aminal`.
- Its equilibrium bond terms are C1-O2 = 1.407 A, C1-O1 = 1.380 A, and C1-HC1 = 1.090 A. The graph does not represent either intended endpoint's C1 chemistry.
- The six mapped ring atoms C2-C7 are all assigned alkane CT/type 135. Their six ring C-C equilibrium lengths are 1.529 A. This is not the aromatic terephthalate ring in the product TPA graph.
- The fragment reports net charge 0.0 e and is capped; this is not the charge of the complete enzyme endpoint.
- `SMT2param.ffld11` contains no usable OPLS-AA atom-type table.

## Consequence

Do not transfer the 40-atom fragment's parameters into either endpoint or use it to generate EVB reactive terms. The P-state TPA parameter gap remains open. The full 8,091-atom `SMT_param.log` is a separate R-side parameter candidate whose source and CYX issues remain to be reconciled. The atom-mapped TPA and standard Ser inventories remain transfer candidates only.

## Reproduce

```powershell
& 'C:\Users\Nayanika\miniconda3\envs\quimica-echem\python.exe' 'D:\MHETase\mhetase_openmm_inputs\audit_p3_small_fragment_parameters.py'
```

Machine-readable details: `p3_small_fragment_parameter_audit.json`.
