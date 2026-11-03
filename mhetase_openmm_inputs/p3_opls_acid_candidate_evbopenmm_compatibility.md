# P3 acid-candidate compatibility with the EVBOpenMM OPLS-AA/M source

**Status:** `NO_DIRECT_EVBOPEMM_TYPE_MAP__NOT_INTEGRABLE_AS_IS`.

This is a static text/XML source audit only; it did not construct an OpenMM System or run a calculation.

## Finding

The GROMACS OPLS-AA/M acid candidate contains useful atom-class bonded terms, but no mapping of its GROMACS classes C/O_3/OH/HO to the EVBOpenMM XML classes was found. The XML `Type name` field is an internal atom/index namespace, not the GROMACS numeric OPLS type ID. The candidate therefore cannot be passed directly into the active P3 FFLD builder.

The existing standard-Ser comparison reports 2 sigma mismatches, 2 epsilon mismatches, and 10 proper-term mismatches, while charges, bonds, and angles matched in that one residue. It does not establish global incompatibility; it shows that force-field identity cannot be assumed from the shared OPLS label.

The candidate TPA charge vector and production P System remain absent. Any use would require an explicit atom/type/term mapping and a consistent R/P endpoint route.

## Audited source files

- Acid candidate: `D:\MHETase\mhetase_openmm_inputs\p3_opls_aam_benzoic_acid_transfer_audit.json`
- EVBOpenMM force field: `D:\EVBOpenMM\src\evbopenmm\data\opls_aam\opls-aam.xml`
- EVBOpenMM regeneration parameters: `D:\EVBOpenMM\src\evbopenmm\data\opls_aam\regenerate\par_opls_aam.inp`
- Existing P3/standard-Ser comparison: `D:\MHETase\mhetase_openmm_inputs\p3_ffld_vs_evbopenmm_opls_aam_ser_compatibility.json`

SHA-256 hashes are recorded in the JSON report.
