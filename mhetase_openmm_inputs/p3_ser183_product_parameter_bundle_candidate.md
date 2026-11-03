# P3 product Ser183 parameter bundle candidate

**Status:** source-matched candidate bundle only. It is not a complete product force field or an OpenMM System.

The bundle maps a standard 11-atom neutral Ser template and Cys182–Ser183–Glu184 boundary terms to P3 product references, all from the P3 FFLD 4.1.0 / OPLSAA dataset. The transferred proton uses the R water-H2 identity at product SER183:HG.

## Coverage

| Component | Candidate coverage |
|---|---:|
| Product Ser atoms | 11 |
| Internal bonds | 10 |
| Internal angles | 15 |
| Internal proper torsions | 18 |
| Internal impropers | 0 |
| Cys/Ser/Glu boundary bonds | 2 |
| Boundary angles | 8 |
| Boundary proper torsions | 20 |
| Boundary impropers | 4 |
| Standard Ser candidate partial-charge sum | -0.000000 e |

All 34 boundary terms have a same-source candidate: 32 have unchanged type signatures, and 2 Cβ-dependent proper torsions have matching parameter vectors for the product standard-Ser type signature in the same FFLD file. The machine-readable bundle retains the per-term atom references, type signatures, source records, values and approval state.

## Still missing before System construction

Product TPA atom-wise parameters and partial charges are absent; the new topology's exclusions/1-4 terms must be rebuilt; global disulfide corrections and source consistency remain unresolved; and this local candidate has not been checked in a complete P-state System. Do not load it as a production force field.

The JSON stores FFLD-native bonded values. Use the existing source-specific conversion path only after the full P topology and its force-field route are approved. No QM or OpenMM energy/dynamics calculation was performed.
