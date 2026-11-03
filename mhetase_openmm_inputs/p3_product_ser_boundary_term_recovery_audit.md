# P3 product Ser183 peptide-boundary term recovery audit

**Result:** found 34 exact same-source candidate records out of 34 boundary terms after mapping the R SMT183 site to the standard-Ser OPLS type candidate. These remain candidates, not production-approved P terms.

Source: P3 FFLD 4.1.0 / OPLSAA (`SMT_param.log`).

| Term family | Exact unchanged source signature | Exact product signature found in same FFLD | Missing / ambiguous |
|---|---:|---:|---:|
| bonds | 2 | 0 | 0 |
| angles | 8 | 0 | 0 |
| propers | 18 | 2 | 0 |
| impropers | 4 | 0 | 0 |

The changed Ser Cβ type is the main difference affecting boundary torsions. For each term, the JSON records the R and P-candidate OPLS type signature and the matching source-record index/parameter vector when the target signature is unique. The audit does not copy values into a System or approve the whole product residue.

Boundary interactions near the TPA/Ser transformation, state-specific exclusions, the Cys182 disulfide correction, whole-system charge and R/P force-field consistency still require review. No product TPA partial charges are supplied.

Reproduce with `audit_p3_ser_boundary_term_recovery.py`. No energy evaluation or simulation is performed.
