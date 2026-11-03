# P3 local endpoint charge-conservation audit

**Result:** the mapped 28-atom reactive fragment conserves net charge between R and P, based on the present R FFLD assignment, the TPA SDF formal charge, and the same-source standard Ser candidate. This does not provide product TPA partial charges.

| Endpoint component | Atoms | Charge evidence | Charge (e) |
|---|---:|---|---:|
| R SMT183 acyl-Ser/TPA | 25 | P3 FFLD partial-charge sum | -1.000000 |
| R HOH616 attacking water | 3 | P3 FFLD partial-charge sum | 0.000000 |
| **R local total** | **28** | **FFLD sum** | **-1.000000** |
| P TPA monoanion | 17 | SDF explicit formal charge only | -1.000000 |
| P regenerated Ser183 | 11 | Same-source Ser candidate partial-charge sum | -0.000000 |
| **P local total** | **28** | **formal/candidate sum** | **-1.000000** |

Both local fragments contain 28 atoms and total −1 e. This gives a charge-closure target for future P-state parameterization: the TPA plus Ser product partial charges must sum to −1 e in total. The TPA SDF formal charge does not specify the 17 atom partial charges, and the standard Ser extraction remains a candidate pending site-boundary review.

The audit covers only SMT183 + HOH616 in R and TPA + SER183 in P. It does not repair the global disulfide charge/term mismatch, approve P parameters, or create an OpenMM System. See the JSON record and `audit_p3_product_local_charge_conservation.py` for reproducibility.
