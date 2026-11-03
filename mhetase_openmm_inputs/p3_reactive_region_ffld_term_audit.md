# P3 reactive-fragment R FFLD term audit

Counts of reactant FFLD bonded records that touch one or more mapped product TPA/SER183 atoms. These are R-state references only.

| Term class | Touching product fragment | Internal to TPA+SER | Crosses fragment boundary |
|---|---:|---:|---:|
| Bonds | 29 | 27 | 2 |
| Angles | 48 | 40 | 8 |
| Proper torsion records | 72 | 52 | 20 |
| Improper records | 12 | 8 | 4 |

The JSON contains each record with its atom references and native FFLD parameters. The `crosses_product_fragment_boundary` rows identify terms involving the surrounding protein and therefore needing connectivity/type review when the covalent acyl-Ser fragment becomes free TPA plus Ser.

Do not copy these records wholesale into P. The R/P force-field lineage, P charge derivation, exclusions/1–4 exceptions, and the Cys182–Ser183–Glu184 context remain separate gates. The 25 SMT internal bonds and CYS182–SMT183 peptide boundary are supported by the matching MAE/FFLD graph; the five disulfide edges still need a consistent parameter/charge treatment. See `p3_mae_ffld_topology_comparison.md`. No product parameters, OpenMM System, energy, or simulation was generated.
