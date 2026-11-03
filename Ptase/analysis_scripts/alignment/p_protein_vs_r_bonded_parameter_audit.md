# Mapped bonded-term comparison: product protein candidate vs paper-derived R System

**Status:** static term-signature comparison. This is a reconciliation diagnostic, not a validation that the protein-only Amber19 System can replace the paper-derived R protein terms.

The P candidate’s 8,074 protein atoms were parameterized with the installed bundled Amber19 ff19SB XML. R terms were taken from the serialized paper-derived Amber System and both sides were mapped to P atom references through the audited full R/P map. Only terms whose mapped atoms all belong to the P protein-only set were counted. Parameter values were rounded to six decimal places for the exact multiset comparison. No Context, energy, force, minimization, or dynamics was run.

## Results

| Term class | R count | P count | Identical mapped signatures | R-only/different | P-only/different |
|---|---:|---:|---:|---:|---:|
| Harmonic bonds | 8,186 | 8,187 | 6,220 | 1,966 | 1,967 |
| Harmonic angles | 14,715 | 14,716 | 7,912 | 6,803 | 6,804 |
| Periodic torsions | 36,592 | 20,289 | 11,724 | 24,868 | 8,565 |
| CMAP terms | 558 | 559 | 558 | 0 | 1 |
| Nonbonded exceptions | 43,998 | 44,003 | 20,753 | 23,245 | 23,250 |

The broad differences in bonded and exception signatures mean the generated Amber19 protein System must not be substituted wholesale into the paper-derived R/P EVB pair. This comparison does not by itself identify why each term differs; the R System was deserialized from the authors’ Amber topology, while the candidate P protein was generated from the installed Amber19 XML. Exact source/version reconciliation is required before selecting a mixed-system parameter route.

The CMAP comparison is more localized: 558 mapped entries match and one additional product-side CMAP spans the Cys182–Ser183–Glu184 backbone context (two backbone torsions; P XML map index 2). This is a candidate P-specific term because R Ser225 is represented as acylated SMT and does not contain the corresponding standard-Ser CMAP entry. Its use still depends on reconciling surrounding bonded terms and the complete product System.

See `p_protein_vs_r_bonded_parameter_audit.json` and `audit_p_protein_vs_r_bonded_terms.py` for exact signatures and representative differences. The audit normalizes proper-torsion atom order under full reversal; CMAP ordering is compared exactly and not normalized for alternate torsion orientation. This limitation should be considered when interpreting the counts.
