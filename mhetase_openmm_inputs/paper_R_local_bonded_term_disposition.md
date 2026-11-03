# R-to-P bonded-term disposition audit

This static audit checks each R force record touching the 28-atom patch against the mapped P coordinate-file graph. A retained graph path is only a parameter reuse candidate; it is not proof that the R atom types or force constants are valid in P.

## Counts by disposition

| R term class | Disposition | Count |
|---|---|---:|
| bonds | retained_path_candidate | 27 |
| bonds | broken_reactive | 2 |
| bonds | auxiliary | 1 |
| angles | retained_path_candidate | 44 |
| angles | broken_path | 3 |
| torsions | proper_path__retained_path_candidate | 88 |
| torsions | proper_path__broken_pattern | 9 |
| torsions | improper_star__retained_path_candidate | 9 |
| torsions | improper_star__broken_pattern | 1 |
| cmap | retained_R_boundary_CMAP | 2 |

## Product-side interpretation

- R-only chemical bonds are removed from the regular P harmonic topology and replaced by state-specific EVB Morse terms after P-System construction.
- The R-only H1-H2 water-shape harmonic is an auxiliary R-state term and must not be a fifth Morse pair.
- R terms whose required P graph edges survive are candidates to retain only after product atom types/source are shown compatible.
- P-only endpoint bond terms require product-source harmonic parameters in P and are then converted to EVB Morse terms.
- R CMAP entries at Cys182 and Glu184 remain topologically present; standard Ser183 adds a product-side CMAP term from compatible ff19SB source.

Exact R source values, mapped references, path support and per-record disposition are in the JSON. No product parameters are invented.
