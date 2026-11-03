# P3 R-to-P parameter transfer ledger

Static atom-map and reactant FFLD inventory for constructing the P3 product-state System.

- R/P atoms and map rows: 8091 / 8091 / 8091; one-to-one element-preserving map: yes
- P product atoms requiring product-chemistry parameterization: 28 (TPA 17 + SER183 11)
- Other mapped atoms marked reuse candidates, conditional on local-term and source compatibility audit: 8063
- R FFLD total charge: -20.002800 e (not a P-state charge check)

The JSON contains one row per P atom and its mapped R/FFLD value. R values for product TPA/SER atoms are comparison references, not product assignments. Candidate reuse outside the product fragment is conditional on matching force-field provenance and a complete audit of bonded terms, exceptions, exclusions, solvent and particle order.

No product parameters, OpenMM System, Context, or energies were generated.
