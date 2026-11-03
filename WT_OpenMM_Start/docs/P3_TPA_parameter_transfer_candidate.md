# P3 TPA parameter transfer candidate

Status: `R_PARAMETER_SOURCE_INVENTORIED_P_TPA_ASSIGNMENT_NOT_GENERATED`.

The 17 product TPA atoms map to the P3 reactant FFLD source. The four atoms at the C1 acid-forming group (`C1`, `O2`, `OH`, `HH`) are flagged for reparameterization. The remaining 13 mapped ring/remote-carboxylate atoms are listed only as atom-type/LJ/local-term transfer candidates; their product-state charges are not approved from R.

The JSON inventories the source atom charges and LJ values and all reactant bonded records touching the TPA atoms or the leaving Ser oxygen O1. It labels terms for review against P connectivity; it does not constitute product parameters or a System.

Product chemistry target: C1 carboxylic acid (`C1`, `O2`, `OH`, `HH`) plus the C8 carboxylate (`O3`, `O4`), net charge -1. The product O-H and Ser OH groups must receive product-state parameters. No TPA assignment, OpenMM System, or simulation was generated.
