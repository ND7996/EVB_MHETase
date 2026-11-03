# P3 Maestro FFLD and endpoint topology comparison

**Status:** `ACTIVE_R_ENDPOINT_HAS_FFLD_GRAPH_PLUS_FIVE_DISULFIDES__TERMS_UNRESOLVED`

A static comparison verifies that the supplied `initial.mae` and `SMT_param.log` have identical 8,199-edge graphs and matching ordered atom identities. The active filtered R endpoint PDB also contains every FFLD edge. It has five additional disulfide edges, which FFLD and MAE omit.

| Topology source | Bond count | Difference from FFLD |
|---|---:|---|
| Maestro `initial.mae` | 8199 | exact match |
| FFLD `SMT_param.log` | 8199 | reference |
| Original `initial_structure.pdb` parsed by OpenMM | 8178 | lacks 26 FFLD edges; adds 5 disulfides |
| Active `mhetase_P3_reactant_endpoint.pdb` parsed by OpenMM | 8204 | contains all FFLD edges; adds 5 disulfides |

The 26 edges missing from the original PDB graph are the 25 within-SMT bonds and CYS182–SMT183 peptide boundary. The active R endpoint PDB restores all 26. This resolves the earlier 26-edge graph concern for the active R input.

The MAE declares 8,201 bond rows; two are duplicate peptide-boundary records in reverse order (`CYS182:C–SMT183:N` and `SMT183:C–GLU184:N`). The 8,199-edge graph and FFLD stretch count collapse these duplicates, so they do not create extra unique bonds. Inspect these rows if regenerating parameter input; the five disulfides are absent as unique edges in MAE and FFLD.

## Remaining disulfide gate

The active R endpoint includes these five SG–SG bonds, absent from both MAE and FFLD:

- `CYS9:SG--CYS50:SG`
- `CYS182:SG--CYS487:SG`
- `CYS261:SG--CYS278:SG`
- `CYS298:SG--CYS306:SG`
- `CYS535:SG--CYS557:SG`

The disulfides must stay in the model. Their compatible bonded terms, charges, and 1–4/exclusion treatment still need reconciliation; do not remove them just to make the FFLD graph match.

## Limits

This is a static topology comparison, not force-field validation or a production OpenMM System. No parameter-generation job or molecular calculation was performed.

Source hashes are recorded in `p3_mae_ffld_topology_comparison.json`. Reproduce with `python audit_p3_mae_ffld_topology.py` from this directory.
