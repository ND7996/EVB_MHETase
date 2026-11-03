# P3 product parameter coverage atom-map audit

**Status:** `PASS_CANONICAL_28_ATOM_MAPPING_IN_BOTH_ENDPOINTS__PARAMETERS_STILL_UNAPPROVED`

The two product parameter coverage JSON files contained noncanonical five-field R references for regenerated Ser183. They now use the four-field OpenMM AtomReference schema: state, chain, residue ID, atom name. The authoritative references come from the reactive-site charge-transfer ledger; all 28 R source atoms and all 28 P product atoms were checked against their active endpoint PDBs, and all 28 mapped element identities match.

The 28 product atoms map bijectively to 28 present R atoms and 28 present P atoms with matching elements. The initial reconciliation corrected 11 Ser183 references per copy; this rerun changed 0 per copy. The key mappings are product `SER183:OG` ← R `SMT183:O1` and product `SER183:HG` ← R water `HOH562:H2`.

No parameter values changed. The TPA charge vector remains absent, Ser183 values remain candidates, and neither JSON describes a production P-state force field or OpenMM System.

Reproduce with `python reconcile_p3_product_parameter_coverage.py` in the prepared MHETase environment.
