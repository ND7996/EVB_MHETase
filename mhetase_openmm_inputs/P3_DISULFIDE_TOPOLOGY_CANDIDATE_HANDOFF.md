# P3 disulfide topology candidate handoff

## Prepared artifact

`initial_mae_p3_disulfide_topology_candidate.mae` is a separate, connectivity-only copy derived from `P3_MHETase/initial.mae`. The supplied source file was not changed.

The preparation removed one redundant reverse-direction record for each of two peptide bonds (`CYX182:C–SMT183:N` and `SMT183:C–GLU184:N`) and added the five SG–SG links already present in the active R endpoint coordinates:

- CYS9–CYS50
- CYS182–CYS487
- CYS261–CYS278
- CYS298–CYS306
- CYS535–CYS557

The candidate has 8,204 unique bonds. Its atom rows, names, serials, and coordinates are identical to the source MAE. The static audit verifies that its covalent graph matches `mhetase_P3_reactant_endpoint.pdb` exactly. The report and reproducible preparation script are `initial_mae_p3_disulfide_topology_candidate_audit.json` and `prepare_p3_mae_disulfide_topology_candidate.py`.

## Important limit

This file is **not a parameterized or production-ready structure**. The transformation adds connectivity records only. It does not assign or validate linked-cysteine charges, atom types, bond/angle/torsion values, exclusions, 1–4 interactions, system charge, counterions, or product-state terms. In particular, do not infer that the existing FFLD thiolate assignments become valid simply because S–S edges were added. Do not submit this candidate to a force-field generator until a compatible linked-CYS parameter source and its complete conventions have been reviewed.

## Next actions

1. Select one consistent P3-compatible parameter source for the ten cysteine residues and five disulfides; reconcile all local bonded and nonbonded terms, exclusions/1–4 pairs, total charge, and ions.
2. Review the two duplicated source MAE bond records and this candidate with the chosen parameterization workflow before generating any parameters.
3. Parameterize the TPA/Ser183 product fragment and peptide boundaries from a source compatible with the same P3 force-field route.
4. Assemble and statically compare matched R/P Systems, then review path evidence for the proton relay and C1–O2 valence response before fitting EVB terms.

No force-field generation, QC/RESP, OpenMM Context, energy evaluation, minimization, MD, FEP, or EVB sampling was run to create or audit this candidate.
