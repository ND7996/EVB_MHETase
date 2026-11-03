# R local-site patch-boundary audit

Static inventory of serialized R force records touching the 28 mapped P-site atoms. “Crosses boundary” means at least one term atom lies outside the changed-site atom set. The R values are source provenance only, not P assignments. No context, energy, or dynamics was run.

| Force records | Touching site | Wholly within site | Crossing boundary |
|---|---:|---:|---:|
| bonds | 30 | 28 | 2 |
| angles | 47 | 39 | 8 |
| torsions (97 proper, 10 improper) | 107 | 63 | 44 |
| cmap | 2 | 0 | 2 |
| nonbonded_exceptions | 146 | 116 | 30 |

## Boundary atoms outside the 28-particle site

The following unchanged R atoms participate in force records that cross the local patch boundary:
- chain 1, residue 181, atom C
- chain 1, residue 182, atom C
- chain 1, residue 182, atom CA
- chain 1, residue 182, atom CB
- chain 1, residue 182, atom HA
- chain 1, residue 182, atom N
- chain 1, residue 182, atom O
- chain 1, residue 184, atom C
- chain 1, residue 184, atom CA
- chain 1, residue 184, atom CB
- chain 1, residue 184, atom H
- chain 1, residue 184, atom HA
- chain 1, residue 184, atom N
- chain 1, residue 185, atom N

## Assembly implications

- Preserve exact deposited R terms wholly outside the changed local site.
- Rebuild every crossing bonded/CMAP term for P using compatible source records; do not infer it from residue name alone.
- Regenerate local and crossing nonbonded exceptions after the product connectivity is established.
- The JSON contains the detailed particle references and original R force values for source traceability.

## Nonbonded exception paths

The 146 local R exceptions are 30 1–2, 47 1–3 and 69 1–4 pairs, with 2, 8 and 20 crossing the local boundary. They must be reconstructed from the product graph rather than copied as R values. See `paper_R_local_exception_path_classification.md/.json` and `classify_paper_R_local_exceptions.py`.
