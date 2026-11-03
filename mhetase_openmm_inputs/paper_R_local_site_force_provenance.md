# R-state local-site force provenance inventory

**Scope:** exact serialized deposited R-state force records touching the 28 mapped atoms that change chemical identity in P. Source inventory only; no values are assigned to P. No OpenMM Context, energy, minimization, dynamics or EVB calculation was run.

Terms touching the site: bonds 30, angles 47, torsions 107, cmap 2, nonbonded_exceptions 146.

The JSON retains exact R parameter values and maps each particle index to its R PDB reference. This inventory is not a set of P parameters.

## P-state assembly consequences

- Rebuild product TPA bonded terms and the regenerated Ser183 sidechain terms from reviewed, compatible parameters.
- Rebuild every bond, angle, torsion and improper crossing the Ser183/Cys182/Glu184 boundary; reconcile the backbone CMAP entry.
- Rebuild local 1–2, 1–3 and 1–4 nonbonded exceptions for the changed graph.
- Preserve the exact deposited R records for unchanged atoms outside the patch, after explicit review of the EVB reactive-pair exclusions and state coupling.
- Generate the complete P System only after TPA RESP/GAFF2 and Ser boundary/CMAP terms are approved.
