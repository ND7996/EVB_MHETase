# Product candidate reactive-site coordinate check

**Scope:** distances calculated from the current R and product-candidate PDB coordinates by fixed-column PDB parsing. This is a geometry sanity check only. It does not evaluate an OpenMM energy, prove endpoint stability, validate force-field terms, or establish that the whole product structure is clash-free.

## Measured distances

| Pair (PDB serials) | Atom assignment | R (Å) | P candidate (Å) | Interpretation |
|---|---|---:|---:|---|
| 2597–2598 | C1–O2 | 1.219 | 1.217 | Carbonyl-like distance retained in the candidate; this does not describe the transient tetrahedral/oxyanion path valence. |
| 2597–2599 | C1–Ser O1/OG | 1.371 | 2.587 | Acyl ester bond in R; separated in P candidate. |
| 2597–68233 | C1–water O / product OH | 3.375 | 1.346 | Attacking-water approach in R; short product C1–OH distance in P candidate. |
| 68233–68234 | water O–H1 / product OH–HH | 0.957 | 0.975 | H1 remains attached to the water-derived oxygen, now assigned to TPA OH. |
| 68233–68235 | water O–H2 / product OH–Ser HG | 0.958 | 2.228 | R water O–H2 bond is broken in P; H2 is no longer bonded to the water-derived oxygen. |
| 2599–68235 | Ser O1/OG–H2/HG | 3.475 | 0.976 | H2 is assigned to regenerated Ser OG in the P candidate. |

Distances are rounded to 0.001 Å from the stored coordinate precision. The P candidate atom identities/residues are TPA Z:1 (`C1`, `O2`, `OH`, `HH`) and SER 1:183 (`OG`, `HG`); R identities are SMT 1:183 and HOH 1:C978. Serial numbers preserve the mapped nuclei across the candidate construction, but are not OpenMM particle indices.

## What this check supports

- The local P coordinates agree with the intended endpoint assignment: C1–OH and OG–HG are short; C1–OG and OH–HG are separated.
- The retained P C1–O2 distance is carbonyl-like. The candidate endpoint geometry does not itself represent the transient tetrahedral/oxyanion region described by the reaction mechanism.
- The product coordinate candidate is suitable for continued structural auditing and parameterization preparation, not yet for an EVB/OpenMM state.

## What remains unverified

- Product TPA and Ser charges, atom types, bonded terms, Lennard-Jones terms, exceptions/exclusions, and total system charge.
- Full-system steric contacts/relaxation and physical stability under a validated product-state force field.
- Whether the candidate QM-cluster optimization and fixed environment give a suitable product endpoint for the same method used to fit the EVB surface.
- The path-level His528 proton relay and changing C1–O2 valence. These endpoint distances do not validate either feature.

The matching full R/P topology audit remains in `mhetase_product_geometry_candidate_audit.json`; the missing product OpenMM System remains a hard stop for the mapped particle/parameter audit.

## Full-system product-candidate close-contact audit (2 November 2026)

A coordinate-only neighbor search was run over the 73,608-atom `mhetase_product_geometry_candidate.pdb`, focusing on all 28 TPA plus regenerated-Ser183 atoms. No OpenMM `System`/`Context` was loaded and no energy or simulation was evaluated.

- Screening thresholds: heavy-atom pairs <2.30 Å; H–heavy pairs <1.20 Å.
- Excluded PDB bonds plus the known peptide C(i)–N(i+1) covalent links and the expected peptide O(i)···N(i+1) 1–3 geometry contacts, which are present in the chain even when not represented as PDB `CONECT` bonds.
- Result: zero remaining flagged contacts at these conservative thresholds.
- The closest ordinary active-site/environment contacts include TPA O2···Gly90 H 1.684 Å, TPA O3···Arg369 HH21 1.761 Å, TPA O4···water H1 1.798 Å, and product OH···water O 2.305 Å. These are geometry observations consistent with polar contacts; they do not validate their energetic strength or product-state stability.

Interpret this only as evidence that the current product coordinate candidate has no obvious severe nonbonded overlap under the stated coordinate thresholds. It does not replace force-field parameterization, an energy/force audit, minimization, or equilibration. Reproducible code and machine-readable output: `audit_product_geometry_contacts.py` and `product_candidate_contact_audit.json`.
