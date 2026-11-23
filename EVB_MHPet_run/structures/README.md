# Prepared structures (R, I, P) for both deacylation steps

| Step | Reactant state (RS) | Product state (PS) | Scaffold |
|---|---|---|---|
| 1 (Pinto TS3, rate-limiting, 19.35 kcal/mol) | `R/` acyl-enzyme AEI | `I/` tetrahedral intermediate TI2 | `leg1_R_I_scaffold.xml` |
| 2 (Pinto TS4, ~1.86 kcal/mol) | `I/` TI2 | `P/` TPA product (Ser183 regenerated) | `leg2_I_P_scaffold.xml` |

Each state has 84,829 particles (protein, ligand, shared TIP3P solvent, ten Na+), net charge 0 to rounding, and bijective index maps (`maps/`).
Files per state: `start.cif.gz` / `start.pdb.gz` (as built), `relaxed_bounded.pdb.gz` (restrained minimisation + 0.05 ps, a software check, **not** an equilibration) and `system.xml.gz` (the state's OpenMM System).

Restore into the layout the scripts use (verifies SHA-256 first): `python scripts/restore_prepared_structures.py`. Rebuild from the lab inputs instead: `bash scripts/prepare_all.sh`.

## Provenance and limits (read before interpreting energies)
- **R** and **P**: lab Amber endpoint candidates derived from the 6QZ4 crystal structure plus the Pedro-group path snapshot (`classical/inputs/`). Not QM/MM optimised here.
- **I (TI2)**: constructed here from the path snapshot with the Pinto-matched microstate **HIE486 + ASH450** (SI Table S3). It is a classical, provisional structure, not a QM-optimised TI2, and no TS3/TS4 structure is included (not needed to start sampling).
- No coordinates for Pinto's QM/MM structures are published in the paper or SI (distances and figures only). To obtain them, see `docs/calibration_evidence/author_data_request_draft.md`.
- Calcium is excluded by scope.
- Checksums: `MANIFEST.json`. Geometry check against Pinto's reported distances: `docs/PINTO_STRUCTURE_CHECK.md`.
