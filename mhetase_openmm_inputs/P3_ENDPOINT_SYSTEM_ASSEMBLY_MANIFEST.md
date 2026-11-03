# P3 endpoint System assembly contract

**Current status:** `ASSEMBLY_SPECIFIED__R_AND_P_PRODUCTION_SYSTEMS_NOT_AVAILABLE`. This is a verified specification, not a completed System.

## Coordinate inputs
- R: `D:\MHETase\P3_outputs\solvation_candidate\mhetase_P3_R_solvated_coordinates_candidate.pdb`
- P: `D:\MHETase\P3_outputs\solvation_candidate\mhetase_P3_P_solvated_coordinates_candidate.pdb`
- Mapping: `D:\MHETase\P3_outputs\solvation_candidate\mhetase_P3_R_to_P_solvated_coordinate_map.json.gz`
- Each coordinate set has 84,699 atoms. Static audit confirms a complete one-to-one mapping and shared solvent coordinates. They contain 25,536 added TIP3P water molecules but no production water/solute forces or ions.

## Required state systems

- R production System: `D:\MHETase\mhetase_P3_R_system.xml` — MISSING.
- P production System: `D:\MHETase\mhetase_P3_P_system.xml` — MISSING.
- The 8,091-atom dry R audit System is mixed-source and not production-ready. The 84,699-atom shared-solvent R XML is explicitly audit-only.

## Builder integration

`build_p3_system_from_ffld.py` now has an explicit optional `--periodic-cutoff-nm` input. Without it, the converter remains a `NoCutoff` dry audit serializer. With it, electrostatics and geometric Lennard-Jones forces are PME and `CutoffPeriodic`; the value is checked against half the shortest dry-PDB box vector. The shared-water extension now checks that both methods are periodic, their cutoffs agree, and both fit the smaller 9.613 nm solvent box (at most 4.8065 nm). No cutoff is guessed; the selected value still requires protocol review.

This makes the dry-converter output structurally compatible with the existing shared-TIP3P extension utility, but does not create production Systems: the five disulfide/CYX corrections, P product TPA charges and terms, ion model, force-field compatibility, and P System assembly remain unresolved. The supplied MAE supports the FFLD ligand and peptide-boundary edges; the remaining disulfide terms/charges are still unresolved. The water extension currently adds no ions and is itself only a static candidate builder.

## Hard gates before EVB construction

1. exact R/P source and version declared and reconciled
2. same particle counts and mapped masses, atoms, and element identities
3. complete endpoint charges consistent with protonation and ions
4. all bonded terms, CMAP, constraints, exclusions, 1-4 terms and cross interactions inventoried
5. product Ser boundary terms and TPA charges/types/terms reviewed
6. nonbonded and box/periodicity settings identical or justified
7. reactive pairs detected exactly as four; H1-H2 water geometry remains auxiliary
8. serialize and deserialize each System XML; static force inventory and topology audit pass
9. QM/MM reaction-path references support one concerted R-to-P barrier, His528 relay and C1-O2 valence response
10. reactive Morse/soft-pair and alpha/H12 parameters fit and sensitivity reviewed

## Current parameter condition

- FFLD 4.1.0/OPLSAA is the P3 R source label. Its 8,199-edge graph matches the supplied `initial.mae`, but the five disulfide edges inferred from the OpenMM-parsed PDB are absent from both sources; their CYX/disulfide terms and charge accounting remain unresolved.
- No product TPA parameter set exists; the 40-atom small FFLD fragment is not either endpoint, and the P3 TPA/Ser coverage ledger has zero approved P parameters.
- EVBOpenMM OPLS-AA/M cannot be treated as numerically identical to the P3 FFLD output based on the available Ser comparison.
- Do not combine the paper Amber R System with a P3 OPLS product System.

The machine-readable version records exact atom mappings, counts, pair definitions, paths and current existence flags. It does not assign force-field values.

