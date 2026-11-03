# P3 shared-solvent coordinate audit

- Status: PASS for atom-reference/element map, common solvent coordinates, and identical periodic box; coordinates only.
- R/P atoms and map rows: 84699 / 84699 / 84699.
- Added waters: 25536 (TIP3P geometry), 76608 atoms.
- Maximum R/P water-coordinate difference: 0 nm.
- Cubic box vectors (nm): [[9.613, 0.0, 0.0], [0.0, 9.613, 0.0], [0.0, 0.0, 9.613]].
- Water oxygen VDW-radius overlap count (R/P): 0 / 0.

These PDB files are shared-solvent coordinate candidates, not parameterized OpenMM Systems. The solvent is split over chains W/X/Y so PDB residue-number fields remain valid. Ions and the final water model/solute-water interaction parameters remain to be added from the selected, reconciled force-field route. P3 labels His486 HIS but contains HD1 and not HE2, corresponding to the neutral delta-protonated HID tautomer reported in the paper; the coordinate round-trip preserves this inventory, while force-field template compatibility still needs audit. No energy, Context, minimization, MD, or FEP was run.
