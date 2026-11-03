# TPA SDF structural handoff audit

**Result:** both candidate SDF text files pass structural/mapping checks against `tpa_product_parameterization_input.json` and `mhetase_product_geometry_candidate.pdb`.

| Check | O3-negative SDF | O4-negative SDF |
|---|---|---|
| Atom / bond count | 17 / 17 | 17 / 17 |
| Atom names and order match JSON | Pass | Pass |
| Element identities match JSON/PDB | Pass | Pass |
| Coordinates match PDB to 0.0011 Å tolerance | Pass | Pass |
| Explicit SDF formal-charge sum | −1 (`M CHG` on O3) | −1 (`M CHG` on O4) |
| C8–O3 / C8–O4 localized bond orders | single / double | double / single |
| JSON-declared connectivity represented | Pass | Pass |

The two files are valid **structural alternatives for a localized resonance representation**; they are not a resonance average or a partial-charge model. On 2026-11-02, RDKit 2026.03.2 parsed and sanitized both files as single molecules with 17 atoms, 17 bonds, formal charge −1, and the same canonical SMILES. Each conformer was interpreted as 3D, but RDKit warned that the source header did not mark the nonzero-Z coordinates as 3D.

To remove that metadata ambiguity without changing the source candidates, RDKit-written `tpa_product_O3_negative_3D.sdf` and `tpa_product_O4_negative_3D.sdf` derivatives were created. Strict RDKit round-trip checks confirmed unchanged atom and bond order, formal charge, canonical SMILES, `ATOM_INDEX_TO_NAME` mapping, and coordinates (maximum coordinate difference 0.000000 Å at the source precision). Strict reparsing of both normalized files now passes with `is3D=True` and no 2D/3D warning. The original SDFs remain present as provenance.

No partial charges, optimized geometry, force-field parameters, or simulation were generated. The OpenFF toolkit is not installed in the currently available `quimica-echem` environment, so the normalized files have not been parsed by OpenFF or parameterized. Before force-field generation, compare equivalent O3/O4 treatments and use a symmetry-consistent charge model unless evidence supports a physical asymmetry.

The text-level audit is reproducible with `python mhetase_openmm_inputs/audit_tpa_sdf_inputs.py`; it checks local PDB, JSON and V2000 SDF records only. The additional RDKit round-trip was performed by `normalize_tpa_sdf_3d.py`; clean strict reparsing is recorded by `audit_normalized_tpa_rdkit.py` from the workspace root.