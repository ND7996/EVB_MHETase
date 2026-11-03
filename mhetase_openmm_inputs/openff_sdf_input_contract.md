# EVBOpenMM OpenFF SDF input contract for product TPA

## Source-code interface checked

The local `D:\EVBOpenMM\src\evbopenmm\parameterizer\openff.py` accepts a `ligand_sdf_files` mapping keyed by residue name. A value can be a path, a single entry, or a per-state mapping. A per-state entry has this shape:

```json
{
  "TPA": {
    "P": {
      "path": "mhetase_openmm_inputs/tpa_product_O3_negative_3D.sdf",
      "index": 0,
      "charge_method": "preset",
      "charges": ["17 numeric partial charges in atom order"]
    }
  }
}
```

`charges` must be numeric and have the same length/order as the molecule loaded from SDF. The implementation converts every entry with `float(...)`; a list containing `null` will raise an error. For `charge_method: "preset"`, it uses the supplied array or partial charges already embedded in the SDF. If neither exists, it raises an error. It separately checks that (a) the SDF graph's **formal charge** matches `ligand_charges["TPA"]`, and (b) the **partial-charge sum** matches that expected total to 0.001 e.

## What the current SDFs provide

- The original O3-negative and O4-negative SDFs encode opposite localized C8 carboxylate bond/charge forms. RDKit 2026.03.2 strict parsing and sanitization pass for both; each has 17 atoms, 17 bonds, and formal charge −1, and both yield the same canonical SMILES.
- Preferred `_3D.sdf` derivatives carry a correct 3D header. Round-trip checks preserve atom order, the `ATOM_INDEX_TO_NAME` data field, graph, charge, canonical SMILES, and coordinates.
- Neither derivative embeds RESP/CHELPG/OpenFF partial charges. The existing `charges: null` field is a placeholder and is not runnable.
- OpenFF toolkit is not installed in the current `quimica-echem` environment, so OpenFF loading and parameterization have not been checked. No force-field parameters were generated.

## Force-field scope and limitations

The OpenFF path parameterizes the molecule using the configured SMIRNOFF force field and the selected charge assignment. Supplying RESP partial charges does **not** supply GAFF atom types, GAFF bonded terms, or GAFF Lennard-Jones parameters. If the project selects the paper-like Amber/GAFF/RESP route, use a compatible external parameterization path and import audited prebuilt R/P Systems through the custom EVB builder. If it selects OpenFF, document that method difference and validate compatibility with the protein, solvent, 1-4 scaling, and EVB reactive treatment.

The existing full stock `prepare` workflow is not thereby made suitable for MHETase: it still does not import the externally audited R System or establish the required custom reactive-force/QM partition contract. This note documents an API input shape, not a stock-manifest recipe or a validated product System.

## Required before an OpenFF parameterization attempt

1. Decide whether the modeling target remains the paper-like GAFF/RESP route or uses OpenFF as a documented force-field deviation.
2. OpenFF toolkit import and SDF loading are still required in an environment where OpenFF is installed; RDKit has verified graph sanitization, explicit hydrogens, formal charge −1, atom order and 3D coordinates.
3. Generate/obtain a defensible product charge set (or explicitly choose and later validate a supported charge method); record method, geometry, atom order and charge sum.
4. Compare both localized resonance forms. Ensure O3/O4 are treated equivalently in the resulting product charge model unless an independently justified asymmetry is intended.
5. Parameterize Ser183 product chemistry separately with compatible protein parameters; TPA ligand input alone does not produce a complete P-state System.
6. Construct and statically audit the complete P System, including bonded terms, exceptions, exclusions, masses, atom order and total charge, before EVB construction.

RDKit was used for the documented SDF sanitization/round-trip check. OpenFF parsing/parameterization and all simulations remain unrun.
