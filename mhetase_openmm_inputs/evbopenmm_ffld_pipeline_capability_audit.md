# EVBOpenMM FFLD pipeline capability audit

**Status:** `PARSER_AVAILABLE_GENERATOR_NOT_PROVIDED__PRODUCT_FFLD_INPUT_INVALID`

## What the checked-out code does

`evbopenmm.parameterizer.opls.parse_ffld()` reads an already-assigned FFLD text file. `apply_opls_ligand()` applies an existing parsed record to an OpenMM System. The parameterizer package contains no external-process call to launch `ffld_server`; the generator itself is a separate Schrodinger/Academic Maestro step.

The existing R file parses as 8,091 atoms, 8,199 bonds, 14,731 angles, 21,536 proper torsions and 1,771 impropers. The legacy product file parses: **False**. ValueError: D:\MHETase\P3_MHETase\SMT2param.ffld11: no 'OPLSAA FORCE FIELD TYPE ASSIGNED' block found

That product file is structurally not the mapped product (25 atoms versus 28, with missing TPA OH/HH and Ser HG); the relevant structural evidence is `p3_smt2_endpoint_identity_audit.json`. Thus EVBOpenMM can ingest valid FFLD output, but the current project does not contain a valid P assignment and its parser cannot create one.

## Next parameter-generation gate

Generate an FFLD assignment from the correct mapped 28-atom product/chemistry input with a compatible FFLD installation, then audit it against `p3_reactant_endpoint.pdb`, the explicit product atom map, the acid/carboxylate microstate and charge closure. If that generator is unavailable, select a different parameter source and rebuild/reconcile both R and P under that declared route; do not mix a new TPA source into the present P3 FFLD system without compatibility review.

No parameter generation, OpenMM System construction, energy calculation, QM or simulation was run. Machine-readable evidence is in `evbopenmm_ffld_pipeline_capability_audit.json`.
