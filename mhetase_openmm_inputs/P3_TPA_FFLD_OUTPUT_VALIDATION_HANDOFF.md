# Future P3 TPA FFLD output check

`EVBOpenMM` can parse an existing FFLD log, but it does not generate one. If a compatible FFLD generator becomes available, first run it on the audited 17-atom mapped TPA SDF (not `smt2.pdb`), retain the complete raw output, then check it with:

```powershell
. 'D:\MHETase\parameterization_toolchain\use_mhetase_evb_tools.ps1'
python 'D:\MHETase\mhetase_openmm_inputs\audit_future_p3_tpa_ffld_output.py' `
  --ffld-log 'D:\MHETase\mhetase_openmm_inputs\TPA_parameterization_P3_geometry\TPA_product.ffld.log'
```

The checker first confirms the mapped SDF's `ATOM_INDEX_TO_NAME` property agrees with the audited CSV. It then uses EVBOpenMM's documented FFLD/SDF row-order convention to map bonded-record atom labels back to stable P3 names, while checking that every FFLD atom name is unique and every bonded-record reference resolves. Term inventories are compared as multisets, so duplicate records cannot mask missing terms. It compares elements and the exact 17-bond / 25-angle / 34-proper graph inventory, verifies charge closure to −1 e, and reports whether O3/O4 receive identical OPLS parameters. A local pass is only a TPA fragment audit; full R/P topology, disulfide, Ser boundary, water/ion, force-field compatibility and EVB checks remain mandatory. It never assigns parameters, creates an OpenMM System, evaluates energies or runs QM/sampling.

If and only if the audit status is `PASS_STATIC_TPA_FFLD_AUDIT__NOT_PRODUCT_SYSTEM_APPROVAL`, package its exact hashed inputs into a mapped candidate bundle:

```powershell
python 'D:\MHETase\mhetase_openmm_inputs\build_p3_tpa_parameter_bundle_from_ffld.py' `
  --audit 'D:\MHETase\mhetase_openmm_inputs\future_product_TPA_FFLD_audit.json'
```

The extractor rechecks the source hashes, preserves FFLD-native bonded units, maps all atoms and bonded terms to the P3 TPA references, and records candidate 1–2/1–3 exclusions and OPLS-scaled 1–4 pairs using the same source convention as the P3 FFLD converter. It writes a JSON/Markdown candidate bundle and refuses stale or non-passing audits. The exception records remain candidates pending complete P-graph and source review. This is input packaging only: it does not generate parameters, approve source compatibility, assemble a P System, or validate EVB.

**Current handoff:** no `ffld_server` executable is on PATH, and the legacy `SMT2param.ffld11` is not a valid product assignment. Do not create a placeholder log to make the checker pass. See `evbopenmm_ffld_pipeline_capability_audit.md` and `p3_smt2_endpoint_identity_audit.json`.
