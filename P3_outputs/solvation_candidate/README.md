# P3 shared-solvent coordinate candidate

These files are a **coordinate-only preparation artifact**, not production OpenMM Systems and not simulation-ready inputs.

## Files

- `mhetase_P3_R_solvated_coordinates_candidate.pdb` — R endpoint plus common solvent coordinates.
- `mhetase_P3_P_solvated_coordinates_candidate.pdb` — P candidate with the identical solvent block and box.
- `mhetase_P3_R_to_P_solvated_coordinate_map.json.gz` — 84,699 atom-reference pairs, including water atoms.
- `mhetase_P3_R_shared_solvent_AUDIT_ONLY_system.xml` — R audit-only System with EVBOpenMM-bundled OPLS-AA/M TIP3P terms appended; do not use for EVB sampling or production relaxation.
- `mhetase_P3_R_shared_solvent_AUDIT_ONLY_report.json` — provenance and serialized-System read-back checks.
- `solvation_coordinate_candidate_manifest.json` — preparation provenance/limitations.
- `solvation_coordinate_audit.json` / `.md` — PDB read-back audit.

OpenMM placed 25,536 TIP3P-geometry waters once using a temporary ForceField built from the P3 R FFLD nonbonded values as clash radii, then appended those same coordinates to both endpoints. The 9.613 nm cubic box and all solvent atom references match; the coordinate audit finds zero oxygen overlaps under the same radius criterion in either state. An audit-only static R System was then extended with the TIP3P parameters in `D:\EVBOpenMM\src\evbopenmm\data\opls_aam\tip3p.xml`. The XML read-back verifies 84,699 particles, mapped dry R identity/order, water charges/LJ/bonds/angles/intramolecular exceptions, and exact box match. The complete System has 59,276 bond terms and 40,277 angle terms; the water contribution is 51,072 bonds and 25,536 angles. These are distinct counts. It remains ineligible for production: the input dry R System mixes FFLD and separate CYX terms, carries −10.0028 e net charge, has no ions, and the bundled TIP3P/solute cross terms have not been reconciled to the exact FFLD source. No Context or energy was created.

## Regenerate

From PowerShell with the configured Python environment:

```powershell
$env:EVBOPENMM_SRC = 'D:\EVBOpenMM\src'
& 'C:\Users\Nayanika\miniconda3\envs\quimica-echem\python.exe' 'D:\MHETase\mhetase_openmm_inputs\prepare_p3_shared_solvent_coordinates.py'
& 'C:\Users\Nayanika\miniconda3\envs\quimica-echem\python.exe' 'D:\MHETase\mhetase_openmm_inputs\audit_p3_shared_solvent_coordinates.py'
& 'C:\Users\Nayanika\miniconda3\envs\quimica-echem\python.exe' 'D:\MHETase\mhetase_openmm_inputs\extend_p3_dry_system_with_shared_tip3p.py' --dry-system 'D:\MHETase\mhetase_openmm_inputs\p3_unhydrated_R_candidate\mhetase_P3_unhydrated_R_audit_system.xml' --dry-pdb 'D:\MHETase\mhetase_P3_reactant_endpoint.pdb' --solvated-pdb 'D:\MHETase\P3_outputs\solvation_candidate\mhetase_P3_R_solvated_coordinates_candidate.pdb' --output-system 'D:\MHETase\P3_outputs\solvation_candidate\mhetase_P3_R_shared_solvent_AUDIT_ONLY_system.xml' --report 'D:\MHETase\P3_outputs\solvation_candidate\mhetase_P3_R_shared_solvent_AUDIT_ONLY_report.json'
```

No ions or production water/solute-water parameters are included. Build the same validated water/ion model into both endpoint Systems, preserve all custom solute bonded terms, then audit the 84,699-particle Systems before relaxation or EVB construction. Do not run the relaxation/FEP templates against these coordinates until matching production System XMLs exist.
