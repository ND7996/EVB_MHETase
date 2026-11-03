# P3 unhydrated reactant System candidate

This folder contains an **audit-only** 8,091-particle R-state OpenMM System assembled from Schrödinger FFLD 4.1.0/OPLSAA terms plus a separate Yale OPLS-AA/M CYS2/disulfide patch, using EVBOpenMM's FFLD parser. Equivalence of those parameter sources has not been established, so this is not a source-consistent OPLS-AA/M system. The catalytic water is included; bulk solvent is absent.

## Contents

- `build_mhetase_P3_unhydrated_R_audit.py`: static OpenMM System serializer.
- `mhetase_P3_unhydrated_R_audit_system.xml`: serialized candidate System.
- `audit_p3_unhydrated_R_candidate.py` and `p3_unhydrated_R_candidate_audit.json`: internal graph, charge, LJ-exception, and EVBOpenMM flattening audit.
- `opls_aam_source/oplsaam.ff/`: parameter-source excerpt used for the disulfide patch: CYS2 residue data, bonded data, and source documentation.

## Static audit result

The candidate contains 8,204 bonds (8,199 FFLD bonds plus five disulfides), 14,741 harmonic angles, 25,620 periodic torsions, and 44,076 nonbonded exceptions. The corrected total charge is −10.0028 e (the source FFLD sum is −20.0028 e; five disulfides are converted from thiolate-like assignments to CYS2-like assignments, a +10 e shift). The 21,131 OPLS 1–4 pairs are held in `NonbondedForce` exceptions. The audit confirms the atom/mass order and that EVBOpenMM's `flatten_opls_lj_to_nonbonded` preserves per-particle LJ values and all exception parameters.

This is only an internal consistency result. It is **not a validated EVB reactant diabat** because the P3 coordinates have no bulk solvent and the force construction combines the FFLD assignment with a separate CYS2/disulfide source. CYS2 internal torsions and backbone N–H nonbonded values have not been reconciled against the EVBOpenMM CYX template/FFLD source version. The +10 e net charge shift also needs confirmation against the intended full-system protonation and formal charge. Do not use this System for EVB sampling or label it a final R state.

## Reproduce the static build and audit

In PowerShell:

```powershell
$env:EVBOPENMM_SRC = 'D:\EVBOpenMM\src'
$env:PYTHONPATH = "$env:EVBOPENMM_SRC;$env:PYTHONPATH"
$python = 'C:\Users\Nayanika\miniconda3\envs\quimica-echem\python.exe'
& $python 'D:\MHETase\mhetase_openmm_inputs\p3_unhydrated_R_candidate\build_mhetase_P3_unhydrated_R_audit.py'
& $python 'D:\MHETase\mhetase_openmm_inputs\p3_unhydrated_R_candidate\audit_p3_unhydrated_R_candidate.py'
```

These commands serialize and statically inspect an OpenMM `System`; they do not create an OpenMM `Context`, evaluate an energy, minimize, or run dynamics.
