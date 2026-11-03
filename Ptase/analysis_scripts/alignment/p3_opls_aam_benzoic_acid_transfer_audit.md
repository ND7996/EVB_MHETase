# OPLS-AA/M benzoic-acid source-transfer audit

**Status:** aromatic COOH bonded-term candidates found; product charges and force-field lineage remain unverified.

Source: `D:\MHETase\mhetase_openmm_inputs\opls_aam_source\oplsaam.ff` (OPLS-AA/M all-atom force field (2015 aminoacid dihedrals)). This is a static inspection of the local GROMACS force-field files; it does not generate parameters or run a calculation.

## What the source contains

The source labels `opls_470` as the carbonyl carbon in benzoic acid; its nonbonded class is `C`. Candidate atom types for the local TPA acid group are `opls_470` (C1), `opls_269` (O2), `opls_268` (OH), and `opls_270` (HH), based on the source labels and classes. The bonded files use these classes rather than numeric OPLS IDs and contain the main COOH bond, angle, and benzoic-acid proper-torsion patterns. This is a four-atom candidate only; it is not a full TPA parameterization.


| Type | Bonded class | Source label | Charge (e) | σ (nm) | ε (kJ/mol) |
|---|---|---|---:|---:|---:|
| `opls_267` | `C` | Co in CCOOH carboxylic acid | 0.520 | 0.37500 | 0.43932 |
| `opls_268` | `OH` | Oh in CCOOH R in RCOOH is | -0.530 | 0.30000 | 0.71128 |
| `opls_269` | `O_3` | Oc in CCOOH neutral; use #135-#140 | -0.440 | 0.29600 | 0.87864 |
| `opls_270` | `HO` | H  in CCOOH | 0.450 | 0.00000 | 0.00000 |
| `opls_470` | `C` | Co in benzoic acid | 0.635 | 0.37500 | 0.43932 |

## Matched bonded-term candidates

- `ring_C2__acid_C1` (`CA–C`): **found**
  - `ffbonded.itp`: `C     CA      1    0.14900   334720.0   ; wlj 8/97`
- `acid_C1__carbonyl_O2` (`C–O_3`): **found**
  - `ffbonded.itp`: `C     O_3     1    0.12290   476976.0   ; URAGUA,CYT,AA`
- `acid_C1__hydroxyl_OH` (`C–OH`): **found**
  - `ffbonded.itp`: `C     OH      1    0.13640   376560.0   ; TYR`
- `acid_OH__proton_HH` (`OH–HO`): **found**
  - `ffbonded.itp`: `HO    OH      1    0.09450   462750.4   ; SUG(OL) wlj mod 0.96-> 0.945`
- `ring_C3__ring_C2__acid_C1` (`CA–CA–C`): **found**
  - `ffbonded.itp`: `C      CA     CA      1   120.000    711.280   ; TYR(OL)`
- `ring_C2__acid_C1__carbonyl_O2` (`CA–C–O_3`): **found**
  - `ffbonded.itp`: `CA     C      O_3     1   120.400    669.440   ; wlj`
- `ring_C2__acid_C1__hydroxyl_OH` (`CA–C–OH`): **found**
  - `ffbonded.itp`: `CA     C      OH      1   120.000    585.760   ; TYR(OL)        GELIN`
- `carbonyl_O2__acid_C1__hydroxyl_OH` (`O_3–C–OH`): **found**
  - `ffbonded.itp`: `O_3    C      OH      1   121.000    669.440   ; RCOOH  wlj 2/15/95`
- `acid_C1__hydroxyl_OH__proton_HH` (`C–OH–HO`): **found**
  - `ffbonded.itp`: `C      OH     HO      1   113.000    292.880   ; TYR(PHENOL)     HARMONY MEOH`
- `ring_C4__ring_C3__ring_C2__acid_C1` (`CA–CA–CA–C`): **found**
  - `ffbonded.itp`: `X      CA     CA     X       3     30.33400   0.00000 -30.33400   0.00000   0.00000   0.00000 ; aromatic ring`
- `ring_C3__ring_C2__acid_C1__carbonyl_O2` (`CA–CA–C–O_3`): **found**
  - `ffbonded.itp`: `CA     CA     C      O_3     3      8.78640   0.00000  -8.78640   0.00000   0.00000   0.00000 ; aryl acid, amide, ester`
- `ring_C3__ring_C2__acid_C1__hydroxyl_OH` (`CA–CA–C–OH`): **found**
  - `ffbonded.itp`: `CA     CA     C      OH      3      8.78640   0.00000  -8.78640   0.00000   0.00000   0.00000 ; aryl acid, ester`
- `ring_C2__acid_C1__hydroxyl_OH__proton_HH` (`CA–C–OH–HO`): **found**
  - `ffbonded.itp`: `CA     C      OH     HO      3     29.28800  -8.36800 -20.92000   0.00000   0.00000   0.00000 ; benzoic acids & esters`

## Why this does not complete P3 TPA parameters

The nonbonded entry for `opls_470` maps to the GROMACS bonded class `C`; the bonded files use class names rather than numeric OPLS identifiers. They contain candidate `C–CA`, `C–O_3`, `C–OH`, and `OH–HO` bonds, the local acid angles, and benzoic-acid/aromatic-acid proper torsions. These source rows can support a preliminary aromatic COOH bonded-term bundle, subject to exact class mapping and endpoint convention checks.

The four candidate acid-atom partial charges sum to +0.115 e; ring atoms are part of the charge model, so this is not a neutral-fragment charge vector. The full TPA charge distribution, including equivalent treatment of the O3/O4 carboxylate and total charge −1 e, remains unresolved. The generic `X–CA–CA–X` aromatic-ring torsion covers the ring-to-carbonyl edge pattern in the static class lookup.

## Disposition

Retain the extracted COOH terms as a cross-source candidate bundle for product parameter recovery. Do not add them to the production P3 endpoint builder yet. First reconcile atom classes and units against P3 FFLD/EVBOpenMM, obtain a complete TPA charge set, and audit the product TPA plus Ser183 terms and matched production R/P Systems.

## Reproducibility

Run the audit script from the project checkout with Python 3. It reads only the local OPLS-AA/M text files and writes the adjacent JSON/Markdown report. SHA-256 hashes of each source file are recorded in the JSON.

Source evidence: `atomtypes.atp`, `ffnonbonded.itp`, `ffbonded.itp`, `ffbonded_new.itp`, `forcefield.doc`.
