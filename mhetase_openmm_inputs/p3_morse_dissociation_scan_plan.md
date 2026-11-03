# P3 MHETase Morse dissociation-scan input plan

**Status:** atom-mapped scan plan only; not a runnable QM input deck. No QM job or Morse fit was run.

## Four required scans

| Scan ID | Bonded endpoint | Atoms | Scan direction |
|---|---|---|---|
| MORSE_C1_O1_BREAK | R | R:1/183/C1–R:1/183/O1 | dissociation curve along C1-O1 in R bonded state |
| MORSE_WATER_O_H2_BREAK | R | R:1/562/O–R:1/562/H2 | dissociation curve along water O-H2 in R bonded state |
| MORSE_C1_WATER_O_FORM | P | R:1/183/C1–R:1/562/O | dissociation curve of product C1-OH in P bonded state |
| MORSE_SER_O_H2_FORM | P | R:1/183/O1–R:1/562/H2 | dissociation curve of product Ser OG-HG in P bonded state |

Each scan must return a distance-energy series and a fit of `V(r)=De*(1-exp(-alpha*(r-r0)))^2`. EVBOpenMM needs `r0_nm`, `de_kj_mol`, and `alpha_per_nm` for every pair; the global 18.22 kcal/mol barrier does not determine these values.

## Source method and preparation choices

The local EVBOpenMM tutorial demonstrates this procedure only for the unrelated CH3Cl C–Cl bond using ORCA B3LYP/def2-TZVP. Its fit and scan settings are not transferable. The MHETase papers use DFTB3/3OB QM/MM; the deposited Pedro input has 38 explicit atoms despite the article reporting 39, and QM/MM link atoms are a separate boundary convention. Resolve the QM region, link atoms, embedding, and scan protocol before writing runnable decks.

For each pair, record whether the curve is rigid, relaxed, or constrained-relaxed; retain the per-point geometry, target-bond distance, relative energy, convergence, method, region, caps, charge/multiplicity, and fit uncertainty. Independent pair scans do not by themselves establish a concerted reaction path.

## Current local data search

No Q6 `.fep` file or P3 Morse scan energy file was found in the project or EVBOpenMM checkout. The available C–Cl scans are examples only.

Machine-readable pair map and input requirements: `p3_morse_dissociation_scan_plan.template.json`.
