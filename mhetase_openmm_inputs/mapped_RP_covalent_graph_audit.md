# Mapped R/P covalent-graph audit

OpenMM PDB topology comparison using the full 73,608-atom R/P atom map. This compares covalent graph edges only; PDB parsing does not establish bond order or force constants.

- R/P atoms: 73,608 each; mapped atom pairs: 73,608.
- Parsed graph bonds: R 51,876; P 51,876.
- After mapping P edges to R particle identity: 51,876; changed edges: 2 broken and 2 formed.

## R-only edges (broken)

| R atom references | In local 28-atom patch |
|---|---|
| 1:183:C1–1:183:O1 | True |
| 1:20616:O–1:20616:H2 | True |

## P-only edges mapped to R identity (formed)

| Mapped R atom references | In local 28-atom patch |
|---|---|
| 1:183:C1–1:20616:O | True |
| 1:183:O1–1:20616:H2 | True |

## Interpretation

These four graph changes reproduce the expected net deacylation endpoint connectivity: break C1–Ser O1 and water O–H2; form C1–water O and Ser O1–H2. The mapping preserves the nuclei when atom/residue names change between endpoints. The water H1–H2 distance in the R OpenMM System is an auxiliary TIP3P geometry harmonic, not a covalent PDB edge and not a chemical reactive pair. The EVB adapter must retain it as a state-specific auxiliary term and exclude it from the four-pair chemical Morse set.

No OpenMM Context, energy, minimization, trajectory, FEP or EVB calculation was performed.
