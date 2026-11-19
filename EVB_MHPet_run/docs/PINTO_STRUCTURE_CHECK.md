# Our R and I against Pinto et al. 2021 (ACS Catal. 11, 10416)

Pinto built from PDB 6QGA (residues 1-25, 40, 41 modelled with Modeller; PROPKA pH 7). Ours derive from 6QZ4 plus the lab path snapshot. The paper and SI give **averaged distances and pictures, not coordinates**, so they can be used to check our structures but not to replace them. Our residue numbers are Pinto's minus 42. Values are from the bounded-relaxation structures (`structures/*/relaxed_bounded.pdb.gz`), not equilibrated ensembles. Arrow-to-distance assignment in Pinto's Fig. 8 panels was read from the figure.

## Reactant (AEI), Fig. 8 left panel
| Distance (Å) | Ours (R) | Pinto AEI (mean ± SD) |
|---|---|---|
| acyl C to water O | 3.31 | 3.25 ± 0.18 |
| water H to His NE2 | 2.05 | 1.96 ± 0.17 |
| His HD1 to Asp O | 2.01 | 1.82 ± 0.20 |
| Glu184 N-H to carbonyl O | 2.22 | 2.48 ± 0.37 |
| Gly90 N-H to carbonyl O | 1.89 | 2.33 ± 0.23 |

All within about 2 SD; our Gly hydrogen bond is the tightest (about 0.4 Å shorter).

## Intermediate (TI2), Fig. 8 middle panel (umbrella sampling) and SI Fig. S26 (ONIOM)
| Quantity | Ours (I, relaxed) | Pinto US | Pinto ONIOM |
|---|---|---|---|
| new C-O (water-derived) | 1.40 Å | 1.47 ± 0.04 | 1.47 |
| C-O(Ser183) | 1.44 Å | 1.54 ± 0.07 | 1.48 |
| C-O(oxyanion) | 1.35 Å | 1.31 ± 0.03 | 1.33 |
| O-C-O angles | 108 / 101 / 121° | 113 / 106 / 112° | 110 / 103 / 112° |
| Gly90 H...O | 1.86 Å | 2.11 ± 0.22 | |
| Glu184 H...O | 1.85 Å | 1.77 ± 0.14 | |
| His ND1...H-Asp | 1.73 Å | 1.89 ± 0.18 | |

The classical single C-O bonds are 0.04-0.10 Å shorter than Pinto's and the oxyanion bond 0.04 Å longer; the O(Ser)-C-O(oxyanion) angle is about 9° wider (angle labels are uncertain from the figure). The shortfall is consistent with earlier comparisons against the lab DFT fragment. The raw path snapshot (`I/start.pdb.gz`) is farther from TI2 (C-O 1.87 and 1.75 Å) and is the reason the relaxation step exists. A QM/MM re-optimisation of I would close this gap.

TS3 (ONIOM): d(N-epsilon-H) 1.19, d(O-H) 1.34, d(C-O water) 2.21 Å. No TS structure is needed to start sampling.
