# P3 reactant/intermediate/product reactive-geometry audit

**Status:** static coordinate comparison only; no energy or force-field validation.

## Mapped reactive distances

Distances are Å. The proton is mapped R water H2 → I His486 HE2 → P Ser183 HG.

| Pair | R | I | P |
|---|---:|---:|---:|
| C1 to leaving O1 | 1.3647 | 1.7492 | 2.5861 |
| C1 to persistent carbonyl O2 | 1.2249 | 1.2251 | 1.2166 |
| C1 to attacking water O | 3.3066 | 1.8740 | 1.3458 |
| water O to retained H1 | 0.9750 | 0.9581 | 0.9748 |
| water O to relay H2 | 0.9504 | 1.9423 | 2.2284 |
| His NE2 to relay H2 | 2.0475 | 1.0104 | 2.4149 |
| leaving O1 to relay H2 | 3.4017 | 2.0380 | 0.9761 |

## What the I geometry supports

- His486 NE2–H2 is 1.010 Å in I; water O–H1 remains 0.958 Å.
- C1–attacking O and C1–leaving O1 are 1.874 Å and 1.749 Å, respectively: both lie between the endpoint distances.
- C1–O2 is 1.225 Å in I, remaining carbonyl-like in this coordinate file.
- The I PDB contains no CONECT records, so it does not encode a covalent graph. The mapped atom coordinates alone cannot identify bond order or formal charge.
- This is one structure, not an energy-optimized path point. Its atom map supports the proton relay identity but cannot establish whether the configuration is a stable intermediate, a transition-state-like snapshot, or an unevaluated geometry.

## EVB relevance

The endpoint EVB adapter represents R and P and the four net endpoint bond changes. The mapped I geometry is an additional checkpoint for the transient His proton and the C1–O2 valence response. A two-state fit must be evaluated against these path observables; matching an activation barrier alone would not validate the paper mechanism. If a stable intermediate basin is confirmed by appropriate path energetics, revisit the diabatic-state count rather than labeling the two-state path as mechanistically validated.

## Reproducibility and limits

Reproduce with `audit_p3_reaction_intermediate_geometry.py`. Input SHA-256 values are in `p3_R_I_P_reactive_geometry_audit.json`. Angles are included in the JSON. PDB coordinates contain no trusted bond-order/energy data; this audit does not run an OpenMM Context, QM calculation, minimization, dynamics, FEP, or EVB.
