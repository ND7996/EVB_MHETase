# R reactive-site exception audit

**Result:** the two reactive bonds present in R are represented as harmonic bonds and carry fully zeroed nonbonded exceptions. The two R→P forming pairs are not bonded and have no exceptions in R.

| Pair (PDB serials) | R bond | R NonbondedForce exception | Interpretation |
|---|---|---|---|
| C1–Ser225 O1 (2597–2599) | Present | `q=0`, `eps=0` | R 1–2 nonbonded interaction excluded; bond is harmonic in R and replaced by EVB reactive Morse treatment in the reactive force build. |
| water O–H2 (68233–68235) | Present | `q=0`, `eps=0` | R 1–2 nonbonded interaction excluded; bond is harmonic in R and replaced by EVB reactive Morse treatment. |
| C1–water O (2597–68233) | Absent | No exception | Correct R endpoint; this P bond must be added in P with appropriate P-state exclusions. |
| Ser O1–H2 (2599–68235) | Absent | No exception | Correct R endpoint; this P bond must be added in P with appropriate P-state exclusions. |

The serialized R System contains 73,713 harmonic-bond records and 109,584 NonbondedForce exceptions. The local pair audit matched XML particle indices using `PDB serial - 1`. It also confirms why the P System cannot be made by copying the R exclusion list unchanged: new endpoint bonds create new local 1–2 and 1–3 relationships, and the EVB scaffold needs state-dependent exclusion patches for those topology differences.

This is only the R-side check. It does not validate all R 1–3 pairs or any P exception/1–3 topology. Build the product System against the P topology, then run EVBOpenMM's static `validate_diabat_topology` and state-dependent exclusion checks before any dynamics Context. Reproduce the R pair check with `python mhetase_openmm_inputs/audit_r_reactive_exceptions.py` from the workspace root.
