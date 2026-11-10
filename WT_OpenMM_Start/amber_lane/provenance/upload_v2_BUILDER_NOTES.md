# Changes required before `scripts/build_p3_mhetase_evb.py` can consume the Amber-lane Systems

STATUS: NOT APPLIED, NOT TESTED. EVBOpenMM was unreachable from the build sandbox (git requested credentials), so its API and its
nonbonded handling could not be inspected. Each item states what is known from the project script and what is unverified.

| # | project script line(s) | current behaviour | required for Amber lane | certainty |
|---|---|---|---|---|
| 1 | 25 `EXPECTED_FULL_PARTICLE_COUNT = 84699` | rejects 84,679-particle Systems | set to 84679 (10 Na+ replace 10 waters); same value in `coordinate_trajectory_output.expected_atom_count` (already updated in `configs/amber_mapping_fep.json`) | certain |
| 2 | 161-164 `expected_force_field_route` | accepts only the FFLD-derived OPLS-AA string | accept the Amber-lane string written in the parameter record (`force_field_route`) | certain |
| 3 | 279-280 | requires `'opls'` in `provenance.parameterization_route` | replace with an Amber/GAFF2 check | certain |
| 4 | 333-336, 386 `flatten_opls_lj_to_nonbonded(system)` | rewrites LJ for OPLS geometric combining | **must not run** on these Systems: their LJ is per-particle sigma/epsilon with Lorentz-Berthelot mixing | certain that the OPLS flattener is wrong for Amber; behaviour of the function itself UNVERIFIED |
| 5 | 388-389 `force_field='opls-aam', lj_combining='geometric'` | declares OPLS geometric mixing | declare Lorentz-Berthelot (arithmetic sigma, geometric epsilon). The accepted keyword spelling in `P3MHETaseEVBSystem` is UNVERIFIED | keyword unknown |
| 6 | 410 `force_field_backend` text | OPLS-AA/M wording | Amber wording | cosmetic |

## Acceptance test for item 5 (to run once EVBOpenMM is available)
Build the scaffold with the R-state weight = 1 and no coupling, evaluate the potential energy at the minimised R coordinates, and compare with the plain
`mhetase_AMBER_R_ions_flexwater_system.xml` evaluated at the same coordinates (same for P with weight 0). Any disagreement larger than ~1 kJ/mol
indicates that mixing, exclusions or the reactive-pair partition changed the endpoint Hamiltonian, and the scaffold must not be used.

## Already satisfied on the Systems side (verified here)
* Under the explicit map the two states differ by exactly four bonds: R-only C1-O1 and water O-H2; P-only Ser O1-H2 and C1-O(water). (`scripts/amber_lane/bond_difference_check.py`)
  The rigid-water H1-H2 constraint of the reactive water was replaced in R by a harmonic H-O-H angle so that it is not an extra bond difference.
* Mapped particle masses are identical in R and P (1e-6 Da).
* Net charge 0 in both states; the same 10 Na+ at the same sites; map updated to 84,679 pairs.
