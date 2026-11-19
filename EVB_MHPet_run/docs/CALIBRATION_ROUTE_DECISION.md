# Calibrating alpha and H12: the decision, and what each route can and cannot show

**Supplied calibration discussion, reviewed with qualifications below. No calibration route has been selected.**

| | Route A: fit to the enzyme profile (Pinto) | Route B: aqueous reference reaction |
|---|---|---|
| Targets | leg 1: barrier 19.35, reaction +11.58; leg 2: barrier 1.86 (curve 1.75), reaction -22.04 (all kcal/mol; sources in `reference/pinto2021_targets.json`) | leg 1 only: barrier 19.0, reaction +10.0 (from the cited EVB source, derived from experimental ester hydrolysis; the ester there is not ours) |
| What it needs | validated reference targets/model, adequate sampling and a consistent shared intermediate | a separate solution model system with the same diabats (capped acyl-Ser analogue + water + methylimidazole + acetate) and its own windows: **not built** |
| Leg 2 | covered | **no suitable reference is supplied** |
| Independent of the enzyme result? | **No**: the enzyme barrier and reaction energy are inputs. Independence has to come from other observables (below) | Yes for the enzyme barrier, but the model reaction differs chemically from the real one |
| Main risk | over-fitting a target known only to about +/-0.7 kcal/mol; leg 2 sits on a ~2 kcal/mol deep minimum, so alpha/H12 may be poorly determined | transferring a different ester's reference to this substrate; no leg 2 |

**Target uncertainty to respect.** The SI profiles move with the data block (4-10 ... 9-10 ps): leg 1 reaction free energy 9.9-11.6 (std 0.67), TS3 18.6-19.4, leg 2 barrier 1.74-2.10, leg 2 reaction -22.0 to -21.5. The authors' +/-0.15 is a bootstrap error of one fit, not this sensitivity.
Practical consequence: refit with the extreme targets (e.g. leg 1 reaction 9.9 and 11.6) and report how alpha/H12 move; do not treat a fit that hits 11.58 to two decimals as more meaningful than one that hits 11.0.

**Independent tests available if Route A is chosen** (none uses the fitted targets):
1. Residue-deletion effects (Arg229 +3.6, Glu230 -2.3, His488 -2.4, Ala493 -3.3, Ser491 +2.2; `reference/pinto2021_deletion_tests.json`): sign for all five, rank for the extremes. Energies, not free energies: qualitative only.
2. The experimental TST estimate (15.71) as a comparison, not a test, since the fit sets the barrier.
3. Cycle closure and replica reproducibility from `assemble_two_leg_profile.py` (the overall -10.46 is reproduced by construction, so it only tests the arithmetic).
4. Leg 2 shape: with only two numbers per leg, the TI2 depth and the barrier are fitted; the location of TS4 along the gap coordinate is not, but its position on an energy-gap axis cannot be numerically equated to the position on Pinto’s geometric xi4 coordinate without a sampled coordinate mapping.

If you want an independent prediction of the barrier itself, Route B (leg 1) or sampling a different system (mutant with measured kinetics) is required.

Review qualifications: the deletion values are interaction-energy analyses, not experimental mutation free-energy changes or independent kinetic validation. Cycle closure to fitted targets is bookkeeping, not a convergence test. Overlapping time-block variation is sensitivity, not a replica SEM. The report’s +11.58/−22.04 values remain an unverified alternative figure extraction; current canonical targets have not been silently replaced. Shared-I geometry-dependent Hamiltonian mismatch must be resolved before a physical combined profile is claimed.
