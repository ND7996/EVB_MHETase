# Two elementary deacylation events

[Pinto et al., ACS Catalysis 2021](https://doi.org/10.1021/acscatal.1c02444) describes:

**AEI (R) → TS3 → TI2 (I) → TS4 → products (P).**

These are two events within deacylation, not acylation followed by deacylation. Local Ser183/His486/Asp450 correspond to paper Ser225/His528/Asp492. The new intermediate implements the handoff's HIE486/ASH450 assignment, pending physical/source validation.

## States and atom identities

R is the acyl-Ser endpoint plus water. In leg 1 the incoming water O attacks acyl C1; water H2 transfers to His NE2; His ND1–HD1 transfers its proton to Asp OD2. I has a tetrahedral STM unit, HIE and ASH. In leg 2 the C1–Ser O1 linkage breaks, His HE2 transfers the original water proton to Ser O1, and Asp returns the other proton to His ND1. P contains TPA and regenerated Ser. Atom maps preserve both hydrogen nuclei throughout.

Each scaffold detects five pairs:

| Leg | Reactive pairs |
|---|---|
| R→I | C1–Ow, Ow–Hw2, Hw2–NE2, ND1–HD1, HD1–OD2 |
| I→P | C1–O1, O1–Hw2, Hw2–NE2, ND1–HD1, HD1–OD2 |

These pairs do not by themselves validate all bond-order, torsional, charge or nonbonded changes. Complete lab internal terms and Amber backbone interfaces are retained; transferred reactive Morse/soft-pair candidates remain provisional.

## EVB Hamiltonian and two-leg convention

For one leg, the diabatic Hamiltonian is `[[V1, H12], [H12, V2 + α]]`. Its lower eigenvalue is `(V1 + V2 + α)/2 − sqrt(((V1 − V2 − α)/2)^2 + H12^2)`. H12 mixes the states; α shifts their relative energy. Neither is the barrier. The Morse parameter also called alpha is an inverse-length bond-potential parameter and is unrelated to this EVB energy offset.

Mapping dynamics samples λV1+(1−λ)V2. The script saves both diabatic energies for later EVB reweighting/fitting. It does not obtain a barrier by plotting energy against λ. Validate coverage and reweighting before interpreting an energy-gap profile; do not fill unsampled regions by interpolation.

Taking R=0, the joined levels would be I=ΔG1, TS3=ΔG†1, TS4=ΔG1+ΔG†2 and P=ΔG1+ΔG2, provided both legs share the same I definition and energy zero. The highest TS relative to the appropriate preceding basin controls the profile barrier; local barriers are not added. Conditional level-assembly arithmetic is implemented, but a physical shared-I profile remains unvalidated. A uniform energy-zero shift cancels from local free-energy differences; a geometry-dependent Hamiltonian mismatch requires a sampled correction or matched potentials, not an added endpoint offset.

## Reference route and present limits

The supplied target transcription lists local barriers 19.35 and 1.86 kcal/mol, ΔG1≈+11.36 (figure reading), ΔG2≈−21.82 (derived), and overall −10.46. New article transcriptions were not independently verified here; see [the target record](reference/pinto2021_targets.json) and [review](docs/REVIEW_2026-11-17.md). Their small printed statistical uncertainties do not cover reference-method errors, model transfer or figure-reading uncertainty.

Fitting to these enzyme values is enzyme-target calibration, not an independent enzyme prediction. An aqueous reference model has not been built. Missing TS coordinates do not prevent trying EVB windows, but validation requires appropriate reference structures/path/PMF data. Literature Morse analogues do not automatically remove that need.

Use [README.md](README.md) for preparation and [RUN_ON_GPU.md](RUN_ON_GPU.md) through diagnostic fitting. Readiness gates deliberately keep unvalidated production separate. Generated files remain in ignored `runs/`; no full MD result or calibrated barrier is supplied by the merge.
