# Full-enzyme adaptation and validation

Scope: a full-enzyme EVBOpenMM adaptation with supported electrostatics, independently validated and without a claim of exact Q6 reproduction.

`q_topology.py` reads every supplied atom, bonded term, LJ coefficient, compact/long exclusion and 1–4 pair. `full_enzyme.py` applies the native FEP charge/type/bond/angle/proper/improper changes to both states and constructs the EVBOpenMM force stack. The carrier NonbondedForce is a parameter container; EVBOpenMM constructs geometric LJ. Do not simulate the carrier directly as an OPLS endpoint.

Native two-fold host impropers and changed wrapped harmonic Q impropers are treated separately. Rigid three-site solvent constraints are retained; reactive hydrogen bonds remain flexible Morse terms. Atom masses are shared between states. Nonstandard labels preserve native protonation variants that OpenMM otherwise normalizes to the same residue name. Numerical atom identities remain unchanged.

The changed boundary is a finite nonperiodic droplet with a 9.9 nm interaction cutoff, water-oxygen flat-bottom wall (10,000 kJ/mol/nm² at the native solvent radius) and frozen native excluded outer protein. This has no Q6 local reaction field or solvent polarization boundary. Native electrostatic constant 332.0 kcal Å/mol/e² is replaced by the library's OpenMM convention. Those differences require new validation/calibration.

## Checks and limits

- All four native topology payloads parse and preserve complete atom counts and solvent exclusions.
- Both state charges are conserved, the native reactive Morse count is two in R and one in P, and the default case retains 2,313 solvent constraints.
- The executable check evaluates finite energy and force arrays at lambda_R = 1, 0.5 and 0, and checks linear mapping-energy closure at unchanged coordinates.
- The short trial starts directly from native coordinates and runs 90 integration steps total across three windows, storing a DCD and both diagonal energies. It is an engineering test, not equilibrated production.

Still required before scientific production: independent component-by-component numerical comparison to the intended imported Hamiltonian, broader finite-difference force validation beyond the current one-coordinate check, explicit review of state-dependent exclusion/1–4 conversion and changed improper ordering, endpoint/path stability under the changed boundary, appropriate solution-reference calibration of coupling and offset, overlap/coverage checks, independent replicas and uncertainty estimates. Finite energies alone do not establish these conditions.

The +44.5 kcal/mol P-relative-to-R Morse correction restores the native zero convention only. A calibrated model offset is a separate quantity. No experimental enzyme barrier is used as an automatic fitting target. Raw engineering records use a separate schema so that they cannot be mistaken for the teaching-model or native Q6 production output.

The initial minimization attempt produced NaN coordinates during minimization. It remains an unresolved validation issue. The engineering trial therefore tests direct short integration from the supplied geometry; it does not bypass a validated relaxation stage for production.
