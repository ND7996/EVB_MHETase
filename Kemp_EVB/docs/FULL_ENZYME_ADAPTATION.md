# Full-enzyme EVBOpenMM adaptation: status and validation

The selected route imports the enzyme, substrate, solvent and native reactive state changes into EVBOpenMM with supported electrostatics. It is an independently validated adaptation, without an exact Q6-reproduction claim. The executable workflow now covers preparation, constrained minimization, heating, initial equilibration and restartable mapping production.

## Corrected coefficient conversion

Native topology tables contain a = sqrt(Aii) and b = sqrt(Bii). For the standard 4-epsilon LJ form:

- sigma = (a/b)^(1/3) Å, converted to nm.
- epsilon = b^4/(4*a^2) kcal/mol, converted to kJ/mol.
- Mixed coefficients remain geometric; 1–4 coefficients use their own native tables.

The earlier prototype incorrectly used b^2 in normal epsilon, making repulsion much too weak. The short finite-energy check did not detect that mistake. Direct native-coefficient pair-energy regression now checks the conversion independently at several separations. Earlier full-enzyme engineering trajectories and energy traces are superseded. Reduced teaching-core and native Morse exercises do not use this importer.

## Whole-system construction

`q_topology.py` reads all supplied atoms, bonded terms, LJ coefficients, compact/long exclusions and 1–4 pairs. `full_enzyme.py` applies the native FEP charge/type/bond/angle/proper/improper changes in both states and builds the EVBOpenMM force stack. Its carrier NonbondedForce is a parameter container: EVBOpenMM constructs geometric LJ. Do not simulate that carrier directly as an OPLS endpoint.

Native periodic host impropers and changed wrapped harmonic Q impropers are distinct. Three-site solvent constraints are retained; reacting bonds are flexible Morse terms. Shared atom masses and numerical atom identities remain consistent. Alternative residue labels prevent OpenMM from conflating native protonation variants. Topology connectivity is rebuilt from the imported per-state bond graph.

The changed boundary uses nonperiodic electrostatics within 9.9 nm, a water-oxygen flat-bottom wall (10,000 kJ/mol/nm² at the native solvent radius), and frozen native excluded outer protein atoms. This has no Q6 local reaction field or SCAAS solvent polarization boundary. The native 332.0 kcal Å/mol/e² Coulomb constant is replaced by the library's OpenMM convention. Those model differences require new reference validation/calibration.

The +44.5 kcal/mol P-relative-to-R correction restores the native Morse energy origin only; it is not a fitted physical offset. Raw records retain EVBOpenMM's zero-minimum convention. Mapping production requires neither an assumed coupling nor fitting the enzyme to a chosen experimental barrier.

## Relaxation and runtime safeguards

The corrected implementation uses displacement-limited, constrained energy-decreasing steps before L-BFGS minimization. Candidates are checked and rejected or rolled back when nonfinite or energy-increasing. Heating does not start after a minimizer exception. The relaxation report distinguishes the iteration limit from reaching the requested force tolerance; constraint-normal forces can remain nonzero in the reported force metric. Bounded minimization is not proof of a stationary unconstrained minimum.

Heating progresses through configured temperatures, followed by initial and per-window equilibration. Checkpoints record finite energies, forces, positions and velocities. A temperature ceiling and a droplet-extent check stop unstable sampling. Every energy sample checks that the active mapping energy equals lambda_R*E_R + (1-lambda_R)*E_P within CPU precision tolerance.

SQLite commits sampled energies and the matching binary checkpoint/cursor in one transaction. Resume uses the same inputs, config, force-code hashes, OpenMM and platform/hardware. It avoids re-inserting previously committed samples. DCD and trace segments are separate files on every invocation; a crash can leave uncommitted trajectory frames, so use recorded steps when combining segments. JSON/CSV exports are reconstructed from committed database data.

## Scientific limits

Execution through production does not establish convergence. Still needed for a scientific activation profile: broader independent component/force checks across reaction geometries, review of state-dependent exclusion/1–4 conversion and improper ordering, longer endpoint/path stability tests, justified solution-reference coupling/offset calibration, overlap/coverage assessment, independent replicas and uncertainty estimates. A histogram overlap or forward/reverse FEP check is necessary evidence, not a convergence certificate. This workflow does not fit or report a physical barrier from uncalibrated records.

## Archived analysis input now recovered

The default `--mode profile` route now uses source H12=100.4 and native alpha−110 kcal/mol, with the+44.5 Morse correction. It mixes energies per frame before exponential bin averaging. The [archived-input report](ARCHIVED_QFEP_PARAMETERS.md) records provenance, semantic reactive-FEP equality and the unvalidated transfer to this boundary. The short-run estimate is not fitted to the enzyme barrier.
