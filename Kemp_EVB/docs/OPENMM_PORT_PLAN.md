# Full Q6 → EVBOpenMM port: deliverables and validation

The selected implementation route is now a **full-enzyme EVBOpenMM adaptation with changed, supported electrostatics**, requiring independent physical validation and without an exact Q6 reproduction claim. See [current implementation and checks](FULL_ENZYME_ADAPTATION.md). The strict-reproduction checklist below is retained as a comparison target; Q6 LRF implementation is not a prerequisite for the selected adaptation. The reduced teaching model remains separate.

## 1. Freeze the native reference

Use the four supplied Q6 `.top`/`.fep`/PDB sets, the original production/equilibration files, and the fitted Qfep settings. The topology records Q6 commit `f04f99ed0722be0611f22dd963263bcc5bc78290`. Obtain intact copies of the 25 empty input files and the actual shift/coupling/reference-calibration/reconstruction inputs. Resolve author path and restart placeholders without claiming the placeholders were executable.

`denovoKemp` is the Rosetta design repository, not the simulation engine input set. The native Q6 topology embeds compiled terms; absent raw library paths are a rebuild/provenance issue, not automatic proof that an already compiled topology cannot run in Qdyn.

## 2. Translate the whole Hamiltonian

- Read the full atom/coordinate/type/charge/bond/angle/torsion/improper tables, exclusions, 1–4 neighbours and nonbonded coefficients from Q topology.
- Distinguish **Q-atom indices** (`[atoms]`, `[soft_pairs]`, `[change_charges]`) from **PDB/global indices** in `[change_bonds]` and other bonded changes. Check the actual numerical map; ignore stale atom/residue comments.
- Apply the FEP changes per state. The published model has more changing bonded terms than the three net bond changes; C–N shortening, aromatic/phenoxide response and Asp protonation need the complete state-specific network.
- Import the actual Q atom-type soft-pair coefficients, including per-type hydrogen values. Do not replace them with the water/MHETase generic defaults.
- Preserve geometric LJ and exceptions. Native topology Coulomb/1–4 constants must be examined explicitly; standard OpenMM constants/combination rules are not automatically identical.
- Preserve Morse energy origins. Q6 `qbond` uses `D*(exp(-2*a*dr)-2*exp(-a*dr))`, not a zero-minimum well. For only these three Morse terms, the zero-minimum conversion requires +44.5 kcal/mol on P to preserve gaps. Verify signs/units against the complete model, not this isolated arithmetic alone.

## 3. Match boundary conditions

The paper uses TIP3P, a spherical SCAAS environment and Q6 local reaction field. The supplied EVBOpenMM source has SCAAS APIs, but `docs/scaas_validation_plan.md` explicitly excludes LRF and exact Q6 equivalence. Therefore strict reproduction requires implementation/validation of missing terms. A periodic-PME or direct-Coulomb variant is a different method, requiring its own reference calibration and validation. Do not silently make that substitution to obtain a plot.

Review neutralized peripheral residue states and histidine tautomers using Supplementary Table 7 and actual input identities; do not copy bulk-MD protonation/ion rules into the Q droplet.

## 4. Establish numerical agreement before sampling

For matched coordinates spanning reactant-like, transition-region and product-like geometries, compare:

1. Native Q6 versus ported per-term/per-state energies, forces, exclusions and charge conventions.
2. Shared and state-dependent bonded/nonbonded contributions, with explicit reference offsets.
3. Force finite differences; constraints at reacting bonds; cutoff and solvent-boundary responses.
4. Two-state eigenvalues/mixing coefficients and mapping energy-gap definitions.
5. Raw energy-window analysis against native Qfep with the same shift, coupling, temperature, binning and free-energy reconstruction.

Set tolerances before looking at the experimental answer; account for precision and cutoff algorithms. The current OpenMM/EVBOpenMM five-atom eigenvalue check and source-algebra Morse check are useful component tests, **not this whole-system agreement test**.

## 5. Sampling and scientific interpretation

Start with one short engineering trial after the full model is numerically checked. Then expand to the paper's in/out conformations, both designs, long equilibration and independent replicas. Preserve raw energies, topology, DCD, seeds, parameters and runtime versions. Report overlap/coverage, replica variation and uncertainties. The paper's computed errors are replica standard deviations, not standard errors. Its experimental kcat-derived barriers and microscopic computed chemical barriers are distinct observables.

Do not fit separate α/H12 values to each design until its profile matches the experimental number. Recover and reuse the authors' reference calibration as intended; independent validation is what tests the model.
