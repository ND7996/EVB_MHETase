# Kemp EVB workshop: slides and speaker notes

## 1. EVB in Q6 and OpenMM: Kemp elimination

- One method, two simulation engines.
- Understand states, coupling, sampling and validation.
- Case: Listov et al., Nature 2025; published enzyme EVB used Q6.
- Our live OpenMM teaching results are included; full-paper reproduction is a separate unfinished port.

Speaker notes: 2 min. Set a clear expectation: executed reduced teaching model, not the published enzyme PMF.

## 2. Define the reaction before running code

- Asp162 abstracts the substrate proton.
- The N–O ring bond breaks; nitrile/phenoxide character develops.
- R/P describe different bonding and charge distributions of the same mapped atoms.

Speaker notes: 3 min. Use the actual Q6 atom identities CH, HT, OR, NR and Asp OD1. The full reactive region has 22 atoms and charge -1 in both states. Diagram is newly authored.

## 3. What is a diabatic state?

- A classical force-field description of one bonding/charge pattern.
- R and P retain the same atom identities and total charge.
- Each includes its own bonded terms, charges, LJ/exclusion rules and reactive potentials.
- Diabatic labels are model states, not a claim that every state is a stable physical species.

Speaker notes: 2 min. Distinguish state labels from structures and from a transition state.

## 4. The EVB Hamiltonian

- H = [[V_R, H12], [H12, V_P + alpha]].
- Diagonalization gives upper and lower coupled potentials.
- The lower eigenvalue and its forces define an adiabatic EVB surface.
- Eigenvector weights describe mixing of the model states.

Speaker notes: 3 min. Write E-minus = (VR+VP+alpha-sqrt((VR-VP-alpha)^2+4H12^2))/2. The same algebra applies in Q and OpenMM.

## 5. Offset and coupling have different roles

- Alpha sets the relative diabatic energy origin.
- H12 mixes states and produces an avoided crossing.
- Neither coefficient equals the activation barrier.
- Recover a justified reference calibration; do not tune each enzyme to its experimental answer.

Speaker notes: 2 min. The workshop slider values are explicitly illustrative, not recovered paper parameters.

## 6. Mapping/FEP is a sampling strategy

- Sample mapping potentials, commonly lambda*VR + (1-lambda)*VP.
- Store per-state energies and an energy-gap coordinate at each sampled geometry.
- Reweight to the selected EVB target with a method-consistent analysis.
- Lambda is a sampling control; it is not the adiabatic state-mixing coefficient or physical reaction time.

Speaker notes: 3 min. Distinguish mapping dynamics, adiabatic dynamics, geometric scans and free-energy reconstruction.

## 7. A potential curve is not a free-energy profile

- A geometric scan evaluates selected configurations; a PMF includes ensemble sampling.
- Free-energy estimates need overlap, coverage, independent repeats and uncertainty.
- A smooth line or a peak at zero does not prove convergence.
- Reaction trajectories and DCDs must be labelled by the sampled Hamiltonian.

Speaker notes: 3 min. Do not convert the reduced teaching scan into an activation free-energy claim.

## 8. What changes between Q6 and OpenMM?

- The EVB idea and matrix algebra are the same.
- File formats, parameter conventions, constraints, electrostatics and solvent boundaries may differ.
- Q .top/.fep files are not direct OpenMM inputs.
- A faithful port preserves the complete Hamiltonian and verifies matched-coordinate energies/forces and analysis.

Speaker notes: 2 min. An engine change does not justify changing the force field without documenting a new model.

## 9. What the paper actually simulated

- Conventional MD: Amber ff19SB/GAFF2 with OPC.
- Enzyme EVB: Q6/OPLS-AA, TIP3P, spherical SCAAS and local reaction field.
- 30 replicas per case; 30 ns equilibration each.
- 51 mapping windows x 200 ps = 10.2 ns per replica; two designs, in/out poses.
- Paper example: Des27.7-in calculated13.2 +/-0.6 kcal/mol (replica SD); not a result of our demo.

Speaker notes: 2 min. These are paper methods, not the short workshop settings. Amber support in OpenMM does not make Amber the paper EVB force field.

## 10. Audit the real deposited files

- Four Q6 starting sets and Amber starting complexes are supplied.
- The Q reactive region has 22 atoms; numerical atom mapping matters.
- Some FEP comments are stale; the upload also contains 25 empty templates.
- Archived Qfep settings recovered: H12=100.4 and native alpha=-110 kcal/mol; boundary transfer remains unvalidated.

Speaker notes: 2 min. Show Q index13 -> global serial4014 -> HT; index21 ->2526 -> Asp162 OD1. Source comments incorrectly mention residue100.

## 11. Our live OpenMM EVB teaching result

- Three published Morse terms and state-specific C-N harmonic terms.
- Five-atom imposed geometry path; illustrative H12/extra offset.
- OpenMM eigenvalues checked against EVBOpenMM at 81 points; not an enzyme PMF.

Speaker notes: 3 min. All other force-field terms, protein, solvent and entropy are omitted. No barrier is extracted. Avoid suggesting the visible potential height reproduces the paper.

## 12. What the audience can explore

- Move the coupling and offset sliders in the offline viewer.
- Recompute a chosen combination in an actual OpenMM Context.
- Inspect lower energies, changing state weights and unit conventions.
- Saved CSV/HTML and a separately labelled Amber protein trajectory are available.

Speaker notes: 2 min. Sliders are algebraic recalculation of evaluated diabats, not fresh molecular dynamics or fitting.

## 13. Full enzyme: relaxation through production

- Corrected native LJ conversion; all 6330 enzyme/solvent atoms imported.
- Minimization, heating, equilibration and restartable mapping production now run.
- One-command short run: full_enzyme.py --mode run --config configs/full_enzyme_short.json
- Still required: broader Hamiltonian validation, reference calibration and converged sampling.

Speaker notes: 1 min. Talk total30min. Current inspected EVBOpenMM explicitly documents no LRF.

## 14. Practical: first 15 minutes

- 0-5: identify bond/charge changes from the real FEP file.
- 5-10: run the input audit and inspect atom identities and missing inputs.
- 10-15: run kemp_protocol.py --mode evb-demo and open the offline viewer.
- All installation and optional AmberTools setup are pre-work.

Speaker notes: Practical first15min. Use HANDS_ON.md exact commands.

## 15. Practical: next 15 minutes

- 15-20: recompute a second coupling/offset combination and compare.
- 20-25: inspect native -De Morse wells and the energy-origin conversion.
- 25-30: inspect the coupling/offset grid; find two pairs matching one barrier.
- If a live run is slow, use the recorded, clearly labelled results.

Speaker notes: Practical next15min. A short mapping trajectory is not an observed Kemp reaction; calibration and convergence remain separate.

## 16. Appendix: Amber does work with OpenMM

- AmberTools builds prmtop/inpcrd; prepared default-case files are included.
- OpenMM reads these directly; AmberTools is not needed for the prepared-file live run.
- Our optional4015-atom test: bounded minimization, then100 steps at0.5fs,100K, vacuum heavy-atom restraints.
- It writes an actual DCD/PDB/energy trace; it is not paper OPLS/Q6 EVB.

Speaker notes: Optional. The source structure has close contacts; recorded minimization reduces the high initial forces. Finite short dynamics is not equilibration. Workshop uses AmberTools26, not exact paper Amber24.

## 17. Appendix: native Morse energy origins

- Q6 uses D*(exp(-2*a*dr)-2*exp(-a*dr)), with minimum -De.
- A zero-minimum Morse implementation adds De for each active bond.
- For only the three published Morse terms: R gains182.75, P gains138.25 kcal/mol.
- Thus P-R shifts by -44.5; compensating P by +44.5 preserves that convention-only gap.

Speaker notes: Do not treat44.5 as a physical correction to fit the enzyme. Whole-model conversion must include every term and existing fitted offset.

## 18. Appendix: full-enzyme production execution

- 6330 atoms; corrected native LJ coefficient conversion.
- Minimization, heating, equilibration and three mapping production windows.
- 480 MD steps at0.25fs;15 samples; checkpoint resume tested.
- Execution evidence only: no calibrated enzyme barrier or convergence claim.

Speaker notes: Optional. Load topology.pdb, then trajectory.dcd and trajectory_resume.dcd from the corrected recorded results. The short trajectory is not an observed chemical reaction.

## 19. Appendix: archived analysis input recovered

- The new GNCA archive contains qfep.inp: H12=100.4, native alpha=-110 kcal/mol.
- Morse convention correction +44.5 gives total P offset -65.5 kcal/mol.
- Default profile mixes state energies per frame before exponential bin averaging.
- Short OpenMM comparison: about9.57 kcal/mol at18 coarse bins; not fitted to13.2, not convergence evidence.

Speaker notes: Optional. Source reactive parameters match after Q-index mapping. No GNCA structures replace Des27. Explain the source settings versus the short sampling settings and the remaining boundary/reference validation.

## 20. Appendix: many combinations, one workshop target

- No longer simulation: reuse the completed short-run state energies.
- 25 grid combinations plus5 matches to the chosen13.2 kcal/mol barrier.
- One example keeps alpha=-110 and uses H12 about88.72 kcal/mol.
- Compare reaction free energies: one matched barrier does not identify two parameters.
- These are workshop target matches, not independent predictions or convergence evidence.

Speaker notes: Optional hands-on extension. Run full_enzyme.py --mode scan --open. The dropdown/table keeps the archived baseline visible. Ask participants to find two equal forward barriers with different reaction free energies. Raw records and archived parameters are not modified.

## 21. Appendix: grey baseline and where to put zero

- Grey dashed: archived H12=100.4, alpha=-110; blue: selected candidate on the same saved energies.
- Markers show binned free-energy maxima, not independently validated molecular transition states.
- Raw or offset-corrected gap zero need not be a free-energy maximum.
- Optional TS-centred view shifts both curves equally and changes no energies or barriers.

Speaker notes: Optional. The illustration uses grid H12=80, alpha=-90. Its raw maximum is-74.36 kcal/mol; a common shift puts it at0 and the baseline at-52.86. Keep the original coordinates and coarse-bin resolution explicit. Use the live viewer checkbox.
