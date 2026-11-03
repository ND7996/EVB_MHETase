# P3 concerted two-state EVB: mechanism representation audit

## Evidence inspected

1. **Pedro-group article and deposited SMD inputs.** `external_reference/pedro_fulltext.xml` and `external_reference/PLATERO_ROCHART_SMD_INPUT_AUDIT.md` identify the authors' two collective variables: attacking-water O–C1 shortened from 3.3752 to 1.2 Å, and Ser225 O1–C1 lengthened from 1.3713 to 2.0 Å. Both used a 600 kcal mol⁻¹ Å⁻² steering constant. The QM region includes His528, Ser225(TPA), Asp492 and water; the article reports 39 atoms/net charge −2, while the deposited qmmask lists 38 explicit atoms. The local archived qmmm.in does not define a separate proton-transfer CV or provide trajectory frames/energies.
2. **P3 structures and R/I/P atom map.** `p3_histidine_relay_microstate_audit.json` confirms R/P His486 has the HIS residue label with HD1 and without HE2 (the neutral delta-protonated tautomer called HID in the paper). The path snapshot has HIP486 with HD1 and HE2. The map follows the mobile proton from R HOH562:H2 to snapshot HIP486:HE2 to P SER183:HG. It also records that the snapshot is not evidence of a stable intermediate or transition state.
3. **Current OpenMM EVB adapter.** `build_p3_mhetase_evb.py` requires exactly four Morse pair records and compares those records with `EVBSystem.get_forming_breaking_bond_pairs()`, which derives changes from the R/P endpoint graphs. The pairs are C1–O1 break, water O–H2 break, C1–water O formation, and Ser O1–H2 formation. The transient His NE2–H2 pair exists in neither endpoint and is therefore not among the adapter's four reactive pairs.

## What this means for the requested model

The paper establishes a two-coordinate *heavy-atom steering protocol* for deacylation and includes His528 in the DFTB3 QM region, so proton transfer could respond to the electronic potential during the authors' trajectories. The deposited steering file alone does not show whether His protonation happened before, during, or after the heavy-atom changes, and the trajectories are not in the supplied archive. Therefore it does not establish a concerted proton relay from the available files.

The current P3 EVB adapter is a **four-net-pair, two-endpoint approximation**. It can set up the net R→P chemical changes and then test whether the surface follows the expected pathway. It does not explicitly add a His–H reactive bond or a protonated-His diabatic state. Treating the current force scaffold as already reproducing the water→His→Ser relay would overstate what its Hamiltonian encodes.

### Scope of the word “two-step” in the Pedro paper

The paper describes the **overall MHET hydrolysis cycle** as two main stages: acylation of Ser225, followed by deacylation of the Ser225–TPA acyl-enzyme intermediate. It identifies deacylation as rate-limiting based on prior computational work. For its deacylation sMD, it steers two heavy-atom distances together: water O–C1 formation and Ser225 O1–C1 cleavage. That simultaneous steering is a protocol for the overall deacylation path; it does not, from the deposited inputs, resolve whether proton transfer through His528 is concerted with those bond changes or occurs through a discrete intermediate. The available article/SI record has no separate proton-transfer coordinate or trajectory/energy series that settles that timing. Consequently, “two stages of the enzyme cycle” and “one versus multiple elementary events within deacylation” must not be conflated. This audit does not assign a different reaction mechanism from the paper.

## Required validation gate

Before calling this a concerted two-state model of the paper mechanism, obtain or generate method-matched path reference data that include, at minimum:

- C1–water-O and C1–Ser-O1 distances used in the paper;
- water-O–H2, His NE2–H2 and Ser OG–H2 proton-transfer distances;
- C1–O2 bond order/length and the tetrahedral/oxyanion region;
- energies/forces or a well-defined free-energy path with method, embedding, charge, multiplicity, link atoms, constraints and uncertainty recorded.

Then demonstrate that the fitted two-state EVB surface reproduces the ordering and geometry of those events and does not create a false intermediate or skip the relay. If a concerted path cannot be supported, revise the potential/state representation (for example, an explicitly validated transient relay term or additional diabat) before claiming the same mechanism. Do not infer concertedness from the 18.22 kcal mol⁻¹ SMD pulling-work barrier, the partially transformed P3 snapshot, or the two heavy-atom steering coordinates alone. The 18.22 value is nevertheless the selected activation-barrier target for α/H12 calibration when paired with the +2.6 kcal mol⁻¹ Knott reaction free energy; those two scalar targets calibrate energetics, while this section addresses separate mechanism/path fidelity.

## Current result

**Mechanism-representation status: OPEN / NOT VALIDATED.** Static coordinates, mapping and EVBOpenMM adapter requirements are now audited. Production endpoint Systems, path energetics and fitted EVB parameters remain missing. No QM, energy, minimization, MD or FEP calculation was performed for this audit.


## Additional Knott et al. reference evidence and P3 geometry logging (2026-11-03)

The official PNAS 2020 supporting information is now locally audited in `external_reference/KNOTT_PNAS_SI_AUDIT.md`. Its deacylation calculation used SCC-DFTB3/3OB QM/MM and two-dimensional umbrella sampling along forming water-O–C1 and breaking C1–O1. The reported MFEP has one overall barrier and no metastable tetrahedral basin; the SI also shows an illustrative 2 ps Aimless Shooting path (13/23 accepted), but the authors did not analyze those path trajectories quantitatively. The PMF is published as a figure, not a numerical grid; the supplement supplies no per-window coordinates, energies or gradients for EVB fitting. The proton relay is included in the QM region/mechanism but is not a separate sampled reaction coordinate, so the data do not give its free-energy timing. See `external_reference/p3_literature_validation_targets.json` for the Knott PMF targets and Pedro SMD barrier kept as separate, comparison-only references.

The P3 mapping-FEP runner writes `reaction_geometry_samples.csv` and, when run with the reviewed coordinate-output setting, a full mapped DCD plus R-topology PDB for each replica. Geometry rows and DCD frames share the cumulative simulation-step cadence, allowing selected configurations to be inspected or used for later QM/MM path review. The CSV records the two paper heavy-atom distances, water-H2/HisNE2/SerO1 relay distances, and C1–O2, tagged with lambda window and equilibration/production phase. These outputs can reveal whether a candidate two-state path visits relevant geometries; they do not provide electronic protonation or bond-order evidence by themselves, new reference energies, fitted EVB parameters, a transient His–H diabatic state, or the literature's two-dimensional PMF. Any mechanism claim remains open until adequate sampling, independent path/reference evidence and fit sensitivity checks pass.

## Machine-readable model-scope gate added (3 November 2026)

The P3 fit template and active record now state explicitly: two endpoint states, four endpoint-derived reactive pairs, no explicit transient His528 NE2–H reactive pair, no separate HIP528 diabatic state, and no C1–O2 reactive pair. His528 is neutral HID in both endpoints; the mobile proton maps from water H2 to Ser HG, with the snapshot's HIP486:HE2 event in between.

The build adapter copies these limits into scaffold metadata. It requires a pre-calibration scaffold to remain marked `not_validated`; a final scaffold requires `validated_after_path_review` plus four mechanism gates: two-state path fidelity, His528 relay, His protonation-state response, and C1–O2 tetrahedral/oxyanion valence. A distance-only observation does not pass the protonation-state response gate. If the path evidence fails, revise the state/coordinate representation before claiming the paper mechanism. No new reactive pair or fitted value has been added.

## Final-build path-evidence gate (3 November 2026)

The same mapped R/I/P geometry checkpoint is now embedded in both P3 parameter records with its source hash, cross-state atom references, and six structural observables: water O–H2, His NE2–H2, Ser O–H2, C1–attacking O, C1–leaving O1, and C1–O2. It remains labeled `reference_geometry_only_path_validation_pending`; the path-energy/trajectory list is empty. The P3 final scaffold builder now requires a reviewed path-gate pass, method-matched path/energy file references, all six required observables, documented acceptance criteria, reference IDs present in the validation record, and an explicit `two_state_supported` decision. This gate is separate from the pre-calibration scaffold path and cannot be passed by the current static geometry alone. No QM, parameter generation, energy evaluation, minimization, MD, FEP, or EVB sampling was performed.

## EVBOpenMM implementation audit: relay representation (3 November 2026)

Static inspection of `D:\EVBOpenMM\src\evbopenmm\system.py` and the P3 adapter confirms how the current two-state implementation treats reaction pairs:

- `EVBSystem.get_forming_breaking_bond_pairs()` compares the bonded terms in the endpoint states. `replace_reactive_bonds_with_morse()` installs Morse terms only for pairs present in that detected endpoint bond-change map.
- The P3 `P3MHETaseEVBSystem` subclass in `build_p3_mhetase_evb.py` enforces exactly four R→P changes: C1–Ser O1 break, water O–H2 break, C1–water O formation, and Ser O1–H2 formation.
- EVBOpenMM's `add_reactive_softpair_vdw_forces()` can accept an explicitly selected extra pair, but that adds a soft nonbonded term. It does not create a covalent His486 NE2–H2 bond or a protonated-His charge/bonded state. The current P3 adapter also does not select that extra pair.

Therefore this endpoint-only two-state scaffold encodes the net R→P bond changes, but it does not explicitly encode the transient water-H2 → His486 NE2 → Ser183 OG relay or HIP486 microstate. A sampled distance pattern may be consistent with relay-like geometry, but it cannot by itself establish that the Hamiltonian represents transient His protonation. The available paper steering coordinates are the heavy-atom water-O–C1 and Ser-O–C1 distances; the deposited input has no separate proton-transfer coordinate or trajectory data that would parameterize an explicit His–H event.

**Disposition:** retain the requested two-state R/P model as a testable net-reaction hypothesis. Do not describe it as a validated explicit His-mediated proton-relay model unless a relay-capable Hamiltonian representation and suitable path-level reference evidence are supplied and validated. This is a code/data scope finding, not a claim that the paper's overall reaction is stepwise or that a second metastable intermediate exists. No code was changed in EVBOpenMM and no molecular calculation was run for this audit.
