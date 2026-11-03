# MHETase EVB preflight checklist

Use this before adapting the templates into a runnable workflow. Record the evidence and date for every gate. `NOT CHECKED` means no evidence has been reviewed; it is not a pass. This checklist describes preparation and review only. No QM energy/gradient calculation, parameterization, OpenMM force/energy evaluation, Context, or simulation has been run. RDKit and OpenMM were used for structure/XML parsing and template matching.

## Completed static-audit evidence (does not clear the run gates)

- OpenMM 8.5.1 `PDBFile` parsed the exact R and P candidate structures. The 73,608-entry atom map is a bijection over both parsed reference sets; residue IDs, atom names, chains and mapped elements agree. See `full_atom_map_text_audit.md`.
- The R System XML contains 73,608 particles and zero constraints. A mapped R mass reference for every P atom is saved in `r_mapped_particle_mass_reference.json.gz`; these are Amber model masses, not periodic-table masses. See `r_system_particle_audit.md`.
- The R System's water model has an H1–H2 harmonic geometry term (serials 68234–68235) in addition to the two O–H terms. EVBOpenMM treats all `HarmonicBondForce` entries as bond topology, so this term would be falsely counted as an extra reactive pair unless explicitly resolved. See `evb_topology_fidelity_audit.md`.
- In R, the two currently bonded reactive pairs have fully zeroed nonbonded exceptions; the two P-only forming pairs are absent in R. See `r_reactive_exclusion_audit.md`.
- Both TPA SDF candidates pass text-level checks and RDKit sanitization; normalized 3D-header derivatives preserve atom order, name mapping, graph and coordinates. OpenFF parsing, charge derivation and parameterization remain undone. See `tpa_sdf_structural_audit.md`.
- The product-state OpenMM System, reactive parameterization, and EVB calibration are still absent. Static checks above do not establish a run-ready model.

## 1. State structures and atom identity

- [ ] **R/P atom inventory** — Compare each endpoint PDB with its own OpenMM system: same atom count, atom identity, elements, particle order, masses, constraints, and virtual sites. Record hashes and audit output. The full map has 73,608 R/P references, but matching counts alone do not prove correct identities.
- [ ] **Atom mapping** — Check every R↔P identity is unique and element-consistent; report missing, duplicated, or ambiguous atoms. Confirm the converted map matches the builder's required tuple-key schema.
- [ ] **Reactive atom assignment** — Review `reaction_map.json` against both coordinate files and the mechanism drawing:
  - break Ser225 O1–C1 (serials 2599–2597)
  - form water O–C1 (68233–2597)
  - break water O–H2 (68233–68235)
  - form Ser225 O1–H2 (2599–68235)
- [ ] **Hydrogens and protonation** — The endpoint map and product-geometry construction assign water H2 (serial 68235) through His528 and ultimately to Ser225 HG; the structure-based `p3_reactant_relay_product_atom_map.json.gz` provides the intermediate His486:HE2 crosswalk and `p3_R_I_P_reactive_geometry_audit.json` records the geometry. The previously cited xTB path files are absent from the current tree and are not evidence. Preserve the structural-only limitation in provenance, then assign the water-derived TPA hydroxyl H, TPA acid/carboxylate protonation, Ser225 hydroxyl, and neutral His528 tautomer in each endpoint. Check residue names and total system charge.
- [ ] **Product geometry** — Inspect the mapped active-site product geometry, covalent connectivity, clashes, and local relaxation. The supplied P coordinates are a candidate geometry, not a validated equilibrium product structure.
- [ ] **Result/evidence:** `NOT CHECKED` — add audit report, structure hashes, atom counts, charge totals, and exceptions.

## 2. Endpoint force-field systems

- [ ] **Product-state parameters exist** — Produce an OpenMM P system on the exact P topology/order. A geometry PDB or candidate SDF is not a parameterized state. The paper-derived R System is Amber-family, while the P3 `SMT_param.log` / `SMTparam.ffld11` report OPLS-AA and the `SMT2param.ffld11` attempt terminates with a fatal Lewis-structure error. None supplies product-state parameters. See `parameter_provenance_audit.md`.
- [ ] **Declared parameter route** — Record force-field versions and provenance for protein, solvent, ions, TPA, Ser225, and water-derived atoms. Confirm how the TPA monoanion resonance/charge symmetry is handled. Do not copy the entire reactant TPA RESP parameterization into the chemically different product.
- [ ] **Per-particle audit** — Compare mapped R/P charges, atom types, masses, Lennard-Jones terms, and bonded terms. Every change must follow from the reaction or a documented parameterization decision; unexplained differences must be zero.
- [ ] **Topology/exclusions audit** — Check bonds, angles, proper/improper torsions, CMAP where present, constraints, exceptions, and 1–2/1–3/1–4 nonbonded interactions in both states. Confirm reactive X–H constraints are converted to explicit bonds before EVB reactive terms are built.
- [ ] **Auxiliary water geometry term** — Resolve the R-only H1–H2 harmonic term before pair detection. Preserve the intended R water geometry and correct state-specific exclusions while ensuring it is not mistaken for a fifth chemical Morse pair. Record the implementation and verify the API's detected pair list against the four chemical pairs.
- [ ] **Static system audit** — Verify finite energies/forces and no missing parameters for each state, without starting dynamics. Preserve the audit output and exact input hashes.
- [ ] **Result/evidence:** `NOT CHECKED` — link the R/P parameter and system audits; list all approved differences.

## 3. QM reference and reactive EVB force inputs

- [ ] **QM region decision** — The deposited explicit mask contains 38 atoms, while the paper reports a 39-atom QM region and separately says dummy-hydrogen link atoms were added at QM/MM cuts. The available files do not establish whether the reported count includes boundary/link atoms. Reconcile the explicit selection and caps before claiming reproduction; do not infer the missing explicit atom from the historical 39-atom xTB variant, whose referenced files are absent from the current tree, or from a P3/FFLD candidate.
- [ ] **Mechanism-fidelity reference set** — Use `reaction_state_atom_ledger.md`. The paper's Scheme 1 labels a tetrahedral intermediate; the SMD simultaneously steers water O–C1 attack and Ser O1–C1 cleavage but does not alone prove a concerted single chemical step. Obtain/inspect path or surface data that resolves the His528 proton relay and tetrahedral valence region, including the atom identity of P3 HIP486 HE2 relative to R water H2. Show that the requested two-state EVB path reproduces them, or revise the state model before claiming the same mechanism. The P3 intermedia PDB is a partial path geometry, not a validated free-energy minimum.
- [ ] **QM/MM reference set** — Document method, embedding, protonation, charge, multiplicity, atom mapping, and geometry source for the references used to assess/fit the EVB. The reported 18.22 kcal/mol SMD estimate is a comparison point, not sufficient EVB fitting data.
- [ ] **Four chemical Morse terms** — For each changing chemical pair, populate `r0_nm`, `de_kj_mol`, and `alpha_per_nm`, with provenance and fit residuals. Values are currently absent; do not substitute the paper's steering spring constant. Do not include the auxiliary H1–H2 water geometry term as a fifth chemical Morse bond.
- [ ] **Soft-core/nonbonded terms** — Define and inspect soft-pair treatment for reactive atom types; verify no pathological close-contact energy and no missing or double-counted interactions.
- [ ] **State topology consistency** — Run the source's static diabat topology checks: reactive bonds present only as intended, no dropped bonded terms, correct state-specific exclusions, and no duplicate interactions. Preserve the full validator report.
- [ ] **Energy offsets and coupling** — Fit R/P state offset(s) and coupling against the chosen reference data, report fit quality and sensitivity, and leave the later `evb_profile` analysis unconfigured until these are supported.
- [ ] **Result/evidence:** `NOT CHECKED` — attach QM region map, path/mechanism evidence, reference-data manifest, parameter table, fit report, and topology validation.

## 4. Endpoint preparation design (genrelax analogue)

- [ ] **Independent endpoint protocol** — Specify separate R and P preparation using their own audited systems. A single mixed-lambda `equilibrate_schedule` is not independent endpoint relaxation and the current relaxation JSON is descriptive only.
- [ ] **Restraint stages** — For each state record restrained atoms, force constants, release schedule, solvent/ion stages, temperature, pressure choice, timestep, equilibration duration, and stopping criteria. Justify settings for this system; template values are planning placeholders.
- [ ] **Endpoint review** — From future run logs/restarts, check energy and temperature stability, active-site geometry, key reactive distances, water placement, proton orientations, and absence of unintended chemistry or structural drift. Use independent starting velocities/replicates where appropriate.
- [ ] **Result/evidence:** `NOT CHECKED` — endpoint protocol review now; attach logs and coordinate checks only after a separately authorized run.

## 5. Mapping FEP design and go/no-go (genfeps analogue)

- [ ] **Manifest contract** — Confirm the chosen custom driver can load the prebuilt, audited R/P systems and restricted QM region. The stock prepare/serialized workflow does not directly satisfy these requirements.
- [ ] **Window plan** — Record the R→P Hamiltonian mixing schedule, seeds/replicates, per-window equilibration and production steps, temperature, timestep, restraints, and output cadence. Lambda is a Hamiltonian mixing weight, not chemical progress. Current values in `fep_manifest.template.json` are unvalidated planning defaults.
- [ ] **Pilot acceptance criteria** — Before expanding sampling, define minimum adjacent-window overlap, stable window estimates across blocks, agreement among independent replicas, acceptable endpoint behavior, and uncertainty reporting. No universal threshold should be treated as passed without inspecting the actual diagnostics.
- [ ] **Analysis scope** — First analyze mapping-FEP overlap and adjacent-window free-energy diagnostics with `analyze_manifest.template.json`. Do not call that an EVB reaction profile. After sampling and reference-based calibration, evaluate the EVB profile separately and report uncertainty and sensitivity.
- [ ] **Result/evidence:** `NOT CHECKED` — attach validated driver/input hashes before run approval; later attach per-window and replica diagnostics.

## Current go/no-go snapshot

**NO-GO for molecular dynamics, mapping FEP, or EVB profile runs.** Structural and parameter preparation is incomplete: there is no validated P-state OpenMM system, no resolved QM-region description, no fitted four-pair chemical reactive force set, no resolution of the R-only auxiliary water geometry term, and no calibrated EVB offset/coupling. The manifests remain review templates. This is a readiness status, not a request to launch anything.
