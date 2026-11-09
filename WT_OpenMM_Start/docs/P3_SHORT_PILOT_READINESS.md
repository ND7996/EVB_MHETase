# MHETase P3 short-pilot readiness

**Finding:** a short PTase-specific run is the right test before a longer calculation, but the current P3 directory is not runnable for that test yet. The endpoint coordinates and map exist; required OpenMM Systems and EVB reactive parameters do not. Starting the FEP command now will stop at missing files or the builder's parameter gates. No PTase simulation or parameter-generation calculation was run during this inspection.

## What is already available

- Shared-solvent P3 R/P endpoint coordinate candidates and their 84,699-particle atom map in `P3_outputs/solvation_candidate/`.
- A mapped atom ledger in `docs/reaction_state_atom_ledger.md`, including the four net endpoint bond changes and H2 correspondence.
- `scripts/build_p3_mhetase_evb.py`, endpoint-relaxation and mapping-FEP drivers, and analysis scripts.
- Configuration templates in `templates/` for endpoint relaxation, mapping FEP, and alpha/H12 calibration.
- The selected comparison targets: 18.22 kcal/mol from the Pedro-group SMD/Jarzynski estimate and +2.6 ± 0.07 kcal/mol from the Knott QM/MM umbrella calculation. These come from different studies and estimators; the fit record already says so.
- Candidate same-source Ser183 terms and TPA source inventories. These are evidence for review, not production parameters.
- Two RDKit-validated, atom-mapped TPA product SDF inputs have now been generated from the P-endpoint coordinates: one with O3 localized as the carboxylate O⁻ and one with O4 localized as O⁻. Both preserve the same 17-atom order and formal charge −1 e. These are **parameterization inputs**, not generated force-field parameters.

## Why a PTase profile cannot be produced yet

1. **No complete R or P production OpenMM System XML is present.** The P3 coordinate files contain positions and connectivity, not force-field terms. The build runner requires matched, periodic R/P Systems with the same particle inventory and box.
2. **The product force field is incomplete.** The 17 TPA partial charges are unassigned. The regenerated-Ser and peptide-boundary entries are candidate terms only; the product-site audit says 0/28 changed-site atoms have approved product parameter records.
3. **The R disulfide force-field route is unresolved.** The supplied P3 MAE/FFLD graph and endpoint graph differ at five disulfides. Those bonds need a single source-consistent parameter assignment before the R System can be promoted.
4. **The EVB reactive terms are blank.** All four Morse triplets (r0, De, alpha), C/O/H soft-pair terms, and MM/QM cutoffs are null in the parameter template. The 18.22 barrier and +2.6 reaction free energy cannot generate these terms.
5. **The state calibration cannot run before sampling.** The alpha/H12 search grids are empty. The fitter requires at least two independent, source-identical raw FEP replicas; none exist for P3.

The local environment has Psi4, RDKit, OpenMM, and EVBOpenMM. It does not have OpenFF Toolkit/OpenMMForceFields or the P3 FFLD generator. Chimera supplies some AmberTools executables, but not `ffld_server`, `tleap`, or a complete AmberTools setup. Psi4 can calculate quantum energies/ESP; it cannot by itself assign a force-field-compatible TPA and build the matched P3 Systems. Substituting GAFF/RESP or OPLS-AA/M terms into the P3 FFLD/OPLS route would mix force-field families and would not be a correct shortcut.

The parameterization input SDFs are at `mhetase_openmm_inputs/parameterization_inputs/TPA_product_O3_negative.sdf` and `TPA_product_O4_negative.sdf`; the audit and input notes are beside them. They were constructed from the P3 product PDB's mapped atom names and CONECT graph, with chemically explicit carboxylate bond-order alternatives. They still need geometry/microstate review and a compatible parameter generator.

## Exact project files and their current role

| File | Role | Current state |
|---|---|---|
| `P3_outputs/solvation_candidate/mhetase_P3_R_solvated_coordinates_candidate.pdb` | R coordinates | Candidate coordinates; no production System |
| `P3_outputs/solvation_candidate/mhetase_P3_P_solvated_coordinates_candidate.pdb` | P coordinates | Candidate coordinates; no production System |
| `P3_outputs/solvation_candidate/mhetase_P3_R_to_P_solvated_coordinate_map.json.gz` | R/P atom map | Available and audited |
| `mhetase_openmm_inputs/qm_region_P3_candidate.json` | Reactive-region partition for EVB force construction | Available; it does not run QM |
| `docs/P3_TPA_parameter_transfer_candidate.json` | Mapped TPA source inventory | No product TPA assignment |
| `docs/P3_product_ser_same_source_parameter_candidate.json` | Ser183 term candidate | Candidate; not full-system approved |
| `templates/p3_evb_parameter_fit_record.template.json` | Four Morse, soft-pair, cutoffs, alpha/H12 and validation record | Intentionally unfilled; not runnable |
| `templates/p3_endpoint_relaxation_run.template.json` | Endpoint minimization/equilibration | Requires R/P System XML paths and reviewed stage durations |
| `templates/p3_mapping_fep_run.template.json` | Replica mapping FEP | Null sampling values and missing production Systems |
| `templates/p3_alpha_h12_calibration.template.json` | Alpha/H12 calibration targets and search | No grid or raw replica records |

## The short test to use once the chemistry inputs exist

Use the same 84,699-particle P3 R/P model, with a deliberately short pilot schedule. Keep two independent replicas and a coarse endpoint-to-endpoint lambda schedule for the first execution check. Use a conservative timestep no larger than 0.5 fs initially, then benchmark on the actual OpenMM platform before selecting an overnight step budget. Save raw per-window diabatic energies and the mapped geometry diagnostics. The two replicas should use the same endpoint/System/map/parameter/config hashes and distinct seeds.

The first pilot's purpose is to test: (a) both endpoints build and remain stable, (b) every lambda window returns finite energies, (c) the raw records can be analyzed over alpha/H12, and (d) mapped C1–water O, C1–Ser O1, water O–H2, His NE2–H2, Ser O1–H2, and C1–O2 distances can be inspected. It will be an **initial exploratory profile**, not a converged barrier or a validated reproduction of the paper mechanism. A short trajectory may leave energy-gap bins unresolved; a profile must preserve those gaps rather than smoothing them away.

For that reason, a four-file pilot config pack has been staged under `runs/configs/`: `p3_endpoint_relaxation_short_pilot.json`, `p3_mapping_fep_short_pilot.json`, `p3_alpha_h12_short_pilot.json`, and `p3_evb_parameter_fit_record.json`. The first two remain status-blocked, and the parameter record intentionally retains null reaction terms. The proposed FEP schedule is 11 windows, 300 K, 0.5 fs, 5 ps equilibration and 50 ps production per window, two seeds (101, 202), and a 0.5 ps sample/trajectory cadence. The calibration file has a coarse alpha/H12 search grid and the already declared comparison targets. These settings define a **pilot plan**, not a run authorization, validated Hamiltonian, or promise of an overnight wall time; actual speed depends on the user's hardware, and the exploratory histogram may remain incomplete.

## Parameter-generation route needed before the pilot

The active route documented for P3 is one consistent P3 FFLD-derived OPLS family. The files currently contain source inventories but no FFLD executable or complete product assignment. Obtain a compatible FFLD/OPLS parameterization tool or explicitly approve a separately rebuilt Amber/GAFF route. Do not combine Amber/GAFF output with the present P3 OPLS systems. Then:

1. Generate a complete, source-recorded P3 R assignment including all five disulfides; build and audit the R System.
2. Generate complete TPA product atom charges and bonded/nonbonded terms from a force-field-compatible tool; review the O3/O4 resonance alternatives and net charge −1 e.
3. Complete regenerated Ser183, peptide boundary/CMAP, exceptions and 1–4 terms; assemble and audit the matched P System.
4. Obtain method-matched reactive reference data for the four endpoint bond pairs, fit/review their Morse and soft-pair terms, and populate the parameter record with provenance.
5. Run endpoint relaxation, then the two-replica short mapping-FEP pilot. Fit alpha/H12 only after finite, source-identical raw replicas are available.

See `docs/P3_OPENMM_EVB_LINUX_WORKFLOW.md` for the full build and execution sequence. The commands in that guide are exact for the scripts, but its null templates must first be populated with reviewed files. An overnight wall-clock promise cannot be made until a one-window performance benchmark is measured on the user's actual CPU/GPU and the full Systems exist.

## Mechanism figures

- `project_docs/figures/MHETase_deacylation_mechanism.svg` — mapped reactant/product atom identities and the proposed water → His528 → Ser225 proton relay; marks the transient tetrahedral/oxyanion region and limits of the current two-state adapter.
- `project_docs/figures/MHETase_deacylation_reference_profile.svg` — literature barrier and reaction free-energy context, clearly labelled as a schematic rather than an EVB result.

Primary references: Platero-Rochart et al., *J. Chem. Inf. Model.* (2023), DOI 10.1021/acs.jcim.3c00772; Knott et al., *PNAS* (2020), DOI 10.1073/pnas.2006753117.

## Software-only check available now

To check installation and the EVBOpenMM code path before the MHETase parameter build, use the packaged EVBOpenMM example/fixture or the prepared two-water toy workflow. The latter tests basic state mapping and FEP execution only: its chemistry is isolated two-water autoionization and its illustrative parameters are not MHETase or a validated bulk-water model. A successful software smoke test is not evidence that the P3 force field or mechanism is ready.
