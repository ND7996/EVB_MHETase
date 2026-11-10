# Active Amber v2 inputs for short WT MHETase endpoint runs

Use [the main README](../README.md) for Conda installation and the short-run commands. The canonical files for the new runner are in **`inputs/`**, merged from `MHETase_amber_lane_R_P_systems_v2.zip`. The larger merged ZIP could not be inspected because it exceeds the 32 MiB transfer limit.

| Input | Purpose |
| --- | --- |
| `inputs/R_system.xml.gz` | Fully parameterized classical acyl-enzyme reactant, including rigid TIP3P reactive water. |
| `inputs/P_system.xml.gz` | Fully parameterized classical regenerated-Ser/TPA product. |
| `inputs/R_start.pdb.gz`, `inputs/P_start.pdb.gz` | Supplied partially minimized starting coordinates; the short runner continues PME minimization. |
| `inputs/R_initial.pdb.gz`, `inputs/P_initial.pdb.gz` | Original neutralized coordinate inputs, retained for rebuilding and inspection. |
| `inputs/R_flexible_reactive_water_system.xml.gz` | Candidate with the reactive water H–H constraint replaced by an angle; retained for future EVB work, not the default classical run. O–H constraints remain. |
| `inputs/R_to_P_atom_map.json.gz` | Complete atom-identity mapping, including the 10 common Na+ ions. |
| `inputs/ion_placement.json` | Ion-placement provenance; neutralization only, not physiological added salt. |
| `configs/wt_short.json` | Active restrained classical short-run settings. |
| `params/`, `frag/`, `reactive/` | Existing classical fragment terms, RESP/QM provenance and first-pass Morse candidates. No regeneration needed for the endpoint test. |
| `p3_evb_parameter_record_AMBER_candidate.json` | Incomplete reactive EVB record; never used as a readiness gate for plain classical MD. |
| `provenance/input_merge.json` | Input hashes, source paths, included/excluded scope and upload-access limitation. |

Both endpoints have **84,679 particles**, near-zero total charge, **10 Na+**, PME with a **1.0 nm** real-space cutoff and a **9.613 nm** cubic periodic box. The R-to-P map is bijective and mapped masses agree. R has 25,527 water residues; P has 25,526 because attacking-water atoms become part of the product/Ser. The atom count remains identical. R/P particle order differs in the changed region; direct index-by-index comparison is invalid.

The lane is **Amber ff14SB + TIP3P + GAFF2/Psi4-RESP**. The serialized OpenMM Systems are sufficient for classical endpoint MD. They are not an EVB Hamiltonian. A short finite-energy run is an execution check, not a chemical or force-field validation.

The upload's product mass sidecar was stale by up to **0.00057 Da** after mass harmonization. It is not used or imported into the active lane: the XML masses are authoritative. The input audit reads both Systems directly and checks mapped masses.

## Historical material

`systems/`, `static_audit.json` and `scripts/audit_amber_lane_systems.py` describe the earlier **84,699-particle, net −10 e, no-counterion** candidate in `../inputs/coordinates/`. They are retained as historical provenance and are not the v2 short-run inputs. The audit used by the current README is `../scripts/run_wt_short.py --mode audit`.

Uploaded notes under `provenance/upload_v2_*` are preserved source documents, including statements about software availability at archive creation. The project already has a partial Amber EVB builder route; the current blockers are ion-aware mapping/count support, incomplete reactive terms and reaction-model validation. Source notes do not supersede the current instructions.

## What is not ready

C/O/H soft-pair C/a values, a compatible QM-region cutoff, fitted state offset/coupling and enzyme-path validation remain missing. The MM cutoff is supplied. Morse terms are gas-phase first-pass estimates, not validated protein-embedded reaction curves. The proposed His528 proton relay and transient C1–O2 valence response are not established by the four mapped endpoint bond changes. Aromatic improper/charge assumptions still need scientific review.

Run the classical pilot to inspect preparation, not to generate a reaction barrier. Do not use the old EVB builder commands directly on the new ion-containing inputs.

## Separate exploratory EVB inputs

`exploratory_inputs/` contains the later archive's neutralized R/P Systems with two additional ipso-improper torsions per state and its candidate EVB record. `params/MHETase_SMT_TPA_gaff2_v2_ipso_improper.xml` supplies the matching force-field correction. These do not silently replace the classical inputs in `inputs/`.

The record includes provisional default soft-pair values and proposed equal 1.0 nm cutoffs in separately named fields; the reviewed fields remain unset. `../scripts/run_wt_evb_trial.py` selects them only with `--allow-provisional`, builds the repaired Amber scaffold, and can run a tiny three-window mapping test. It does not generate a fitted EVB profile. See the main README for commands, limitations and the source merge manifest in `provenance/evb_trial_input_merge.json`.
