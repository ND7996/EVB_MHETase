# Amber lane for the wild-type MHETase EVB project

This folder contains a separate Amber-compatible parameter lane for the two mapped endpoints of MHETase deacylation. It uses Amber ff14SB for the protein, TIP3P water, GAFF2 terms for the modified Ser–TPA reactant and TPA product, and Psi4 RESP fragment charges. Keep this lane internally consistent; do not mix its endpoint terms with the OPLS-AA/FFLD lane.

## Current status

The archive supplied two OpenMM endpoint Systems. Both are included here as gzip-compressed OpenMM XML to keep the GitHub checkout small. Their uncompressed XMLs are about 23.6 MB each; the compressed pair is about 2.5 MB. The existing matched-solvent coordinate files and atom map are in `../inputs/coordinates/`.

A static audit with OpenMM 8.5.1 confirmed that both XMLs deserialize, each has 84,699 particles matching its PDB, and the explicit R-to-P map is a complete bijection over all particles. Mapped masses match; 22 mapped atoms change charge and 3 change Lennard-Jones parameters. The endpoint total charge is −10 e in each state. The PDBs do not have identical particle-index order at the changed Ser/TPA region, so any comparison or EVB construction must use the explicit atom-identity map rather than compare raw particle indices.

These are candidate endpoint Systems, not production-ready simulation inputs. Both structures have the same periodic 9.613 nm cubic box and PME cutoff of 1.0 nm, but neither contains neutralizing counterions. The supplied archive’s force checks report maximum forces of about 152,849 kJ mol⁻¹ nm⁻¹ including solvent and 6,489 kJ mol⁻¹ nm⁻¹ after excluding water, with RMS non-water forces around 1,358–1,360 kJ mol⁻¹ nm⁻¹. Those force results were already in the archive; the static audit did not calculate energies or forces. They indicate that the starting coordinates need investigation and careful minimization before dynamics. The AmberTools LEaP log also has two warnings about missing sp² improper torsion types for the aromatic group; resolve their treatment before calling the ligand parameterization reviewed.

The four reactive Morse triplets in `p3_evb_parameter_record_AMBER_candidate.json` are first-pass estimates. Their equilibrium distances and curvatures are internally consistent with the endpoint force-field bond lengths/constraints and harmonic terms. Their dissociation energies are gas-phase Psi4 fragment electronic energies, not protein-embedded reaction-path fits.

| Reactive pair | r0 (nm) | De (kJ mol⁻¹) | α (nm⁻¹) | Current assessment |
|---|---:|---:|---:|---|
| Break C1–O1 | 0.13621 | 450.4 | 18.07 | Candidate; gas-phase fragment De |
| Break water O–H2 | 0.09572 | 507.9 | 21.34 | Candidate; gas-phase fragment De |
| Form C1–water O | 0.13556 | 499.1 | 17.35 | Candidate; gas-phase fragment De |
| Form Ser O1–H2 | 0.09600 | 449.6 | 22.69 | Candidate; gas-phase fragment De |

The record is correctly marked `morse_prefit_candidate_INCOMPLETE_not_runnable`: C/O/H soft-pair values, EVB cutoffs, and the later state offset α and coupling H12 are incomplete. The proposed transient His528–H bond is not an explicit EVB pair in the current four-pair endpoint map, so path fidelity still needs evidence.

**Do not start production MD, mapping-FEP, or EVB sampling from these files yet.** A conventional restrained minimization is the next preparation calculation only after the charge/ion setup, LEaP warnings, and starting geometry have been reviewed. No simulation was run during this integration.

## Files

- `systems/mhetase_AMBER_R_system.xml.gz`, `systems/mhetase_AMBER_P_system.xml.gz` — endpoint OpenMM Systems.
- `systems/charges_R.npy`, `systems/charges_P.npy` — charge sidecars; checked against their Systems.
- `systems/masses_R.npy`, `systems/masses_P.npy` — mass sidecars; the P sidecar was refreshed from the final P System because the archive copy predated a small mass harmonization.
- `systems/build_report.json`, `systems/force_check*.json`, `systems/force_check*.log` — supplied build/force reports. The large forces are a run-readiness blocker.
- `params/MHETase_SMT_TPA_gaff2.xml`, `params/*.mol2`, `params/*.frcmod`, `params/*.prmtop`, `params/*.inpcrd`, `params/leap.log` — fragment force-field inputs and AmberTools provenance.
- `frag/SMT_resp.json`, `frag/TPA_resp.json`, `frag/*_psi4.out` — RESP data and fragment QM output.
- `reactive/bde_results.json`, `reactive/bde_summary.json`, `reactive/bde_psi4.out`, `reactive/bde_run.log` — gas-phase dissociation calculations used for the candidate Morse depths.
- `p3_evb_parameter_record_AMBER_candidate.json` — explicit parameter record; not runnable until the missing EVB terms and reviews are supplied.
- `static_audit.json`, `scripts/audit_amber_lane_systems.py` — reproducible static XML/mapping audit. It does not create an OpenMM Context or evaluate forces.

## Linux: expand the Systems and repeat the static audit

From a Linux clone, set `PROJECT_ROOT` to the `WT_OpenMM_Start` directory:

```bash
export PROJECT_ROOT="$HOME/src/EVB_MHETase/WT_OpenMM_Start"
export RUN_ROOT="$PROJECT_ROOT/runs"
mkdir -p "$RUN_ROOT/systems"
gzip -dc "$PROJECT_ROOT/amber_lane/systems/mhetase_AMBER_R_system.xml.gz" > "$RUN_ROOT/systems/R_system.xml"
gzip -dc "$PROJECT_ROOT/amber_lane/systems/mhetase_AMBER_P_system.xml.gz" > "$RUN_ROOT/systems/P_system.xml"
python "$PROJECT_ROOT/amber_lane/scripts/audit_amber_lane_systems.py" \
  --project-root "$PROJECT_ROOT" \
  --output "$RUN_ROOT/systems/amber_lane_static_audit.json"
```

The expanded XML files are working copies under `runs/`, which is excluded from Git. The audit checks deserialization, particle counts, PDB correspondence, the complete atom map, total charge, mapped mass/charge/Lennard-Jones differences, and box/cutoff metadata. A successful static audit is not a force-field or EVB validation.

## What must happen before an endpoint trial

1. Confirm the force-field lane with the supervisor. Review the modified-residue charge assignment and the two aromatic improper warnings in `params/leap.log`.
2. Add an explicit, matched neutralizing-ion/salt setup to R and P, or document and justify another electrostatic treatment. Map every added common ion identically in both states. The current P3 map validator only permits water extensions, so update it deliberately if ions are added; do not silently append particles.
3. Inspect the high-force starting contacts and protein/solvent geometry. Prepare a restrained minimization plan, then minimize and review energy, force, bond geometry, water integrity, and active-site distances before any endpoint MD. Do not use the archived force-check values as evidence that minimization has passed.
4. Generate or obtain method-documented QM/QM-MM scans for the mapped reactive pairs and coupled reaction path. Reassess the gas-phase Morse depths and the two-state representation against water attack, Ser cleavage, the His528 proton relay, and C1–O2 valence change.
5. Supply reviewed C/O/H soft-pair values and compatible cutoffs. Only then can the Amber-enabled builder create a pre-calibration EVB force scaffold. Mapping-FEP follows the scaffold and prepared endpoints; α and H12 are fitted later from the raw profile against the selected literature comparison targets.

The published 18.22 kcal mol⁻¹ barrier and +2.6 ± 0.07 kcal mol⁻¹ reaction free energy are separate comparison targets from different studies. Neither provides the missing Morse curves, soft-pair values, or EVB coupling.

## EVB scaffold command after all gates pass

The updated project builder has a separate Amber14/Lorentz–Berthelot branch. It is syntax/import checked, but it has not built a scaffold. After the endpoints have been neutralized and re-mapped, the starting geometries have passed reviewed minimization, the reactive parameters/cutoffs have been filled from reviewed references, and the record status is set to `reactive_parameters_ready`, run from Linux:

```bash
python "$PROJECT_ROOT/scripts/build_p3_mhetase_evb.py" \
  --r-pdb "$PROJECT_ROOT/inputs/coordinates/mhetase_P3_R_solvated_coordinates_candidate.pdb" \
  --p-pdb "$PROJECT_ROOT/inputs/coordinates/mhetase_P3_P_solvated_coordinates_candidate.pdb" \
  --r-system "$RUN_ROOT/systems/R_system.xml" \
  --p-system "$RUN_ROOT/systems/P_system.xml" \
  --mapping "$PROJECT_ROOT/inputs/coordinates/mhetase_P3_R_to_P_solvated_coordinate_map.json.gz" \
  --parameters "$PROJECT_ROOT/amber_lane/p3_evb_parameter_record_AMBER_candidate.json" \
  --output "$RUN_ROOT/systems/evb_scaffold.xml" \
  --precalibration
```

This is a future build command, not runnable with the current incomplete record. Adding ions also requires updating the builder's map-size gate and validating common-ion mapping. The command builds a force scaffold only; it does not run minimization, FEP or EVB sampling.
