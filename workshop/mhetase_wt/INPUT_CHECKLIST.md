# What is present, and what is still needed?

## Initial short classical test: supplied

- R acyl-enzyme and P regenerated-Ser/TPA structures, original and partially minimized coordinates.
- Complete serialized classical endpoint Systems, including masses, charges, bonded/LJ terms and exclusions.
- Internally consistent Amber ff14SB/TIP3P/GAFF2/Psi4-RESP family.
- Explicit water, 10 common Na+ ions, neutral charge and matched periodic box.
- 84,679-pair explicit bijective map, including changed ligand identities and ions; mapped masses match.
- Restrained PME minimization/NVT runner, short settings, Conda definition and input audit.

You need a working OpenMM platform and enough memory to hold the protein/solvent system. There is no native build step. Endpoint execution does not need to regenerate the uploaded fragment parameters.

## EVB/FEP: not supplied or not validated

- Fitted/reviewed C/O/H soft-pair C/a parameters and a compatible QM-region nonbonded cutoff. The later archive supplies only default trial values and proposed 1.0 nm cutoffs.
- Validated reactive Morse/path data for this enzyme environment; current Morse depths are gas-phase first-pass candidates.
- Evidence that the selected states capture His528 proton relay and C1–O2 valence changes; the current four-pair endpoint adapter has no transient His–H pair.
- Ion-aware mapping/count support and numerical validation of the Amber EVB scaffold. The old builder assumes 84,699 particles and water-only map extensions; these inputs have 84,679 particles.
- Prepared/equilibrated endpoints, adequate FEP overlap/repeats, then method-justified state offset/coupling calibration.
- Scientific review of charge/protonation and aromatic improper assumptions.

The α/H12 values and water-test settings do not supply the missing enzyme reactive terms.

## Future lab starting structures

Changing only coordinates is safe only when the exact parameterized atom identities/order, connectivity, protonation, solvent/ion inventory and box remain compatible. Otherwise rebuild both Systems and the map, preserve a consistent parameter family, repeat input/force/geometry checks, and then minimize. A PDB alone cannot parameterize a new ligand or an altered acyl-serine residue.

The supplied case is MHETase deacylation. A different PTase/PETase requires its own inputs and reaction model.

## Archive access

The integrated input source is `MHETase_amber_lane_R_P_systems_v2.zip`. The larger `MHETase_WT_OpenMM_Start_merged_amber_lane.zip` exceeds the tool's 32 MiB transfer limit and was not inspected. No claim about its additional contents is made. The extracted input manifest is in `WT_OpenMM_Start/amber_lane/provenance/input_merge.json`.

The repaired exploratory adapter and `run_wt_evb_trial.py` now provide an explicit provisional execution path, including native restoration of unshared constraints. This supersedes the software count/ion blocker for that trial only; the older gated builder is unchanged. The 3-window smoke configuration is not adequate physical sampling.
