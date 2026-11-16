# Current input coverage

Present and exercised: new Gaussian optimization/ESP logs, STP/STM/TPA libraries/frcmods, dry R/P structures, graph mapping, namespaced lab terms with ff14SB backbone interfaces, shared neutral TIP3P solvent, complete 84,829-pair map, OpenMM preparation/check/short-run code and DCD/energy reporters.

Review before physical interpretation: absent calcium versus 6QZ4; intended pH and monoanionic TPA; MK/ESP versus undocumented subsequent RESP fit; capped-fragment mapping provenance; residual forces and incomplete minimization/equilibration. The 18-atom TPA xTB XYZ is excluded from the 17-atom Gaussian charge mapping.

For reactive EVB: consistent state chemistry and His proton relay, validated reaction geometries, reactive bonded/nonbonded terms, same-model reference calibration, equilibrated window overlap and independent replica uncertainty. The new STM intermediate requires corresponding His protonation/charge balance and is not silently substituted into the 25-atom acyl endpoint.

See the [full lab audit](../../WT_OpenMM_Start/docs/LAB_GAUSSIAN_AMBER_AUDIT.md). The older prebuilt Psi4 and OPLS routes are separate; their trial parameters are not validation of the new lab model.
