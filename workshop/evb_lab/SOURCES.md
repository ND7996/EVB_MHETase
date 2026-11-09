# Sources and figure/data provenance

## EVB, Q and OpenMM

- Warshel, A.; Weiss, R. M. J. Am. Chem. Soc. 102, 6218–6226 (1980): foundational EVB paper.
- Åqvist, J.; Warshel, A. Chem. Rev. 93, 2523–2544 (1993), and Kamerlin, S. C. L.; Warshel, A. WIREs Comput. Mol. Sci. 1, 30–45 (2011): EVB background reviews.
- Marelius et al. “Q: a molecular dynamics program for free energy calculations and empirical valence bond simulations in biomolecular systems,” J. Mol. Graph. Model. 16, 213–225 (1998), [DOI 10.1016/S1093-3263(98)80006-5](https://doi.org/10.1016/S1093-3263(98)80006-5).
- [Q6 README and manual](https://github.com/qusers/Q6/tree/d993af2a20623fcf9dc867341fb6902d395c0ec9), actually inspected at this revision. Supports the documented Qprep/Qdyn/Qfep, boundaries, mapping/coupling and multistate comparison. No Q/OpenMM equivalence run is claimed.
- Eastman et al. “OpenMM 7: Rapid development of high performance algorithms for molecular dynamics,” PLoS Comput. Biol. 13, e1005659 (2017), [DOI 10.1371/journal.pcbi.1005659](https://doi.org/10.1371/journal.pcbi.1005659). Background architecture paper, not the installed version.
- [OpenMM user guide](https://docs.openmm.org/latest/userguide/) is the canonical installation/API reference; its site returned proxy 403 during preparation. Runtime validation uses OpenMM 8.6.1/Python 3.12.
- [EVBOpenMM source](https://github.com/Martin-Floor/EVBOpenMM/tree/dedf301eb9b0021a4be200327cea53f5b7f034c6), inspected and installed for the legacy workflow/shared helpers. The current Voth force kernel is an independent direct OpenMM implementation, not a claim that a full bulk MS-EVB model is a built-in EVBOpenMM feature.

## Selected Voth reference

- [Official Voth-group RAPTOR source](https://github.com/uchicago-voth/raptor/tree/4e6d4f8081887fff973861fcb846540579de9547), commit `4e6d4f8081887fff973861fcb846540579de9547`. README, manual, installation files and native parameter/force sources were retrieved and inspected. The current work also builds and runs the native implementation.
- Native source parameters: `tests/1H3O_256Wat/{evb_single.par,bond_coeff.inp,pair_coeff.inp}`; repulsion and coupling equations: `EXTRA-RAPTOR/{EVB_rep_hydronium.cpp,EVB_offdiag_pt.cpp}`. File hashes are stored and verified in `inputs/voth_msevb32_cluster_parameters.json`.
- The README cites Kaiser et al., “Molecular Dynamics Simulation of Complex Reactivity with the Rapid Approach for Proton Transport and Other Reactions (RAPTOR) Software Package,” J. Phys. Chem. B 128, 4959–4974 (2024), and Yamashita et al., “Computationally Efficient Multiconfigurational Reactive Molecular Dynamics,” J. Chem. Theory Comput. 8, 4863–4875 (2012). These bibliography entries were checked in the official README; publisher full papers were not independently retrieved.
- Native repulsion-source comments identify the related equations at J. Phys. Chem. B 112, 467 (2008) and the midpoint-coordinate correction at 112, 7146 (2008). The implementation follows the pinned code, not an unverified transcription of a paper table.
- Voth, “Computer simulation of proton solvation and transport in aqueous and biomolecular systems,” Acc. Chem. Res. 39, 143–150 (2006), [DOI 10.1021/ar0402098](https://doi.org/10.1021/ar0402098), supplies background. The tested EVB3.2 parameter variant is taken from the versioned native source, not assigned to that review's publication date.
- Native engine is LAMMPS `stable_23Jun2022`, commit `7d5fc356fefa1dd31d64b1cc856134b165febb8a`. A single-complex gas cut-pair initializer compatibility patch is explicitly recorded; coefficients are unchanged and upstream's gas-mode warning remains. Full bulk/SCI support is not inferred from it.

See [VOTH_REFERENCE_CALIBRATION.md](../../Water_Bond_EVB_Test/docs/VOTH_REFERENCE_CALIBRATION.md) for actual fitting, held-out energy/force checks, geometry-dependent results and limits. It is model-reference calibration, not experimental cluster calibration or complete liquid-water OpenMM validation.

## Other literature and access limits

Asmis et al., “Gas-Phase Infrared Spectrum of the Protonated Water Dimer,” Science 299, 1375–1377 (2003), [DOI 10.1126/science.1081634](https://doi.org/10.1126/science.1081634), is a separate spectroscopy reference. Publisher/DOI/attempted author-copy requests returned proxy 403. No spectral table or experimental numerical target from it has been independently checked or fitted here.

Guthrie, JACS 118, 12886–12890 (1996), [DOI 10.1021/ja9618614](https://doi.org/10.1021/ja9618614), was suggested in earlier supervisor comments for intrinsic proton-transfer barriers. Its SI table remains unverified here and is not used as a universal target for the isolated cluster. Hynes-specific numerical references were not selected without checking a source. The present implemented route is Voth's versioned model.

## Figures and data

- `assets/evb_mixing.png`: analytic two-state teaching curves in arbitrary units, not an MD free energy.
- `assets/window_overlap.png`: schematic distributions, not observed histograms.
- `assets/mechanism.png`: labeled diabatic bond descriptions from the repository; not proof of physical endpoint basins.
- `assets/voth_reference_calibration.png`: original plot of the recorded Voth-restriction potential slices, generated by `WT_OpenMM_Start/scripts/update_water_validation_proposal.py`. Curves are referenced to their own slice minima and show the true delta zero. They are not PMFs or spectra.
- `data/voth_*`: copies of current calibration/scan/validation evidence from `Water_Bond_EVB_Test/docs/validation/voth_calibration`. Native training and held-out coordinates/energies/forces and serialized XML are in that original folder.

All new figures are generated locally from equations or recorded data, not copied publisher figures. The source build retains upstream licenses; no native force-field code distribution is substituted for its source/provenance record.

## Enzyme status

[Repository overview](../../README.md) and [Amber-lane preparation record](../../WT_OpenMM_Start/amber_lane/README.md) define current MHETase readiness. Native water-model reference matching does not parameterize or validate enzyme chemistry. PETase and MHETase are distinct enzymes.

Previous toy profiles/coupling scans and their result figures were removed from the current checkout at the user’s request. They remain in earlier Git revisions; only the new Voth-reference calibration fixtures/figures are bundled now.
