# Sources and scope

- Input source: `MHETase_amber_lane_R_P_systems_v2.zip`; extracted files and SHA-256 hashes are recorded in [input_merge.json](../../WT_OpenMM_Start/amber_lane/provenance/input_merge.json). The larger uploaded merged ZIP was not inspected because of the transfer limit.
- Active scientific/implementation scope: [WT run guide](../../WT_OpenMM_Start/README.md), [Amber inventory](../../WT_OpenMM_Start/amber_lane/README.md), serialized input Systems, and the explicitly incomplete reactive parameter record.
- OpenMM installation, platforms, constraints, minimization and reporters: [OpenMM documentation](https://docs.openmm.org/latest/userguide/).
- Amber ff14SB: Maier et al., *J. Chem. Theory Comput.* **11**, 3696–3713 (2015), [DOI:10.1021/acs.jctc.5b00255](https://doi.org/10.1021/acs.jctc.5b00255). A force-field citation does not validate the custom SMT/TPA fragment parameters.
- TIP3P: Jorgensen et al., *J. Chem. Phys.* **79**, 926–935 (1983), [DOI:10.1063/1.445869](https://doi.org/10.1063/1.445869).
- Q/OpenMM and EVB background: retained in the existing [water-workshop sources](../evb_lab/SOURCES.md). No Q simulation or Q/OpenMM numerical equivalence test is claimed in the enzyme practical.

The presentation is a protocol lesson. It includes no generated enzyme trajectory, reaction free-energy profile or fitted enzyme barrier. Rebuild slides using `python workshop/mhetase_wt/scripts/build_materials.py`; building teaching files requires python-pptx, reportlab and the DejaVu Sans fonts, which are not needed by workshop participants to run MD.

The later `amber_lane.zip` and uploaded Amber builder/validation scripts are recorded in [evb_trial_input_merge.json](../../WT_OpenMM_Start/amber_lane/provenance/evb_trial_input_merge.json). Trial soft-pair values are library defaults, not new literature-fitted MHETase parameters. Mechanical repairs and their tests are in `WT_OpenMM_Start/scripts/amber_lane/` and `tests/test_wt_evb_trial.py`.
