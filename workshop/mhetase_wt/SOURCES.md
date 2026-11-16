# Sources

- Supplied Gaussian/Amber lab files in `WT_OpenMM_Start/`: source hashes, actual executed checks and limitations are in [lab_executed_checks.json](../../WT_OpenMM_Start/docs/lab_executed_checks.json).
- [Structure audit](../../WT_OpenMM_Start/docs/lab_structure_audit.json), checked against [6QZ4](https://www.rcsb.org/structure/6QZ4).
- [OpenMM documentation](https://docs.openmm.org/latest/userguide/): PME, custom forces, minimization, integration and trajectory reporters.
- ff14SB: [Maier et al.,2015](https://doi.org/10.1021/acs.jctc.5b00255).
- TIP3P: [Jorgensen et al.,1983](https://doi.org/10.1063/1.445869).
- [Kemp workshop](../kemp_evb/README.md): EVB matrix, Q6/EVBOpenMM differences, actual short native results and replica uncertainty, with linked papers/data.

The new Gaussian jobs demonstrate MK/ESP calculation, not proven RESP provenance or a complete reaction reference. Force-field citations do not validate the custom fragments or their transfer to a reactive enzyme model. Build teaching files with `python workshop/mhetase_wt/scripts/build_materials.py` (python-pptx/reportlab/fonts are instructor build dependencies, not MD dependencies).
