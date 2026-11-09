# Water EVB — Voth model

Voth is now the default for the same staged commands. This is a conditional named-proton cluster test: fixed O–O and spectator framework, not full bulk-water MS-EVB.

```bash
conda activate water-evb-trial
cd /home/hp/nayanika/github/EVB_MHETase/Water_Bond_EVB_Test
python scripts/clean_water_results.py
python scripts/water_protocol.py --mode prepare
python scripts/water_protocol.py --mode relax --run
python scripts/water_protocol.py --mode fep --run
python scripts/water_protocol.py --mode diagnose
python scripts/water_protocol.py --mode fit --run
python scripts/water_protocol.py --mode profile --open
```

`fep` runs dynamics; `profile` reweights the actual variable-coupling EVB surface. `fit` independently fits native-reference energies, not a chosen PMF barrier. Missing bins remain gaps.

## Longer sampling

Edit `configs/voth_fep.json`: `production_steps`, `equilibration_steps`, `lambda_windows` or `replica_seeds`. The default is 21 windows, 1,000 equilibration + 8,000 production steps/window, one seed and 0.25 fs. Then rerun the sequence above from cleanup.

## More fit-start combinations

Edit `configs/voth_fit.json`: `initial_amplitudes_kcal_mol` and `initial_energy_origins_kcal_mol`. Defaults try 15 combinations. These are optimizer starts, not target barriers or relative state offsets.

## Native build tools, only if missing

```bash
conda install -c conda-forge cxx-compiler make git
python scripts/water_protocol.py --mode fit --run
```

The first reference fit builds pinned native tools; subsequent fits reuse the cache. Configs and native caches survive result cleanup.

[Method and validation](docs/VOTH_REFERENCE_CALIBRATION.md) · [Workshop](../workshop/evb_lab/README.md) · [Proposal](../WT_OpenMM_Start/project_docs/MHETase_project_proposal_updated.docx)
