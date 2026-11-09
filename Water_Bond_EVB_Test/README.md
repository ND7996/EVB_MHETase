# Voth-reference-calibrated two-water model

From your existing checkout, run:

```bash
conda activate water-evb-trial
cd /home/hp/nayanika/github/EVB_MHETase/Water_Bond_EVB_Test
python scripts/clean_water_results.py
python scripts/calibrate_voth_water.py --open
```

The cleanup removes previous generated results and keeps local configs/native build caches. Calibration builds the reference once, fits against native energies, checks held-out energies and forces, then opens the new proton-sharing plot. This is a seven-atom Voth-model restriction, not a bulk-water free-energy calculation.

## Build tools, only if missing

```bash
conda install -c conda-forge cxx-compiler make git
python scripts/calibrate_voth_water.py --open
```

## Run the checked model without repeating calibration

```bash
python scripts/run_voth_water.py --open
```

## Change the scan

Edit `configs/voth_water_scan.json`, then run:

```bash
python scripts/run_voth_water.py --open
```

[Model, reference and validation](docs/VOTH_REFERENCE_CALIBRATION.md) · [Workshop](../workshop/evb_lab/README.md) · [Proposal](../WT_OpenMM_Start/project_docs/MHETase_project_proposal_updated.docx)
