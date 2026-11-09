# Retired toy mapping workflow

The previous toy FEP/profile/coupling-scan results have been removed from the current checkout. Their earlier versions remain in Git history. The old protocol code/configs are retained for regression and method-development context; they do not run the new Voth model.

For a fresh reference-calibrated run, follow the main [README](../README.md). Do not reuse old FEP data, toy fitted constants or a 20/30 kcal/mol target in the new backend. The current coordinate-scan settings are in `configs/voth_water_scan.json` and do not request molecular dynamics.
