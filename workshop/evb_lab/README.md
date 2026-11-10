# EVB with OpenMM and Q: laboratory workshop

**30-minute introduction + 30-minute practical**, starting from basic concepts. The current practical uses the Voth-reference-calibrated two-water OpenMM restriction, not the historical toy FEP profile.

- [Editable PowerPoint](EVB_lab_workshop.pptx): 24 talk slides and 5 appendix slides, with notes.
- [Presentation PDF](EVB_lab_workshop.pdf).
- [Speaker notes](SPEAKER_NOTES.md).
- [Hands-on and installation](HANDS_ON.md).
- [Exact settings/files](SETTINGS.md), including separate legacy FEP duration controls.
- [Q/OpenMM comparison](COMPARISON.md).
- [Instructor checklist and answers](FACILITATOR.md).
- [Sources](SOURCES.md) and [validation](VALIDATION.md).

From `Water_Bond_EVB_Test`, with the environment active:

```bash
python scripts/clean_water_results.py
python scripts/water_protocol.py --mode prepare
python scripts/water_protocol.py --mode relax --run
python scripts/water_protocol.py --mode fep --run
python scripts/water_protocol.py --mode diagnose
python scripts/water_protocol.py --mode fit --run
python scripts/water_protocol.py --mode profile --open
```

Voth is the default. `fep` performs dynamics and `profile` estimates the conditional PMF; `fit` independently performs native-reference fitting with 15 optimizer-start combinations. Prepare the first native build before class. Longer MD settings are in `configs/voth_fep.json`; fit starts are in `configs/voth_fit.json`.

The case fixes O positions and the spectator framework; only H2 moves. Coupling-assisted sampling is reweighted with MBAR to the actual variable-coupling EVB target. The 16,800-record pilot had no internal gaps or detected extra-state violations, but one seed is not convergence evidence. This is not full liquid-water MS-EVB. The separate static potential scan remains available through `run_voth_water.py`; it is not a PMF.

See [the method/scope record](../../Water_Bond_EVB_Test/docs/VOTH_REFERENCE_CALIBRATION.md). Current static/native evidence is in `assets/voth_reference_calibration.png` and `data/voth_*`; the staged pilot is in `assets/voth_mapping_fep.png`. Previous toy results were removed. MHETase production remains a separate unfinished task.

## Rebuilding teaching files

Author-only dependencies: `python-docx`, `python-pptx`, `reportlab`, `numpy`, `matplotlib`, `Pillow` and the specified DejaVu Sans fonts. The proposal authoring helper generates the current figure from stored data:

```bash
python WT_OpenMM_Start/scripts/update_water_validation_proposal.py
python workshop/evb_lab/scripts/build_materials.py
```

The first command also refreshes the proposal DOCX/figure; PDF export of the proposal uses LibreOffice separately. Participant execution needs none of these authoring packages.

## Enzyme follow-on practical

The separate [MHETase WT workshop](../mhetase_wt/README.md) uses the neutralized Amber v2 inputs for a short classical endpoint test. This water workshop remains available; its Voth calibration and PMF steps do not supply enzyme reactive parameters.
