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

With the working environment active, from `Water_Bond_EVB_Test`:

```bash
python scripts/run_voth_water.py --open
```

This replays the checked calibration, performs constrained proton-sharing scans and opens the SVG. It needs no native compilation, prior FEP data, GPU, Q or Matplotlib. To repeat actual native-reference fitting, prepare `python scripts/calibrate_voth_water.py --open` before class; its first run builds pinned RAPTOR/LAMMPS and needs Git, make, C++ and network access.

The new model reproduces native energies and forces at checked geometries. It shows a shared-proton minimum at 0.24 nm and a ~2.542 kcal/mol potential-slice height at 0.27 nm, with strong O–O dependence. This is **implementation/reference calibration**, not experimental cluster calibration or a complete bulk-water OpenMM model. The native gas comparison uses a documented compatibility patch. See [the full calibration/scope record](../../Water_Bond_EVB_Test/docs/VOTH_REFERENCE_CALIBRATION.md).

Saved current results are in `assets/voth_reference_calibration.png` and `data/voth_*`. Previous toy coupling/FEP results were removed; only the current Voth reference/scan evidence is bundled. MHETase production is not ready.

## Rebuilding teaching files

Author-only dependencies: `python-docx`, `python-pptx`, `reportlab`, `numpy`, `matplotlib`, `Pillow` and the specified DejaVu Sans fonts. The proposal authoring helper generates the current figure from stored data:

```bash
python WT_OpenMM_Start/scripts/update_water_validation_proposal.py
python workshop/evb_lab/scripts/build_materials.py
```

The first command also refreshes the proposal DOCX/figure; PDF export of the proposal uses LibreOffice separately. Participant execution needs none of these authoring packages.
