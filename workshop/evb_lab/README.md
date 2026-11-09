# EVB with OpenMM and Q: laboratory workshop

A **30-minute introductory talk and 30-minute practical** for laboratory researchers. No previous EVB experience is assumed; basic terminal use helps. Complete installation before the session.

- [Editable PowerPoint](EVB_lab_workshop.pptx) — 24 talk slides and 5 appendix slides, with embedded speaker notes.
- [Presentation PDF](EVB_lab_workshop.pdf) — share or present without PowerPoint.
- [Speaker notes](SPEAKER_NOTES.md) — explanations, caveats and timing.
- [Hands-on instructions and installation](HANDS_ON.md) — commands, expected output, troubleshooting and saved-result fallback.
- [Exactly which file and parameters to change](SETTINGS.md) — longer simulations, windows, replicas and recording frequency.
- [Q versus OpenMM comparison](COMPARISON.md) — differences in workflow, model conventions and validation.
- [Instructor checklist and answer key](FACILITATOR.md).
- [References and evidence](SOURCES.md).
- [Validation record](VALIDATION.md) — practical rerun and artifact checks.

The practical uses the existing **seven-atom symmetric H5O2+ exchange software test**, one replica, Reference platform. It needs no GPU, Q installation, Matplotlib or `six`. It demonstrates construction, mapping-FEP, diagnostics, an unfitted profile and a fast 11-value coupling-sensitivity scan with an explicit energy-gap-zero reference. It does not produce a physically calibrated water barrier, validate enzyme parameters, or teach Q through a second executable exercise.

The recorded profile is around 16 kcal/mol with illustrative parameters. We discuss why that is not a validated water result. No arbitrary low target is supplied to make it appear correct. The transfer to PETase/MHETase is a workflow roadmap; current MHETase candidates remain unready for production.

## Presenting

Use slides 1–24 for the 30-minute talk. Slides 25–29 are reference material. Then give participants `HANDS_ON.md`; installation is pre-work. If computing takes too long, use the bundled profiles rather than using the entire practical for troubleshooting.

## Rebuilding the materials

Only the material author needs `python-pptx`, `reportlab`, `matplotlib`, `numpy`, and `Pillow`, plus DejaVu Sans fonts at the paths in the builder. In an authoring environment:

```bash
python workshop/evb_lab/scripts/plot_saved_profiles.py
python workshop/evb_lab/scripts/build_materials.py
```

The PowerPoint contains editable text and embedded images; its notes are also available in Markdown. Scientific figures are generated from the recorded CSVs or clearly labeled analytic/schematic teaching examples. No external images or publisher figures are required.

## Physical-water scope revision

The current cluster is a software/structural diagnostic, with R/P treated as diabatic bonding descriptions rather than established physical basins. The new proton-sharing command, appendix slide 29 and [benchmark revision](../../Water_Bond_EVB_Test/docs/WATER_BENCHMARK_REVISION.md) document the current potential's failure and the separate Voth bulk-water reference route. No spectrum, physical cluster calibration, native bulk simulation or OpenMM MS-EVB reproduction is claimed.
