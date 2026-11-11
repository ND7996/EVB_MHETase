# Kemp EVB workshop

**Open `index.html` in Edge, Chrome or Firefox.** On Windows, double-click it; no installation or simulation is required. Keep this folder together so its images and viewers load.

- `index.html`: paper, atom names, mechanism, preparation, relaxation, FEP and Q6/OpenMM comparison, with source links.
- `presentation.html`: browser slides; opens from the workshop page.
- `Kemp_EVB_workshop.pdf`: presentation PDF.
- `PARTICIPANT_HANDOUT.pdf`: 30-minute practical worksheet.
- `guides/`: setup, practical, instructor notes, speaker notes and attribution.
- `assets/`: figures and attributed source-page images.
- `viewers/`: three offline interactive exercises.
- `data/`: minimal inputs and saved energies for the optional practical.

For optional live recomputation, follow [setup](guides/SETUP.md), activate the environment, then run from this folder:

```bash
python run_practical.py --step core
python run_practical.py --step profile
python run_practical.py --step scan
```

`start_workshop.py` is an optional launcher; `workshop_manifest.json` verifies delivered files. No long MD run is needed. Target-matched curves are teaching examples, not validated physical predictions.

Build tools live outside this delivery folder, in `Kemp_EVB/workshop_tools/`. No PowerPoint or generated simulation results are distributed here.
