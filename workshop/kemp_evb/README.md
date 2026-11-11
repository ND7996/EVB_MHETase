# Kemp EVB workshop — ready to teach

**30-minute talk + 30-minute practical.** Learn EVB states, coupling, offsets and sampling; compare Q6 with OpenMM/EVBOpenMM; explore the full-enzyme Kemp example without waiting for more MD. This is a teaching workshop, not a claim of exact Q6 reproduction or a validated activation barrier.

Start here:

```bash
python start_workshop.py
```

Run from this folder, or open [index.html](index.html) directly. The included browser exercises work offline and require no OpenMM installation. All energies and controls are already embedded in the saved viewers.

| File | Use |
| --- | --- |
| [Slides PDF](Kemp_EVB_workshop.pdf) | Slides1–13:30-minute talk. Slides14–15: practical instructions. Later slides: optional backup. |
| [Participant worksheet](HANDS_ON.md) / [printable PDF](PARTICIPANT_HANDOUT.pdf) | One timed30-minute route, questions and commands. |
| [Setup](SETUP.md) | Pre-work for live OpenMM recomputation; CPU is sufficient. |
| [Instructor guide](INSTRUCTOR_GUIDE.md) | Minute plan, expected results, answer key, fallback and DCD instructions. |
| [Q6/OpenMM comparison](COMPARISON.md) | Shared theory and concrete implementation/model differences. |
| [Sources and attribution](SOURCES.md) | Papers, archived parameters, data origins and result labels. |
| [Speaker notes](SLIDES.md) | Notes and timings matching the deck. |

## For live recomputation

Complete [SETUP.md](SETUP.md) before the session. Activate `kemp-openmm`, then run from this folder:

```bash
python run_practical.py --check
python run_practical.py --step core
python run_practical.py --step profile
python run_practical.py --step scan
```

The core exercise actually evaluates OpenMM forces/energies. Profile and scan reuse the included small energy sample; they do not launch enzyme dynamics or need a participant's existing `runs/` folder. Outputs go under `outputs/` and are ignored by Git. The core runner selects a fresh output directory on repeat runs.

## What participants will see

- A five-atom EVB potential/mixing exercise for fundamentals, with illustrative parameters.
- A source-parameter comparison from a21-window short **OpenMM adaptation**: H12=100.4, native alpha −110, and+44.5 Morse convention correction give total P offset−65.5 kcal/mol. The coarse comparison barrier is about 9.57 kcal/mol; it is not a reproduced13.2 result.
- A workshop scan of25 combinations and five target-matched13.2 examples. Those matches are teaching examples, not independent predictions. Reaction free energies are shown alongside barriers.
- A labelled grey archived baseline, blue selected curve, red target and binned maximum markers. The optional TS-at-zero checkbox is a common **display shift only**; original coordinates and energies remain unchanged.

The paper used Q6/OPLS-AA/TIP3P with SCAAS/LRF. Our full-enzyme model changes the boundary/electrostatics. No additional simulation is required for this workshop; scientific convergence and transfer validation remain separate work. Optional full-enzyme MD and VMD inspection are described in the instructor guide and [project README](../../Kemp_EVB/README.md).

## Check or rebuild

```bash
python start_workshop.py --check
```

This verifies the delivered files against `workshop_manifest.json` without numerical dependencies. To rebuild slides, handout, offline viewers and manifest, see the instructor guide. No ZIP archive is required.

Read [Paper and EVB method](PAPER_AND_METHOD.md) for the article, supporting information, Zenodo inputs and Q/OpenMM comparison. Open [the browser presentation](presentation.html) in a new tab; the workshop is distributed as browser slides and PDF.
