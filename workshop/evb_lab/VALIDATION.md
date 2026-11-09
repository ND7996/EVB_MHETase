# Workshop validation

Checked on 9 November 2026 against the prepared repository and the installed Python 3.12 / OpenMM 8.6.1 environment, with EVBOpenMM revision `dedf301eb9b0021a4be200327cea53f5b7f034c6`.

## Practical command sequence

Repeated the participant commands in a new output directory: prepare, model audit, endpoint relaxation, fast FEP, diagnose, and preview. Every stage exited successfully and the SVG was created. FEP took 31.48 seconds on this machine; all six stages totaled approximately 35 seconds, excluding inspection and discussion. Installation was already complete; this is not a promise for other machines.

Results: one seed (101), 11 windows, 4,400 samples, 36 resolved bins, no internal missing bins, maximum edge disagreement 0.540593 kcal/mol. Top-level sampling checks passed; fit readiness remained false because there was only one replica, as explained in the practical.

No chemical-model or simulation-code changes were made for the teaching pack. The earlier 21-window comparison is represented by its recorded CSV/JSON evidence; it was not rerun just to create the slides. The Q comparison was checked against source/manual documentation; no equivalent Q simulation or Q/OpenMM numerical agreement is claimed.

## Artifact checks

- PowerPoint opens as a valid archive: 29 slides, each with speaker notes.
- PDF has 29 pages; inspected a rendered montage of all slides and checked text boundaries.
- All PowerPoint elements remain within slide bounds.
- Local links in workshop Markdown resolve and embedded JSON examples parse.
- Profile images are generated from bundled CSVs; no interpolation of missing bins.
- Synthetic analytic and overlap figures are labeled as teaching examples.
- Git whitespace check passed.

## Axis and expanded-scan update

Reran all 11 default couplings on the existing 21-window records, without new MD. Every profile retains the original gap coordinate and explicitly draws a zero tick/reference line. The summary includes all 11 coupling/replica combinations; alpha remains zero. A regression test confirms that an input peak at x=1 is not recentered to x=0. All 32 regression tests pass. The PowerPoint, PDF, speaker notes, hands-on instructions and saved-data gallery were rebuilt/updated for this change. Low scan barriers remain sensitivity outputs, not physical validation.

## Proton-sharing / reference-scope revision

The structural-coordinate script ran successfully for three O–O separations and 41 delta points each; all 123 spectator optimizations met the recorded criteria. It did not alter force-field parameters or force a central minimum. The resulting failures and grid-edge limits are reported explicitly. Five additional tests cover the physical coordinate, exchange geometry, mixing-force derivative and honest curvature classification; all 37 regression tests pass. Workshop files now contain 24 talk slides and 5 appendix slides. The Voth native-source audit documents model/composition differences and no claim of a completed native simulation or an OpenMM port. Asmis and selected paper/SI quantitative validation remain pending.
