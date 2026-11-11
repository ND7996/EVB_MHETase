# Recorded OpenMM workshop exercises

These are actual executed exercises on **Des27.7-IN inputs**, not reproduced full-enzyme EVB results from the paper.

| Recorded result | What it demonstrates | What it does not demonstrate |
| --- | --- | --- |
| [Static potential/mixing plot](evb_teaching/teaching_evb.png), [interactive two-state viewer](evb_teaching/teaching_evb.html), [CSV](evb_teaching/teaching_evb.csv), [summary](evb_teaching/teaching_summary.json) | OpenMM evaluates the lower coupled surface of a reduced five-atom Kemp core at 81 imposed geometries; each energy is checked against EVBOpenMM. H12=10 kcal/mol and extra offset=0 are illustrative controls. | No full protein/solvent, other force-field terms, path optimization, entropy, MD or enzyme activation free energy. |
| [Native-Morse SVG](morse_components/morse_components.svg), [CSV](morse_components/morse_components.csv) | Unit/force checks for the three published Morse components in OpenMM. | Not a reaction profile or a full native Q6 runtime comparison. |
| [Amber trajectory](amber_smoke/trajectory.dcd), [topology](amber_smoke/topology.pdb), [trace](amber_smoke/trace.csv), [summary](amber_smoke/run_summary.json) | Actual 4,015-atom Amber/OpenMM restrained-vacuum compatibility test: bounded minimization, then 100 steps at 0.5 fs and 100 K. Load the PDB before the DCD. | Not EVB, equilibrium, paper solvent conditions or Amber24 reproduction; recorded environment used AmberTools26/GAFF2 2.2.30. |

[Checksums and runtime provenance](manifest.json). The starting Amber structure has close contacts and very high initial forces; the smoke run's summary records their reduction during minimization. Finite values do not establish scientific readiness.

Open the HTML locally after pulling. Its sliders perform algebraic recalculation from evaluated diabats; slider changes do not run new molecular dynamics or fit paper parameters. No numerical enzyme barrier is reported from these teaching exercises.

## Corrected full-enzyme workflow results

[Execution details](full_enzyme_engineering/README.md), [energy trace](full_enzyme_engineering/diagonal_energies.png), [CSV](full_enzyme_engineering/energies.csv), [validation](full_enzyme_engineering/validation.json), [relaxation](full_enzyme_engineering/relaxation.json), [raw records](full_enzyme_engineering/replica_101_raw.json), [first DCD](full_enzyme_engineering/trajectory.dcd), [resumed DCD](full_enzyme_engineering/trajectory_resume.dcd), [topology](full_enzyme_engineering/topology.pdb), [provenance](full_enzyme_engineering/manifest.json).

The corrected 6,330-atom EVBOpenMM adaptation completes minimization, heating, equilibration and three mapping production windows: 480 MD steps at 0.25 fs, one replica, 15 samples. A timed relaxation pause and a production interruption were resumed without duplicate committed samples. Load the PDB, then the first and resumed DCDs in order.

These outputs replace the earlier full-enzyme prototype results, which had an incorrect ordinary LJ epsilon conversion. The corrected short run tests execution; its bounded relaxation and brief sampling do not establish a calibrated barrier, equilibrium or convergence. The default short workflow exposes 21 windows; only the three-window smoke preset is represented in these recorded files.

## Explicit target-fitting illustration

[Target-fitted13.2 kcal/mol curve and before/after comparison](target_fitted_13p2/README.md). It uses the uploaded completed short run with18 coarse bins and fixed illustrative coupling10; the fitted offset and implied reaction free energy are reported. This is a chosen-target match, **not independent validation, paper-profile reproduction or a calibrated physical prediction**.

## Preferred archived-parameter comparison

[Source-based comparison plot and analysis](source_parameter_comparison/README.md) now uses recovered author QFEP input (H12=100.4, native alpha−110) with the explicit Morse convention correction. Energies are mixed per frame before exponential bin averaging. The uploaded short run gives about9.57 kcal/mol at18 coarse bins, without fitting13.2. This is an unvalidated source-parameter comparison, not a reproduced published barrier. The earlier target-fitted curve is retained as a labelled illustration, not the preferred analysis.

## Workshop parameter scan (no new dynamics)

[Interactive25-combination viewer, five target-matched examples and full comparison](workshop_parameter_scan/README.md). This intentionally matches the chosen13.2 target for teaching. The archived baseline remains distinct; every candidate's reaction free energy is shown. It does not establish independent physical calibration or convergence.
