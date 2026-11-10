# Recorded OpenMM workshop exercises

These are actual executed exercises on **Des27.7-IN inputs**, not reproduced full-enzyme EVB results from the paper.

| Recorded result | What it demonstrates | What it does not demonstrate |
| --- | --- | --- |
| [Static potential/mixing plot](evb_teaching/teaching_evb.png), [interactive two-state viewer](evb_teaching/teaching_evb.html), [CSV](evb_teaching/teaching_evb.csv), [summary](evb_teaching/teaching_summary.json) | OpenMM evaluates the lower coupled surface of a reduced five-atom Kemp core at 81 imposed geometries; each energy is checked against EVBOpenMM. H12=10 kcal/mol and extra offset=0 are illustrative controls. | No full protein/solvent, other force-field terms, path optimization, entropy, MD or enzyme activation free energy. |
| [Native-Morse SVG](morse_components/morse_components.svg), [CSV](morse_components/morse_components.csv) | Unit/force checks for the three published Morse components in OpenMM. | Not a reaction profile or a full native Q6 runtime comparison. |
| [Amber trajectory](amber_smoke/trajectory.dcd), [topology](amber_smoke/topology.pdb), [trace](amber_smoke/trace.csv), [summary](amber_smoke/run_summary.json) | Actual 4,015-atom Amber/OpenMM restrained-vacuum compatibility test: bounded minimization, then 100 steps at 0.5 fs and 100 K. Load the PDB before the DCD. | Not EVB, equilibrium, paper solvent conditions or Amber24 reproduction; recorded environment used AmberTools26/GAFF2 2.2.30. |

[Checksums and runtime provenance](manifest.json). The starting Amber structure has close contacts and very high initial forces; the smoke run's summary records their reduction during minimization. Finite values do not establish scientific readiness.

Open the HTML locally after pulling. Its sliders perform algebraic recalculation from evaluated diabats; slider changes do not run new molecular dynamics or fit paper parameters. No numerical enzyme barrier is reported from these teaching exercises.

## Full-enzyme experimental trial

[Energy trace](full_enzyme_engineering/diagonal_energies.png), [CSV](full_enzyme_engineering/energies.csv), [validation](full_enzyme_engineering/validation.json), [raw records](full_enzyme_engineering/replica_101_raw.json), [DCD](full_enzyme_engineering/trajectory.dcd), [topology](full_enzyme_engineering/topology.pdb), [provenance and known failure](full_enzyme_engineering/manifest.json).

This is actual 6,330-atom EVBOpenMM mapping integration with a changed droplet boundary: three windows, 90 total steps (9 fs), one replica. It is an engineering demonstration with no calibrated coupling or activation free energy. Initial minimization produced NaN coordinates and remains unresolved; the recorded run integrates directly from supplied coordinates. Load the PDB before the DCD. The movie is too short to demonstrate a reaction or equilibration.
