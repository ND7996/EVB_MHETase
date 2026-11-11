# Published results versus our workshop exercises

## Published full-system EVB reference — not reproduced here

Listov et al. (2025), Supplementary Table 3. All values are kcal/mol. Calculated uncertainties are **standard deviations across 30 EVB replicas**, not standard errors. Experimental values are apparent activation free energies derived from kcat, with the reported experimental uncertainty.

| Design | Substrate orientation | Published calculated activation free energy | Experimental kcat-derived value |
| --- | --- | --- | --- |
| Des27 | in | 16.6 ± 2.1 | 19.8 ± 0.6 |
| Des27 | out | 17.1 ± 2.4 | 19.8 ± 0.6 |
| Des27.7 | in | 13.2 ± 0.6 | 16.7 ± 0.3 |
| Des27.7 | out | 15.5 ± 1.5 | 16.7 ± 0.3 |

These values come from the paper's full Q6/OPLS/TIP3P/SCAAS/LRF simulations. They are reference observations, not coupling constants and not separate fit targets to impose on each design. Conformational populations and the relationship between microscopic chemical rates and observed kcat must be considered when comparing experiment and simulation.

## Actually executed OpenMM workshop results

| Exercise | Executed result | Interpretation |
| --- | --- | --- |
| Reduced coupled Kemp core | 81 geometry points; OpenMM lower eigenvalues match EVBOpenMM's two-state calculation; finite forces | Correct evaluation of this reduced, explicitly illustrative potential. No enzyme activation free energy is estimated. |
| Native Morse components | 3 published terms × 61 distances; OpenMM energy/force checks match source Q6 algebra | Unit/sign/energy-origin component verification, not whole-system Q6 parity. |
| Amber/OpenMM protein–substrate smoke | 4,015 atoms; bounded minimization, 100 MD steps, 0.05 ps; finite checks and a 10-frame DCD | Successful classical file/engine compatibility execution under restraints in vacuum, not reactive EVB or equilibrium. |

The reduced-core graph is a potential curve along an imposed path, with most force-field/environment terms absent and illustrative coupling/offset. Its numerical height **must not be compared with the paper's activation free energies**. The saved classical DCD is not a Kemp reaction movie.

See [recorded demo files](../demo_results/README.md), [Q6–OpenMM comparison](../../workshop/kemp_evb/COMPARISON.md), and [full-port plan](OPENMM_PORT_PLAN.md).

## Full-enzyme mapping workflow

The corrected native-input importer constructs all 6,330 atoms for Des27.7-IN in EVBOpenMM, with a changed nonperiodic droplet model. The short integration test now includes constrained minimization, heating, equilibration and all three production windows, with DCD and diagonal-energy records. The standard short preset exposes 21 windows and the longer template 51 windows. These are executable production stages, not a calibrated activation profile.

The initial prototype's ordinary LJ epsilon conversion was wrong; weak repulsion caused instability. That conversion is fixed and independently checked against the native square-root coefficient formula. Earlier full-enzyme prototype outputs are superseded by the corrected workflow results. There is still no justified calibrated coupling/offset or converged activation free energy. See [current validation](FULL_ENZYME_ADAPTATION.md).

## Source-parameter comparison

The uploaded GNCA archive contains the missing QFEP analysis input: H12=100.4 and native alpha−110 kcal/mol. The current per-frame source comparison applies the+44.5 Morse correction and gives about9.57 kcal/mol for the uploaded21-window short run at18 coarse bins. This uses no enzyme-target fit. Finer coverage, sampling convergence, physical reference calibration and transfer across the changed boundary remain unvalidated. [Plot, raw-derived CSV and limitations](../demo_results/source_parameter_comparison/README.md).
