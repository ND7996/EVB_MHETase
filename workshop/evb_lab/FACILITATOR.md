# Instructor checklist and answer key

## Before the session

- Plan **30 minutes talk + 30 minutes practical**. Installation is homework or a prepared lab environment.
- Present slides 1–24; keep 25–29 for questions. Aim for foundations 10 min, Q/OpenMM 5 min, demo/settings 9 min, interpretation/enzyme roadmap 6 min.
- Verify the pinned EVBOpenMM installation with the exact participant commands on the teaching machines. Run the full fast sequence once into a new directory. Have an SVG viewer and the saved PNG ready.
- Ensure each pair has a terminal and separate output directory. If necessary provide prepared machines or the saved-data route, rather than sharing write access to someone else's results.
- Pre-open `HANDS_ON.md`, `configs/trial_fep.json`, `configs/convergence_fep.json`, the mechanism figure, saved sampling JSON , `assets/recorded_profiles.png`, and the saved coupling gallery at `data/coupling_scan/index.html`.
- Explain that scientific calibration is unfinished. Do not advertise a validated low water barrier or a runnable enzyme production model. No Q live demo is included.

## Suggested delivery

Use the mechanism to ask “which atom changes bond?” before showing the Hamiltonian in detail. Relate two bonding drawings to two diagonal energy functions at the same coordinates. Keep the eigenvalue derivation in speaker notes; focus on offset versus coupling and potential versus free energy.

For Q, show the pipeline comparison and acknowledge its established EVB workflow. Describe OpenMM's flexibility without claiming that a newer engine validates the chemistry. Mention explicitly that both model and conventions must match before translating a Q parameter set.

During the practical, use the five-minute fallback rule: if a pair cannot import packages or the run stalls, switch to the saved profile and diagnostic files. Return to installation problems after the workshop. A successful teaching session is not contingent on all laptops compiling or downloading software during class.

During the final seven minutes, scan the existing `outputs/lab_demo` samples using `python scripts/scan_water_couplings.py --run-dir outputs/lab_demo --open`. Show the default 11 couplings and the zero-offset constraint. Point to the explicit x-axis zero and explain that it is a reference line, not a forced TS position. Use the saved gallery if local post-processing is unavailable. No new dynamics are needed for the scan.

## Answer key

| Question | Expected answer |
| --- | --- |
| What is EVB? | An empirically parameterized reactive model that mixes alternative valence-bond descriptions via a Hamiltonian. |
| Is Q a quantum electronic-structure program here? | No; it is the Q molecular dynamics/free-energy package. |
| Is OpenMM itself an EVB force field? | No; EVBOpenMM supplies the added model/workflow in this exercise. |
| Which proton moves? | H2: O1–H2 breaks and O2–H2 forms. |
| Are these two neutral waters? | No. Seven atoms, H5O2+, total charge +1; hydronium/water exchange. |
| What does endpoint symmetry establish? | The diabatic descriptions are equivalent under exchange. Separate physical basins and a central barrier are not established; symmetry alone does not define a physical reaction ΔG. |
| What does λ mean? | Weight of diagonal state energies in the mapping potential, not reaction time or a proton position. |
| Which file controls run length? | The JSON passed to FEP with `--config`, normally `configs/trial_fep.json` or supplied `configs/convergence_fep.json`. |
| Increase `production_steps`? | More sampled integration per window. |
| Decrease `sample_interval`? | More correlated saved frames at unchanged integration length. |
| Increase `lambda_windows`? | More mapping states and more total requested dynamics, unless an explicit schedule overrides it. |
| Increase timestep? | Changes numerical integration; cannot be used as an unvalidated runtime shortcut. |
| One seed passes sampling but top-level readiness is false? | Repeatability is untested; one-seed preview remains allowed. |
| No gaps but still ~16 kcal/mol? | Numerical coverage improved; the illustrative potential/coupling is not physically calibrated. |
| Why is zero marked on x? | It is the unshifted energy-gap origin. Neither the samples nor the TS are translated to put the peak there. |
| Can we interpolate empty bins? | Keep missing data visible and improve sampling. Interpolation does not supply thermodynamic evidence. |
| Is the shifted state offset identical to reaction ΔG? | Not generally; the sampled free energy also reflects force fields/environment/entropy. |
| Do we fit to 3 just because water should be low? | No. Match exact species, environment, observable and reference first. |
| Can we now run PETase/MHETase production? | No. Only the staged workflow transfers; enzyme preparation and model/calibration remain incomplete. |

## Demonstrated numerical results

| Metric, seed 101 | Pilot | Longer comparison |
| --- | ---: | ---: |
| Windows | 11 | 21 |
| Equilibration / production steps per window | 500 / 4,000 | 1,000 / 8,000 |
| Recorded frames | 4,400 | 16,800 |
| Internal missing bins | 0 | 0 |
| Max edge disagreement, kcal/mol | 0.5406 | 0.1431 |
| Unfitted barrier, kcal/mol | 16.2123 | 16.3645 |
| Unfitted reaction difference, kcal/mol | −0.3077 | −0.0753 |

Same model, zero offset, illustrative coupling 2.390057 kcal/mol, 0.5 fs. These are same-seed numerical comparisons, not independent uncertainty estimates or physical validation. Saved JSON paths have been normalized; new raw records remain under local run output, not bundled with the workshop.

## Enzyme discussion

PETase and MHETase are distinct. This repository's enzyme project is WT MHETase deacylation. Its endpoint Systems and atom map exist, but missing preparation/calibration includes geometry/large initial forces, ion/electrostatic setup, improper-term warnings, reactive soft-pair/cutoff values, reaction-path/state adequacy and EVB calibration. Do not give participants the enzyme builder as an executable next step with current incomplete inputs. Use the project/Amber-lane README for the readiness record.

## After the session

Ask each pair to submit the exact config path, model identity, seed, sample count, missing-bin list, readiness interpretation and one scientific limitation. This small report tests understanding more usefully than rewarding the smoothest plot.

## Physical interpretation revision

Show appendix slide 29 if the audience asks whether a low fitted barrier validates water chemistry. R/P label diabatic descriptions and do not prove two stable physical basins. The new `check_proton_sharing.py` demonstrates why the existing potential needs revision: inspect actual proton-distance difference and O–O dependence, not just where a binned energy-gap peak appears. The Asmis full text/SI and quantitative cluster calibration remain unavailable. The Voth group's official RAPTOR example is a documented prospective bulk reference, with a multistate model and periodic solvent/counterion; it has not been simulated here or ported to OpenMM. Do not present the native-source audit as a completed physical benchmark.
