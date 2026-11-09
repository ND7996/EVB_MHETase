# EVB with Q and EVB with OpenMM

**EVB is the model; Q and OpenMM-based code are ways to implement and sample it.** Q is not an abbreviation for “quantum mechanics” in this comparison. OpenMM is not a reactive force field by itself. The implementation taught here is the separate EVBOpenMM package on top of OpenMM.

| Topic | Q6 route | OpenMM + EVBOpenMM route in this repository |
| --- | --- | --- |
| Primary emphasis | Specialized molecular dynamics/free-energy package with EVB, FEP and LIE workflows | General programmable molecular simulation engine plus a separate EVB extension |
| Preparation | Qprep6, force-field libraries/parameters and topology | Python builders, endpoint PDBs/OpenMM Systems, explicit atom map and parameter records |
| State changes | Q FEP definitions specify state-dependent charges and interactions | Mapped state systems and custom/reactive force construction in EVBOpenMM |
| Sampling | Qdyn6 across mapping states; energy files analyzed later | `collect_mapping_fep_samples` across lambda windows; raw JSON records in the water driver |
| Analysis | Qfep6: adjacent-window FEP and EVB reconstruction with offsets/couplings | EVBOpenMM analysis methods called from Python; water driver adds diagnostics and SVG output |
| Hamiltonian | Diabatic energies, relative offsets and off-diagonal coupling; multistate supported | Same broad EVB concepts; the historical toy uses two states/constant coupling; the current Voth cluster restriction uses geometry-dependent coupling |
| Software control | Compiled code, input files and scripts | Python-facing API and compiled OpenMM kernels |
| Computing | Reviewed Q6 source provides serial/CPU and MPI build routes; check the chosen release | OpenMM platforms can include Reference, CPU, CUDA, OpenCL or HIP depending on build; not all are installed or validated here |
| Solvent/boundaries | Q6 manual documents spherical and periodic boundaries | OpenMM supports varied boundaries/forces; this water test is isolated and nonperiodic |
| Reproducibility | Record version, force-field files, topology, FEP definitions and energy analysis settings | Record both package versions, parameter/input hashes, seeds, config, compute platform and analysis settings |
| This workshop | Conceptual comparison; no validated Q execution practical is supplied | Reference-matched seven-atom OpenMM potential test with saved native energy/force evidence; legacy FEP is separate |

Neither implementation is automatically more physically accurate. GPU capability does not establish correctness, and speed should be measured on equivalent systems and validated protocols. The small Reference-platform test is not a hardware benchmark. We have not run an equivalent Q system or demonstrated cross-engine numerical agreement.

## Common mathematical model

For a two-state example with reactant reference offset zero:

```text
H(x) = [ V_R(x)       H12(x)      ]
       [ H12(x)      V_P(x) + α  ]

E_minus(x) = (V_R + V_P + α)/2
             − sqrt((V_R − V_P − α)^2/4 + H12^2)
```

The state offset influences relative stability, but **α is not generally equal to the sampled reaction free energy**. Coupling controls mixing; it must be calibrated with an appropriate model and reference. For the exact endpoint-exchange symmetry of this water test, α is fixed to zero.

Our sampler uses `U_lambda = lambda*V_R + (1-lambda)*V_P`, then reconstructs/reweights the EVB profile. A mapping trajectory is different from directly integrating the lower EVB surface. A plotted free-energy profile also differs from a single-coordinate potential-energy scan.

## What must match when translating a model

1. Species, protonation state, total charge, atom identities and state definitions.
2. Bond/angle/torsion functional forms and harmonic prefactors; reactive Morse and soft-pair definitions.
3. Electrostatic units, LJ radius versus sigma/epsilon conventions, mixing rules, exclusions and 1–4 scaling.
4. Boundary conditions, solvent, restraints, cutoff/electrostatic treatment and any corrections.
5. Constraints, masses, thermostat/integrator settings and supported sampling protocol.
6. Offset/coupling signs and units, energy-gap definition, binning, sampling thresholds and reference state.
7. Reference calibration, temperature, basin definitions and uncertainty analysis.

At identical mapped configurations, compare **state energies and forces** before comparing free energies. A common additive energy zero may be arbitrary, but state-relative energies and coordinate-dependent differences must be consistent. After static tests, compare stable integration, sampling overlap and independent-replica profiles within estimated uncertainty. Do not expect bitwise-identical trajectories or paste alpha/H12 values between unmatched force fields.

## Installations are different

The OpenMM practical installation is given in [HANDS_ON.md](HANDS_ON.md). Q6 is a separate optional installation: its reviewed README describes Git, `gfortran` and a serial build, or a compatible MPI environment for an MPI build. A Q exercise also requires correctly prepared Q topology, library/parameter, MD and FEP files. Merely compiling Q does not make this OpenMM water model runnable in Q. Check the current official Q6 README for release-specific build instructions.

## Source checks

Q6 README and `documentation/manuals/qman.tex` were reviewed at commit `d993af2a20623fcf9dc867341fb6902d395c0ec9`. The manual documents Qprep/Qdyn/Qfep, mapping potentials, energy-gap binning, offset/coupling functions, multiple states and both boundary types. EVBOpenMM was inspected at `dedf301eb9b0021a4be200327cea53f5b7f034c6`. See [SOURCES.md](SOURCES.md) for direct source links and literature.

## Current practical versus the legacy EVBOpenMM exercise

The main practical now uses an independent OpenMM CustomCV two-state restriction of the Voth EVB3.2 model. It reproduces native RAPTOR energies/forces for an isolated two-water complex and recovers the native geometric-coupling amplitude from reference energies. The native single-complex gas comparison uses an explicit compatibility patch. It is not a full multistate bulk-water OpenMM port. `run_voth_water.py` performs potential-coordinate scans, not mapping-FEP; the EVBOpenMM/toy mapping examples remain historical optional exercises. The comparison of underlying EVB concepts is unchanged, but do not apply the old constant-coupling sampler labels to the new backend. See [the calibration record](../../Water_Bond_EVB_Test/docs/VOTH_REFERENCE_CALIBRATION.md).

## Restored staged interface

`water_protocol.py --mode prepare/relax/fep/diagnose/fit/profile` now selects Voth by default (one mode per command). The new conditional fixed-framework sampler uses coupling-assisted mapping and MBAR with the actual variable H12 per frame. The native fit is separate and targets reference potential energies, not a chosen PMF barrier. This differs from the unassisted linear/adjacent-window Q6 example; no equality of sampling protocols or Q numerical results is claimed. The optional standalone coordinate scan is still potential-energy analysis, not FEP. Bulk state selection/environment terms and experimental validation remain outside this restricted case.
