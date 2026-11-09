# Voth-reference calibration of the two-water OpenMM model

## What is now implemented

The main water test now uses an independently implemented **seven-atom, two-state restriction of the Voth group's EVB3.2 model**, using coefficients/equations from the pinned official RAPTOR source. It replaces the arbitrary toy diagonal potentials and constant coupling for the new test. It does **not** replace old FEP records or silently reinterpret their ~16 kcal/mol profile.

The restriction contains two oxygens and five hydrogens, charge +1. R/P are two localized bonding descriptions; a physical shared-proton minimum does not require two metastable basins. This is an isolated nonperiodic calculation, with all pair distances below the 9 Å native comparison cutoff. No environment atoms exist, so the exchange-charge/environment contribution is exactly zero. The native comparator checks that exactly two states are present; it refuses geometries requiring additional states.

The OpenMM force model contains the native state-specific water/hydronium charges, water harmonic bonds, hydronium Morse bonds, state-specific angle terms, native LJ mixing and the special water-H/hydronium-O pair, switched geometry-dependent diagonal repulsions, and the geometric off-diagonal function. It does not reuse the toy Morse/soft-pair constants.

```text
H12(R,q) = A [1 + P exp(-k (R-D)^2)]
             [0.5 (1-tanh(beta (R-R0))) + P' exp(-alpha (R-r0))]
             exp(-gamma |q|^2)

q = (r_O1 + r_O2)/2 - r_H2
```

Here q is a spatial vector relative to the oxygen midpoint, not the energy-gap coordinate. Native coefficients use Å and kcal/mol; the OpenMM expressions convert distances from nm and energies to kJ/mol explicitly. Harmonic-force conventions, exclusions and the native Coulomb constant are matched. The relative diabatic state offset stays zero.

## Actual calibration and independent checks

`calibrate_voth_water.py` (also used by `water_protocol.py --mode fit`) generates native reference **potential energies and forces**, rather than selecting an assumed few-kcal barrier:

- 15 training geometries: three O–O separations and five proton positions.
- Fits the magnitude of the geometry-dependent coupling amplitude plus a common energy zero. The common zero is not a state offset. Optimizer starts span five amplitude magnitudes and three common origins; none is a target barrier.
- 12 distinct held-out geometries include off-axis proton/spectator perturbations. Their forces are never fitted.
- Five additional relaxed scan checkpoints are checked against the native engine, including the central configurations and resolved slice minima.
- A complete clean native-reference build and calibration were exercised. An OpenMM-only replay command loads the checked calibration without rebuilding anything.

The recovered native-sign amplitude is **−21.064268 kcal/mol**, agreeing with the reference value. It is an amplitude in a geometry-dependent function, **not a constant coupling or a barrier**. The common energy-zero shift is numerically zero.

Held-out maximum absolute discrepancies were approximately **4.6×10⁻¹⁴ kcal/mol in energy** and **5.3×10⁻¹³ kcal mol⁻¹ Å⁻¹ in force** on the validation machine. These numbers establish implementation agreement at the checked geometries, not experimental accuracy or a parameter uncertainty estimate. Replay from the serialized OpenMM XML is also checked.

Saved evidence in `validation/voth_calibration/` includes the full native training/held-out coordinates, energies and forces, calibration results/source hashes, validation CSV, scan settings/results and the serialized OpenMM System. Runtime native source/config/log files remain in ignored run directories. All **52 regression tests** pass.

## Resulting proton-sharing behavior

The post-calibration scan fixes the oxygens and bridging proton on their axis and locally minimizes the four spectator H coordinates. Delta is the actual O–H distance difference. Each slice uses 61 points with a declared extent; generous ±0.14 nm spectator coordinate bounds keep line searches inside the reference domain. **No optimum activates those bounds**, and all 183 optimizations meet the recorded gradient/status criteria.

| Fixed O–O | Result in this restricted classical potential |
| --- | --- |
| 0.24 nm | Shared-proton center is the slice minimum; no central barrier. |
| 0.27 nm | Off-center minima; center is ~2.542 kcal/mol above the slice minimum. |
| 0.30 nm | Off-center minima; center is ~18.225 kcal/mol above the slice minimum. |

Minima are resolved within all three selected grids. This geometry dependence is why there is **no universal water barrier** to fit. These numbers are computed model outputs, not quoted paper values, activation free energies, bulk-water predictions or reproduced spectra. An O–O-constrained potential slice is also different from an unconstrained cluster equilibrium or a quantum proton probability distribution. Center curvature is a local diagnostic, not a full transition-state/Hessian analysis.

## Native reference and the gas-mode compatibility patch

Reference source: [Voth group RAPTOR](https://github.com/uchicago-voth/raptor/tree/4e6d4f8081887fff973861fcb846540579de9547), commit `4e6d4f8081887fff973861fcb846540579de9547`, using `tests/1H3O_256Wat/{evb_single.par,bond_coeff.inp,pair_coeff.inp}` and the native repulsion/coupling equations. Source-file SHA256 checks are enforced before calibration.

Native engine: LAMMPS `stable_23Jun2022`, commit `7d5fc356fefa1dd31d64b1cc856134b165febb8a`. The serial build uses MPI stubs and the bundled FFT implementation. MPI, a GPU and FFTW development headers are not needed for this reference build. A C++ compiler, make and Git are needed once; the build helper honors Conda's `CXX` setting.

The current native RAPTOR release disables the cut-Coulomb initializer for the gas route. The helper **explicitly restores the existing legacy cut-pair initializer for a single isolated complex**. This compatibility patch is stored verbatim in the build/calibration metadata; no physics coefficient is changed. Upstream's “gas-phase calculation has not been fully tested” warning is retained. Therefore this comparison does not imply that the authors validated an isolated cluster experimentally, or that a modified gas route is a validated bulk/SCI implementation. The native patch helper identifies its upstream authorship/GPL provenance; downloaded source checkouts retain their licenses.

Before that patch, the official 770-atom periodic single-proton example also completed a **100-step, 0.5 fs NVE smoke run** with native multistate search (26 states initially). That 0.05 ps control verifies execution only: it is not equilibrium sampling, a diffusion calculation or a bulk free-energy validation. Full bulk proton transport remains unimplemented in OpenMM here.

## Literature connection and remaining physical validation

The selected route is **Voth**, not an unspecified Hynes numerical target. The official RAPTOR README cites Kaiser et al., “Molecular Dynamics Simulation of Complex Reactivity with the Rapid Approach for Proton Transport and Other Reactions (RAPTOR) Software Package,” J. Phys. Chem. B 128, 4959–4974 (2024), and Yamashita et al., J. Chem. Theory Comput. 8, 4863–4875 (2012). Native source comments link the repulsive equations to J. Phys. Chem. B 112, 467 (2008), with a correction discussed at 112, 7146 (2008). This work matches the **versioned implementation**, not an unverified transcription of a paper's tables.

Voth's background review: “Computer simulation of proton solvation and transport in aqueous and biomolecular systems,” Acc. Chem. Res. 39, 143–150 (2006), DOI `10.1021/ar0402098`.

Publisher full-text/SI access remains blocked here; no exact experimental or spectral target has been extracted. The Asmis isolated-cluster spectroscopy citation is a different validation question. Reference matching to a published model is **not new experimental calibration**, and extending a condensed-phase parameterization to this cluster restriction does not establish experimental transferability. A physical bulk benchmark still requires the complete multistate/environment model, proper solvent/counterion/electrostatics, sustained sampling, suitable observables and independent uncertainty. Water coefficients are not transferable to the MHETase reactive region.

## Commands

Run the checked OpenMM model immediately:

```bash
python scripts/run_voth_water.py --open
```

Repeat the actual native-reference fit/validation (first run builds dependencies):

```bash
python scripts/calibrate_voth_water.py --open
```

The second command saves a new calibration, calibrated coefficients, XML and plots without overwriting previous experiments. It does not modify the checked-in parameter set or old FEP results. An explicit `--calibration /path/to/calibration.json` can be passed to the replay script for another successful run. Changed model/parameter fingerprints or incomplete calibrations are rejected.

## Current staged interface and conditional mapping-FEP

`water_protocol.py` now defaults to the Voth backend for `prepare`, `relax`, `fep`, `diagnose`, `fit` and `profile`. The retired toy backend requires explicit `--model legacy`; old toy configs/records are rejected by the Voth backend.

The sampling experiment is **not the relaxed potential slice above**. It fixes the oxygen positions at 0.27 nm and the spectator-H framework, with only H2 moving in three dimensions. The symmetric framework uses native water bond/angle values and native hydronium spectator-to-axis angles. A declared flat-bottom H wall at 0.30 nm makes the cluster domain finite; its energy is included in both sampling and target potentials. The recorded pilot never activates it. These constraints define a named-proton, finite-cluster conditional ensemble, not liquid water or a fully flexible gas cluster.

Unassisted linear mapping had poor transition-region support. The default therefore uses an explicitly recorded coupling-assisted mapping potential:

```text
U_lambda(x) = lambda*V_R(x) + (1-lambda)*V_P(x)
              - b*abs(H12(x)) + U_wall(x),  b=1 by default

E_target(x) = (V_R+V_P-sqrt((V_R-V_P)^2+4*H12(x)^2))/2 + U_wall(x)
```

The extra term is a sampling bias, **not a changed target barrier**. Every frame stores V_R, V_P, H12 and the wall contribution. MBAR uses the actual biased window energies and actual per-frame variable-coupling target energy to remove the sampling bias. It does not mix already-binned curves with a constant coupling or interpolate missing bins. The estimator is checked against analytic Gaussian free energies and target distributions. Method background: Shirts and Chodera, J. Chem. Phys. 129, 124105 (2008), DOI `10.1063/1.2978177`.

The default pilot uses 21 windows, 1,000 equilibration and 8,000 production steps/window, interval10, 300 K, 0.25 fs, friction5/ps and seed101. Total requested integration is 47.25 ps and 16,800 production records. The tested full sequence resolved 39/40 bins with **no internal gaps**, minimum neighboring overlap ~0.104, no detected extra-state geometry, zero wall energy and converged MBAR equations. These are necessary numerical screens, not proof of equilibrium convergence; there is only one seed. Importance-weight ESS does not account for time correlation. A short 1 ps NVE screen passed at all three tested mapping weights for 0.25 fs; it is not a full timestep-convergence study.

All native-reference fit starts (amplitude magnitudes 5, 10, 15, 25, 35 kcal/mol crossed with common origins −5, 0, 5 kcal/mol) recovered the same ~−21.064268 kcal/mol amplitude. Selection uses training cost only; held-out energies/forces are never used to tune or select starts. The common origin is not the relative state offset. No target PMF barrier or reaction free energy is fitted.

The new sampled profile is a conditional **energy-gap-coordinate PMF** at 300 K. Its coordinate, frozen framework and entropy differ from the relaxed potential slices, so their heights must not be compared as identical observables. No peak is moved to zero and no bulk/experimental activation barrier is claimed. Current staging evidence is in `validation/voth_staged/`; only the validation summary/profile are bundled, not the large generated raw trajectory records. The original command style is retained; see the main README.
