# Validation of the current workshop

Prepared on the tested Python 3.12 / OpenMM 8.6.1 environment. Existing EVBOpenMM helpers use revision `dedf301eb9b0021a4be200327cea53f5b7f034c6`; the new force kernel is a separate direct OpenMM implementation.

## Current Voth-reference path

- A clean pinned LAMMPS/RAPTOR serial build succeeded. The calibration workflow subsequently completed against that build.
- Actual native reference energies/forces were generated for 15 training and 12 held-out geometries. Forces were never fitted.
- Amplitude recovery gives −21.064268 kcal/mol; the common energy origin is numerically zero and the state offset is fixed zero.
- Held-out maximum discrepancies are ~4.6e−14 kcal/mol and ~5.3e−13 kcal mol−1 Å−1. Five relaxed scan checkpoints also agree.
- All 183 spectator optimizations passed, none activated the generous bounds, and all slice minima are inside the selected grids.
- The OpenMM-only replay command succeeded without a native build or existing FEP data. Serialized XML replay is checked against a native frame.
- Model/parameter hashes, changed-source rejection, held-out forces, scope flags and source-file checks are covered by tests. All **52 regression tests pass**.

The native gas comparison restores a documented legacy cut-pair initializer and retains the upstream gas-mode warning. This is implementation/reference matching, not experimental cluster or bulk-water validation. The native periodic 770-atom example also completed 100 NVE steps before that patch; this is only an execution control.

## Materials

The 29-slide PowerPoint/PDF includes 24 talk slides and 5 appendix slides. Speaker notes, hands-on commands, settings and source records now distinguish the new model from the optional legacy FEP exercise. The proposal DOCX/PDF and new water figure are regenerated from recorded calibration outputs.

The saved current workshop data are copied from `Water_Bond_EVB_Test/docs/validation/voth_calibration`. Historic toy profile/coupling-scan result files were removed at the user’s request; they are not bundled as current Voth evidence.

## Scope

No Q-equivalent simulation, experimental IR spectrum, converged bulk PMF/diffusion study or full bulk-water OpenMM model is claimed. MHETase remains a separate preparation/path/calibration task.

## Original-command staged regression

The complete prepare → relax → fep → diagnose → fit → profile sequence was executed with Voth as the default backend. The final native-geometry fixed-framework pilot resolved 39/40 bins with no internal gaps from 16,800 production records; MBAR converged, minimum neighboring overlap was ~0.104, detected extra-state violations were zero and the declared far wall was inactive. A separate 1 ps NVE integration screen passed at lambda1,0.5,0 with 0.25 fs. These are numerical screens, not proof of equilibrium or bulk validation.

The native fit tested all 15 amplitude/common-origin starting combinations and recovered the same native solution. Gaussian analytic free-energy/target-moment tests and common-energy-shift invariance check the estimator. Additional tests cover default CLI routing, mass/fixed-framework setup, exact per-frame target reconstruction and rejection of legacy configs/manual coupling edits. All 52 tests pass. The static potential scans and staged PMF are labeled separately throughout the materials.
