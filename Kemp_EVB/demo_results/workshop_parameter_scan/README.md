Current legend: grey horizontal line/band is the published Q6 barrier13.2±0.6 (replica SD), not a full paper curve. Blue is the selected computed OpenMM profile, starting with archived parameters; optional amber is the archived-parameter OpenMM overlay. Target-matched examples remain teaching fits.

# Workshop-only coupling/offset combinations

Open scan.html locally for a dropdown and clickable table of25 grid combinations plus5 refined target matches. It works offline without Matplotlib. The selected example and archived baseline are overlaid by default. Every candidate's forward barrier, reaction free energy and energy reference are visible. No MD is rerun and no force parameters, raw records or archived input are overwritten.

Default couplings:60,80,100.4,120,140 kcal/mol. Default native offsets:−130,−120,−110,−100,−90 kcal/mol. The total P offset additionally includes the fixed+44.5 Morse convention conversion. The common raw-gap overlay axis is not forced to place the TS at zero. All curves use per-frame energy mixing and exponential bin averaging.

The default chosen target13.2 kcal/mol is the published Des27.7-IN computed mean used as a workshop target, not an independent prediction. At each scanned offset, coupling is refined where a resolved continuous bracket is available. Among target matches, the selection policy prefers the offset closest to the archived−110. This is an explicit display convention, not evidence that the selected fit is uniquely correct.

For the uploaded short run, all five scanned offsets have different target-matching couplings. The selected example holds native alpha−110, uses H12≈88.721774 kcal/mol, and gives a forward barrier≈13.2000 with conditional reaction free energy≈−47.8122 kcal/mol. Other matching pairs have different reaction free energies (about−69.0 to−25.6). This demonstrates the underdetermination of a two-parameter model by one barrier. The archived baseline H12=100.4, alpha−110 remains separately visible and unmodified.

These files are labelled WORKSHOP ONLY, target-matched where applicable, uncalibrated and unconverged. The coarse connected curve is not evidence of finer sampling adequacy, independent samples, physical reference calibration or Q6 reproduction. Source SHA256 is stored in scan.json; original raw records are not republished here.

From Kemp_EVB, after installation and a completed short run:

```bash
python scripts/full_enzyme.py --mode scan --open
```

This uses18 bins by default and writes scan.html, scan.json, combinations.csv and selected_example/profile.html under runs/full_enzyme_short/workshop_scan_target13.2_bins18_min20. Repeating this same output specification replaces only the reproducible workshop reports, not the raw simulation. Use `--couplings`, `--offsets`, `--target-barrier`, `--bins` and `--min-points` to vary the exercise; `--no-refine` keeps only the chosen grid. Select an appropriate target explicitly when studying a different enzyme/case.

## Legend and maximum/zero diagnostics

The plot legend is now inside the SVG. Grey dashed is the archived baseline on the same saved energies; blue is the selected candidate; red dashed is the chosen target. A blue diamond marks the selected binned maximum and an open grey circle the archived maximum. An explicit vertical zero line/tick and horizontal reactant-zero line are shown. `profile_peak` in scan.json/selected-example summary and the extra CSV columns retain raw and offset-corrected peak gaps, bin width and a peak-bin/zero overlap check.

The optional centring checkbox subtracts the selected raw-peak coordinate from both curves. It labels the axis as a display shift and preserves all original data. Only the selected maximum is guaranteed to display at0; the baseline is not independently shifted. This is not a physical requirement or a molecular transition-state validation.

[Raw-view screenshot](viewer_raw_axis.png), [centred-view screenshot](viewer_centered_axis.png), [axis explanation](reading_axes.png). Screenshots intentionally use the grid candidate H12=80, alpha−90 from the user's question, not the default target-matched example. Its raw maximum is−74.3595 kcal/mol and bin width52.8586; the baseline raw maximum is−127.2181. A common+74.3595 display shift puts the selected estimate at0 and baseline estimate at−52.8586. The same free energies and barriers are retained. The coarse bin centre does not establish an exact molecular TS position.
