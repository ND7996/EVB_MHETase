# Water-model response to supervisor feedback

| Concern | Current response |
| --- | --- |
| Define the exact system | Seven-atom H5O2+, +1 charge; R/P are diabatic bond descriptions, not assumed physical basins. |
| Avoid an arbitrary high barrier | The new model uses Voth EVB3.2 coefficients/equations and native-energy amplitude calibration, not a chosen barrier target. |
| Explain proton sharing | Actual delta = r(O1,H2) − r(O2,H2) and fixed O–O scans show a center minimum at 0.24 nm and distance-dependent double wells. |
| Fix missing FEP bins | Previous toy results were removed. The new coordinate scans are not relabeled FEP or free-energy profiles. |
| Use a Voth/Hynes reference | Voth's versioned RAPTOR implementation is selected; the two-water OpenMM restriction matches native held-out energies/forces. A documented compatibility patch is required for native gas comparison. |
| Make the physical claim precise | No full bulk-water OpenMM, experimental spectrum, universal activation barrier or enzyme validation is claimed. |

See [the complete calibration record](VOTH_REFERENCE_CALIBRATION.md) and the main [run instructions](../README.md). A physical bulk benchmark still needs the complete multistate environment, adequate sampling and appropriate validation. Paper/SI experimental values were not guessed where full-text access was blocked.
