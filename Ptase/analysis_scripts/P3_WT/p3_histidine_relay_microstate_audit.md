# P3 His528 relay microstate audit

- Status: static structure and atom-map pass; this is not force-field validation.
- R and P endpoints: residue name HIS486, with HD1 present and HE2 absent; the atom inventory corresponds to neutral delta-protonated HID tautomer (matching the paper's stated His528 tautomer).
- Deposited path snapshot: HIP486 with both HD1 and HE2.
- Mapped mobile proton: R HOH562:H2 → snapshot HIP486:HE2 → P SER183:HG.
- Original His ring proton HD1 remains mapped His486 throughout.

## EVB consequence

The current R/P model uses four net endpoint bond changes and does not include the transient NE2–H2 bond as a reactive pair. The path snapshot supports the relay atom identity, but does not prove a stable intermediate or validate a two-state EVB surface. Two-state mechanism fidelity must be checked against reaction-path reference data that resolves the transient His protonation and the C1–O2 valence change.

No electronic-structure calculation, force-field validation, EVB fit, energy, Context, minimization, MD or FEP was performed.
