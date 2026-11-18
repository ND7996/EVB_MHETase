# Deriving QM inputs for EVB: Morse + RESP

How the two QM-derived ingredients of a reactive EVB setup are produced:

- **Morse** bond for each reactive (breaking/forming) pair, fit from a QM relaxed
  dissociation scan — worked on the CH3Cl + Cl- C-Cl bond (the same Morse used in
  `tutorials/01_gas_phase_sn2/`).
- **Per-state RESP** charges for a charge-reorganizing reaction — inspected on the
  chorismate -> prephenate dianion Claisen.

## Environment

The notebook is self-contained: it only needs `numpy`, `scipy`, and `matplotlib`
in whatever Python environment you run it from. The library wrappers it points to
(`qmbio.applications.morse_fit`, the RESP pipeline) are not required to run it.

## Layout

- `morse_resp_derivation.ipynb` — the executed notebook
- `inputs/`
  - `ccl_cl_relaxed_scan.dat` — ORCA relaxed-scan energy vs C-Cl distance
  - `chorismate_resp_charges.npz` — per-state RESP charges + element labels

## What it shows

- Fitting `V(r) = De (1 - exp(-alpha (r-r0)))^2` to the scan and reading off a
  `MorseBondParameter(r0_nm, de_kj_mol, alpha_per_nm)` (the fit reproduces the
  library's stored value to RMS ~4.6 kJ/mol).
- The per-state RESP procedure (HF/6-31G* -> Molden -> Multiwfn two-stage), then
  validating each state's charge sum (-2 e) and the per-atom reorganization
  (largest on the ether carbon, |dq| ~ 0.88 e).
- How both feed `EVBSystem` (`reactive_morse_parameters=...` and per-state preset
  charges via `ligand_sdf_files`).

## Notes

- **Relaxed vs constrained scans** matter for `De`: a relaxed scan can inflate the
  well depth by letting the rest of the solute reorganize. Match the scan to what
  the diabatic state's bonded terms already model.
- The full ORCA QM-reference outputs are kept local (not in the repo); this
  tutorial ships only the small curated data needed to reproduce the fits.
