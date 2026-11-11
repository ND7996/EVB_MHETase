# Calibration and source-parameter status

**The author analysis input has now been recovered.** The uploaded `Kemp_variants.zip` contains QFEP input with constant H12=100.4 kcal/mol and native alpha=−110 kcal/mol. The native-to-zero-minimum Morse correction gives total P offset−65.5 in the current EVBOpenMM representation. [Actual input, formula order, conventions and checks](ARCHIVED_QFEP_PARAMETERS.md).

## What is established

- The Nature2025 Des27/Des27.7 paper cites Gutierrez-Rus et al., JACS2025, DOI10.1021/jacs.4c09428 for its EVB protocol.
- The uploaded JACS main article and SI concern GNCA Kemp eliminases. The main article points to Zenodo12666978 for updated parameters and to Risso et al., Chemical Science2020,11,6134–6148 for its protocol/parameters.
- That second archive is now supplied and inspected. Its MD5 matches the published listing. The original qfep.inp, README and representative FEP are preserved with hashes under inputs/protocol_reference.
- After numerical atom identities are mapped back to Q indices, all reactive parameter sections and changes match all four supplied Des27 FEP files. This supports using the archived analysis settings as a comparison.

The archive README refers to qfep.inp as production input, but its actual format is a QFEP analysis input. Original binary .en files and native QFEP results are absent. The input's energy-file names are references to data, not included trajectories.

## Current analysis

The simulation remains **OpenMM through EVBOpenMM**, using the selected changed nonperiodic droplet boundary. No GNCA structures replace Des27 and no simulation force parameter was changed by recovering this input. Completed enzyme raw energies can be reanalyzed without a dynamics rerun:

```bash
python scripts/full_enzyme.py --mode profile --bins 18 --open
```

The default reads the archived H12/alpha and mixes the two-state Hamiltonian for each sampled frame before exponential bin averaging. It does not fit an enzyme activation target. In the uploaded short run,18 coarse bins and minimum20 per window/bin yield a connected comparison and a conditional forward barrier about9.57 kcal/mol. The archived51-window/skip4000/minimum1000 settings cannot be imposed blindly on50-record windows. Actual and native settings are explicit in the summary. The40-bin curve remains fragmented; coarse connectivity is not evidence of convergence.

## What remains unvalidated

Original alpha/H12 values are known, but the independent reference reaction, its supported activation/reaction free-energy targets, reference-system configurations/raw energies and original QFEP output have not been recovered. The selected OpenMM model changes Q6 SCAAS/LRF and peripheral/boundary treatment. Reference/boundary transfer, native numerical parity and sufficient sampling/replicas still need testing before reporting a physical or reproduced barrier. The source-based9.57 estimate is neither forced to nor established as agreement with the published13.2±0.6.

No further uploaded file is needed for the current source-parameter comparison. The structured audit and reference record distinguish author-input recovery from physical calibration. The older13.2 target-fit remains only an explicitly labelled illustration of why matching one number does not validate an entire profile; its fitted−224.516 offset is not adopted for the preferred analysis.

## Source-review trail

[Protocol SI review](REFERENCE50_SI_REVIEW.md), [main-article review](REFERENCE50_MAIN_REVIEW.md), [structured current audit](calibration_audit.json), [reference record](../configs/calibration_reference.template.json). Historical statements that the archive had not yet been inspected describe earlier evidence availability; the recovered-input report above is the current status.
