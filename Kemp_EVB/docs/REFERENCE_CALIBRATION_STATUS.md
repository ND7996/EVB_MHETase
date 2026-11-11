# Reference calibration: evidence and missing information

The workflow executes in OpenMM through EVBOpenMM. It does not execute Q6, Amber MD or the Voth water backend. The source Q6/OPLS coefficients are imported into a changed, nonperiodic droplet Hamiltonian. Full-enzyme mapping production runs, but its physical calibration is not established.

## What was checked

The supplied Nature2025 article, its seven-page supplement, four native enzyme topology/FEP/PDB sets, and the uploaded EVB simulation input archive were searched. The corresponding Rosetta design repository supplies design code, not the missing reference analysis. No QFEP analysis input/output or solution-reference calibration dataset was identified in the supplied inputs. The FEP off-diagonal rows contain zero placeholders used for mapping; they must not be interpreted as the physical coupling or as an error that requires inventing it.

The Nature Methods explicitly say the EVB protocol follows reference50: **Gutierrez-Rus et al., Enzyme enhancement through computational stability design targeting NMR-determined catalytic hotspots**, JACS2025, [DOI10.1021/jacs.4c09428](https://doi.org/10.1021/jacs.4c09428). This identifies the next protocol source; it does not establish that its SI necessarily contains every missing value. ACS/Figshare, EuropePMC and Zenodo requests from this environment returned proxy403 access errors during the audit.

Supplementary Table3's13.2±0.6 kcal/mol is the computed Des27.7-IN enzyme barrier mean and replica SD. It is not a solution-reference calibration measurement. Fitting that number gives no independent enzyme prediction.

## Protocol SI subsequently received and reviewed

The uploaded `ja4c09428_si_001.pdf` is the correct JACS protocol SI. [The page-specific review](REFERENCE50_SI_REVIEW.md) records what it supplies. Its Table S10 explicitly directs EVB methods to the main Experimental Section. Coupling/offset values, reference-reaction targets and QFEP settings were not located in this SI. The next required document is the **main article at DOI10.1021/jacs.4c09428**, particularly Experimental Section and data availability. The previous SI request is satisfied; it is not being requested again.

## Main article subsequently received and reviewed

The uploaded main JACS article is indeed about **Kemp eliminases**, but GNCA variants rather than Des27/Des27.7. [The main-article review](REFERENCE50_MAIN_REVIEW.md) identifies the actual next sources: EVB/analysis data at **Zenodo12666978** (different from the supplied Nature archive14563437), and the parameter/calibration protocol in its reference18, Risso et al., Chemical Science2020,11,6134–6148. Main article and SI requests are both satisfied. No numerical alpha/H12 or independent reference targets have yet been established; no new simulation parameters are inferred from the article alone.

## Required next inputs

1. The EVB/analysis package cited at Zenodo12666978, or actual QFEP/reference-calibration files. Both main JACS article and SI have now been reviewed; reference18 is their stated parameter-method source. Full inputs are preferred to two isolated numbers because coupling can have a functional form and energy-origin convention.
2. Reference-reaction definition and sources: base identity/protonation, substrate, solvent and temperature, activation and reaction free energies (or equivalent independent reference constraints). These have not been established from the supplied files and must not be guessed.
3. If available, reference-system structures, topology/FEP files and raw reference energies. Reproduce the reference under the chosen OpenMM boundary/electrostatics, fit only to those independent reference observables, then transfer parameters unchanged to the enzyme and assess sampling/replica sensitivity.

The structured [audit](calibration_audit.json) records the supplied FEP evidence; [the reference template](../configs/calibration_reference.template.json) leaves missing scientific fields null. It is a request record, not a runnable or validated calibration.

## Current model and outputs

Keep the completed short run as an engineering/sampling dataset. Do not start the long production template merely to repair an unsupported relative state offset. The target-matched13.2 illustration remains labelled: fixed H12=10, fitted extra offset−224.516 and implied reaction free energy−172.923 kcal/mol. These are not adopted as physically calibrated parameters. More enzyme sampling alone cannot supply the missing reference calibration.

Original Q6 parameters would be valuable comparison evidence. Their direct transfer still requires validation because the selected OpenMM model changes SCAAS/LRF and the solvent boundary. A physically meaningful profile is not obtained by smoothing or vertically adjusting the target illustration.
