# Review of the uploaded JACS protocol supporting information

Reviewed file: `ja4c09428_si_001.pdf`, 82 PDF pages, supporting information for Gutierrez-Rus et al., [DOI10.1021/jacs.4c09428](https://doi.org/10.1021/jacs.4c09428). The publisher PDF is not republished here. [The evidence record](reference50_si_review.json) contains its SHA256 and findings.

| Location in the SI | What it establishes | What it does not establish |
| --- | --- | --- |
| Table S10, S16 | Computed and experimental barriers for GNCA4-WT, GNCA4-12, V4 and V4-4; 30-replica averages/SD. The footnote points to the main Experimental Section. | A solution-reference calibration or transferable coupling/state offset. |
| Table S12, S18 | GAFF2 substrate atom types/charges for conventional MD. Its footnote points to the main Experimental Section. | Reactive OPLS EVB parameters or calibration. |
| Table S13, S19-S20 | Outer-residue neutralization and histidine states for the GNCA variants. | Des27/Des27.7 protonation choices or energy calibration. Those proteins have separate supplied inputs. |
| Section S4, S45-S46 | Additional classical CHI/PTE simulations. | The missing Kemp EVB reference model. |

Table S13's footnote also identifies protonated catalytic acids D218/D220 in the GNCA systems. This reinforces that protocol citation alone does not make the GNCA chemical/protonation model identical to the supplied Des27 Asp162-base model. The main reaction description must be checked before transferring calibration evidence.

The calibrated coupling (including functional form), relative state offset, solution-reference target activation/reaction free energies and original QFEP analysis inputs were not located in this SI. Nothing in this document justifies replacing the illustrative H12 or extra offset with guessed numerical values.

The next required source is the **main research article** at the same DOI, particularly its Experimental Section (Kemp MD/EVB methods) and data-availability statement. This is a specific cross-reference in the supplied SI, rather than an assumption that another supplement must contain the numbers. If the main article delegates calibration to another reference or dataset, that source must then be checked explicitly.

The selected simulation engine remains **OpenMM through EVBOpenMM**. Original Q6 calibration would be a valuable comparison reference, but cannot be declared validated for the changed droplet/electrostatics model without testing an appropriate matched reference system. The current enzyme raw energies remain useful and need not be regenerated merely because this document was reviewed. No physical calibration was completed and no force parameters were changed by this review.
