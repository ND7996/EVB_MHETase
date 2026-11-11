# Q6 and OpenMM/EVBOpenMM: similarities and differences

**EVB is the reaction model; Q6 and OpenMM are simulation engines.** The choice of engine does not make H12 a barrier or turn a short trajectory into a converged free-energy profile.

| Topic | What is shared | Paper's Q6 setup / supplied files | OpenMM and this workshop |
| --- | --- | --- | --- |
| States | Mapped atoms with different bonding and charge distributions. | Two states; 22 reactive atoms in the supplied FEP definition. | The full-enzyme adaptation imports both native reactive states plus enzyme/solvent. A separate five-atom model illustrates mixing. |
| Coupled surface | Diagonalize the EVB Hamiltonian; lower eigenvalue and derivatives define its adiabatic surface. | Uses a reference-calibrated model/analysis whose complete fitted settings are not yet verified in this upload. | CustomCVForce evaluates the reduced lower surface; energies are checked against EVBOpenMM. Teaching H12/offset are illustrative. |
| Sampling | Mapping potentials, per-state energy records, temperature and adequate sampling matter. | 30 replicas/case, 30 ns equilibration and 51 x 200 ps mapping/replica. | The full workflow samples mapping potentials and stores both diagonal energies. Its short tests do not establish convergence; the separate imposed teaching scan is not sampling. |
| Force fields | Parameters belong to the model, not inherently to an engine. | This paper's reaction EVB uses OPLS-AA; its conventional MD uses Amber ff19SB/GAFF2. | OpenMM supports Amber and can implement OPLS/EVB. Using Amber does not reproduce an OPLS calculation. |
| Native units | Energies, lengths and constants must represent the same physics after conversion. | Q6 inputs commonly use kcal/mol and angstrom; specific file conventions must be inspected. | OpenMM internal force expressions use kJ/mol and nm. Convert De, inverse length, stiffness, Coulomb/LJ coefficients and offsets consistently. |
| Energy origin | A common offset is harmless; a different relative state offset changes mixing and reaction energetics. | Native Q Morse terms have minima -De. | A zero-minimum Morse convention requires explicit state-offset compensation. The workshop replays native -De terms. |
| Boundary/electrostatics | A matched Hamiltonian requires matched solvent and electrostatic treatment. | TIP3P spherical SCAAS and local reaction field. | The inspected EVBOpenMM has SCAAS APIs but explicitly no LRF. PME or another boundary is a changed model, not an automatic equivalent. |
| Input formats | Both require identities, topology and parameters. | Q `.top`, `.fep`, input/restart and Qfep reconstruction files. | Python/OpenMM Systems, serialized XML and workflow configs. AmberPrmtopFile reads Amber prmtop, not Q topology; renaming a file does not convert it. |
| Outputs | Coordinates and raw energies need preserved atom order and provenance. | Native energy `.en`, DCD, restart and analysis outputs. | Formats depend on the workflow: CSV/JSON, DCD, PDB, XML/checkpoints. A Q-style `.en` file is not automatic. |
| Hardware/code | Numerical implementation affects cost and precision; equivalence requires tests. | Q6 is a compiled simulation package. | OpenMM exposes programmable forces and CPU/GPU platforms; EVBOpenMM adds model/workflow code. Native extensions can add requirements. |
| Validation | Compare matched configurations, energies/forces, sampling and analysis before interpreting barriers. | Native outputs/reference settings anchor a reproduction. | Component tests do not validate a whole imported enzyme Hamiltonian. Exact agreement must be measured. |

## How to explain this to the audience

1. Describe the reaction and both states without naming an engine.
2. Show the same 2 x 2 EVB matrix for Q and OpenMM.
3. Explain how mapping sampling differs from adiabatic state mixing.
4. Show the reduced OpenMM Kemp result and identify every omitted contribution.
5. Show the corrected full-enzyme mapping DCD and energy trace; the separate Amber DCD demonstrates classical compatibility. Neither short movie demonstrates a completed chemical reaction.
6. Explain the chosen adaptation and remaining reference calibration, broader numerical validation and sampling requirements. Exact Q6 reproduction would also require matching its boundary and analysis.

The publication's full-system barriers and the workshop's reduced potential curves are different observables from different models. Displaying them together is not evidence of validation, and tuning an illustrative slider until one number matches the paper does not calibrate the enzyme.

## Full-enzyme relaxation through production

The full-enzyme EVBOpenMM adaptation now includes minimization, heating, equilibration and checkpointed mapping production. Its native square-root LJ coefficient conversion is corrected and regression-tested. Earlier full-enzyme prototype results are superseded. This uses a changed finite-droplet boundary, with no exact Q6 or calibrated-barrier reproduction claim.

After the installation pre-work, run from `Kemp_EVB`:

```bash
python scripts/full_enzyme.py --mode run --config configs/full_enzyme_short.json
```

Append `--resume` to continue the same run. Inspect the saved DCD/PDB, energy traces and progress under `runs/full_enzyme_short`. The short preset has one replica and 21 windows; it is a workflow test. CPU runtime can exceed the 30-minute practical, so use recorded full-system results for the live workshop. The reduced five-atom exercise remains the interactive EVB fundamentals exercise.

Longer lengths and platform settings are documented in the [Kemp README](../../Kemp_EVB/README.md); [scientific validation and limitations](../../Kemp_EVB/docs/FULL_ENZYME_ADAPTATION.md) remain separate from execution.

### Archived QFEP input: current source evidence

The newly uploaded Kemp_variants.zip supplies the original analysis input. Its reactive FEP matches the Des27 input after Q-index mapping. [Recovered values, energy conventions and analysis formula order](../../Kemp_EVB/docs/ARCHIVED_QFEP_PARAMETERS.md). Prefer the default source-parameter profile route to the earlier illustrative H12=10 or target-fit exercises. Explain that a source-based comparison is still not exact Q6 reproduction or convergence evidence.

### Parameter-sensitivity exercise

The workshop scan reuses saved per-state energies for multiple off-diagonal couplings and offsets. It is offline post-processing; selecting a new curve does not launch OpenMM dynamics. Multiple pairs can match a chosen forward barrier while predicting different reaction thermochemistry. Label those curves target-matched, and keep the archived-input baseline separate from them.
