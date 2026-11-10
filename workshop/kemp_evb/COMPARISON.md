# Q6 and OpenMM/EVBOpenMM: similarities and differences

**EVB is the reaction model; Q6 and OpenMM are simulation engines.** The choice of engine does not make H12 a barrier or turn a short trajectory into a converged free-energy profile.

| Topic | What is shared | Paper's Q6 setup / supplied files | OpenMM and this workshop |
| --- | --- | --- | --- |
| States | Mapped atoms with different bonding and charge distributions. | Two states; 22 reactive atoms in the supplied FEP definition. | The same full states must be imported for reproduction. The live teaching model includes only five atoms and selected bonded components. |
| Coupled surface | Diagonalize the EVB Hamiltonian; lower eigenvalue and derivatives define its adiabatic surface. | Uses a reference-calibrated model/analysis whose complete fitted settings are not yet verified in this upload. | CustomCVForce evaluates the reduced lower surface; energies are checked against EVBOpenMM. Teaching H12/offset are illustrative. |
| Sampling | Mapping potentials, per-state energy records, temperature and adequate sampling matter. | 30 replicas/case, 30 ns equilibration and 51 x 200 ps mapping/replica. | EVBOpenMM provides mapping/FEP and EVB analysis APIs; our imposed teaching scan is not mapping sampling. |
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
5. Show the separate classical Amber/OpenMM DCD as file/engine compatibility, not reaction EVB.
6. Explain what remains to reproduce the paper: complete import, missing input/analysis settings, boundary support and numerical/sampling validation.

The publication's full-system barriers and the workshop's reduced potential curves are different observables from different models. Displaying them together is not evidence of validation, and tuning an illustrative slider until one number matches the paper does not calibrate the enzyme.

## Full-enzyme experimental extension

The selected extension imports all enzyme/solvent atoms and native state changes into EVBOpenMM with a changed finite-droplet electrostatics/boundary model. It has a separate validation track; no exact Q6 or published-barrier reproduction is claimed. From `Kemp_EVB`, after installing the documented environment and EVBOpenMM:

```bash
python scripts/full_enzyme.py --mode validate
python scripts/full_enzyme.py --mode trial
```

Use the saved teaching exercises for the scheduled 30-minute practical; the full-system construction/trial duration depends on hardware. The full trial writes a DCD, topology and diagonal energies, but its 90 total steps cannot yield a free-energy barrier. Read [the validation status](../../Kemp_EVB/docs/FULL_ENZYME_ADAPTATION.md) before extending it.
