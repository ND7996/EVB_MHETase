# EVB in Q6 and OpenMM/EVBOpenMM

EVB is the reaction model. Q6 and OpenMM are simulation engines; EVBOpenMM adds an EVB model/workflow layer to OpenMM. Sharing the matrix algebra does not guarantee identical Hamiltonians, sampling or results.

| Topic | Shared concept | Paper's Q6 setup | This OpenMM example |
| --- | --- | --- | --- |
| States | Same mapped atoms with different bonding/charges. | Two reactive states; 22 Q atoms. | Imports both native states into the full-enzyme scaffold; separate five-atom model teaches fundamentals. |
| Coupling/offset | Off-diagonal mixing and relative diagonal origin. | Archived protocol input: constant H12=100.4, native alpha=−110 kcal/mol. | Source comparison applies the Morse correction; workshop grid varies parameters explicitly. |
| Dynamics | Forces act on molecular configurations. | Qdyn and its native topology/FEP formats. | OpenMM kernels and Python API, with EVBOpenMM force construction. |
| Mapping | Sample lambda-weighted potentials and retain both state energies. | 30 replicas; 30 ns equilibration; 51 × 200 ps production. | Restartable workflow exists; the practical uses a short saved dataset rather than fresh long MD. |
| Profile analysis | Mix/reweight/bucket energies consistently. | QFEP analysis input and native energy records. | Default source route mixes per-frame energies before exponential bin averaging; native binary parity is not established. |
| Force fields | Parameters belong to the chosen model. | Reaction EVB: OPLS-AA/TIP3P. Separate conventional MD: Amber ff19SB/GAFF2/OPC. | Imports the Q-OPLS reactive model. Amber file support is a separate capability. |
| Units | Energy/length/reference conventions must agree. | kcal/mol and angstrom in the native files. | OpenMM internal kJ/mol and nm; reports convert back to kcal/mol. |
| Morse energy zero | A relative state shift affects mixing. | Minimum −De. | Zero-minimum wells; +44.5 kcal/mol on P restores this convention-only gap. |
| Boundary/electrostatics | Environment changes the Hamiltonian. | SCAAS sphere and local reaction field. | Changed nonperiodic direct-electrostatics droplet, wall and fixed outer protein; no LRF equivalence claim. |
| Hardware/software | Numerical implementation affects precision and speed. | Compiled Q6 toolkit. | OpenMM supports CPU/GPU; no Q6 or Voth/LAMMPS build is needed for the practical. |
| Outputs | Preserve atom order, energy definitions and provenance. | Native .en, restart, DCD and analysis outputs. | CSV/JSON, DCD/PDB and XML/checkpoints; no automatic Q-style .en file. |
| Validation | Reference calibration, overlap, replicas and numerical checks matter. | Published results refer to the authors' setup. | Engineering checks/source comparison are not a validated reproduction; target matches are not predictions. |

## Explain the figures correctly

1. The five-atom core is an imposed-path potential/mixing exercise, not an enzyme PMF.
2. The source comparison reuses the saved short full-enzyme OpenMM data; its about 9.57 kcal/mol estimate is not established agreement with the paper's13.2±0.6.
3. The workshop grid deliberately matches one chosen forward barrier. Different matching pairs have different reaction free energies. A single target does not identify two parameters.
4. Grey dashed is the archived baseline on the same energies, blue the selected candidate, red the chosen target. Markers are binned maxima, not validated molecular transition states.
5. Centring subtracts the selected peak's raw gap from both curves. It changes only the display origin. Raw/corrected gap zero is not a required free-energy maximum.

## Applying the method to other enzymes

The workflow concepts transfer: define the mechanism/states, map atoms, establish parameters and references, sample and validate. Kemp numerical couplings, offsets, charges and soft pairs must not simply be copied to MHETase or another phosphotriesterase. Those systems require their own chemistry, state mapping and calibration evidence.
