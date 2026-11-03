# Transferability audit: D:\EVB_epoxide workflow to MHETase/P3 EVBOpenMM

Date: 3 November 2026

## What was examined

- `D:\EVB_epoxide\README.md`
- `D:\EVB_epoxide\ToolsInstallation.md`
- `D:\EVB_epoxide\FINAL THESIS WRITE-UP.pdf` (20 pages; methods, results and conclusions, especially pp. 10-17)
- The current P3 endpoint ledger, literature-target audit, fit-record template and EVBOpenMM P3 adapter under `D:\MHETase\mhetase_openmm_inputs`

The local epoxide folder is for cis-stilbene-oxide hydrolysis by limonene epoxide hydrolase (LEH), with Asp101/Asp132 catalysis. MHETase deacylation is a different substrate and enzyme: an acyl-Ser225 ester is hydrolyzed by water, with His528 in the proposed proton relay. These are distinct reaction coordinates, residues, endpoint microstates and force-field fragments.

## What the epoxide thesis reports

The thesis describes an aqueous reference reaction used to calibrate the EVB free-energy shift (Delta alpha) and coupling (H12) against quantum-cluster energetics, then carries those same values to WT and mutant enzyme simulations. It reports M06-2X/6-31G(d,p)/SMD cluster calculations, a reported aqueous reaction energy of −17.32 kcal/mol, and a QM-cluster barrier of 21.56 kcal/mol. It reports fitted values Delta alpha = 594.92 kcal/mol and H12 = −199.98 kcal/mol (pp. 12, 14-17). Those values are system- and convention-specific; their magnitude and sign are not suitable as MHETase inputs, and the current OpenMM adapter requires a positive coupling magnitude.

The reported protocol includes a spherical 20 Å system, 1,141 waters, SCAAS boundaries, ten replicas, lambda increments of 0.02 (51 windows), 20 ps per window, a 1 fs time step, and Qfep analysis. It also describes OPLS-AA parameters generated with Schrödinger ffld_server and soft-core settings for that epoxide's reactive atoms (pp. 11-12). These are useful as questions/checklist items for a project protocol, not plug-in settings for a periodic 8,091-atom OpenMM P3 system.

The thesis reports notable limitations: barriers in the enzyme/mutants differ from earlier QM-cluster and experimental results; its aqueous reference shows an anomalous water O-H bond-length change, and the authors attribute some inconsistencies to the reference simulation (pp. 14-17). This reinforces that reproducing parameter values is not enough; endpoint stability, topology, reactive bond behavior, replica agreement and independent comparison targets must be checked.

## Internal inconsistency in the epoxide folder

The local README calls the project a GROMACS EVB simulation and `ToolsInstallation.md` gives a GROMACS topology workflow using `gmx4evb.py`. The thesis methods instead state that its production EVB/MD used Q 6.0/Qdyn6 and Qfep (p. 11), while also describing GROMACS/AmberTools setup notes. The local folder contains no `qmatoms.dat`, generated `.opls` parameter files, Gaussian output/RESP files, `ffld` outputs, `gmx4evb.py`, or supporting-documentation directory. Therefore this folder is a workflow reference, not a complete executable parameter bundle. Do not treat its docs as proof that an executable model is present.

## Transferability decision

| Epoxide item | MHETase disposition | Reason |
|---|---|---|
| General two-state Hamiltonian and FEP/mapping-lambda concept | Transfer as theory only | Same EVB framework, but implementation details depend on the EVBOpenMM code and force-field route. |
| Calibrate aqueous reference, then hold state shift/coupling fixed across variants | Useful methodological precedent | For this project, first fix and audit both MHETase diabatic Systems and reactive-bond terms; only then fit the user-selected 18.22 kcal/mol Pedro SMD barrier and +2.6 kcal/mol Knott reaction free energy. Preserve that these targets come from different studies/estimators. |
| Epoxide Delta alpha = 594.92 and H12 = −199.98 kcal/mol | Reject | Different reaction, states, charge distribution, force fields, boundary conditions and sign convention. |
| Epoxide Morse, soft-core, atom typing, OPLS values | Reject | Different reactive atom types and proprietary parameter source; none correspond to MHETase. |
| 1 fs, 51 windows, 20 ps, ten replicas, SCAAS sphere | Do not copy as defaults | Different model size, periodic/environment design and sampling implementation. Select parameters from stability and convergence requirements for the actual OpenMM System. |
| Asp101/Asp132 catalytic residues and epoxide state labels | Reject | MHETase chemistry uses Ser225, His528, Asp492, substrate acyl carbon C1 and attacking water. |

The two scalar targets cannot determine a valid P3 Hamiltonian until the underlying state force fields, four reactive Morse terms, soft-pair terms, and FEP energy-gap samples are available. The existing `fit_p3_alpha_h12_from_two_targets.py` is therefore conditional on real R/P Systems and raw mapping-FEP data; it is not a substitute for those missing inputs.

## Model-specific issue confirmed by the comparison

The current P3 adapter derives reactive Morse pairs only from endpoint bond-presence differences. These are the four net R→P changes: C1-O1 cleavage, water O-H2 cleavage, C1-water O formation, and Ser O1-H2 formation. The His528-NE2/H2 bond is present only in the P3 path snapshot, not in either endpoint, so the current two-state bond-difference mechanism does not explicitly parameterize that transient bond. The epoxide thesis cannot fill this gap. The two-state P3 model must be tested against path-level evidence for proton transfer through His528 and the C1-O2 tetrahedral/oxyanion response before it can claim to reproduce the complete proposed mechanism.

## Toolchain update from help-only checks

The Chimera-bundled utilities `parmchk2.exe`, `respgen.exe`, and `sqm.exe` return help/usage successfully with process-local `AMBERHOME` set. `sleap.exe -h` opens a `[gtkleap]$` LEaP-style shell prompt. No standalone `resp.exe` or `tleap.exe` was found in that bundle. VeloxChem RESP and GAFF database support is present in the active Python environment. This is enough to prepare an Amber-family fragment workflow, but it does not create P3-compatible OPLS terms or repair the broken Conda launcher. Keep all Amber-family trial products separate from the P3 FFLD/OPLS route unless both endpoints are deliberately rebuilt in one consistent Amber force-field family.

## Consequent next work for P3

1. Preserve the source-verified 8,091-atom P3 R structure and resolve its FFLD graph/CYX discrepancy; do not promote the existing mixed-source audit XML.
2. Generate and review a P endpoint force field from an explicitly compatible OPLS-AA source, including the new C1-COOH group and regenerated Ser225; do not transplant GAFF/RESP data into the P3 model.
3. Prepare method-matched reference points that span R-like, the barrier region and P-like structures, tracking both paper heavy-atom coordinates, water-H2/His528-NE2/Ser225-O1 distances, and C1-O2.
4. Fit fixed reactive terms and audit the R/P mapping-FEP data before fitting the state offset/coupling to the selected literature target pair; record uncertainty and sensitivity.
5. Only after the model passes endpoint, topology, path-fidelity and sampling checks, run WT and then Ser131Gly (P3 SER89Gly) comparisons.

## Bottom line

The epoxide project contributes a high-level calibration strategy and useful failure lessons. It contributes no transferable MHETase force-field values, no executable parameter bundle, and no substitute for the missing P3 product System or reaction-path reference data. The MHETase build remains incomplete; the current P3 coordinates, atom map, OpenMM adapter and run-input templates are preparation artifacts, not a validated EVB Hamiltonian.
