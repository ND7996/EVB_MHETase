# Lab Gaussian/Amber endpoint audit

This route uses the newly uploaded files directly, without substituting the older Psi4/RESP or OPLS Systems. See `lab_executed_checks.json` for source hashes and actual execution results.

| Lab unit | Library atoms / charge | Gaussian atoms / charge | Interpretation |
|---|---|---|---|
| STP |25 / −1|37 / −1|Acyl-enzyme Ser unit; extra quantum atoms are consistent with caps, but a cap-to-library fitting protocol is not supplied.|
| STM |27 / −2|39 / −2|Tetrahedral intermediate candidate; a coupled protonated His must be represented to conserve the reaction-state total charge.|
| TPA |17 / −1|17 / −1|Monoanionic product; regenerated Ser is represented separately.|

All six optimization/charge logs terminate normally; the three optimizations finish and the ESP charge counts/sums agree with their Gaussian jobs. The charge calculations are B3LYP/6-31G(d,p), Pop=MK. They do not establish a subsequent RESP fit or prove that the library charges were derived from the supplied logs. Libraries are retained as supplied. `03_TPA.opt.xyz` has18 atoms and an xTB header, so it is not the17-atom Gaussian structure and is not used for charge mapping.

The PDB reactant residue called SMT contains25atoms. The new SMT library unit contains27atoms, so matching by residue name would be incorrect. Graph matching assigns the25-atom **STP** unit instead. Symmetry-related graph maps must have identical charge/type assignments; otherwise assembly stops. The product uses the17-atomTPA unit. Free TPA's library head/tail markers are cleared in derived templates so they cannot create peptide links.

The new custom atom types are namespaced; frcmod entries cannot overwrite ff14SB protein types globally. Internal bonded/nonbonded terms are copied from the audited library/frcmod component. Peptide boundary terms are explicit ff14SB backbone aliases. Both reactant peptide bonds have positive force constants; all structural bonds and angles have exactly one active term. Internal charges, LJ and1–4 parameters are checked against the component System. This validates bookkeeping, not the accuracy of the chemical model.

## Structure checks

The supplied561-residue sequence aligns to568-residue6QZ4 with **zero substitutions**, missing the seven N-terminal reference residues. Local Ser183/His486/Asp450 correspond to paper Ser225/His528/Asp492. Five disulfides are retained in both endpoint candidates: local residue pairs50–9,278–261,306–298,487–182,557–535. The complete8091-atom dry R/P map is extended to all84,829 solvated particles. Solvent and10Na+ positions are shared; nonreactive nonbonded parameters agree. Three mapped water/product masses differ only by standard element-mass rounding and are aligned within0.01amu.

**Calcium review:** the original supplied `P3_MHETase/initial_structure.pdb` and derived endpoints have no calcium;6QZ4 contains a calcium ion per protein chain. No calcium was silently added. Confirm whether the lab intentionally omitted it and supply/approve its position and parameters before interpreting long simulations. Crystallographic sulfate is also not automatically included.

TPA is the supplied monoanion; its physiological protonation and the His relay states must be reviewed for the intended pH. Sequence/numbering and ion evidence can be regenerated with `python scripts/audit_lab_structures.py` and is recorded in `lab_structure_audit.json`.

## Actual OpenMM execution

Each endpoint passed a finite-energy/force test, bounded minimization and200 steps at0.25fs (0.05ps) under heavy-solute restraints. DCD, energy CSV, final PDB and checkpoint were produced. This extremely short run tests assembly and execution. Minimization convergence and equilibration are **not established**; residual maximum forces remain thousands of kJ mol−1 nm−1. Review the structure, calcium, protonation, minimization and stability before increasing duration or releasing restraints.

## What is still needed for reactive EVB/FEP

A consistent state definition (including His protonation for an intermediate), validated full reaction geometries and atom mapping, reactive bond/soft-pair treatment and a same-model reference calibration for H12 and alpha. Endpoint Gaussian optimization/ESP data do not supply a transition-state reference or reaction free energy. Do not transfer Kemp coupling/offset values to MHETase. The current runnable result is a classical endpoint candidate, not calibrated reactive EVB.
