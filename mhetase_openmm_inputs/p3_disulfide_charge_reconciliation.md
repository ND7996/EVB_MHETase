# P3 disulfide charge and topology reconciliation

Status: `CHARGE_ARITHMETIC_RECONCILED__DISULFIDE_PARAMETER_TRANSFER_UNRESOLVED`.

## Pair-by-pair charge evidence

The P3 input contains five S-S-linked cysteine pairs. In the FFLD log each linked SG carries -0.9 e and is labelled as an RS- atom, so each pair sums to -1.8 e. The available OPLS-AA/M CYX comparison changes each linked cysteine residue by +1.0 e, or +2.0 e per pair and +10.0 e across all ten residues.

| P3 disulfide pair | FFLD SG charges (e) | FFLD SG sum (e) | CYX candidate delta (e) |
|---|---:|---:|---:|
| CYS9:SG-CYS50:SG | -0.9, -0.9 | -1.8 | +2.0 |
| CYS182:SG-CYS487:SG | -0.9, -0.9 | -1.8 | +2.0 |
| CYS261:SG-CYS278:SG | -0.9, -0.9 | -1.8 | +2.0 |
| CYS298:SG-CYS306:SG | -0.9, -0.9 | -1.8 | +2.0 |
| CYS535:SG-CYS557:SG | -0.9, -0.9 | -1.8 | +2.0 |

The FFLD atom-charge sum is -20.0028 e against its reported -20.0 e. Adding the CYX comparison's +10.0 e gives -10.0028 e arithmetically; this is not an approved system charge. Recompute total charge and ion count from the selected complete parameter set.

## Full linked-cysteine residue charge check

The comparison of the complete ten-atom residues sharpens the issue: each FFLD-linked CYS residue sums to −1.000 e, while the EVBOpenMM OPLS-AA/M CYX reference residue sums to 0.000 e. Thus, taking the FFLD cysteine charges unchanged would make the ten disulfide-linked residues contribute −10 e in total; the CYX reference contributes 0 e for those residues. This is evidence of a serious charge-state/source mismatch for the linked residues, not permission to add +1 e arbitrarily. The OPLS CYX bonded terms also differ from FFLD and require a full source-consistent reconciliation.

| Linked residue | FFLD charge sum (e) | OPLS CYX reference sum (e) | Difference (e) |
|---|---:|---:|---:|
| CYS9 | -1.000 | 0.000 | +1.000 |
| CYS50 | -1.000 | 0.000 | +1.000 |
| CYS182 | -1.000 | 0.000 | +1.000 |
| CYS261 | -1.000 | 0.000 | +1.000 |
| CYS278 | -1.000 | 0.000 | +1.000 |
| CYS298 | -1.000 | 0.000 | +1.000 |
| CYS306 | -1.000 | 0.000 | +1.000 |
| CYS487 | -1.000 | 0.000 | +1.000 |
| CYS535 | -1.000 | 0.000 | +1.000 |
| CYS557 | -1.000 | 0.000 | +1.000 |

## Where the charge difference comes from

The backbone charge subtotal (N, H, CA, HA, C, O) is identical between these records. The −1 e FFLD subtotal is entirely in the linked cysteine side chain: CB, HB2, HB3 and SG. FFLD's own atom comments identify CB as `C in RS- thiolate` and SG as `S in RS-`; the CYX reference removes the thiol hydrogens and gives the disulfide side-chain group a net charge of 0 e. This confirms the difference is a linked-CYS chemical-state assignment issue, not a peptide-boundary bookkeeping artifact.

| Linked residue | FFLD backbone (e) | CYX backbone (e) | FFLD side chain (e) | CYX side chain (e) |
|---|---:|---:|---:|---:|
| CYS9 | 0.000 | 0.000 | -1.000 | 0.000 |
| CYS50 | 0.000 | 0.000 | -1.000 | 0.000 |
| CYS182 | 0.000 | 0.000 | -1.000 | 0.000 |
| CYS261 | 0.000 | 0.000 | -1.000 | 0.000 |
| CYS278 | 0.000 | 0.000 | -1.000 | 0.000 |
| CYS298 | 0.000 | 0.000 | -1.000 | 0.000 |
| CYS306 | 0.000 | 0.000 | -1.000 | 0.000 |
| CYS487 | 0.000 | 0.000 | -1.000 | 0.000 |
| CYS535 | 0.000 | 0.000 | -1.000 | 0.000 |
| CYS557 | 0.000 | 0.000 | -1.000 | 0.000 |

## What the topology audit resolves

The supplied `initial.mae` and FFLD have identical 8,199-edge graphs. The active filtered R endpoint PDB has 8,204 edges and contains every FFLD edge plus the five disulfide links. The original `initial_structure.pdb` parsed by OpenMM has 8,178 edges; it misses 25 within-SMT edges and the CYS182-SMT183 peptide boundary. The active R endpoint therefore resolves the prior 26-edge connectivity concern.

A separate coordinate audit measures the five SG-SG distances at 1.999-2.091 Å in R and 1.999-2.091 Å in P. The original, R and P coordinates at the disulfide CB/SG sites are identical. This supports retaining the structural links, but it does not validate their parameter values.

## Why disulfide parameters remain unresolved

Within the ten disulfide residues, the CYX comparison has 50 bond terms with differing values and 5 CYX-only S-S bonds; 10 CYX-only angles; and 60 CYX-only torsion signatures plus 60 differing matched torsion signatures.

The CYX records are traceable candidates from EVBOpenMM OPLS-AA/M, but they have not been reconciled numerically with P3 FFLD 4.1.0/OPLSAA. The candidate charge shift is +10 e over the five pairs; bonded terms and exclusions also differ. Do not splice the source terms or charge deltas into P3 without reconciling the complete local parameter set.

## Next R-state gate

1. Select one R/P force-field source and protonation/ion state.
2. Resolve all ten cysteines and five disulfides under that source, including charges, bonded terms, and 1-4/exclusion effects.
3. Preserve the active R endpoint PDB topology, which contains the MAE/FFLD graph plus the five disulfides.
4. Recompute the full-system charge and ion count from approved parameters.
5. Only then serialize and statically audit a production R OpenMM System.

The machine-readable pair records and topology context are in `p3_disulfide_charge_reconciliation.json`. No force-field values were changed and no molecular calculation was run.
