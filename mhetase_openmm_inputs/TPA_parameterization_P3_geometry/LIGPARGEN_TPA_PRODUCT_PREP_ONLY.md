# LigParGen candidate handoff for P3 TPA parameters

**Status: prep-only candidate; no LigParGen parameter job has been run and no output has been accepted.**

## Why this route is worth checking

The current P3 R endpoint has no source record for the neutral C1 carboxylic-acid group in product TPA. Yale’s LigParGen provides OPLS-AA atom typing and CM1A-family partial charges and writes complete ligand parameters, including bonds, angles, torsions, impropers and Lennard-Jones terms, for OpenMM. Its guide says the supplied atom names and ordering are preserved. This is a closer force-field-family lead than transferring the already-rejected OPLS-AA/M GROMACS candidate, but that alone does **not** establish compatibility with P3’s FFLD assignment.

- Official information: [LigParGen software page](https://jorgensenresearch.com/software), [LigParGen 3.0 download](https://jorgensenresearch.com/ligpargen/download), [user guide](https://jorgensenresearch.com/ligpargen/guide).
- The current project’s installed OpenMM/EVBOpenMM Python environment is already present. The optional Windows desktop app is not installed. The Yale page lists Windows 10/11, a 170 MB installer and a per-user installation; the installer download may require interactive verification.
- Prefer the local desktop app if this route is later authorized, so P3 substrate structures are not uploaded to a web service. Its generated files should live under `D:\MHETase\parameterization_toolchain\.local_tools\LigParGen` or another ignored local-only location, not in the Git repository.

## Prepared chemical inputs

Use these existing atom-mapped 17-atom product TPA files in the parent `mhetase_openmm_inputs` directory; each has net formal charge −1 and the same atom order and molecular graph:

- `..\p3_TPA_product_O3_negative_geometry.sdf`
- `..\p3_TPA_product_O4_negative_geometry.sdf`
- Atom names/elements: `TPA_product_P3_geometry_atom_map.csv`
- Expected TPA internal graph and counts: `p3_product_local_bonded_term_inventory.json`
- P3 product geometry and mapped 28-atom product context: files in this directory and `..\mhetase_P3_product_TPA_SER183_local_28atom_geometry_only.pdb`

O3-negative and O4-negative inputs are alternate Lewis/resonance localizations of the same formal monoanion. They are separate audit inputs, not evidence for separate reaction states. Keep whichever atom order/output is used explicitly tied to the P3 map.

## Future job specification (not executed)

If LigParGen is run later, use the charged-molecule setting `1.14*CM1A`; the official guide says the 1.14 scaling is not applied for ions. Do not use its default `1.14*CM1A-LBCC` option, which the guide specifies for neutral molecules. Record the exact app version, charge option, input SHA-256, output file list, `CITE.txt`, log and all warnings. Generate independent outputs for both localized SDFs and preserve their mapped atom names/order. The guide says its BOSS charge cycle performs three OPLS-AA optimization/charge iterations while retaining the input coordinates in output files; record this behavior and do not interpret those internal steps as validation of the enzymatic reaction path.

Before any parameter bundle can be considered for a P-state build, audit all of the following:

1. Exactly 17 heavy/H atoms, unique mapped names and elements in the supplied order; no missing/extra atoms.
2. Correct complete TPA product graph: 17 expected internal bonds, 25 angles, 34 proper torsions and 8 improper centers, with every expected term present and no unexplained extra term.
3. Atom partial charges and total charge are reported; the mapped TPA net charge is −1.0 e within a declared numerical tolerance. Record whether the O3/O4 pair is symmetry-equivalent in charges, types and bonded terms, or explain the localization differences.
4. Preserve the complete OpenMM deliverable trio (`.openmm.xml`, `.openmm.pdb`, `.openmm.py`) plus `CITE.txt` and the log. The official guide says to load via the generated Python `build()` wrapper because geometric LJ combining and BOSS impropers cannot be represented by the XML alone. Confirm the resulting OpenMM parameters use conventions compatible with the P3 R source and EVBOpenMM builder: units, geometric LJ mixing, 1–4 scaling, torsion convention and exceptions/exclusions. Compare atom-by-atom values for chemically unchanged atoms where comparison is meaningful; do not transfer R charges by atom type alone.
5. Reconcile the TPA–Ser183 peptide boundary, regenerated Ser parameters, local CMAPs, 1–4 pairs and total system charge. The separate Ser candidate and boundary audit remain candidate-only.
6. Reconcile the five P3 disulfides and their charges/terms under the **same** force-field route. LigParGen only parameterizes the organic ligand and does not solve the protein/disulfide source problem.
7. Only after the full source-consistent R/P Systems pass static comparison may the product bundle be promoted into the P3 builder. A ligand output alone is not a product System or EVB model.

## Prepared output auditor (not run)

`audit_ligpargen_tpa_openmm_candidate.py` is prepared to load the generated `NAME.openmm` package using its documented `build()` wrapper and write a JSON audit. It checks the 17-atom map/order, element order, exact SDF bond graph, expected angle paths, expected four-atom torsion paths and −1 e partial-charge closure. It records output force classes and artifact hashes. Path presence alone does not classify proper versus improper terms or Fourier multiplicities; verify all 34 proper paths and eight mapped impropers from the generated parameter records. It also does not compare the generated values with P3 FFLD; those remain manual review gates. The script has not been run because no LigParGen output exists and this work remains prep-only.

When parameter generation is authorized and files are available, the prepared PowerShell pattern is:

```powershell
. 'D:\MHETase\parameterization_toolchain\use_mhetase_evb_tools.ps1'
python 'D:\MHETase\mhetase_openmm_inputs\TPA_parameterization_P3_geometry\audit_ligpargen_tpa_openmm_candidate.py' `
  --output-dir 'D:\MHETase\parameterization_toolchain\.local_tools\LigParGen\TPA_O3' `
  --package-name TPA_O3 `
  --sdf 'D:\MHETase\mhetase_openmm_inputs\p3_TPA_product_O3_negative_geometry.sdf' `
  --report 'D:\MHETase\mhetase_openmm_inputs\TPA_parameterization_P3_geometry\ligpargen_TPA_O3_audit.json'
```

Repeat with the O4-negative input, `--output-dir ...\TPA_O4`, `--package-name TPA_O4` and report path `ligpargen_TPA_O4_audit.json`. This command is documentation only; it has not been executed.

## Remaining model gates

This route does not supply the missing P3 production R/P Systems, four reviewed reactive Morse terms, soft-pair parameters, α/H12 fit, or mechanism-resolving path data. The paper’s 18.22 kcal/mol barrier remains a comparison/calibration target, not a molecular parameter. The supplied intermediate geometry supports the mapped water→His486→Ser183 proton identity but does not show the required C1–O2 bond-order response or establish concertedness.

No software was installed, no structure was uploaded, and no atom typing, parameter generation, force-field assignment, OpenMM Context, energy, minimization, MD, FEP, QM or EVB job was run while preparing this handoff.

