# Knott et al. PNAS 2020 supporting-information audit

## Source and local files

- Article: Knott et al., “Characterization and engineering of a two-enzyme system for plastics depolymerization,” PNAS 117 (2020), DOI `10.1073/pnas.2006753117`, PMCID PMC7568301.
- Supplementary archive: retrieved from the official Europe PMC endpoint, `https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7568301/supplementaryFiles`.
- Archive: `knott_PMC7568301_supplementary.zip` (18,540,688 bytes; SHA-256 `D81239637672AA517AFC29BC7B9F4048065C6A2D920D5D9AF5501A6C58B196D2`).
- Extracted review folder: `knott_PNAS_SI\`.
- PDF: `pnas.2006753117.sapp.pdf` (3,233,233 bytes; SHA-256 `A19C58D1BBD0D684369189183DE9918C8527841D79C3986D50E5290E45B7EE2B`), 37 pages, no embedded files.
- Spreadsheet: `pnas.2006753117.sd01.xlsx` (19,813 bytes; SHA-256 `957174E1E1D18D606A9DFADBB8B876451F14E19D88FE80ECE20B5818AF61B602`). The workbook has only “Plasmid construction”, “Synthesized DNA fragments”, and “Primers” sheets; it is not reaction-simulation data.
- The archive includes four static figures as JPG/GIF, three MP4 movies, the PDF and the spreadsheet. The movies remain in the ZIP and were not extracted.

## Directly relevant deacylation method in the SI

The supplementary methods describe QM/MM two-dimensional umbrella sampling for deacylation:

- The classical model was built in CHARMM, then converted to Amber with CHAMBER. QM/MM used Amber's SCC-DFTB method, third-order 3OB parameterization (DFTB3/3OB), with PME and an 8 Å cutoff.
- The deacylation QM region contains the MHET acyl-enzyme substrate, catalytic Ser225, Asp492 and His528 (each region cut across the Cα/Cβ bond), and one attacking water; ethylene glycol was removed. The article/SI report 39 QM atoms and QM charge −2, with hydrogen link atoms at QM/MM covalent boundaries.
- The two reaction coordinates are the forming water-O–carbonyl-C bond (`r1`) and breaking acyl-enzyme C–O-Ser bond (`r2`). Each receives a 400 kcal mol⁻¹ Å⁻² harmonic umbrella restraint. Windows are spaced by 0.1 Å; reported ranges are 1.3–3.4 Å for `r1` and 1.3–3.9 Å for `r2`, omitting selected high-energy combinations.
- Each window has 25 ps equilibration and 500 ps collection in NVE. The 2D surface was reconstructed with variational free-energy profile (vFEP); ten-block averaging was used for uncertainty estimates.
- For illustrative transition-path sampling, they report 2 ps Aimless Shooting trajectories; the deacylation movie is the last accepted trajectory, with 13 of 23 trajectories accepted. The authors explicitly say the path-sampling trajectories were illustrative and no data were analyzed from them.

These details provide a defensible **literature protocol and comparison target** for the deacylation event. They are not an OpenMM setup recipe: the work used Amber 12, CHARMM-derived classical parameters and SCC-DFTB3 QM/MM. Reproducing those QM/MM calculations is distinct from running the P3 FFLD/OPLS EVB model through `D:\EVBOpenMM\src`.

## What the supplement does and does not provide

Figure S6 plots one-dimensional PMFs along the two-dimensional minimum-free-energy paths. The figure is useful for qualitative profile shape, but the SI does not include tabulated PMF ordinates or a machine-readable two-dimensional free-energy grid. The PDF has no embedded topology or data attachments. The XLSX contains plasmid/DNA/primer records. The three movies are visualizations, not trajectories with coordinates and energies. No production topology, coordinate set for each umbrella window, per-frame QM/MM energies/gradients, or fitting data suitable for EVB Morse/soft-pair parameter fitting was recovered from this official supplementary archive.

The main paper's reported deacylation targets remain ΔG‡ = 19.8 ± 0.10 kcal mol⁻¹ and ΔG_rxn = +2.6 ± 0.07 kcal mol⁻¹, with no metastable configuration reported along the minimum-free-energy path. Use these as **out-of-fit validation comparisons**, together with method caveats; they do not determine the individual reactive Morse terms, soft-pair parameters, state offset, or coupling.

The two sampled coordinates are heavy-atom bond distances. His528 is part of the QM region and is proposed to relay a proton from water to Ser225, but the supplement does not give a separate proton-transfer free-energy coordinate or per-window proton-transfer statistics. It therefore does not resolve the relay's timing or prove that a four-pair classical EVB parameterization represents the transient protonated-His geometry. Validate the proton path independently.

## Consequence for the P3/OpenMM build

1. Use the exact published 2D reaction coordinates and PMF/barrier/reaction-free-energy values to define external checks for an overall one-barrier deacylation profile.
2. Keep the P3 current four-pair R→P atom map as a testable endpoint model. The SI supports a two-heavy-bond-coordinate deacylation surface, but does not by itself validate His486–H2 bonding or C1–O2 tetrahedral/oxyanion valence in this P3 EVB representation.
3. Obtain or generate method-matched reference geometries/energies (and ideally gradients) for fitting the EVB parameters. Do not fit four Morse terms by treating the single literature barrier as four separate bond parameters.
4. Maintain method separation: this SI's Amber/DFTB3 free-energy data and the Pedro 2023 SMD work value are validation/comparison evidence, not P3 FFLD/OPLS state parameters.

No OpenMM energy calculation, QM calculation, minimization, MD, umbrella sampling or FEP was run in this audit.
