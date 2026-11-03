# Platero-Rochart et al. SMD input audit

## Provenance

The files below were retrieved from the authors' Zenodo deposit for the 2023 JCIM paper:

- Zenodo record: https://zenodo.org/records/13149215 (DOI 10.5281/zenodo.13149215)
- Article: https://doi.org/10.1021/acs.jcim.3c00772
- Article supporting information: https://doi.org/10.1021/acs.jcim.3c00772.s001
- Downloaded archive: `Platero_Rochart_2023_SMD.tar.bz2`
- Published archive MD5: `b10ebab66bbdf5480b0277c872c42bf8`; local checksum matches.

The extracted author files are in this folder: `SMD/cv.in`, `SMD/qmmm.in`, and `SMD/wtstep2_8764.rst`. The archive contains a 73,608-atom restart plus steering and QM/MM settings; it contains no trajectory frames or per-frame energy/work series.

## Exact steering definition in `cv.in`

Both collective variables are DISTANCE variables and are steered simultaneously along two-point linear paths (`npath=2`, `path_mode='LINES'`):

| CV | Amber atom serials | Project identity | Path length (Å) | Harmonic constant |
|---|---|---|---|---|
| `O-attack` | 2597, 68233 | acyl carbon C1 to attacking-water O | 3.3752 → 1.2 | `NHARM=1`, `HARM=600` |
| `CO-breaking` | 2597, 2599 | acyl carbon C1 to Ser225 O1 | 1.3713 → 2.0 | `NHARM=1`, `HARM=600` |

The input values `HARM=600` are steering-force settings in the author's Amber SMD input. They are **not** EVB Morse well depths, EVB coupling, state offsets, or transferable force constants. The two coordinates define the authors' heavy-atom pulling path; there is no independently specified proton-transfer CV in this file. The proton relay is therefore not proven to occur concertedly in time by the steering deck alone.

## Exact principal controls in `qmmm.in`

- 10,000 integration steps × 0.0002 ps = 2 ps.
- Initial/target temperature 300 K; Langevin collision frequency `gamma_ln=1.0 ps−1`.
- Constant-pressure settings: `ntb=2`, `ntp=1`, `pres0=1` bar; periodic, truncated nonbonded cutoff `cut=10 Å`.
- QM/MM enabled (`ifqnt=1`); semiempirical QM model `DFTB3`; total explicit QM-region charge `−2`; `qmcut=10 Å`; DFTB electronic temperature `dftb_telec=100`.
- Deposited `qmmask` contains 38 explicit atoms: His528/local His486 (11); Ser225–acyl-TPA fragment/local Ser183 (18); Asp492/local Asp450 (6); attacking water (3). This file does not reconcile the paper's text-reported 39 QM atoms or determine the link-atom convention.

The atom mask is the one encoded in `qm_region_candidate.json`; that JSON is a reference/partition candidate for EVBOpenMM and does not activate DFTB3 within EVBOpenMM.

## Static coordinate reconciliation

Read-only parsing of `wtstep2_8764.rst` using OpenMM's `AmberInpcrdFile` gives 73,608 atoms. Compared in input order with `mhetase_paper_amber_R.pdb`:

- direct coordinate RMS displacement = 0.000500 Å;
- maximum single-atom displacement = 0.000850 Å;
- the small differences are consistent with PDB coordinate rounding.

The two start distances measured from the restart are:

- C1(2597)–water O(68233) = 3.3751716 Å vs input 3.3752 Å;
- C1(2597)–Ser O1(2599) = 1.3713309 Å vs input 1.3713 Å.

This verifies the atom serial interpretation and that the paper R PDB is the same starting structure to coordinate precision. The full-system R/P map identifies those same atoms as `R:1:183:C1`, `R:1:20616:O`, and `R:1:183:O1`.

## What this audit supports and what remains open

This archive now gives the exact SMD starting structure, two geometric steering definitions, QM-region selection, charge, method, and principal simulation controls. It improves the structural/method setup for recreating the paper's reaction path and checking the proposed two-state EVB geometry.

It does not provide a transition-path ensemble, per-frame DFTB3 energies/gradients, a two-dimensional free-energy surface, EVB Morse parameters, soft-pair parameters, EVB coupling, or the R/P state energy offset. The paper's SMD pulling-work barrier remains a comparison target rather than an EVB fitting dataset. The separate Zenodo `MD.tar.bz2` archive was retrieved on 2026-11-03. Its size (1,676,263,876 bytes) and MD5 (`68fac5aae10c8ef1f60f12a9415c177d`) match the official record. The complete tar member listing contains only an `MD/` directory: equilibration/minimization/production inputs, `wtstep2.top`, `wtstep2.crd`, a restart, and compressed `wtstep2_strip` DCD/PDB trajectory files. It contains no SMD reaction trajectories, per-trajectory pulling-work values, or QM/MM reaction energies. The large DCD member remains compressed in the downloaded archive; it is a classical MD conformational resource, not an EVB fitting dataset. The official ACS SI PDF has been audited separately; it contains supplementary figures/tables only and has no embedded files. The public ACS Figshare record exposes only that PDF, although the main-article data statement says topology/logs/matrices are SI attachments. Treat recovery of those assets as unresolved; see PEDRO_JCIM_SI_AUDIT.md.

No simulation, minimization, QM calculation, or parameterization was run for this audit.

## Cross-check against the article full text and SI record

The official Europe PMC full text (`pedro_fulltext.xml`) independently states that the QM region is 39 atoms/net charge −2; RC1 shortens water O–carbonyl C and RC2 lengthens Ser225 O–carbonyl C; both receive 600 kcal mol⁻¹ Å⁻² harmonic steering; the trajectories are 2 ps, 0.2 fs, 300 K and 1 bar. The archived `qmmm.in` explicit mask enumerates 38 atoms, so the 38-versus-39 discrepancy is real in the files and must remain unresolved until the authors' boundary/link-atom accounting is established. Do not add an atom by guess.

The official ACS Figshare SI record (article 23730535; file 41660428) was downloaded from https://ndownloader.figshare.com/files/41660428. The 4,400,813-byte PDF matches its supplied MD5 (26f02ae2ed9df64843414b95735b6677) and has eight pages. Full text extraction and page rendering show supplementary figures S1-S6 and tables S1-S5; PyMuPDF reports zero embedded PDF files. The public Figshare metadata lists this PDF as the record's sole file, so the downloaded SI does not contain a separate solution topology, table logs, ML matrices, or raw path data. This conflicts with or leaves ambiguous the main-article data statement that topology/logs/matrices are “included as attachment to the Supporting Information.” No separate topology was recovered in this audit; request it from the authors or locate the full data archive before treating it as available. The published SI provides no EVB parameters. See PEDRO_JCIM_SI_AUDIT.md.


## Full Zenodo MD archive inventory (2026-11-03)

The 1.676 GB MD archive has now been retrieved and checksum-verified against Zenodo metadata. It adds the authors' WT MD preparation inputs and compressed classical MD trajectory files, but does not add reaction-steering trajectories or work/energy series. Keep this archived Amber/CHARMM-family data separate from the P3 FFLD/OPLS EVB systems. The large nested DCD remains compressed because it does not supply the missing reaction-path energetics needed for EVB fitting.
