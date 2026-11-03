# Pedro et al. JCIM Supporting Information: local audit

## Provenance

- Article: Platero-Rochart et al., “Prediction of Enzyme Catalysis by Computing Reaction Energy Barriers via Steered QM/MM Molecular Dynamics Simulations and Machine Learning,” J. Chem. Inf. Model. 2023, DOI 10.1021/acs.jcim.3c00772.
- Supporting Information DOI: 10.1021/acs.jcim.3c00772.s001.
- Public ACS Figshare article ID: 23730535; file ID: 41660428.
- Download URL: https://ndownloader.figshare.com/files/41660428
- Local file: ci3c00772_si_001.pdf.
- Size: 4,400,813 bytes. MD5: 26f02ae2ed9df64843414b95735b6677.
- PDF metadata/render: 8 pages. Text extracted with PyMuPDF. Embedded file count: zero.

## Contents found

The PDF contains supplementary figures S1-S6 and tables S1-S5: workflow schematic, sMD convergence plot, QM-region depictions, ML prediction plots, pulling-work trajectory ensemble figure, atom indices for PLS coefficients, and model-performance tables.

It does not contain a separate Amber topology, parameter or coordinate file, trajectory frames, per-frame QM/MM energies or gradients, or a free-energy surface. The public Figshare metadata lists only this PDF as a file. Therefore the downloaded SI is useful for understanding paper methods and results, but it does not provide an EVB fitting dataset or product-state atomwise force-field parameters.

## Data-statement discrepancy

The main article's data availability statement says the solution topology, selected table log files, and ML matrices are included “as attachment to the Supporting Information,” with remaining raw data available on request. The accessible public SI record exposes one PDF only, and that PDF has no embedded attachments. This audit does not establish whether the referenced topology/logs were distributed elsewhere or were omitted from the public SI record. Treat those files as unavailable until they are recovered from another author archive or obtained from the authors.

The article's published method is Amber20/ff19SB, GAFF/RESP for the modified substrate, and DFTB3 for the steered QM/MM reaction calculation. These are paper-method assets; they do not directly parameterize the P3 FFLD/OPLS endpoint pair and do not provide EVB parameters.

## Reproduction commands

From PowerShell, using the installed Poppler pdfinfo and PyMuPDF in the base Conda Python:

    pdfinfo D:\MHETase\mhetase_openmm_inputs\external_reference\ci3c00772_si_001.pdf
    C:\Users\Nayanika\miniconda3\python.exe -c "import fitz; d=fitz.open(r'D:\MHETase\mhetase_openmm_inputs\external_reference\ci3c00772_si_001.pdf'); print(d.page_count, d.embfile_count())"

This is a source-content audit only; it does not run QM, parameterization, OpenMM energies, or EVB.