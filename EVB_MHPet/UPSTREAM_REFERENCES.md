# Upstream references for Claude

The original lab inputs and current preparation scripts are included in this ZIP. Paper PDFs and third-party engine source are linked below rather than duplicated in the public archive.

- Pinto2021 main article: https://doi.org/10.1021/acscatal.1c02444
- Pinto supporting information, direct PDF: https://ndownloader.figshare.com/files/29066110
- Pinto published input archive: https://ndownloader.figshare.com/files/29066113 (its four text inputs are already included under reference/pinto2021/).
- Pedro/Platero-Rochart author manuscript, direct PDF: https://raw.githubusercontent.com/ND7996/MHETase/main/MHETase/P3_MHETase/MHETase.pdf
- Pedro journal article: https://doi.org/10.1021/acs.jcim.3c00772
- EVBOpenMM source, pinned revision: https://github.com/Martin-Floor/EVBOpenMM/tree/dedf301eb9b0021a4be200327cea53f5b7f034c6
- EVBOpenMM main System/API source: https://github.com/Martin-Floor/EVBOpenMM/blob/dedf301eb9b0021a4be200327cea53f5b7f034c6/src/evbopenmm/system.py

If Claude cannot retrieve external files, attach the linked SI/manuscript and your EVBOpenMM source separately. Do not let it infer missing numerical parameters without reference data. Current classical audit/preparation does not require EVBOpenMM; the future reactive adapter does.
