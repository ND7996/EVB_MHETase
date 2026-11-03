# Deposited Amber 1–4 exception scaling audit

**Status:** source scales confirmed; product pair assignment still requires topology review.

- Source: `pedro_paper_MD_inputs/MD/wtstep2.top`
- SHA-256: `4073f3279ef5d643cbb2a616030e54fbec01e26af37754fc97492b0c7d31e3d1`
- SCEE array: 210 entries; 206 use 1.2 and 4 use 0.0.
- SCNB array: 210 entries; 206 use 2.0 and 4 use 0.0.

For active 1–4 pairs, the deposited Amber convention is `q_i q_j / 1.2`, arithmetic-mean sigma, and geometric-mean epsilon divided by 2.0. 1–2 and 1–3 pairs remain fully excluded. The four zero-scale array records are retained as special source entries; this audit does not map or reinterpret them.

For the future P System, derive exception membership from the mapped P connectivity and rebuild terms whenever either endpoint particle parameters or the graph class changes. Never copy the R exception value for a changed pair. This audit supplies only the global scaling convention.

No OpenMM System, energy, minimization, MD, FEP, or EVB calculation was performed.
