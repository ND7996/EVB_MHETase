# Reviewed handoff status — 17 November 2026

The updated Claude handoff is merged. Current instructions are [README.md](README.md) and [RUN_ON_GPU.md](RUN_ON_GPU.md); independent findings are in [the review](docs/REVIEW_2026-11-17.md).

R/P and provisional HIE486/ASH450 I rebuild, with 84,829 particles, conserved charge/masses and bijective maps. Both five-pair EVB scaffolds rebuild. Diagnostic sampling and fitting code exists; production remains unvalidated. α/H12 are not calibrated.

The review fixes NVT barostat control, intermediate metadata, map checking, atom-order/equilibration provenance checks, replica identity, fit safeguards and JSON serialization. Newly transcribed paper targets are retained provisionally because the article was absent and source retrieval returned HTTP 403. Transferred analogue parameters require validation; the claim that QM/reference checks are unnecessary is not established.

No GPU run, meaningful equilibration, converged multi-replica sampling or validated final two-leg profile has been completed. The old one-step lane is unchanged; calcium remains excluded by scope. Historical detailed claims are retained in docs/CLAUDE_ASSESSMENT_2026-11-16.md.

Second handoff update: 42 tests now pass, including synthetic MBAR/BAR/decorrelation and assembly tests. Added tools and supplied evidence are reviewed in docs/REVIEW_CLAUDE_REVISION2_2026-11-17.md. Physical joint assembly remains blocked by the shared-I Hamiltonian mismatch; no new production MD or calibrated barrier is claimed.

Third handoff selectively integrated: source-PDF tools and experimental opt-in scaffold overrides. Current suite: 45 passed, one real-PDF check skipped. Older runtime code, the default-model switch and unsupported offset correction were excluded. See docs/REVIEW_CLAUDE_REVISION3_MERGE.md.
