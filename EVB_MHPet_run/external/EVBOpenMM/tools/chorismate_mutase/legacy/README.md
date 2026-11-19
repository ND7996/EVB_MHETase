# legacy/ — historical launch scripts (DO NOT CLONE)

Superseded SLURM launchers (`run_*.sh`, `bench_*.sh`, `phase0_*.sh`) and job-generators
(`generate_*.py`) from earlier BsCM EVB campaigns. **They hardcode outdated settings** — 2 fs+HMR,
6.2/2 nm cutoffs, α=100/104/197, RESP charges, stale bundles — and are kept only as a record.

Do not clone or run them. Build new runs from `../docs/bscm_evb_protocol.md` (§1.5 matched-arms
contract); canonical scripts are listed in `../README.md`.
