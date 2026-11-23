# Chorismate mutase (BsCM) EVB — START HERE

**Source of truth: [`docs/bscm_evb_protocol.md`](docs/bscm_evb_protocol.md).** Read its §0 dashboard
(what's proven/running/proposed) and **§1.5 matched-arms contract** (the settings that MUST be identical
between the water and enzyme arms) before launching anything.

## ⚠️ Do NOT clone the `run_*.sh` scripts

There are ~80 `run_*.sh` / `generate_*.py` here. **They are historical launch records**, not templates.
Most hardcode **superseded settings** that will silently reproduce old mistakes:
`--timestep-fs 2 --hmass 3` (EVB must be 1 fs, no HMR — the library now warns), 6.2/2 nm cutoffs
(use 3 nm), α=100/104/106/112/197 (current OPLS calibration is **α=119/H₁₂=74**), RESP charges, and stale
bundles (`bundle_tsa_2fs`, extended-pose enzyme). **Build new runs from the protocol, not by cloning a
sibling.** Always confirm the *logged* protocol after launch (`grep 'ns/window\|HMR\|cutoff\|alpha=' *.out`).

## Current settings (2026-08-08) — see protocol §1.5 for the full contract

`1 fs · no HMR · 3 nm nonbonded cutoff (= sphere radius) · TIP3P · R=30 Å · 21 windows · 0.8+1.6 ns/window
· genuine OPLS-AA/M (SUB σ=0.375) · aqueous α=119/H₁₂=74 (ΔG‡=24.8) · water keeps --solute-com-k 5.0,
enzyme has none.`

## Canonical scripts (the current pipeline)

| script | role |
|---|---|
| `prepare_chorismate_droplet.py` / `enzyme/build_enzyme_nac_opls.py` | build aqueous / enzyme OPLS bundles |
| `enzyme/run_gs_endpoint_pbc.py` | ground-state PBC sampling (1 fs, checkpoint net) |
| `enzyme/carve_gs_to_droplet.py` | carve GS frame → SCAAS droplet (FF-guarded, SUB-anchored imaging) |
| `enzyme/verify_droplet_solvation.py` | droplet acceptance gate (≥95% deep-bulk) |
| `run_droplet_fep.py` | aqueous mapping-FEP (has `--solute-cutoff-nm`) |
| `enzyme/run_enzyme_droplet_fep.py` | enzyme mapping-FEP (cutoff comes from `scaas_metadata.json`) |
| `aq3nm_agg.py` | fit (α, H₁₂) to exp from the aqueous profiles |

Dated history / dead ends: [`EXPERIMENTS_LOG.md`](EXPERIMENTS_LOG.md). SLURM must be written locally then
`rsync`'d — never via nested heredoc through ssh (it mangles `$COMMON` → argparse defaults).
