# Notes on mutant_results.csv

Empty cells = not finished, or not usable yet. Only structures with all four values enter the figures, tables and text. One replica per structure.

- **F495A**: step 1 finished (barrier 18.89, reaction 12.74 kcal/mol, clean) and step 2 finished (1.58 / -24.12), but the window check of step 2 reports a HOLE
  (no window sampled gap -672 .. -615 kcal/mol, 49 samples; verdict WARN, "do not trust its numbers"; job 40083_7). Left out until step 2 is repeated or the hole is shown to lie
  outside the barrier region. (The exported step 2 profile spans -449 .. +197 kcal/mol with no gap larger than 38.)
- **R411Q**: both steps flagged by the window check. Step 1 20.55 / 17.92 with a HOLE at gap 654 .. 673 (19 samples); step 2 10.77 / -13.88 with a HOLE at 710 .. 731 (16 samples)
  (job 40087_11). Excluded; both steps need a repeat (e.g. other seed, EQ0/FEP0 overridable in cluster/run_pedro_step.sbatch) or extra windows.
- **S416A, W397A**: step 2 finished; step 1 never started because the equilibrated reactant had the reacting water 4.35 A (S416A) / 4.39 A (W397A) from C1 (limit 4.25 A; check_reactive_water.py).
  Step 1 re-equilibrated with another seed (EQ0=20), jobs 40726 / analysis 40727 (22 Dec 2026). The first equilibrations are kept as eq/R_rep1_seed11_far.
- **F495I**: step 2 barrier 0.33 kcal/mol is the lowest of all structures, and its step 2 profile has only 15 bins, the transition state sits at the first bins; treat with care.

## Decision of 22 December 2026: spherical boundary only
All results in `mutant_results.csv` come from the PERIODIC setup (cubic box, PME 1.0 nm, 96.13 A, one replica). From here on production runs use a spherical droplet (EVBOpenMM SCAAS, radius 25 A around C1, scripts/droplet/).
Periodic results stay in the repo and in the handout, labelled "periodic box, PME", and are not mixed with droplet results. The periodic repeats of F495A step 2 and R411Q (jobs 40730-40734) were cancelled before they started;
their old runs stay excluded (window holes). S416A and W397A periodic step 1 (jobs 40726/40727) are left to finish.

## Spherical droplet (SCAAS, R = 25 A around C1): alpha / H12 fitted on the droplet wild type (24 Dec 2026, one replica)
| | alpha | H12 | barrier (target) | reaction (target) |
|---|---|---|---|---|
| step 1 | 108.5 | 72.5 | 19.42 (19.35) | +11.44 (+11.36) |
| step 2 | -89.0 | 102.0 | 1.89 (1.86) | -21.89 (-21.82) |
With the periodic-box values the droplet wild type gives 10.88 / -0.86 (step 1) and 3.87 / -12.07 (step 2): the droplet shifts the product energy, so alpha is refitted. Both window checks: VERDICT OK.
Droplet sampling time per job: 16-18 h (Tesla K20c) / about 22 h (Quadro K5000); on 14 CPU cores about 6 days.
