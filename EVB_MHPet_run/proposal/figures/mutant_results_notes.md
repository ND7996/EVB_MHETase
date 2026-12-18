# Notes on mutant_results.csv

Empty cells = not finished, or not usable yet. Only structures with all four values enter the figures, tables and text.

- **F495A**: step 1 finished (barrier 18.89, reaction 12.74 kcal/mol, one replica, clean) and step 2 finished (1.58 / -24.12), but the window check of step 2 reports a HOLE
  (no window sampled gap -672 .. -615 kcal/mol, 49 samples; verdict WARN, "do not trust its numbers"; job 40083_7). Step 1 values are therefore left out of the csv
  until step 2 is repeated or the hole is shown to lie outside the barrier region. (The exported step 2 profile spans -449 .. +197 kcal/mol with no gap larger than 38.)
- **R411Q**: step 2 gave 10.8 kcal/mol with a sampling hole and drift; must be repeated. Excluded.
- **F495I**: step 2 only so far (step 1 running).
