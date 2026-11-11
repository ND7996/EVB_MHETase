# Target-fitted illustration:13.2 kcal/mol

**Historical illustration only.** The archived QFEP input has since been recovered. Prefer the [source-parameter comparison](../source_parameter_comparison/README.md), which does not fit an enzyme barrier.

This curve was fitted to the user-selected published Des27.7-IN computed barrier mean. It is not an independent prediction, physical calibration or Q6 reproduction. The original uploaded raw trajectory records are not republished here; summary.json stores their SHA256.

Holding illustrative H12=10 kcal/mol fixed, fitting only the extra P offset gives −224.516003 kcal/mol and a conditional forward barrier of13.200000 kcal/mol. The implied reaction free energy is −172.922925 kcal/mol, with no independent reference supporting it here. One barrier does not determine coupling and offset uniquely. Another fixed coupling can produce a different fitting offset and different thermochemistry.

The original40-bin result is fragmented (only8 resolved bins). The fitted curve uses18 coarser connected bins, with the same library minimum20 requirement; no samples were added and no unresolved fine bins were interpolated. Coarsening is a reporting change, not convergence evidence. The unfitted18-bin baseline has a conditional barrier of109.177116 kcal/mol. Both unfitted CSVs/summaries are included so the binning choice and change of model parameters are explicit.

The graph shows the full fitted range and a labelled reactant-to-peak detail. The product well remains visible, including the large fitted reaction free energy. Do not label this graph as the paper's reproduced profile or as successful independent validation.

From Kemp_EVB, after pulling the updated code, repeat on your own completed short records:

```bash
python scripts/full_enzyme.py --mode target-fit --target-barrier 13.2 --coupling 10 --bins 18 --open
```
