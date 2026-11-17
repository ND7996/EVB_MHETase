# Workflow validation

The code changes fix acceptance of failed fits. They do not establish a converged water reaction profile.

## Checks that passed

- Eight regression tests cover incompatible targets, undefined thermochemistry despite optimizer success, failed replica detection, manual approval of failed fits, target residuals, and plotting across missing bins.
- The updated CLI completed endpoint relaxation and a short two-replica mapping-FEP run in a separate output directory.
- A separate analytic two-state harmonic regression dataset passed sampling diagnostics, fitting, profile analysis, and SVG plotting. It recovered a barrier of 19.999999996 kcal/mol and a reaction free energy of approximately 0 kcal/mol against synthetic 20/0 targets. These are generated regression data, not water simulation results.
- The old sparse molecular records are rejected before optimization. The old uploaded fit remains unusable even if its status is set to `reviewed_candidate`.
- SVG plotting uses Python's standard library, preserves missing bins, and requires neither Matplotlib nor `six`.

Run the fast checks in the prepared Conda environment:

```bash
python -m unittest discover -s tests -v
```

The optional analytic integration check takes longer and writes a separate temporary directory:

```bash
python tests/validate_analytic_workflow.py
```

## Molecular sampling remains unresolved

Two new water replicas each completed 66 windows and 66,000 saved samples. Windows were densified from reactant weight 0.60 to 0.35. Each window used 2,000 equilibration steps and 10,000 production steps at 300 K and 0.25 fs with OpenMM Reference. The original illustrative model parameters were retained.

| Replica seed | Internal unresolved bins | Maximum forward/reverse disagreement (kcal/mol) | Fit-ready |
| --- | --- | --- | --- |
| 101 | 3 | 0.7241 | No |
| 202 | 4 | 2.2858 | No |

The first replica has only 4 and 8 raw samples in two of its missing bins. The analysis requires at least 20 samples **per window per bin** before retaining that window's contribution. A zero retained count therefore does not necessarily mean there were no raw observations.

Detailed counts and raw-record hashes are in [dense_sampling_validation.json](dense_sampling_validation.json). Raw records are retained in the validation workspace; the hashes identify the tested records, but the records are not bundled in Git.

Denser lambda spacing alone did not solve the transition-region sampling problem. A smooth, defensible profile still requires better sampling, potentially a separately implemented and validated enhanced-sampling/reweighting method, and review of the illustrative force field. Repeatedly fitting the sparse records, interpolating the missing region, or declaring the optimizer successful does not supply that information.

The previously uploaded molecular fit/profile files are retained as historical diagnostic results. No new successful molecular fit is claimed.
