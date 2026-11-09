# What is required to call this a physical water benchmark

Historical toy-result files mentioned below were removed from the current checkout at the user’s request. The current model and retained native-reference fixtures are described in [VOTH_REFERENCE_CALIBRATION.md](VOTH_REFERENCE_CALIBRATION.md).


## Exact current reaction

The seven-atom model is the isolated H5O2+ cluster, represented by two equivalent localized bonding descriptions:

```text
H3O+(O1; H1,H2,H3) + H2O(O2; H4,H5)
                  ⇌
H2O(O1; H1,H3) + H3O+(O2; H2,H4,H5)
```

H2 moves from O1 to O2. The same two oxygens and five hydrogens are present in both states, with total charge +1 e. This differs from both neutral-water autoionization and a bulk liquid proton-transport calculation. The labeled mechanism is in `figures/symmetric_proton_exchange.png`.

Endpoint environments and parameters are related by exact exchange symmetry. The state energy offset is therefore fixed to zero in the fitter; the inherited 60 kcal/mol starting offset has been removed. A nonzero reaction-energy target is rejected for this symmetric model. A finite-sampling estimate need not be exactly zero.

## Why the earlier high barrier is not acceptable as a physical result

The unfitted ~16 kcal/mol preview comes from illustrative diagonal force fields and a fixed illustrative coupling. It is not a prediction validated against the cited water-transfer literature. More sampling can test numerical stability and coverage, but cannot repair an incorrect potential. Conversely, changing coupling until a curve shows 3 kcal/mol only calibrates a selected number; it does not verify that number or the mechanism.

An arbitrary 3 kcal/mol demonstration was considered and explicitly set aside. No such target or result is supplied as a physical water reference. The physical fitting template keeps its barrier unset.

## Supervisor-suggested reference

Guthrie, J. P., *Intrinsic Barriers for Proton Transfer Reactions Involving Electronegative Atoms, and the Water Mediated Proton Switch: An Analysis in Terms of Marcus Theory*, JACS 118(51), 12886–12890 (1996), DOI `10.1021/ja9618614`, as cited in the annotated proposal.

The paper and supplementary tables must be read before adopting a number. In this execution environment, requests to the ACS publisher and Figshare supplementary-data services returned HTTP 403, so no supplementary table value has been independently verified here. This is an access limitation, not evidence that the paper or tables are unavailable elsewhere.

For any candidate table entry, record:

1. Exact table/row or reaction identifier and its numeric value and units.
2. Donor, acceptor, transferred proton(s), charge and stoichiometry in R and P.
3. Whether the system is a gas-phase cluster, a solvated acid/base pair, a water-mediated relay, or bulk water.
4. Temperature, solvent and constraints, where specified.
5. Whether the number is an intrinsic Marcus barrier, an apparent activation barrier, an electronic energy, or a free-energy barrier.
6. Whether an explicit reaction free energy is reported and whether zero follows from a matched symmetric self-exchange reaction.
7. Why that reaction and definition match this model. If they do not, the model must change before calibration.

A general statement that proton transfer is a few kcal/mol does not uniquely set this cluster's parameters. The hydronium charges/angles, reactive potentials, solvent/environment representation and coupling need a documented physical source and reaction-path checks. Nuclear quantum effects may also matter for a quantitative proton-transfer benchmark. The current classical toy model does not include them.

## Numerical convergence check

`configs/convergence_fep.json` compares the fast 11-window, 500/4,000-step pilot with 21 windows and 1,000/8,000 steps per window, using the same model, timestep and single seed. It is a numerical comparison, not an independent-replica or physical-accuracy test. Do not change the preview coupling, zero offset, binning or sample threshold when comparing the two runs.

The physical calibration remains pending a matched reference and model validation. Neither interpolation over missing bins nor automatic fitting to a convenient low target supplies that evidence.

## Executed comparison (9 November 2026)

With the same fixed illustrative coupling (2.390057 kcal/mol) and zero offset:

| Diagnostic | 11-window pilot | 21-window longer run |
| --- | ---: | ---: |
| Production steps/window | 4,000 | 8,000 |
| Saved frames, seed 101 | 4,400 | 16,800 |
| Internal missing bins | 0 | 0 |
| Maximum forward/reverse disagreement (kcal/mol) | 0.5406 | 0.1431 |
| Unfitted diagnostic barrier (kcal/mol) | 16.2123 | 16.3645 |
| Unfitted diagnostic reaction difference (kcal/mol) | −0.3077 | −0.0753 |

The longer FEP run took about 115 seconds on the validation machine. The improved overlap and near-zero reaction difference do not make the ~16 kcal/mol barrier a physical water result. The comparison supports separating the model-calibration problem from the already-resolved internal-bin gap. A single seed is not an independent uncertainty study. No few-kcal/mol fit result is presented as a verified reference or prediction.

See `validation/convergence_sampling.json` and `validation/convergence_unfitted_thermochemistry.txt` for the longer-run diagnostics. The physical barrier remains unset until the supervisor-suggested supplementary tables can be checked against the exact modeled reaction.

## Revised interpretation and reference route

R/P are diabatic descriptions, not established physical metastable basins. Symmetry does not require a central transition state; proton sharing and its O–O dependence must be assessed first. The new structural-coordinate diagnostic and the distinct Voth MS-EVB bulk-water reference route are documented in [WATER_BENCHMARK_REVISION.md](WATER_BENCHMARK_REVISION.md). No physical barrier target has been assigned from the unverified Asmis spectroscopy citation or by selecting a convenient coupling.

## Current implementation status

The toy-model limitations above are retained as historical context. The new [Voth-reference-calibrated two-water restriction](VOTH_REFERENCE_CALIBRATION.md) now replaces arbitrary constants for the main water test, with native held-out energy/force agreement. It is a versioned-model implementation calibration, not an experimental gas-cluster calibration or a complete bulk-water proton-transport model. Those physical-validation questions remain distinct.
