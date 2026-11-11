# Recovered QFEP input: coupling, offset and analysis settings

The supplied `Kemp_variants.zip` has MD5 **a1b26a6571dc0efda2e2e25d64123a16**, matching the listed deposition. The missing input is present at `Kemp_variants/EVB_Simulations/Inputs_EVB/qfep.inp`. The file format and pinned Q6 source confirm it is analysis input; the archive README's description as a production input must not be read as a Qdyn dynamics command.

| Field | Actual archived value |
| --- | --- |
| States / predefined off-diagonals | 2 /0 |
| Native alpha for state2 | **−110.0 kcal/mol** |
| Off-diagonal entry | `1 2 100.4 0.0 0.0 0.0` |
| Coupling form | Constant H12=**100.4 kcal/mol**; mu/eta zero |
| kT |0.596 kcal/mol |
| Energy files |51, from fep_100.en to fep_000.en |
| Skipped records |4000 per window |
| Bins / minimum points |51 /1000 per window-bin |
| Gap coefficients |1 −1 |

The Q6 reader explicitly reads alpha, the six-field off-diagonal entry and the minimum count; comments saying bins/minimum are “not used here” do not disable those settings in the source. See Q6 topology-pinned revision f04f99ed0722be0611f22dd963263bcc5bc78290, src/qfep.f90, input reading, energy shifts, ground-state energies and bin accumulation.

## Convention and reactive model check

Q6 adds alpha to state2. Q6 reactive Morse minima are −D; EVBOpenMM uses zero-minimum Morse terms. With the supplied R and P terms this changes P−R by−44.5. Therefore use native alpha−110 **plus+44.5**, giving total P offset **−65.5 kcal/mol** in the current zero-minimum representation. The common R energy constant is irrelevant to profile differences. Do not apply this correction twice or use the earlier target-fitted−224.516 value.

Every parameter section and charge/type/soft-pair/bond/angle/proper/improper change matches the supplied Des27 FEP after global atom indices are converted back to Q indices. [The manifest](../inputs/protocol_reference/manifest.json) records all four comparisons, source-file hashes and the archive SHA256. Only the small original analysis input, README and representative FEP are stored; GNCA structures/topologies are not substituted for Des27.

## Reconstruction order

The default profile route now evaluates the lower two-state eigenvalue **for each sampled frame**, then computes conditional-bin exponential averages of target-minus-mapping energy. Each window is normalized using its cumulative average forward/reverse FEP free energy and eligible bin estimates are count-weighted across windows. This follows the native QFEP operation order. It avoids diagonalizing already-averaged diabatic free-energy curves, which was an explicitly illustrative but different construction in the earlier plotting route. No native binary-energy/QFEP parity run is claimed: the original energy files/output are absent, current boundary differs, and the highest-gap endpoint is retained explicitly.

The plotted gap is offset-adjusted E_R−E_P−(native alpha+Morse correction), not a geometric reaction progress variable and not a forced TS-zero axis. The `--min-points` criterion is applied per window/bin. Unresolved bins remain gaps; a disconnected profile is plotted without reporting a whole-profile barrier.

## What can now be done

```bash
python scripts/full_enzyme.py --mode profile --bins 18 --open
```

The uploaded21-window,50-record/window run yields a conditional forward barrier of about **9.57 kcal/mol** with18 coarse connected bins and minimum20. This number was **not fitted to13.2**. Source settings51 bins/minimum1000/skip4000 cannot be copied literally into a run with50 records/window. Actual settings and native settings are both preserved in the summary. The default uses the actual sampling temperature and zero additional skip because simulation equilibration was discarded before production records were saved; this does not establish adequate equilibration.

The archived parameters are now known. Independent reference-calibration targets/raw data are still absent, and transfer to a different finite-droplet/direct-electrostatics model is unvalidated. More sampling, native-vs-adaptation comparison and independent replicas are needed before claiming a physical or reproduced barrier. Retain the explicit target-fit graph only as an illustration of underdetermination, not the preferred result. [The source-based plotted comparison](../demo_results/source_parameter_comparison/README.md) is the relevant new analysis.
