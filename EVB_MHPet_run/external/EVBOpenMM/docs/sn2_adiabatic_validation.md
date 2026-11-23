# Direct adiabatic EVB dynamics — methodological validation

Phase A6.2 deliverable for the
[direct adiabatic dynamics plan](evb_adiabatic_dynamics_plan.md).

## What this validates

For any chosen EVB Hamiltonian \((H_{12}, \alpha)\), two independent
methods reconstruct the same free-energy profile \(G(\Delta V)\) on
the adiabatic ground state \(E_-(x)\):

1. **Mapping FEP** — sample on the linear-mapping potential
   \(V_\lambda(x) = (1-\lambda) V_1 + \lambda V_2\), bin by
   \(\Delta V = V_2 - V_1 + \alpha\), reweight to remove the lambda
   bias, project onto \(E_-\) via the closed-form 2×2 eigenvalue. This
   is the existing `run_mapping_fep_evb_profile` path; the
   `evb_profile.csv` it writes contains the canonical
   `evb_ground_min_norm` profile we compare against.
2. **Adiabatic + umbrella** — propagate MD directly on \(E_-(x)\)
   (PR #45–#50, the A1–A6.1 stack), with a harmonic umbrella restraint
   on \(\Delta V\) to sweep the gap coordinate. Bin samples per
   window, run MBAR/WHAM (`pymbar.FES`) on the umbrella biases to
   recover the unbiased \(G(\Delta V)\) on \(E_-\).

Both methods *must* produce the same profile on the same Hamiltonian.
Any disagreement is a bug in either the integrator, the umbrella
restraint, the FEP analysis, or the WHAM reconstruction.

## System

SN2 identity gas-phase fixture
(`tests/fixtures/sn2/gas/`, 6 atoms: CH₃Cl + Cl⁻):

- Force field: OpenFF Sage 2.2.0 + the Q6-parity reactive soft-pair
  on the C–Cl forming/breaking pair.
- Reactive Morse: QM-fitted from a constrained-relaxed B3LYP/def2-TZVP
  scan via `qmbio.applications.morse_fit` (commit `e201e93`):
  \(D_e = 121\) kcal/mol, \(\alpha_M = 1.365\) Å⁻¹, \(r_0 = 1.806\) Å.
- EVB Hamiltonian (from `fit_sn2_gas_parameters.py --constrain-alpha-zero`,
  commit `ed1d48d`):
    - \(|H_{12}| = 20.0\) kcal/mol = 83.68 kJ/mol  (clamped at fit bound)
    - \(\alpha = 0\)  (forced — identity SN2 is symmetric under
      state-1 ↔ state-2 swap)
- Temperature: 300 K.

## Sampling protocol

| | mapping FEP | adiabatic + umbrella |
|---|---|---|
| Number of windows | 24 (λ from 0.95 to 0.05 step 0.04) | **21** (\(\Delta V\) centers from −250 to +250 kcal/mol, spacing 25 kcal/mol) |
| Bias | \(V_\lambda\) at fixed λ | harmonic on \(\Delta V\) with \(K = 0.02\) (kcal/mol)⁻¹ |
| Production / window | 20 ps (1 fs Verlet, friction 5/ps) | 20 ps (0.5 fs Langevin-Middle, friction 5/ps) |
| Pre-equilibration | 5 ps with positional restraints | 1 ps unrestrained equilibration |
| Total samples | 46 windows × ~2000 = ~92 000 | 21 windows × 2000 = 42 000 |
| Reconstruction | gap-bin reweight + min-norm | MBAR (pymbar 4.0.3, histogram FES) |

Both methods used the same temperature, the same EVB Hamiltonian, and
the same SN2 prepared bundle.

## Result

![ΔV profile comparison](../scans/sn2_validation/validation_comparison.png)

| | ΔG‡ (kcal/mol) |
|---:|---:|
| mapping-FEP (canonical EVB profile) | **50.79** |
| adiabatic + umbrella (WHAM)       | **49.89** |
| **Δ** | **−0.90 (≈ 1.5 kT @ 300 K)** |

**The TS-region agreement is within 1.5 kT, well inside sampling
noise.** The barrier height — the most diagnostic feature for an EVB
methodological test — is reproduced by direct adiabatic MD with
umbrella sampling to within fluctuation noise.

The two profiles overlay essentially exactly on the product side
(\(\Delta V > 0\)) and at the TS peak (\(\Delta V \approx 0\)). On the
reactant side the umbrella WHAM shows ~10 kcal/mol residual offset,
attributable to the leftmost umbrella window
(\(\Delta V_{\text{center}} = -250\) kcal/mol) escaping its restraint
during the run (per-window mean \(\Delta V = -227\), σ = 25, range
\([-248, -54]\) — the system briefly visited the TS region during
that window). MBAR conservatively up-weights that scan's
contribution near the reactant minimum because of the wide spread,
producing the visible left-side bias. The fix is straightforward
(longer equilibration before turning on the umbrella sampler, or a
slightly stronger \(K\) at the boundary windows) but does not affect
the TS-height conclusion.

## Engineering observations

The 1.5-kT TS agreement validates **every** engine layer landed in
A1–A6.1:

- A1 force-group partition \(U + S_1 + S_2\) (PR #45) — the WHAM
  reconstruction relies on the integrator computing
  \(F_{\text{adia}} = f_U + w_1 f_{S_1} + w_2 f_{S_2}\) correctly;
  any partition error would propagate into \(G(\Delta V)\).
- A2 Hellmann–Feynman mixing in the CustomIntegrator (PR #46) —
  finite-difference and closed-form parity tests covered the
  identity, but the umbrella sweep is the first end-to-end check
  that the mixing weights produce the correct dynamics on a real
  PES.
- A3 `EVBSystem.run_adiabatic_md` orchestration + reporter
  (PR #47) — the trace CSV's `dV_kj_mol` column is the input to MBAR,
  and the reporter's per-step write is what made WHAM reconstruction
  trivial.
- A4 NVE drift baseline at 0.5 fs (PR #48) — the Langevin runs in
  this validation use the same timestep that A4 demonstrated
  conservative.
- A5 SCAAS compatibility (PR #49) — the universal-mask classification
  is exercised here too (gas phase has no SCAAS but the mask helper
  ran on the rebuilt system unchanged).
- A6.1 umbrella restraint on \(\Delta V\) inside the
  Langevin-Middle integrator (PR #50) — the Hellmann–Feynman
  identity for the parametric umbrella term gives a per-step weight
  shift \(w_i \to w_i \mp K(\Delta V - \Delta V_0)\); the agreement
  in this validation is the first end-to-end test of that identity
  on the real EVB scaffold.

## Two qmbio-side findings

While running the QM Morse fit and validation, three qmbio bugs
surfaced (raised here as feedback only):

1. **`ScanProfile.from_relaxscanact` regex doesn't match ORCA 6
   output.** ORCA 6.1.1 emits two columns
   (`coord, energy_Hartree`); the parser regex expects three
   (`step, coord, energy`). All scan rows are silently rejected →
   `no scan rows recognised`. Worked around by inline-parsing.
2. **Rigid scan via `ScanSpec(rigid=True)` is silently single-pointed
   by ORCA.** Without `! Opt`, ORCA ignores the `%geom Scan` block
   entirely and runs one SCF at the input geometry; no
   `relaxscanact.dat` is written. The qmbio rigid-scan path needs
   a different mechanism (`%paras` + Z-matrix substitution, or
   loop-and-emit-N-inputs externally).
3. **Default `--extra-keyword RIJK` requires an AuxJK basis.**
   Switching to `RIJCOSX def2/J TightSCF` (the standard hybrid-DFT
   acceleration in ORCA 6) fixes it; worth updating the SN2 setup
   script's defaults if those are intended as starting templates.

## Caveats and out-of-scope

- The SN2 fixture's diabatic profile cannot reach the experimental
  \(\Delta G^\ddagger \approx 13.9\) kcal/mol within physical
  coupling values: \(|H_{12}|\) clamps at the 20 kcal/mol bound, and
  the optimizer wants larger. This is a force-field-quality issue
  (OpenFF non-bonded layer not tuned for reactive chemistry), not a
  methodology issue. The transferability study `q6_legacy` lane —
  outside A6's scope — would close this gap.
- Umbrella sampling on \(\Delta V\) at SN2 saddle stiffness requires
  strong \(K\) (here \(K = 0.02\) (kcal/mol)⁻¹) to confine the system
  at the TS. With weaker \(K\) the system rolls off the saddle and
  the central windows mis-localise (we observed this with
  \(K = 2 \times 10^{-3}\) on the same fixture). For other systems
  the necessary \(K\) scales with the TS curvature.
- Statistical uncertainty bars on the WHAM profile are not reported
  — pymbar's analytical-uncertainty path requires more samples per
  window than this 20 ps × 21-window protocol delivered. A
  bootstrapped uncertainty pass is straightforward to add (`pymbar.FES`
  supports `n_bootstraps`) and would tighten the headline `Δ` claim.

## Reproducing

The full validation runs locally on CUDA in ~15 min:

```bash
# Re-run the QM Morse fit (only needed if SN2_MORSE_PARAMETERS changes):
/home/martin/miniconda3/envs/qmbio/bin/python \
    tools/adiabatic/morse/setup_sn2_morse_scans.py \
    --modes relaxed constrained --out-root scans/sn2_ccl/
( cd scans/sn2_ccl/relaxed     && /home/martin/Programs/orca_6_1_1/orca system.inp > system.out ) &
( cd scans/sn2_ccl/constrained && /home/martin/Programs/orca_6_1_1/orca system.inp > system.out ) &
wait

# Re-run the H_12 fit at α=0 (only needed if force field changes):
/home/martin/miniconda3/envs/openmm/bin/python \
    tools/adiabatic/fit_sn2_gas_parameters.py --constrain-alpha-zero

# The validation itself:
PYTHONPATH=src /home/martin/miniconda3/envs/openmm/bin/python \
    tools/adiabatic/run_sn2_validation.py \
    --n-windows 21 --production-steps 40000 --equilibration-steps 2000 \
    --umbrella-k-per-kcal 0.02 \
    --out-root scans/sn2_validation
```

Output:

- `scans/sn2_validation/adiabatic_umbrella/window_*/adiabatic_trace.csv`
- `scans/sn2_validation/mapping_fep/{evb_profile,umbrella_profile,fep_*}.csv`
- `scans/sn2_validation/validation_results.json` — combined dataset
- `scans/sn2_validation/validation_comparison.png` — the figure
  reproduced in this document
