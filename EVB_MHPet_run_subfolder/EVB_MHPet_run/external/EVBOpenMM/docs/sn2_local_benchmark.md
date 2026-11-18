# SN2 transferability study — local performance benchmark

Wall-time measurement of one mapping-FEP replica of the SN2 system across
the two protocol environments (`gas` and `aqueous`), used to budget the
Phase-0 and Phase-1 cluster runs against the protocol
(`docs/sn2_transferability_study.md`).

Captured 2026-04-25 against the **Q6-parity-default** architecture: the
EVB layer's reactive soft-pair on forming/breaking C–Cl bonds is now part
of the unconditional `EVBSystem.__init__` path (it used to be opt-in via
the now-removed `q6_legacy` lane). The numbers below correspond to the
single force-field baseline currently wired up (OpenFF 2.2.0 + Q6
soft-pair via `ccl_cl.fep` per-atom values).

## Setup

| | |
|---|---|
| CPU | Intel i7-11800H @ 2.30 GHz (16 threads) |
| GPU | NVIDIA RTX 3060 Laptop, 6 GB, driver 535.288.01 |
| OpenMM | 8.2 (CUDA platform) |
| Bundle | Built locally via `tools/sn2/prepare_sn2_bundle.py` at 25 Å sphere |
| Solute | CH₃Cl + Cl⁻, 6 atoms |
| Aqueous waters | 2,155 (TIP3P-FB, 25 Å SCAAS sphere); 6,471 atoms total |
| Reactive soft-pair | Q6 `ccl_cl.fep` per-atom values (`C: 91, Cl: 90`), unconditional |
| Timestep | 1 fs |
| Pre-equilibration | disabled (per-window equilibration only) |
| λ-windows per replica | 10 (λ ∈ [0.05, 0.95], step −0.10) |

Per-window: 200–1,000 equilibration steps + 5,000–10,000 production steps.
The wall times below are end-to-end including bundle load, simulation
construction, sampling, and analysis. Run-to-run variance is roughly ±10 %
(CUDA startup, kernel-cache state).

## Raw timings

| env | wall (s) | total MD steps | steps/s | ns/day @ 1 fs |
|-----|---------:|---------------:|--------:|--------------:|
| gas | 7.0 | 110,000 | 15,800 | **1,365** |
| aqueous | 84.3 | 55,000 | 650 | **56.5** |

The aqueous cell is ≈ 25 × slower than gas on a per-step basis. Expected —
solute electrostatics + SCAAS scale with solvent atom count.

The reactive soft-pair adds ~1 % overhead in the aqueous cell (within
noise) and ~10–15 % overhead in the gas cell (4 CustomBondForce
evaluations vs 6-atom MD). Total system size dominates timing in any
practical scenario.

Bundle-load + CUDA-context startup adds **≈ 1–4 s per replica**, so very
short replicas (< 5 s wall) are dominated by overhead. Numbers above use
enough steps that startup is < 5 % of wall time.

## Derived per-replica cost (protocol values)

51 windows × 100 ps production = 5.1 M MD steps per replica:

| cell | wall on RTX 3060 |
|------|------------------:|
| gas | ≈ 5.5 min |
| aqueous | ≈ 2.2 h |

## Cluster-scale extrapolation

Assuming MN5 H100 ≈ 3–4 × the RTX 3060 Laptop:

| stage | replicas | RTX 3060 GPU-hours | MN5 H100 GPU-hours (est.) |
|-------|---------:|-------------------:|--------------------------:|
| Phase 0 — sweeps A/B/C, all aqueous, mean ≈ 50 ps prod/window | 65 | ~ 1.6 | ~ 0.5 |
| Phase 1 — gas + aqueous at 100 ps prod/window | 60 | ~ 70 | ~ 20 |

Both stages fit comfortably within `acc_bscls` (48 h cap). Phase 0 also
fits per-replica within `acc_debug` (2 h cap), so calibration jobs can
use the debug queue.

### MN5 H100 calibration probe (job 39620394, 2026-04-26)

A small 2-replica probe (1 gas + 1 aqueous, 5 windows × 2200 MD steps each)
ran end-to-end on `acc_bscls` once the post-maintenance backlog cleared:

| env | wall (s) | total MD steps | atoms |
|-----|---------:|---------------:|------:|
| gas | **16** | 11,000 | 6 |
| aqueous | **25** | 11,000 | 6,471 |

**Caveat — too short for steady-state throughput.** Each replica's
fixed cost (CUDA context init + bundle deserialise + 5 × per-window
kernel restart) is on the order of 10 s; for the calib's 11 k MD steps
this dominates the wall time. Translating these numbers directly into
ns/day gives misleading values (especially for the 6-atom gas system,
where H100 kernel-launch latency makes it nominally slower than the
RTX 3060 at this size). The raw calib confirms only:

- The full pipeline (bundle load → softpair + Morse build → SCAAS C++
  backend → Langevin MD → analysis pickle) runs cleanly end-to-end on
  MN5 H100 with `cuda/11.8` + the BSC `openmm_cuda` env.
- One short replica completes in ≲ 30 s, so any acc_bscls allocation has
  ample headroom for protocol-scale runs.

The Phase-0 sweep replicas (mean ≈ 50 ps production/window across 51
windows = ~ 2.5 M MD steps each) will themselves serve as the
proper-scale H100 calibration; the table above can be sharpened against
their wall times once they complete. For now, the 3–4 × estimate based
on H100/Ampere generation gap on water-box benchmarks is the working
assumption.

## Notes & caveats

- `1 fs` is the protocol's chosen timestep. `2 fs` would roughly double
  throughput but requires verifying Morse + softpair stability first.
- Phase-1 totals assume one replica per Slurm task. If queue limits bite,
  `bsc_calculations.mn5.jobArrays(group_jobs_by=N)` can pack `N` replicas
  per task at the cost of less granular fault recovery.
- Once a second force-field baseline (OPLS via Antechamber, Q6 `.fep`
  import, etc.) is wired in, Phase-1 doubles to ~ 40 GPU-h on H100.
- All numbers are for `1 fs` Langevin dynamics with `friction = 5/ps`,
  matching the SCAAS walkthrough notebook.

## Method

```bash
python tools/sn2/prepare_sn2_bundle.py --output-dir /tmp/sn2_bundle_25 --sphere-radius-angstrom 25.0

/usr/bin/time -f "wall=%e" python tools/sn2/run_sn2_replica.py \
    --environment {gas,aqueous} \
    --bundle-path /tmp/sn2_bundle_25/{gas,aqueous} \
    --run-dir /tmp/perf_<env> --seed N \
    --lambda-start 0.95 --lambda-end 0.05 --lambda-step -0.1 \
    --production-steps {10000|5000} --equilibration-steps {1000|500} \
    --pre-equilibration-steps 0 \
    --platform CUDA
```
