# SCAAS C++ Migration Plan (OpenMM)

## Snapshot (2026-03-07)
- Current state: SCAAS now exposes a `cpp`-only public API with a working C++ plugin/runtime path, while the legacy
  Python reporter path remains in-tree only as internal debugging scaffolding.
- Objective: harden the `cpp`-only SCAAS path for ongoing EVBOpenMM development with CUDA as the practical execution
  target, then defer final scientific sign-off to the planned solvation free-energy study.
- Policy decision (2026-03-07):
  - `backend="python"` is no longer a release target.
  - `backend="auto"` / `backend="python"` have been removed from the supported public SCAAS API; `backend="cpp"` is the only accepted backend selector.
  - developer tooling has been aligned to the same policy: public-facing SCAAS profiling/validation CLIs now expose
    `cpp`-only entry points and platform validation rather than `python vs cpp` modes.
  - existing `python vs cpp` studies remain useful as historical debugging evidence, but they are not the scientific
    sign-off criterion for the library anymore.
  - future correctness work should target `cpp Reference` as the oracle, `cpp CPU/CUDA` as accelerated
    implementations, and later molecule-set solvation free-energy validation as the scientific acceptance gate.
  - the currently localized `cpp Reference` vs `cpp CUDA` split in the shared MM nonbonded path is treated as a known
    platform-level/OpenMM-level limitation for now and does not block broader EVBOpenMM development.
  - practical production work should assume CUDA execution for performance; deeper reconciliation of the current
    `Reference` vs `CUDA` nonbonded differences is deferred.
  - a future rewrite of the EVB nonbonded force construction remains a valid follow-up to revisit these platform
    differences, but it is not part of the current delivery path.
- Progress update:
  - Phase 1 completed (backend abstraction + regression tests).
  - Phase 2 completed (plugin/build scaffold + Python plugin probe helper).
  - Phase 3 completed (reference updater parity path for `backend="cpp"` with parity tests).
  - Phase 4 in progress:
    - Profiling baseline captured for Python vs C++ update path.
    - Native bulk bond-parameter update path implemented for `backend="cpp"` (removes Python per-bond loop).
  - Phase 6 cutover checkpoint completed:
    - public SCAAS backend selection now accepts only `backend="cpp"`.
    - public-facing profiling/validation tooling (`validate_q6_parity.py`, `profile_scaas_update_path.py`) is now
      `cpp`-only.
    - plugin smoke workflow, shared tolerance contract, and focused contract/tooling tests were added and committed.
    - focused `cpp` API/tooling smoke suite and the remaining Phase 5 validation/debugging suite passed locally at the
      cutover checkpoints.
    - archived representative `cpp` platform matrix completed with the `cpp`-only validation tool
      (`scaas_phase6_cpp_platform_matrix.reference_cpu_cuda.lockstep.json`) using the gas-phase CH3Cl/Cl SCAAS sphere
      setup (`18 Å`, `warmup=100`, `steps=40`, `sample_interval=10`, `verlet`, `seed=20260306`,
      `platforms=Reference,CPU,CUDA`).
      - `Reference vs CPU`: outside the current lockstep contract; first divergent sampled step `110`;
        max diffs `potential/effective/RC ~ 2.236e-2 kJ/mol`, `force ~ 22.50 kJ/mol/nm`,
        `theta_corr ~ 4.53e-9 rad`.
      - `Reference vs CUDA`: outside the current lockstep contract; first divergent sampled step `110`;
        max diffs `potential/effective/RC ~ 1100.89 kJ/mol`, `force ~ 269.97 kJ/mol/nm`,
        `theta_corr ~ 8.65e-5 rad`.
      - current interpretation: the archived matrix is now in place as the accelerated-path baseline, and the observed
        `Reference` vs accelerated deviations are treated as known platform behavior for current planning rather than an
        active blocker to continued EVBOpenMM development.
    - Focused `cpp Reference` vs `cpp CUDA` diagnosis completed from that archived baseline:
      - step-`101`/warmup-end decomposition report:
        `scaas_phase6_cpp_ref_vs_cuda.step101_110_diagnosis.json`
      - warmup bisect report:
        `scaas_phase6_cpp_ref_vs_cuda.warmup_bisect.json`
      - result:
        - the large sampled split seen at step `110` is downstream, not the origin of the mismatch
        - `Reference` vs `CUDA` is already outside the current lockstep contract at the synchronized initial state
          (step `0`) on very small velocity/force deltas
          (`velocity max ~ 2.04e-7 nm/ps`, `force max ~ 6.31e-3 kJ/mol/nm`,
          `potential diff ~ 4.70e-3 kJ/mol`, `theta_corr diff = 0`)
        - the first live divergent step is step `1`, again with a small but above-contract split
          (`position max ~ 1.34e-7 nm`, `velocity max ~ 1.09e-4 nm/ps`,
          `force max ~ 7.74e-3 kJ/mol/nm`, `potential diff ~ 8.69e-3 kJ/mol`,
          `theta_corr diff = 0`)
        - by warmup end / pre-step `100`, that early split has amplified strongly
          (`position max ~ 8.77e-3 nm`, `velocity max ~ 5.07e-1 nm/ps`,
          `force max ~ 171.91 kJ/mol/nm`, `potential diff ~ 360.81 kJ/mol`,
          `reaction-coordinate diff ~ 1.69e4 kJ/mol`, `theta_corr max ~ 8.65e-5 rad`)
        - at step `101`, the dominant energy discrepancy is concentrated in the `shared` force-group term
          (`~1016.81 kJ/mol`), with much smaller follow-on differences in state-specific electrostatics/bond terms
      - current interpretation:
        - this no longer looks like a late SCAAS correction/update event
        - it looks like immediate platform-level `Reference` vs `CUDA` numerical separation, dominated by the shared
          force-group contribution, which then amplifies during deterministic propagation
        - for current planning, this is treated as sufficient localization of the issue rather than a reason to hold
          broader EVBOpenMM work
    - Shared-force decomposition captured for the same representative `Reference` vs `CUDA` baseline:
      - report:
        `scaas_phase6_cpp_ref_vs_cuda.shared_force_breakdown.json`
      - early-step result (`0` / `1`):
        - the dominant contributor is specifically the shared MM `CustomNonbondedForce`
          (`shared_nonbonded_mm`), not SCAAS and not the shared bonded terms
        - step `0`:
          - total potential diff `~7.92e-4 kJ/mol`
          - `shared_nonbonded_mm` energy diff `~2.61e-3 kJ/mol`,
            force-component max diff `~6.35e-3 kJ/mol/nm`
          - shared bond / angle terms are much smaller
            (`~2.69e-6` / `~1.13e-6 kJ/mol` energy diffs)
        - step `1`:
          - total potential diff `~6.74e-3 kJ/mol`
          - `shared_nonbonded_mm` energy diff `~7.43e-3 kJ/mol`,
            force-component max diff `~7.51e-3 kJ/mol/nm`
          - shared bond / angle terms remain much smaller
            (`~5.95e-6` / `~1.37e-6 kJ/mol` energy diffs)
        - shared QM and shared torsion terms are zero on this gas-phase setup
      - refined interpretation:
        - the initial `Reference` vs `CUDA` split is now localized to the shared MM nonbonded force evaluation path
        - the shared bonded terms contribute only at the low `1e-6 kJ/mol` energy level in this baseline
    - CUDA precision sensitivity check completed on the same shared-force baseline:
      - `mixed` report:
        `scaas_phase6_cpp_ref_vs_cuda.shared_force_breakdown.mixed.json`
      - result relative to the existing `single` baseline:
        - step `0`:
          - total potential diff improved from `~7.92e-4` to `~2.80e-5 kJ/mol` (`~96.5%` smaller)
          - `shared_nonbonded_mm` energy diff improved from `~2.61e-3` to `~1.33e-3 kJ/mol` (`~49.0%` smaller)
          - force-component max did not improve at this first sampled point
            (`shared_nonbonded_mm` stayed at `~6.35e-3 kJ/mol/nm`)
        - step `1`:
          - total potential diff improved from `~6.74e-3` to `~5.20e-3 kJ/mol` (`~22.9%` smaller)
          - total force-component max improved from `~7.74e-3` to `~6.63e-3 kJ/mol/nm` (`~14.4%` smaller)
          - `shared_nonbonded_mm` energy diff improved only slightly
            (`~7.43e-3` -> `~7.19e-3 kJ/mol`, `~3.2%` smaller)
          - `shared_nonbonded_mm` force-component max improved more clearly
            (`~7.51e-3` -> `~5.06e-3 kJ/mol/nm`, `~32.6%` smaller)
      - `double` check:
        - the current CUDA/plugin path does not complete in `double` precision on this baseline
        - setup fails during `setVelocitiesToTemperature(...)` with
          `OpenMMException: Error downloading array posq: The specified vector has the wrong element size`
        - interpretation: `double` is not currently a usable mitigation path for this SCAAS/CUDA runtime stack
      - refined interpretation:
        - part of the early `Reference` vs `CUDA` shared-MM split is precision-sensitive and does shrink in `mixed`
        - however the split does not collapse uniformly, so there is still a residual platform/path difference even
          after moving off `single`
    - Minimal EVB/nonbonded-only isolation completed with the same solvated CH3Cl/Cl sphere but with:
      - no SCAAS forces attached
      - no EVB bonded/angle/torsion forces attached
      - only the EVB nonbonded force family active
      - report:
        `scaas_phase6_cpp_ref_vs_cuda.nonbonded_only.single.json`
      - result:
        - the `Reference` vs `CUDA` split still survives outside SCAAS and outside the bonded EVB terms
        - the dominant contributor remains the shared MM nonbonded force
          (`nonbonded_shared_mm`)
        - step `0`:
          - total potential diff `~1.18e-3 kJ/mol`
          - `nonbonded_shared_mm` energy diff `~1.74e-3 kJ/mol`,
            force-component max diff `~4.41e-3 kJ/mol/nm`
        - step `1`:
          - total potential diff `~4.85e-3 kJ/mol`
          - `nonbonded_shared_mm` energy diff `~1.90e-3 kJ/mol`,
            force-component max diff `~8.31e-3 kJ/mol/nm`
        - step `100`:
          - total potential diff `~124.69 kJ/mol`
          - total force-component max diff `~101.70 kJ/mol/nm`
          - `nonbonded_shared_mm` energy diff `~119.01 kJ/mol`,
            force-component max diff `~101.70 kJ/mol/nm`
          - the next largest contributor is much smaller
            (`elec_substrate_qm ~ 5.63 kJ/mol`)
      - refined interpretation:
        - this materially strengthens the earlier diagnosis: the main `Reference` vs `CUDA` issue is not caused by
          SCAAS and is not caused by the bonded EVB overlay
        - the core problem is already present in the EVB nonbonded construction, dominated by the shared MM
          `CustomNonbondedForce`, and deterministic propagation amplifies it rapidly
    - Shared-MM-only isolation completed on the same solvated EVB nonbonded scaffold by manually forcing
      `lambda_substrate = lambda_product = 0` on both contexts at every sampled step:
      - report:
        `scaas_phase6_cpp_ref_vs_cuda.shared_mm_only.single.json`
      - result:
        - this removes the live contribution of all state-specific EVB nonbonded overlays while keeping the shared
          nonbonded force family active
        - `nonbonded_shared_mm` is the only sampled nonzero force term across steps `0`, `1`, and `100`
        - step `0`:
          - total potential diff `~3.21e-3 kJ/mol`
          - `nonbonded_shared_mm` energy diff `~6.99e-4 kJ/mol`,
            force-component max diff `~4.14e-3 kJ/mol/nm`
        - step `1`:
          - total potential diff `~4.95e-3 kJ/mol`
          - `nonbonded_shared_mm` energy diff `~8.86e-3 kJ/mol`,
            force-component max diff `~5.21e-3 kJ/mol/nm`
        - step `100`:
          - total potential diff `~434.24 kJ/mol`
          - total force-component max diff `~96.27 kJ/mol/nm`
          - `nonbonded_shared_mm` energy diff `~434.24 kJ/mol`,
            force-component max diff `~96.27 kJ/mol/nm`
      - caveat:
        - at steps `0` / `1`, the total potential delta is not reconstructed exactly by the isolated group-energy
          sample even though `nonbonded_shared_mm` is the only sampled nonzero force term; by step `100`, the total
          and isolated-force deltas align exactly
      - refined interpretation:
        - the attribution is now strong: the deterministic `Reference` vs `CUDA` split persists even after removing
          SCAAS, bonded EVB terms, and state-specific nonbonded overlays from the live dynamics
        - the remaining product risk is centered on the shared MM `CustomNonbondedForce` path itself
    - Shared-MM-only CUDA `mixed` precision check completed on the same lambda-zeroed baseline:
      - report:
        `scaas_phase6_cpp_ref_vs_cuda.shared_mm_only.mixed.json`
      - result relative to the existing `single` shared-MM-only baseline:
        - `nonbonded_shared_mm` remains the only sampled nonzero force term
        - step `0`:
          - total potential diff improved from `~3.21e-3` to `~1.88e-3 kJ/mol` (`~41.3%` smaller)
          - total force-component max did not improve (`~4.14e-3 kJ/mol/nm`)
          - sampled `nonbonded_shared_mm` energy diff increased
            (`~6.99e-4` -> `~1.35e-3 kJ/mol`)
        - step `1`:
          - total potential diff improved from `~4.95e-3` to `~3.79e-3 kJ/mol` (`~23.4%` smaller)
          - total force-component max worsened
            (`~5.14e-3` -> `~6.37e-3 kJ/mol/nm`)
          - sampled `nonbonded_shared_mm` energy diff improved strongly
            (`~8.86e-3` -> `~3.14e-3 kJ/mol`, `~64.5%` smaller)
          - sampled `nonbonded_shared_mm` force-component max worsened
            (`~5.21e-3` -> `~6.26e-3 kJ/mol/nm`)
        - step `100`:
          - total potential diff improved from `~434.24` to `~217.58 kJ/mol` (`~49.9%` smaller)
          - total force-component max improved from `~96.27` to `~45.31 kJ/mol/nm` (`~52.9%` smaller)
          - sampled `nonbonded_shared_mm` energy diff improved by the same `~49.9%`
          - sampled `nonbonded_shared_mm` force-component max improved by the same `~52.9%`
      - refined interpretation:
        - `mixed` materially reduces the long-horizon amplification of the shared-MM `Reference` vs `CUDA` split
        - but it does not provide a clean monotonic improvement at the earliest steps, so the remaining issue is not
          just a simple single-vs-mixed precision switch at the pointwise step-0/step-1 level
        - this is the current stopping point for diagnosis; any deeper force rewrite/investigation is deferred until it
          becomes product-relevant again
  - Measured profiling results (CPU, notebook system):
    - Quick run: C++ reporter internal `setBondParameters` share dropped from ~74.3% to ~27.5% after bulk update.
    - Matched run (`warmup=50`, `steps=150`, `repeats=2`):
      - reporter total time improved ~3.75x (`642.5M ns` -> `171.3M ns`)
      - `setBondParameters` stage improved ~15.45x (`503.8M ns` -> `32.6M ns`)
      - reporter share of wall dropped (`0.89%` -> `0.23%`)
      - end-to-end wall time remained effectively flat (~`72.3 s` vs ~`73.3 s`)
  - Phase 5 started:
    - CUDA custom-kernel ownership path added for SCAAS-tagged `CustomCompoundBondForce`.
    - `backend=\"cpp\"` now prefers native CUDA runtime ownership (no per-step Python reporter, no per-step `updateParametersInContext(...)`) when plugin/runtime symbols are active.
    - Matched CUDA re-profile (`warmup=50`, `steps=150`, `repeats=2`, `precision=single`) captured:
      - Python backend wall: ~`8.40 s`; C++ native CUDA wall: ~`0.089 s` (~`94x` faster in this setup).
      - C++ native CUDA `updateParametersInContext(...)`: `0 ns` (fully removed from per-step path).
      - C++ native CUDA runtime share of wall still high (~`89.7%`), now mostly residual around native update staging (e.g., device->host position download + bookkeeping), not context-parameter uploads.
    - Extended native-stage profiling run (`scaas_phase5_profile_cuda_native_runtime.breakdown.matched.json`) shows current C++ native hotspot split:
      - `posq` device download: ~`73.6%` of native update time.
      - reference-update compute: ~`16.4%`.
      - host parameter packing: ~`5.7%`.
      - bond-parameter upload (`ComputeParameterSet::setParameterValues`): ~`1.6%`.
      - `posq` host unpack: ~`2.4%`.
    - Experimental device-side update path was refactored into a hybrid implementation:
      - GPU kernel computes per-molecule `theta` and shell assignment.
      - Host path keeps deterministic per-shell ordering (`theta`, then molecule index), computes targets/corrections,
        and uploads parameter arrays directly.
      - This keeps parity while removing per-step `posq` download/unpack and `ComputeParameterSet::setParameterValues(...)`
        from the fast path.
    - Scale-gate re-run (`18, 22, 26, 30 Å`, matched CUDA cpp settings) after the hybrid refactor:
      - `18 Å`: default(host-staged) `0.0934 s`, opt-in(hybrid) `0.0851 s` (opt-in faster, `1.10x`)
      - `22 Å`: default(host-staged) `0.1762 s`, opt-in(hybrid) `0.1453 s` (opt-in faster, `1.21x`)
      - `26 Å`: default(host-staged) `0.2900 s`, opt-in(hybrid) `0.2360 s` (opt-in faster, `1.23x`)
      - `30 Å`: default(host-staged) `0.4394 s`, opt-in(hybrid) `0.3577 s` (opt-in faster, `1.23x`)
      - parity check: `theta_max_abs_diff=0.0`, update counts and last-update steps matched.
      - report: `scaas_phase5_device_kernel_scale_gate.matched_after_hybrid.json`
    - Promotion to default was tested, benchmarked, and then rolled back:
      - During the promotion experiment, the native CUDA device-update path was made default and compared against
        explicit host-staged fallback.
      - Historical post-promotion verification (`default` = hybrid, `opt-out` = host-staged):
        - `18 Å`: `0.0787 s` vs `0.0885 s` (`1.13x`)
        - `22 Å`: `0.1435 s` vs `0.1733 s` (`1.21x`)
        - `26 Å`: `0.2358 s` vs `0.2857 s` (`1.21x`)
        - `30 Å`: `0.3549 s` vs `0.4462 s` (`1.26x`)
        - report: `scaas_phase5_device_kernel_scale_gate.matched_default_vs_optout.json`
      - Historical long-horizon promotion check (`warmup=200`, `steps=2000`, `repeats=3`):
        - `18 Å`: `0.8701 s` vs `1.0587 s` (`1.22x`)
        - `22 Å`: `1.6128 s` vs `1.9821 s` (`1.23x`)
        - `26 Å`: `2.8446 s` vs `3.5188 s` (`1.24x`)
        - `30 Å`: `4.7456 s` vs `6.0839 s` (`1.28x`)
        - `theta_max_abs_diff`: `2.06e-3` to `7.52e-3`
        - report: `scaas_phase5_device_kernel_scale_gate.matched_long.json`
    - Rollback completed:
      - Host-staged CUDA path is the default again.
      - Hybrid device-update path remains available only behind
        `EVBOPENMM_SCAAS_EXPERIMENTAL_DEVICE_UPDATE=1`.
      - `EVBOPENMM_SCAAS_DISABLE_DEVICE_UPDATE=1` is still honored but no longer required for normal use.
    - Drift diagnosis update:
      - The earlier quick parity gate used `parity_steps=60`, which never crossed the first correction update
        (`pol_update_steps=100`) and therefore could not detect `theta_corr` divergence.
      - Promoting the hybrid path from `float theta` scratch to `double theta` scratch reduced the worst observed
        `theta_corr` gap at `22 Å` from ~`7.52e-3` to ~`5.49e-3`
        (`scaas_phase5_device_kernel_scale_gate.22A_long_after_double_theta.json`), but did not eliminate it.
      - Current interpretation: float truncation was only part of the issue; the remaining mismatch is likely due to
        GPU vs CPU floating-point/transcendental evaluation in the per-step theta accumulation path after the first
        charge-correction update.
    - Observable-level comparison update:
      - Added a dedicated comparison tool to run matched host-staged `default` vs hybrid `opt-in`
        mapping-FEP/umbrella workflows and
        summarize output deltas (`tools/scaas/compare_device_update_observables.py`).
      - Compact 3-seed ensemble (`18 Å`, `lambda 0.9 -> 0.1`, `step -0.1`, `eq=50`, `prod=200`) shows large
        observable separation between host-staged `default` and hybrid `opt-in`:
        - final cumulative-average FEP absolute difference: mean ~`16.7 kcal/mol`, range ~`10.6` to `22.8 kcal/mol`
        - final `theta_corr` max-abs difference: mean ~`4.07e-2 rad`, range ~`3.68e-2` to `4.65e-2 rad`
        - report: `scaas_phase5_observable_compare.quick_replicas.json`
      - Interpretation:
        - The remaining CUDA-path mismatch is materially affecting sampled observables under at least one compact
          mapping-FEP protocol.
        - That result motivated the rollback to host-staged-by-default.
      - Representative 8-seed notebook-like ensemble (`18 Å`, `lambda 0.99 -> 0.01`, `step -0.01`,
        `eq=100`, `prod=500`, `sample_interval=10`, restrained pre-equilibration enabled) confirms the issue persists
        under the normal workflow:
        - paired successful replicas: `6/8`
        - failures:
          - `replica 1`: `default=ok`, `opt-in=failed` (`non-finite coordinates detected at stage 2 step 70`)
          - `replica 3`: `default=failed` (`stage 2 step 52`), `opt-in=failed` (`stage 2 step 81`)
        - successful paired replicas:
          - final cumulative-average FEP absolute difference: mean ~`8.32 kcal/mol`, range ~`2.37` to `17.73 kcal/mol`
          - final `theta_corr` max-abs difference: mean ~`3.26e-2 rad`, range ~`1.21e-2` to `4.93e-2 rad`
          - paired signed shift (`default - opt-in`): mean ~`-7.53 kcal/mol`
        - report: `scaas_phase5_observable_compare.representative_8seed.json`
      - Updated interpretation:
        - The hybrid `opt-in` path remains scientifically unsafe as a default.
        - The issue is observable at notebook-like settings and is not limited to the compact screening protocol.
        - Replica variance is still large, so this ensemble alone does not prove a clean systematic free-energy bias,
          but it does show persistent large divergence plus at least one instability unique to the hybrid path.
      - Re-ran the representative 8-seed notebook-like observable comparison on the stabilized minimized-start
        workflow used by the lockstep harness.
        - all `8/8` replicas completed successfully for both `default` and `opt-in`
        - final cumulative-average FEP absolute difference:
          mean ~`11.32 kcal/mol`, range ~`3.41` to `17.39 kcal/mol`
        - final `theta_corr` max-abs difference:
          mean ~`4.95e-2 rad`, range ~`2.11e-2` to `7.06e-2 rad`
        - report: `scaas_phase5_observable_compare.representative_8seed_minimized.json`
      - Added a same-mode duplicate baseline on that same stabilized workflow (`default` vs `default`) to estimate
        within-mode same-seed variance on CUDA Langevin:
        - all `8/8` replicas completed successfully
        - final cumulative-average FEP absolute difference:
          mean ~`12.45 kcal/mol`, range ~`3.61` to `25.23 kcal/mol`
        - final `theta_corr` max-abs difference:
          mean ~`3.58e-2 rad`, range ~`1.14e-2` to `5.29e-2 rad`
        - report: `scaas_phase5_observable_compare.default_vs_default_representative_8seed_minimized.json`
      - Refined interpretation after stabilized-start + same-mode baseline:
        - removing the start-state instability did not remove large observable spread between independent runs
        - however, the same-mode (`default/default`) duplicate variance is of the same order as the cross-backend
          (`default/opt-in`) spread on this CUDA Langevin workflow
        - therefore these observable ensembles do **not** currently isolate a backend-specific free-energy bias
        - the earlier observable-level argument against the hybrid path was confounded by unstable starts and by large
          same-seed duplicate variance in the stochastic production workflow
      - Added the symmetric same-mode duplicate baseline for the hybrid path (`opt_in` vs `opt_in`) on the same
        stabilized minimized-start workflow:
        - all `8/8` replicas completed successfully
        - final cumulative-average FEP absolute difference:
          mean ~`6.16 kcal/mol`, range ~`0.61` to `15.62 kcal/mol`
        - final `theta_corr` max-abs difference:
          mean ~`3.84e-2 rad`, range ~`1.51e-2` to `9.19e-2 rad`
        - report: `scaas_phase5_observable_compare.opt_in_vs_opt_in_representative_8seed_minimized.json`
      - Refined interpretation after all three pairings:
        - independent same-seed stochastic runs on CUDA Langevin have large within-mode spread for both paths
        - `default/default` is the noisiest of the three tested pairings
        - `opt_in/opt_in` is less noisy than `default/default`, but still not tight enough to make
          `default/opt_in` a clean backend-attribution experiment by itself
        - the cross-backend mean spread (`~11.32 kcal/mol`) is larger than `opt_in/opt_in` (`~6.16 kcal/mol`) but is
          still comparable to the observed within-mode duplicate variance envelope, so the backend-specific component
          remains unresolved under this stochastic protocol
      - Current working policy from the evidence above:
        - the hybrid CUDA device-update path is acceptable for exploratory / throughput-focused CUDA runs when using
          the stabilized minimized-start workflow
        - however it should still be treated as an experimental fast path, not as a scientifically proven-equivalent
          replacement for the host-staged path
        - keep the conservative host-staged behavior as the project default until a cleaner deterministic attribution
          test or agreed scientific acceptance criterion is in place
        - user-facing docs now reflect this stance via `EVBSystem.enable_scaas(...)` notes and the
          `scaas/evb_scaas_single_trajectory_fep.ipynb` fast-path toggle
      - Shared-trajectory comparator update:
        - Added `tools/scaas/compare_device_update_shared_trajectory.py` to replay fixed coordinate histories under
          host-staged `default` and hybrid `opt-in` without independent dynamics.
        - Quick CUDA validation (`warmup=100`, `steps=40`, `frame_stride=10`, source=`default`) sampled steps
          `110, 120, 130, 140` and found:
          - replayed `default` vs `opt-in` on the same fixed frames were nearly identical
            (`potential <= 3.91e-3 kJ/mol`, `effective <= 9.77e-4 kJ/mol`, `reaction-coordinate <= 5.86e-3 kJ/mol`,
            `theta_corr max abs diff = 0.0`)
          - but `source default` vs `replayed default` was not faithful
            (`effective diff <= 9.56 kJ/mol`, `theta_corr max abs diff ~ 1.60e-2 rad`,
            update counts diverged on sampled frames)
        - report: `scaas_phase5_shared_trajectory_compare.quick.json`
        - Added a native CUDA replay trigger (`scaas_cuda_runtime_trigger_update`) and switched the shared-trajectory
          tool to use the live runtime kernel directly instead of relying on `getState(getEnergy=True)` as an implicit
          update trigger.
        - After priming step `0` to match live integrator startup, the same quick CUDA validation became faithful:
          - replayed `default` vs `opt-in` on shared frames remained nearly identical
            (`potential <= 5.86e-3 kJ/mol`, `effective <= 3.91e-3 kJ/mol`, `reaction-coordinate <= 3.91e-3 kJ/mol`,
            `theta_corr max abs diff = 0.0`)
          - `source default` vs `replayed default` tightened to noise-level
            (`potential <= 5.86e-3 kJ/mol`, `effective <= 1.95e-3 kJ/mol`,
            `reaction-coordinate <= 3.91e-3 kJ/mol`, `theta_corr max abs diff = 0.0`,
            update counts and last-update steps all matched)
        - report: `scaas_phase5_shared_trajectory_compare.quick_native_hook.json`
        - Added force-array comparison on the same shared frames and re-ran the quick CUDA check:
          - replayed `default` vs `opt-in`: force arrays matched exactly on sampled frames
            (`force component max/mean/rms diff = 0.0`, `force atom-norm max/mean diff = 0.0`)
          - `source default` vs `replayed default`: force arrays also matched exactly on sampled frames
            (`force component max/mean/rms diff = 0.0`, `force atom-norm max/mean diff = 0.0`)
        - report: `scaas_phase5_shared_trajectory_compare.quick_native_hook_forces.json`
        - Added `tools/scaas/lockstep_device_update_divergence.py` to run live step-by-step `default` vs `opt-in`
          lockstep comparisons on CUDA with identical initial positions/velocities and configurable integrator.
        - First lockstep runs at fixed `lambda=0.5` over `220` steps found no divergence in either mode:
          - `verlet`: no divergence through step `220`, update counts/last-update steps matched exactly
          - `langevin` (same seed on both contexts): no divergence through step `220`, update counts/last-update
            steps matched exactly
        - reports:
          - `scaas_phase5_lockstep_divergence.verlet_220.json`
          - `scaas_phase5_lockstep_divergence.langevin_220.json`
        - Extended the lockstep harness to notebook-like mapping windows with explicit lockstep pre-equilibration
          (instead of independent `equilibrate_schedule()` calls) plus non-finite snapshot detection.
        - After adding state-energy, lambda, restraint, and divergence-only energy decomposition output, the first
          strict-tolerance notebook-style lockstep split was refined to a much earlier and much smaller event:
          pre-equilibration stage 1 step 71 (global step 71).
          - positions, velocities, full force arrays, `theta_corr`, update counts, last-update step, lambdas, and
            restraint/global parameters were still identical
          - the first differing quantity was only potential energy:
            `0.01171875 kJ/mol`
          - per-state diabatic energy differences at that step were tiny:
            `substrate = 0.00390625 kJ/mol`, `product = 0.0048828125 kJ/mol`
          - indicator-force decomposition localized the difference to tiny energy-only shifts in shared /
            `*_electrostatics_qm` / `*_vdw_qm` terms, consistent with floating-point energy evaluation differences
            rather than a force-path or state-mutation mismatch
        - report:
          - `scaas_phase5_lockstep_divergence.mapping_windows_langevin.json`
        - Re-ran the same notebook-style lockstep case with energy tolerances effectively disabled so the harness
          would only stop on coordinate/velocity/force/`theta_corr`/counter mismatches or non-finite values.
          - no dynamic split was observed before instability
          - both `default` and `opt-in` hit the same pre-equilibration instability together at stage 2 step 79
            (global step 179)
          - both contexts had identical step count, update count, last-update step, lambdas, restraint parameter, and
            force arrays when they went non-finite
          - this indicates the current gas-phase notebook-style pre-equilibration protocol itself becomes unstable
            before any backend-specific trajectory divergence is exposed
        - report:
          - `scaas_phase5_lockstep_divergence.mapping_windows_langevin_no_energy_gate.json`
        - Added a shared minimization stage (performed in a temporary context, then reused as the common starting
          geometry for both live contexts) to match the notebook workflow more closely and stabilize the gas-phase
          pre-equilibration.
        - With shared minimization enabled, the no-energy-gate notebook-style lockstep run completed the entire
          protocol without any dynamic divergence:
          - pre-equilibration completed all `12` stages / `1200` steps
          - mapping windows completed all `99` windows / `5049` sampled blocks
          - final steps matched exactly: `60600` vs `60600`
          - update counts and last-update steps matched exactly through the full run
          - `first_divergence = null`
        - report:
          - `scaas_phase5_lockstep_divergence.mapping_windows_langevin_no_energy_gate.minimized.json`
        - Re-ran the full minimized notebook-style lockstep protocol with the normal energy tolerances restored.
          - the first threshold crossing remained energy-only
          - it moved later into the stabilized pre-equilibration path: stage 5 step 54 (global step 454)
          - positions, velocities, forces, `theta_corr`, lambdas, restraint parameter, update counts, and last-update
            step still matched exactly
          - the first difference was again only `potential_energy_abs_diff_kj_mol = 0.01171875`
        - report:
          - `scaas_phase5_lockstep_divergence.mapping_windows_langevin.minimized.json`
      - Refined interpretation:
        - The earlier replay mismatch was a tooling artifact caused by indirect `getState()` triggering and missing
          step-`0` priming, not a limitation of shared-frame replay itself.
        - With the native hook, fixed-frame replay now shows that `default` and `opt-in` are essentially identical on
          shared sampled coordinates, including full force arrays, and that the live source path can be reproduced
          faithfully.
        - The short fixed-`lambda` live lockstep runs also stay identical, so the remaining notebook-scale observable
          divergence does not appear to come from immediate per-step force/runtime mismatches at constant lambda.
        - The notebook-style lockstep evidence now points to two separate issues:
          - an energy-bookkeeping discrepancy under live CUDA execution that appears before any force/trajectory split
            and is consistent with floating-point energy accumulation/evaluation differences
          - the earlier shared pre-equilibration instability was primarily a start-state/protocol issue; once the
            harness reuses a shared minimized geometry, it can traverse the full notebook-style workflow without any
            live coordinate/force/`theta_corr` divergence between `default` and `opt-in`
      - Parity-matrix tooling update:
        - `tools/scaas/validate_q6_parity.py` now supports contract-backed backend/platform parity-matrix mode in
          addition to single-scenario diagnostics / reference-CSV comparison.
        - sampled-record comparisons now evaluate shell counts, shell observables, sampled energies, and
          `theta_corr`/update-counter diagnostics against the codified tolerance contract.
        - the native reference-updater parity test matrix was expanded to multiple geometries, correction settings, and
          update cadences.
        - First representative backend/platform matrix run completed on the gas-phase CH3Cl/Cl SCAAS sphere setup
          (`18 Å`, `warmup=100`, `steps=40`, `sample_interval=10`, `verlet`, `seed=20260306`,
          `compare-backends=python,cpp`, `platforms=CPU,Reference,CUDA`).
        - report:
          - `scaas_phase5_parity_matrix.cpu_reference_cuda.json`
        - outcome:
          - `Reference`: `python` vs `cpp` passed both sampled-metric and diagnostics contracts exactly.
          - `CPU`: `python` vs `cpp` failed sampled-metric and diagnostics contracts badly
            (for example `total_kj_mol max_abs ~ 809.19`, `potential_kj_mol max_abs ~ 810.71`,
            shell counts diverged in outer shells, `theta_max_abs_diff` failed).
          - `CUDA`: `python` vs `cpp` also failed sampled-metric and diagnostics contracts badly
            (for example `total_kj_mol max_abs ~ 1312.14`, `potential_kj_mol max_abs ~ 1287.11`,
            shell observable and `theta_corr` tolerances failed).
        - interpretation:
          - the representative dynamic matrix is a useful backend-isolated parity signal on `Reference`
          - on `CPU` and `CUDA`, running short sampled dynamics in separate contexts is not yet a clean parity probe;
            the trajectories separate enough that the matrix overstates backend mismatch
          - for `CPU` and `CUDA`, future matrix extensions should reuse shared-start / shared-frame / lockstep-style
            sampling before being used as a policy or regression gate
        - Added `matrix_execution_mode` support to `tools/scaas/validate_q6_parity.py`:
          - `independent`: previous separate-context sampled-dynamics behavior
          - `shared_start`: reuse one deterministic start state per backend comparison
          - `lockstep`: step compared backends from the same start and compare live sampled state differences
          - `auto` now selects `lockstep` for deterministic Verlet parity matrices
        - Shared-start rerun (`scaas_phase5_parity_matrix.cpu_reference_cuda.shared_start.json`) reduced the earlier
          `CPU` overstatement but still did not provide a clean regression gate:
          - `Reference`: exact pass
          - `CPU`: sampled-energy / `theta_corr` mismatches dropped sharply but still failed contract
          - `CUDA`: still failed strongly
        - Lockstep rerun completed on the same representative setup and is now the preferred live regression gate:
          - report:
            - `scaas_phase5_parity_matrix.cpu_reference_cuda.lockstep.json`
          - `Reference`: `python` vs `cpp` passed exactly under live lockstep
          - `CPU`: failed live lockstep contract directly
            (`position max ~ 1.21e-2 nm`, `force max ~ 131.62 kJ/mol/nm`,
            `potential/effective/RC energy max ~ 1183.56 kJ/mol`, `theta_corr max ~ 3.14e-6 rad`)
          - `CUDA`: failed live lockstep contract directly
            (`position max ~ 7.36e-2 nm`, `force max ~ 397.47 kJ/mol/nm`,
            `potential/effective/RC energy max ~ 1108.29 kJ/mol`, `theta_corr max ~ 4.16e-5 rad`)
        - updated interpretation:
          - the earlier `CPU`/`CUDA` sampled-dynamics failures were not just an artifact of independent trajectory
            separation
          - after upgrading the matrix to true live lockstep, `python` vs `cpp` still diverge materially on `CPU`
            and `CUDA`, while `Reference` remains exact
          - this makes the lockstep matrix the meaningful backend/platform regression gate for Phase 5 going forward
        - Bisected the first divergent sampled checkpoint on the representative lockstep setup by re-running
          per-platform lockstep matrices with `sample_interval=1` over the first `10` post-warmup steps:
          - `CPU` report: `scaas_phase5_parity_matrix.cpu.lockstep_step1_10.json`
          - `CUDA` report: `scaas_phase5_parity_matrix.cuda.lockstep_step1_10.json`
        - first divergent sampled checkpoint:
          - `CPU`: global step `101` (the very first post-warmup sampled step)
            - `position max ~ 9.10e-5 nm`
            - `velocity max ~ 9.77e-3 nm/ps`
            - `force max ~ 0.635 kJ/mol/nm`
            - `potential/effective/RC energy max ~ 2.71e-2 kJ/mol`
            - `theta_corr max ~ 1.98e-7 rad`
          - `CUDA`: global step `101` (also the very first post-warmup sampled step)
            - `position max ~ 5.81e-3 nm`
            - `velocity max ~ 3.60e-1 nm/ps`
            - `force max ~ 132.82 kJ/mol/nm`
            - `potential/effective/RC energy max ~ 439.44 kJ/mol`
            - `theta_corr max ~ 4.16e-5 rad`
        - interpretation:
          - neither `CPU` nor `CUDA` needs further checkpoint bisection on this representative setup
          - the next debugging step is direct decomposition at global step `101`, because the divergence appears at the
            first sampled step after warmup rather than accumulating gradually across sampled checkpoints
        - Step-101 decomposition reports were then captured directly for both platforms:
          - `CPU`: `scaas_phase5_step101_decomposition.cpu.json`
          - `CUDA`: `scaas_phase5_step101_decomposition.cuda.json`
        - decomposition result:
          - both platforms are already divergent **entering** step `101` (at warmup end / step `100`), so step `101`
            is the first sampled checkpoint that exposes the split, not the step that creates it
          - `CPU` at pre-step `100`:
            - position max diff `~2.18e-7 nm`
            - velocity max diff `~1.06e-5 nm/ps`
            - force max diff `~9.77e-3 kJ/mol/nm`
            - potential/effective/RC energy diff `~2.14e-3 kJ/mol`
            - `theta_corr` max diff `~3.64e-9 rad`
            - dominant force-group delta is still the `shared` term (`~2.14e-3 kJ/mol`), with much smaller
              `substrate/electrostatics_qm` and bond-level differences
            - shell metrics and SCAAS sampled metrics are extremely close; the current failure is mainly against the
              very tight lockstep tolerances, not against a large physical split
          - `CUDA` at pre-step `100`:
            - position max diff `~5.85e-3 nm`
            - velocity max diff `~3.18e-1 nm/ps`
            - force max diff `~126.65 kJ/mol/nm`
            - potential/effective/RC energy diff `~672.43 kJ/mol`
            - `theta_corr` max diff `~4.16e-5 rad`
            - dominant force-group delta is again the `shared` term (`~672.00 kJ/mol`), followed by
              `substrate/electrostatics_qm` (`~4.60e-1 kJ/mol`) and bond/electrostatics-level differences
            - shell metrics already differ visibly before step `101` (for example shell-1 mean theta differs by
              `~5.44e-2 deg`)
        - updated interpretation:
          - `CPU` likely needs a finer warmup bisect or a tolerance/policy decision, because its pre-step split is
            small in absolute terms but above the current lockstep contract
          - `CUDA` has a substantial backend split before the first sampled checkpoint, so the next actionable work is
            to bisect the warmup interval and localize the first live divergence there
- Primary files today:
  - `src/evbopenmm/system.py` (`enable_scaas`, `attach_scaas`, runtime wiring)
  - `src/evbopenmm/scaas.py` (Q6 shell math + Python reporter update algorithm)
  - `src/evbopenmm/_scaas_cpp.py` (Phase 2 native-plugin probe/load helper)
  - `plugins/scaas/` (Phase 2 CMake scaffold)
  - `tools/scaas/validate_q6_parity.py`
  - `tools/scaas/benchmark_scaas.py`

## Migration Goals
- Keep user-facing API stable (`enable_scaas`, `disable_scaas`, `attach_scaas`, diagnostics).
- Make the C++ backend the only supported SCAAS runtime path.
- Preserve shell-state and diagnostics behavior through `cpp Reference`-anchored validation without treating exact
  `Reference` vs accelerated nonbonded agreement as a current release blocker.
- Prioritize stable, performant CUDA execution for practical production calculations.
- Improve throughput and platform behavior on CPU and CUDA where that work is actionable.
- Defer final scientific acceptance to the planned large molecule-set solvation free-energy study.

## Scope
- In scope:
  - Finish the C++ implementation as the only supported SCAAS backend.
  - Validate `cpp Reference` vs `cpp CPU/CUDA` on deterministic snapshot/lockstep checks far enough to catch gross
    regressions and document known platform behavior.
  - Keep radial and shell-fix terms behaviorally identical to current path.
  - Treat CUDA as the practical production target for ongoing EVBOpenMM development.
- Out of scope (first pass):
  - Resolving the current `cpp Reference` vs `cpp CUDA` shared-MM nonbonded divergence before broader library work can
    continue.
  - Rewriting EVB nonbonded assembly in C++ to chase current platform differences.
  - Implementing `excluded_freeze=True` / `exclude_bonded=True`.
  - Using Python parity as the final scientific acceptance gate.

## Target Architecture
- Python layer:
  - `EVBSystem.enable_scaas(...)` backed by the C++ implementation.
  - Any residual backend switch remains temporary migration scaffolding, not a supported product feature.
- C++ layer (new plugin):
  - `SCAASPolarizationForce` (custom force + kernels) owning per-step shell/rank/target updates.
  - Reference + CPU kernels first; CUDA next; OpenCL optional.
  - Deterministic tie-break rules in sorting (use molecule index secondary key).
- Diagnostics:
  - Match current `get_scaas_diagnostics(...)` payload shape where possible.
  - Expose update counters/corrections from C++ backend.

## Phased Execution
Phases 0-5 below are the historical migration record. After the 2026-03-07 policy decision, the active delivery path is
`cpp`-only cutover plus later scientific validation of the C++ backend itself.

### Phase 0: Baseline Freeze (1-2 days)
- Capture baseline parity and performance from Python backend.
- Archive representative outputs for regression gates.
- Commands:
  - `PYTHONPATH=src python tools/scaas/validate_q6_parity.py ...`
  - `PYTHONPATH=src python tools/scaas/benchmark_scaas.py ...`

### Phase 1: Python Refactor for Backend Abstraction (completed 2026-03-05)
- Introduce internal backend interface (Python and C++ implementations).
- Keep current behavior unchanged with `backend="python"` default.
- Move reporter-specific wiring out of `EVBSystem._attach_scaas_to_simulation`.
- Add `backend="auto"` contract (fallback to Python until native kernels are implemented).

### Phase 2: C++ Plugin Skeleton + Build System (completed 2026-03-05)
- Add `plugins/scaas/` with CMake-based build.
- Build minimal force/plugin load path (zero-energy stub first).
- Expose Python import/load helper so EVB code can detect plugin availability.
- Add CI/build instructions for local developer workflow.

### Phase 3: Reference Kernel Parity (completed 2026-03-05)
- Port exact algorithm from `SCAASPolarizationReporter._update_from_state`:
  - radial computation per water oxygen
  - shell assignment by radius thresholds
  - angular ranking and theta target generation
  - optional charge-correction accumulator update every `pol_update_steps`
- Match clamps and numerical guards (`acos` argument limits, near-zero denominators).
- Validate with single-step and short-trajectory parity tests.

### Phase 4: CPU Update-Path Optimization (in progress, 4-7 days)
- Completed:
  - Profiled `backend="python"` and `backend="cpp"` runtime split into:
    - native/reference compute
    - Python per-bond `setBondParameters(...)`
    - `updateParametersInContext(...)`
  - Implemented native bulk bond-parameter update API and wired `SCAASCppPolarizationReporter` to use it (with fallback for older plugin builds).
  - Re-ran before/after profiling with matched settings and archived stable JSON outputs.
- Remaining:
  - Re-profile on CUDA platform to confirm hotspot movement and check for new bottlenecks.
  - Decide whether further gains should target:
    - reducing `updateParametersInContext(...)` overhead cadence/path, or
    - moving to full native force/kernels (Phase 5+) instead of incremental CPU micro-optimization.
- Current interpretation:
  - Phase 4 objective (remove Python per-bond hot loop) is achieved.
  - Further meaningful end-to-end speedups likely require broader kernel/runtime work (Phase 5+), not additional loop-level tuning.
- Profiling split currently tracked as:
  - native reference-update compute
  - bulk/per-bond parameter application
  - `updateParametersInContext(...)`
- Keep results numerically consistent with Reference parity tests.
- Define and enforce a realistic target (minimum 1.3x overall CPU speedup; stretch target 1.5x) on the notebook-sized SCAAS system.

### Phase 5: CUDA Backend (6-12 days)
- Implement CUDA kernel path for production workloads.
- Use same deterministic shell/rank logic and update cadence.
- Validate `cpp` accelerated paths against `cpp Reference` on identical snapshots and lockstep runs.

### Phase 6: C++-Only Cutover (mostly complete)
- Completed:
  - the C++ backend is now the only supported public SCAAS path.
  - `backend="python"` / `backend="auto"` are no longer accepted by the public API surface.
  - docs, examples, smoke workflow, and public-facing developer CLIs have been updated to describe `cpp` as the
    product backend.
- Remaining:
  - keep the smoke workflow green on remote CI and fix any packaging/build regressions quickly.
  - delete the in-tree Python SCAAS scaffolding once no internal debugging workflow depends on it anymore.

### Phase 7: Scientific Validation (future)
- Validate the `cpp` backend on a large molecule set using solvation free energies.
- Use that molecule-set study, not Python parity, as the scientific sign-off criterion for production use.
- After the cutover is stable and the scientific study is complete, remove any remaining Python SCAAS scaffolding.

## Acceptance Gates
- API compatibility:
  - Existing SCAAS entry points remain unchanged.
- Numerical parity:
  - No non-finite coordinates/energies in minimization + short MD.
  - `cpp Reference` remains the deterministic oracle for shell counts, shell observables, and charge-correction state.
  - Energy and force differences stay within the codified tolerance contract in `src/evbopenmm/scaas_contract.py`,
    with the currently diagnosed `Reference` vs `CUDA` shared-MM nonbonded split treated as a documented known
    limitation rather than a block to continuing CUDA-oriented development.
- Performance:
  - CPU: acceptable throughput for the supported `cpp` path.
  - CUDA: no regression vs the current supported `cpp` baseline and remains the practical production target.
- Robustness:
  - The plugin/runtime build is reliable enough to support a `cpp`-only product path.
  - Diagnostics remain available and coherent across backends.

## Risks and Mitigations
- Risk: nondeterministic sort order changes shell ranking.
  - Mitigation: enforce deterministic secondary key (molecule index), add tie-case tests.
- Risk: floating-point drift across platforms.
  - Mitigation: use identical clamps/guards and compare against Reference kernel snapshots.
- Risk: the current `Reference` vs `CUDA` shared-MM nonbonded split may reflect OpenMM/platform-level behavior that is
  not worth fixing immediately but can complicate exact cross-platform expectations.
  - Mitigation: document it as a known limitation, keep CUDA as the practical production target, and defer any deeper
    nonbonded-force rewrite until it becomes product-relevant.
- Risk: packaging complexity for plugin distribution.
  - Mitigation: stage rollout; first support local developer builds, then wheel/distribution work.
- Risk: removing Python parity as a target could hide accelerated C++ bugs.
  - Mitigation: make `cpp Reference` the explicit oracle and compare `cpp CPU/CUDA` against it directly.
- Risk: plugin/runtime failures become product-blocking once Python fallback is removed.
  - Mitigation: keep plugin smoke CI and local developer build coverage mandatory before cutover.

## Immediate Next Tasks
1. Keep the plugin smoke CI green on remote and treat workflow/build failures as blocking for further SCAAS changes.
2. Keep the codified tolerance contract aligned with observed supported behavior of the `cpp` backend family without
   reopening the current `Reference` vs `CUDA` shared-MM diagnosis unless CUDA behavior changes materially.
3. Use the stabilized minimized-start protocol for any future lockstep or observable comparisons so results are not
   dominated by earlier start-state instability.
4. Keep the shipped runtime policy fixed: `cpp` is the supported backend, CUDA is the practical production target, and
   the CUDA hybrid fast path stays experimental until a later scientific decision.
5. Prepare the later molecule-set solvation free-energy study as the real scientific acceptance phase for the `cpp`
   backend.
6. Track a future EVB nonbonded-force rewrite as deferred follow-up work if deeper investigation of current
   `Reference` vs `CUDA` differences becomes worthwhile again.

## Exit Checklist
Use this as the minimum SCAAS bar before shifting attention back to broader EVBOpenMM development:

1. Plugin smoke CI stays green:
   configure/build the plugin and run the focused `cpp` SCAAS test set on every relevant change.
2. Numeric tolerances are explicit:
   document and enforce acceptable thresholds for supported `cpp` behavior, diagnostics counters, shell
   targets/corrections, and the currently accepted `Reference` vs accelerated platform-noise envelope.
3. Validation protocol stays stable:
   use the minimized-start workflow for future lockstep/observable checks so results are not dominated by startup
   instability.
4. Runtime policy stays fixed:
   `cpp` is the only supported backend, CUDA is the practical production target, and hybrid CUDA device update stays
   opt-in experimental until a clearer scientific promotion criterion exists.
5. Scientific sign-off is deferred but explicit:
   final acceptance of the SCAAS implementation comes from the planned molecule-set solvation free-energy study, not
   from maintaining Python parity forever.
6. Known platform limitation is documented:
   the current `Reference` vs `CUDA` shared-MM nonbonded divergence is recorded as deferred follow-up work, with any
   deeper force rewrite postponed until it is worth the engineering cost.

## Tolerance Contract
- Reference parity (`scaas_reference_parity_v1`):
  - active / target / correction arrays: absolute tolerance `1e-12`
  - `theta_corr` state and accumulator arrays: absolute tolerance `1e-12`
  - bulk bond parameters: absolute tolerance `1e-12`
- Diagnostics parity (`scaas_diagnostics_parity_v1`):
  - `theta_corr` max-abs difference: `1e-12 rad`
  - polarization update count: exact match required
  - last polarization update step: exact match required
- CUDA lockstep evaluation noise (`scaas_cuda_lockstep_v1`):
  - positions: `1e-7 nm`
  - velocities: `1e-7 nm/ps`
  - force components: `1e-7 kJ/mol/nm`
  - `theta_corr`: `1e-12 rad`
  - potential / effective / reaction-coordinate energies: `1.25e-2 kJ/mol`
  - polarization update count and last update step: exact match required
