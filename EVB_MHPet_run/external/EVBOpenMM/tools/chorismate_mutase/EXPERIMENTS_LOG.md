# Chorismate mutase EVB — experiments log

Dated history, dead ends, decisions. The clean procedure lives in
`docs/bscm_evb_protocol.md`; this is the "we tried X, it broke because Y, fixed by Z" record.

## 2026-06-25 — RETRACTED: "long sampling loses the product basin" was an ANALYSIS BUG (alpha double-count)
**The dramatic "non-ergodic / product-loss" claim below is WRONG — retained struck-through for the record.**
ROOT CAUSE of my error: `product_free_energy` column = **ε2 + alpha_run** (carries the run's alpha), while
`reactant_free_energy` = raw ε1, and `gap_center` = ε1−ε2−alpha_run (alpha-shifted). The OLD validated
aqueous runs used alpha_run=−94.7; the NEW matched runs used alpha_run=+197. I (a) compared old vs new on
the alpha-shifted gap_center axis (offset by Δalpha≈292) and (b) reconstructed both at alpha=197, which
DOUBLE-COUNTS alpha for the new runs (ε2+197 then +197 again → product diabat ~290 too high → basin erased
→ spurious "no TS / +75"). CORRECT reconstruction = pass raw diabats (state2 = G2 − alpha_run) and scan a
physical alpha. Result: OLD and NEW AGREE — both fit **alpha≈100–108, H12≈48–68 → dG‡ 24–25, dG0 −12 to −13**
(matches exp 24.5/−13.2); forward≈backward; old short-window ≈ new long-window. **No product loss, no
protocol artifact, the matched 2 ns/window aqueous calibration WORKS.** Figure: figures/aqueous_corrected_old_vs_new.png.
Validation: my reconstruction reproduces the validated −12.6 on the old runs. Note: project "alpha=197" is a
LABEL in the alpha_run=−94.7 convention; the physical shift is alpha_eff≈102–104 (197 + (−94.7)).
**TWO REAL LEADS:** (1) the per-run result.json dG (the +75) is inflated by this same alpha double-count when
alpha_run is large → don't trust per-run dG; reconstruct from raw diabats. (2) **CHECK THE ENZYME +66**: the
enzyme FEP used alpha_run=197; if its dG0 was read from result.json or reconstructed at alpha=197 on
G2=ε2+197, it is alpha-double-counted (alpha_eff≈394) and INFLATED. Re-reconstruct the enzyme on raw diabats
at the physical alpha_eff≈102 before trusting +66. This may partly explain the anti-catalytic sign.

### Enzyme re-reconstruction (2026-06-26) — LEAD, NOT settled. +66 likely an artifact; Q6 conflict open.
Reconstructed enzyme on RAW diabats (state2=G2−alpha_run=197; raw gap=gap_center+197) at TRANSFERRED aqueous
calib (alpha≈106/H12≈50). Method validated: reproduces aqueous exp −13.1.
- WIDE FEP (job 42443545, 2ns/window): per-run dG all NULL (alpha=197 double-count → no TS). Correct recon:
  FORWARD reps dG0 ≈ −6 to −10, dG‡ ≈ 37–50.  BACKWARD reps UNUSABLE — product diabat ε2 pinned to EXACTLY 0
  across all 5 (a per-run referencing artifact, backward FEP references free energy to its product start).
- TSA runs (chorismate_enzyme_tsa/runs_tsa, 100ps/window — the ORIGINAL +66 source, result.json dG0=+66.5):
  correct recon dG0 ≈ −16/−17/−14, dG‡ ≈ 21–24.
- ROBUST (alpha-INDEPENDENT): the raw product diabat ε2 at rawgap+400 = **−110±6 (5 WIDE-fwd) and −120±3
  (3 TSA)**, MATCHING aqueous (−113). 8 independent enzyme replicas → the enzyme does NOT destabilize the
  product. Figure: enzyme_fwd_vs_aqueous_diabats.png. → correct enzyme dG0 ≈ −10 to −16 (catalytic-range,
  near exp −13.2), NOT +66.
OPEN / unresolved (do NOT declare catalytic yet): (a) CONFLICTS with Q6 independent engine dG0=+19±16
  (anti-catalytic) — Q6 has no EVBOpenMM alpha bug, must reconcile. (b) couldn't reproduce the runner's exact
  +66 extraction with the buggy recon (gives None, not +66) → the runner's dG0 method not fully pinned.
  (c) backward referencing artifact → half the WIDE data unusable as-is. (d) dG‡ 22–38 vs exp 15.4 → barrier
  catalysis NOT captured/converged. Awaiting user steer on which to chase first.

<details><summary>RETRACTED (wrong) original entry</summary>
The matched aqueous anchor (job 42446094/42446688, 2 ns/window) produced an UNEXPECTED, important result.
- Per-run result.json dG come in at +70..+75 (fwd AND bwd AGREE — converged, not hysteresis). At first this
  looked like a converged anti-catalytic aqueous, contradicting the validated −12.6.
- PROPER analysis (library `evb_ground_state_energy_kj_mol` + `detect_profile_thermochemistry`, the
  analyze_aqueous_3R4R.py method — NOTE: returns dict keys reactant/product/transition_states, dG‡/dG0 =
  ts[0].fe − reactant.fe; an earlier throwaway used `.get('dg_dagger_kcal_mol')` → spurious None on
  EVERYTHING, don't repeat): 
  - OLD 10 ps/window runs (runs_aq_3R4R) reproduce the calibration: @197/52 → dG‡ 27–40 / dG0 −0..−12;
    free re-fit α≈196 H₁₂≈56–60 → 24/−12 ✓ (validates the method).
  - NEW 2 ns/window runs: **NO transition state** at 197/52; **no (α,H₁₂) in the whole grid fits** (only
    degenerate α≈120/H₁₂≈100 → 0/0, i.e. H₁₂ cranked to flatten the surface). The curves are unfittable.
- ROOT: raw diabatic curves are method-independent and decisive. OLD gap reaches +593, product diabat
  G2 dips to −202 (real product basin). NEW gap caps at +423, G2 only +84..+197 — product basin NEVER
  sampled. Backward run is SEEDED at the folded product (window 0 gap 514) but UNFOLDS within 2 windows
  (gap 514→454→378). So with 2 ns/window the forming C2–C6 bond relaxes back toward reactant at each λ;
  the product geometry is not maintained → the mapping-FEP is **non-ergodic along the geometric C2–C6
  coordinate**. The OLD 10 ps/window "worked" only by dragging the system through λ fast (quasi-steered),
  freezing in the product before it could unfold.
- The product IS a genuine minimum (minimizing at λ=0 folds C2–C6→1.59, product E < reactant), so this is
  a SAMPLING/ergodicity failure, NOT thermodynamics. Figure: figures/aqueous_windowlength_product_loss.png.
- **IMPLICATION (reframes the enzyme): the enzyme +66 / "product never reached" is very likely the SAME
  long-relaxation artifact, now reproduced in bulk water → protocol-level, NOT enzyme anti-catalysis.**
  The running enzyme WIDE FEP (job 42443545, same 2 ns windows) will probably reproduce the artifact.
- FIX direction: the energy-gap mapping coordinate doesn't keep the molecule folded; need a GEOMETRIC
  reaction coordinate — umbrella along C2–C6 (forming bond), or 2D (λ × C2–C6) — to hold the product fold
  while sampling. (Was proposed earlier in the project; now strongly motivated by the aqueous control.)

## 2026-06-25 — Matched aqueous calibration anchor launched (bidirectional, enzyme-window sampling)
- WHY: the locked α=197/H₁₂=52 was fit to aqueous at 0.1 ns/window single-direction, but the enzyme
  is now sampled at 0.5+2.0 ns/window bidirectional (job 42443545). Transferring params fit at one
  fidelity onto a run at another isn't a clean no-refit transfer → recalibrate aqueous at the SAME
  window protocol. α/H₁₂ are analysis-time, so the re-fit applies to the already-sampled enzyme gap
  with NO enzyme re-run.
- Launched **aqueous job 42444918**: `bundle_periodic_3R4R` (corrected 3R,4R, same substrate/Morse/RESP
  as the enzyme — Morse de/α/r0 identical, only the atom-key chain differs A vs L), 5 fwd (λ1→0) +
  5 bwd (λ0→1), 51 windows × 0.5+2.0 ns @1 fs, per-pair wall k=100/1.0 Å (runner default = enzyme).
  Equilibration deliberately short (graded heat-up + 50 ps + per-window 0.5 ns) — bulk water is fast,
  not matched to the enzyme's 200 ns GS campaign (user's call).
- Throughput (local RTX 3060 bench): **753 ns/day** for the 1265-atom aqueous scaffold → ~4 h/job at
  laptop rate, faster on H100; `--time-h 12` is 3× margin. ~1.5 GPU-days total, ~3 h wall.
- New tooling: `generate_aqueous_fep_jobs.py` (bidirectional, mirrors `enzyme/generate_fep_jobs.py`),
  `bench_aqueous_throughput.py`. Runner `run_chorismate_replica.py` reused unchanged (already
  `--lambda-start/end/step`-driven). Staged to MN5 `chorismate_groundstate/aqueous/`.
- GOTCHA 1: first submit (42444918) crashed all 10 in ~6 s — `cfg.add_reactive_distance_restraint`
  reads `INPUTS/{reactant,product}.pdb` (=`<config dir>/evb_inputs/`) to compute per-pair wall rmax,
  and I'd staged only the bundle, not the 3R4R wall PDBs. Fixed: rsync `evb_inputs_3R4R/{reactant,
  product}.pdb` → MN5 `aqueous/evb_inputs/`; CPU setup check confirmed "WALL OK: 2 pairs". (No
  --inputs-dir on the runner; INPUTS defaults to config-dir/evb_inputs so the corrected PDBs must live there.)
- GOTCHA 2: resubmit (42445156) crashed all 10 at ~16 s — `non-finite coordinates at heat-up stage 1`
  (50 K). NOT a constraint issue: BOTH bundles ARE HBonds-constrained (aqueous 1239/1265, enzyme
  37091/39911 constraints — verified by getNumConstraints). Cause = **1 fs fresh minimize→heat-up is
  unstable for this bundle**; the enzyme runs 1 fs fine only because it seeds from equilibrated 200 ns
  frames (pre_equilibration=False), never doing a cold heat-up. bundle_periodic_3R4R's validated
  27.3/−12.6 number was produced at the runner's default **0.5 fs**. Reproduced the NaN locally at 1 fs,
  confirmed clean heat-up + windows locally at **0.5 fs** (both forward λ=1 and backward λ=0). FIX:
  run aqueous at 0.5 fs — the timestep is a numerical choice, the configurational gap ensemble that sets
  α/H₁₂ is timestep-invariant, so the calibration is identical while matching the enzyme on everything
  physical (params, HBonds, window-ns, bidirectional). **Final job 42446094** (0.5 fs, time-h 16 for the
  doubled step count: eq 1e6 + prod 4e6 steps/window). No GPU wasted on either failed submit (both <20 s).
- NEXT: re-fit α/H₁₂ to exp (ΔG‡ 24.5 / ΔG₀ −13.2) from these matched bidirectional curves
  (lock_and_plot/fit_average on evb_profile.csv) → apply same α/H₁₂ to enzyme gap (42443545).
  Also measures aqueous inter-replica spread (expected tight → confirms bimodality is pocket-specific).

## 2026-06-25 — Stage-1 ground-state campaign done → reactant is bimodal; WIDE FEP launched
- Job 42334999 (10 reps = {reactant,product}×5, 200 ns @ 2 fs/HMR on `build_ground_state_md_system`)
  finished; all 10 converged seeds (`final_positions_nm.npy` + box) written.
- Endpoint ⟨Δη⟩ spread (`analyze_endpoint_spread.py`, job 42443370, equilibrated >50 ns):
  - **product** single tight basin: mean −222, inter-rep **std 5.9** ≈ single-rep SEM ~5.
  - **reactant BIMODAL**: basin A {s1,s2,s4}≈450, basin B {s3,s5}≈592 — ~140 kcal/mol apart,
    **non-interconverting in 200 ns**. inter-rep **std 78.3** (~15× SEM). `figures/endpoint_spread.png`.
- Decision: the user's worry ("inter-replica noise > single-replica convergence") is **confirmed**
  and localized to the reactant. Deepening per-window FEP can't cross basins → go **WIDE**, not deep.
- Endpoint LRA in BOTH basins is large-positive (½(450−220)≈+115, ½(592−220)≈+186) → bimodality
  sharpens *why* we see anti-catalysis; does **not** reverse the +66 sign.
- Launched **WIDE bidirectional FEP, job 42443545**: 5 fwd (reactant_sN, λ1→0) + 5 bwd
  (product_sN, λ0→1); 51 windows × 0.5+2.0 ns @1 fs; α=197/H₁₂=52. ~16 h wall, ~6.6 GPU-days.
  Spread of the 5 fwd dG₀ = basin-population error bar; fwd↔bwd = hysteresis/convergence check.
- Throughput measured: enzyme scaffold **193 ns/day** per H100 @1 fs (window benchmark).
- Note: gotcha — `rsync | grep -v && sbatch` short-circuited (grep exits 1 when it filters all
  lines), so the first combined submit silently no-op'd; submit sbatch as its own command.

## 2026-06-22 — TSA crystallographic pose rebuild
- Hypothesis: the docked-pose +66 was a preorganization failure → rebuild from the Bartlett
  TS-analog (3ZP4). Result: pose is preorganized (Arg90→O3 3.1 Å, maintained 88%) **but still
  +66** across 3 seeds. Pose **ruled out**.
- First TSA FEP submission (42281039) crashed in 13 s: the MN5 editable `evbopenmm` was stale
  (lacked `from_prepared_bundle(reactive_residue_names=)`). Fixed by rsync of local
  `src/evbopenmm` → MN5 editable install. Resubmitted 42284957 (healthy).

## 2026-06-22/23 — diagnosing the +66 (a chain of refuted hypotheses)
Each was proposed, tested, and **corrected by data** — kept here so they're not re-chased:
- ❌ "Over-polarized product charges" → reactant/product RESP polarization are equal (Σ\|q\|
  9.98 vs 10.19). Refuted.
- ❌ "Wrong α / calibration fudge (the −94.7 dirname)" → α=197/H₁₂=52 *is* the validated
  corrected-stereo aqueous calibration (ΔG‡ 27.3 / ΔG₀ −12.6; refit 196/56). −94.7 is a stale
  label. Refuted.
- ❌ "Profile/FEP bug" → forward umbrella + reverse FEP agree on +66; well-sampled basins.
- ❌ "Protein electrostatics / a villain residue" → PME-consistent decomposition: protein
  −0.6, solvent +5.1, env total +4.4 kcal/mol. Environment is ~neutral.
- ❌ "Reactive-distance wall strain" → `rmax = max(d_R,d_P)+1 Å` by design; inactive at both
  basins.
- ❌ "Asymmetric conformational strain" → strain is **symmetric** (+38 product / +51 reactant,
  net −13). Not the driver.
- ⚠️ "Long-range PME reciprocal inflates the reorganization" → measured: the gap's long-range
  solute–env contribution is large (+37 of a +39.5 gap shift) **but** the reorganization λ is
  **internal-bonded** dominated (λ_PME ≈ −1, λ_LOCAL ≈ +285); Q6 shows the same (bonded λ 314,
  elec 23). So the reorganization is intrinsic inner-sphere, *not* a PME artifact. Partially
  corrected my earlier framing.
- ⚠️ "LRA confirms +66 is real (+93)" → **retracted**: the same LRA gives aqueous **+181** vs
  FEP/exp −13. The bond-making gap is strongly non-Gaussian → LRA (linear response) fails.
  Trust the FEP; the LRA decomposition numbers are qualitative only. (`aqueous_lra.py`)

**Net mechanistic reading:** ε₂ is low at the product *geometry* (a PE snapshot after the
substrate reorganized its own bonds); dG₀ is the *free energy*, dominated by a large
**inner-sphere (bond-making) reorganization** (λ ≈ 280–500). Reading ε₂ or the LRA is
misleading for this reaction; only the converged FEP is trustworthy — motivating the staged
sampling campaign. Both EVBOpenMM (+66) and Q6 (+19) are anti-catalytic; the magnitude gap is
the PME-vs-Q-local-LRF boundary.

## 2026-06-23 — Q6 cutoff investigation
- Q6 `qfep`/`nrgy.f90`: the FEP gap uses **EQ = Q-atom energies only** (qq/qp/qw/q-internal),
  pp/pw/ww excluded; `q_atom = 99 Å` (no cutoff) inside a ~25 Å SCAAS droplet. So the
  EVBOpenMM-vs-Q6 difference is the **boundary** (periodic PME vs finite droplet), not a Q-atom
  cutoff. The plain-1/r hard-cutoff sweep was non-monotonic garbage (charge-group artifacts) —
  exactly why Q uses `q_atom=99` + LRF. Conclusion: matching Q6 = the existing SCAAS droplet
  mode, parked behind the PME convergence work.

## 2026-06-23 — staged-sampling protocol (the current path)
- Goal: converge the slow environment reorganization cheaply so the endpoint ⟨Δη⟩/dG₀ is
  trustworthy (test whether +66 is a convergence artifact — the user's hypothesis).
- `regular_ff` (Morse→matched harmonic for integration only; gap stays exact Morse): fixed the
  reactant 2 fs NaN; **product still NaN at 2 fs**, stable at 1.5 fs.
- Root-caused the product 2 fs failure: water is **already rigid** (verified 3.00
  constraints/water) — *not* the cause; it's the H-angle bending modes. The fork's
  "flexible water" read was wrong.
- HMR to slow H-angles **blocked** by the EVB loader's mass-validation guard
  (`8.034 vs 14.0067 Da`); HAngles **blocked** by a reactive-bond reconstruction error on that
  bundle path. → User's idea: a **freshly-built** standalone pure-MM diabat sidesteps both
  guards. Implemented `build_ground_state_md_system` (clone + pin diabat + Morse→harmonic +
  keep soft-pair + HMR). **2 fs stable at both endpoints.** 5/5 unit tests, 22+7 regression
  green.
- Performance (system-dependent, kept here not in the protocol): TSA EVB FEP replica 5.6 ns in
  2 h on H100 (≈67 ns/day @ 0.5 fs); ground-state 2 fs smoke **384 ns/day H100** → 200 ns ≈
  12.5 h/replica.

### Live
- Smoke job 42333309 (200 ps) CLEAN. Full campaign **42334999** = 10 reps
  ({reactant,product}×5, 200 ns @ 2 fs/HMR), all RUNNING concurrently 2026-06-23 14:31, ETA
  ~12–13 h. Outputs: `/gpfs/projects/bsc72/mfloor/chorismate_groundstate/enzyme/runs_gs/`.
- Library features (`regular_ff` + `build_ground_state_md_system`) **uncommitted** on
  `chorismate-evb-validation`; synced to MN5 editable install. Commit on a feature branch after
  Stage 3 validates the protocol.

## 2026-06-27 — RESOLUTION: +66 was the alpha-bug; corrected enzyme dG0 is CATALYTIC (library pipeline)
Re-derived via the FIXED library only (load_profile_raw de-bakes old alpha-baked CSVs -> analyze_evb_ground;
recalibrate_evb.py). Pipeline VALIDATED: matched aqueous free-fit -> locked alpha=104/H12=52; @locked
dG! 24.0+-0.6 / dG0 -13.4+-0.9 (exp 24.5/-13.2). This is the corrected calibration of record (old "197" was the
buggy-convention label; same physics).
ENZYME @locked 104/52, no refit (load_profile_raw alpha_run=197 -> analyze_evb_ground):
  WIDE forward dG0 -8.1+-2.6 (dG! 35-47); WIDE backward dG0 -15.9+-1.1 (dG! 31-35); TSA dG0 -17.9+-0.6 (dG! 19-22).
ALL catalytic-range (-8..-18, midpoint ~-13 = exp), NOT +66. => the +66 anti-catalytic dG0 was the alpha
double-count, definitively. Figure: figures/enzyme_dg0_corrected.png.
CAVEATS: fwd/bwd hysteresis ~8 kcal (2ns-window WIDE not fully converged on dG0); dG! dataset-dependent (TSA ~20
near exp 15.4 and below aqueous 24 = partial catalysis captured; WIDE higher 31-47). Q6 +19 (independent engine)
now CONFLICTS in sign with corrected EVBOpenMM -13 -> Q6 setup/convention needs its own re-examination; NOT closed.

## 2026-06-27 — MIDPOINT-SEEDING EXPERIMENT Stage A launched (test relative endpoint-vs-TS over-stabilization)
HYPOTHESIS (user): the mapping-FEP over-stabilizes whichever ENDPOINT it is seeded at (slow protein/water
reorganization accumulates there) while the TS, only transited, stays too high -> barrier INFLATED. Evidence:
forward dG! > backward (forward over-stabilizes the reactant = the dG! reference); shorter-window TSA gives a
LOWER barrier than long-window WIDE (less endpoint over-relaxation). TEST = bracketing: seed/equilibrate at
lambda=0.5 (TS/crossing region) FRESH, then two outward FEP sweeps (0.5->1 substrate, 0.5->0 product).
Endpoint-seeded dG! = upper bound; midpoint-seeded = lower bound. If AQUEOUS (converged control) is seeding-
insensitive but ENZYME barrier drops -> demonstrates the relative over-stabilization hides catalysis.
STAGE A (this launch): fresh lambda=0.5 equilibration + convergence logging (gap + C2-C6 every 1ps, frames
every 20ps), NO reuse of prior frames (user). 5 reps each (matches the 5-per-endpoint sampling).
  enzyme  job 42576601: bundle_tsa_2fs chain L, 1fs, 5x150ns (smoke: C2-C6~2.1A at lambda=0.5 = TS region).
  aqueous job 42576602: bundle_periodic_3R4R chain A, 0.5fs, 5x100ns (control).
~5.4 GPU-days, ~19h wall. Runner run_midpoint_equil.py (graded heat-up @0.5fs then production; logs gap+C2C6;
saves seed frames). generate_midpoint_jobs.py. Monitor bidp1q8zb. NEXT: convergence analysis (plateau +
autocorrelation across 5 reps) -> defensible tau_eq + per-window length -> build/launch STAGE B (midpoint FEP,
two outward sweeps seeded from a post-tau_eq frame; enzyme + aqueous).

## 2026-06-28 — Midpoint Stage A: CONVERGENCE result + disk-quota incident + lean re-run
CONVERGENCE (the deliverable): at lambda=0.5 the gap and C2-C6 are FLAT from t=0 (enzyme <gap> 155.5->156.3
across skip 0->40ns; aqueous 151.5->151.7; C2-C6 const ~2.1A = TS region). The TS region equilibrates FAST
(<<5ns) -- opposite the slow/bimodal endpoints (which supports the endpoint-over-stabilization hypothesis).
tau_eq ~ a few ns; use 20-25ns to be safe. Figure: figures/midpoint_convergence.png.
INCIDENT: 3/5 enzyme reps (s2,s3,s5) died at ~13ns with OSError "0 written" on np.save -- NOT chemistry, DISK:
(a) bsc72 GROUP OVER PROJECT QUOTA (112.15/107.67 TB, near 113 hard limit, grace) -> writes fail; (b) my runner
saved a full 40k-atom frame every 20ps = ~9 GB/enzyme rep (6593 frames). Aqueous 5/5 done (small frames).
FIX: run_midpoint_equil.py now saves ONLY the final seed frame (no DCD, no periodic .npy) -> ~1MB/rep. Cleaned
the wasteful frames (enzyme runs_midpoint 21G->15M, aqueous 1.2G->22M; kept the gap/C2-C6 CSVs). Killed the 2
still-running long enzyme reps (s1/s4 had 132ns, plenty). Re-launched LEAN 25ns lambda=0.5 (both systems, 5 reps,
fixed runner) -> runs_midpoint2: enzyme 42606775, aqueous 42606780; ~4h/2.7h, tiny disk. Monitor broygp877.
generate_midpoint_jobs.py gained --ns/--time-h overrides. NEXT: 10 clean seed frames -> STAGE B (two outward
sweeps 0.5->1 & 0.5->0). NOTE for cluster-space guide: bsc72 project space is OVER quota -- broader cleanup due.

## 2026-06-28 — Midpoint Stage B LAUNCHED (two outward sweeps from lambda=0.5; the bracketing test)
Stage A complete: 10 clean 25ns lambda=0.5 seed frames (enzyme 42606775 + aqueous 42606780, 5/5 each, 0 crashes,
lean disk after the frame-dump fix). STAGE B: run_midpoint_fep.py seeds each lambda=0.5 frame and runs TWO outward
mapping-FEP sweeps (toward_product 0.5->0, toward_substrate 0.5->1) sharing that single reference. Windows
0.5+2.0 ns @ corrected calib alpha=104/H12=52 -- IDENTICAL to the endpoint-seeded WIDE run, so midpoint vs
endpoint differ ONLY by seeding (clean bracket). enzyme job 42615310 (1fs), aqueous 42615311 (0.5fs); 5 reps each
(2 sweeps/rep); ~5.7 GPU-days, ~16h wall. Monitor bgo83bzg0. Tooling: run_midpoint_fep.py, generate_midpoint_fep_jobs.py.
TEST: combine each rep's 2 half-sweeps -> one barrier; compare to endpoint-seeded WIDE (upper bound). If ENZYME
dG! drops endpoint->midpoint but AQUEOUS control does not -> demonstrates relative endpoint over-stabilization
hiding catalysis. NEXT: analyze combined midpoint profiles vs WIDE; bracket the barrier.

## 2026-06-28 — Midpoint-FEP tooling: future runs launch the two directions in PARALLEL
The two outward sweeps (toward_product 0.5->0, toward_substrate 0.5->1) share the lambda=0.5 seed and are
independent, so they should run as SEPARATE parallel jobs (1 GPU each) -> ~half wall-clock. Updated:
run_midpoint_fep.py gained --direction {both|toward_product|toward_substrate} (default both = sequential);
generate_midpoint_fep_jobs.py now emits 10 jobs/system (5 reps x 2 directions) by default. The CURRENT
Stage B (jobs 42615310/42615311) was left running sequentially (both-in-one-job) to not waste in-progress
compute; future midpoint-FEP campaigns parallelize. (bsc72 over quota -> avoid wasting compute = let current finish.)

## 2026-06-29 — SESSION STATE / RESOLUTION SUMMARY (BsCM EVB catalysis investigation)
WHERE WE LANDED (the whole arc):
1. The long-standing enzyme dG0 "+66 anti-catalytic" was an ALPHA-BOOKKEEPING ANALYSIS BUG (profile stored
   product=eps2+alpha_run, gap=eps1-eps2-alpha_run; re-analysis double-counted alpha). FIXED in the library
   (raw storage + N2 analyser; PR #67). Corrected enzyme dG0 ~ -13 to -18 (EXERGONIC, thermodynamics RIGHT).
   Corrected calibration: physical alpha~104 / H12~52 (old "197" was the buggy-convention label); aqueous
   reproduces exp 24.4/-13.1 via recalibrate_evb.py (load_profile_raw -> combine -> analyze_evb_ground).
2. The BARRIER (dG!) is NOT catalytic: enzyme ~34 (endpoint-seeded WIDE 33-47; midpoint-seeded Stage B 34.5)
   vs water 24, exp enzyme 15.4. The model gets thermodynamics right but MISSES catalysis (barrier not lowered).
3. MIDPOINT bracket experiment (Stage A lambda=0.5 equil jobs 42606775/42606780; Stage B two-outward-sweeps
   42615310/42615311, DONE): barrier is SEEDING-INSENSITIVE (midpoint ~= endpoint) -> NOT a sampling/seeding
   artifact. (Caveat: TS sits at the seam between the two sweeps -> 2-3/5 reps "no clean TS"; clean reps ~34.)
4. TS-CHARGE test (user idea): computed QM Claisen TS CHELPG charges (ORCA HF/6-31G* local, /tmp/qmcharges;
   method validated vs production RESP 0.037 e). q_TS DEVIATES from the EVB linear mix 0.5(q_R+q_P) by up to
   0.51 e at C6 (forming bond), concentrated at reactive atoms (C2 +0.29, C6 -0.51, O3 -0.23). Figure
   ts_charge_vs_linearmix.png. BUT literature (Aqvist 2024) uses the SAME 2-state linear-mix and SUCCEEDS ->
   the TS-charge error CANCELS in the enzyme-water difference -> real effect but NOT the blocker.
VARIABLES RULED OUT (this session + prior): sampling (ours EXCEEDS Aqvist's 100ps x100reps), boundary (Q6
   droplet+LRF was ALSO non-catalytic vs solution), pose/charge-polarization/wall/strain (earlier forensics),
   TS-charge linear-mix (cancels, per lit). REMAINING UNTESTED VARIABLE = the DIABATIC CHARGES / FORCE FIELD:
   ours OpenFF-RESP and Q6's GAFF BOTH fail; Aqvist's OPLS-AA/M SUCCEEDS.
*** NEXT STEP (gating): get Aqvist's OPLS-AA/M chorismate/prephenate EVB charges and compare Dq=q_P-q_R to ours
   (RESP) + Q6 (GAFF), focused on the carboxylates (Arg-gripped) + reactive atoms (Dq couples to the active-site
   field = the electrostatic catalysis). Charges are in the JCTC SI (PAYWALLED -> USER to provide from
   https://pubs.acs.org/doi/suppl/10.1021/acs.jctc.3c01105). PARALLEL: OPLS-AA/M proxy via LigParGen. ***
LITERATURE (verified DOIs; PDF references/Wilkins_2024_CM-EVB.pdf saved via Europe PMC):
   - Wilkins, Lund, Isaksen, Aqvist, Brandsdal. JCTC 2024, 20, 451. doi:10.1021/acs.jctc.3c01105 (modern EVB CM;
     2-state, B3LYP/6-31G(d,p) charges, OPLS-AA/M, SCAAS 36A droplet + LRF 10A cutoff, 51x100ps, 100 replicas,
     Dalpha=-94.7/H12=86.8 [= our config defaults], PDB 3ZO8).
   - Strajbl, Shurki, Kato, Warshel. JACS 2003, 125, 10228. doi:10.1021/ja0356481 (foundational EVB CM; electrostatic TSS).
   - Burschowsky et al. PNAS 2014, 111, 17516. doi:10.1073/pnas.1408512111.
LIBRARY: PR #67 (feature/evb-raw-profile-storage -> main, OPEN, not merged): 6 raw-storage commits
   (c039713/9162622/8c7396d/cfe81a5 raw storage + load_profile_raw + reference + 06cb37d combine_evb_profiles +
   478d7dd equilibrate_reactive_evb) + the broader post-#65 EVBOpenMM work. Suite 517 passed. 103 uncommitted
   working-tree files (pre-existing staged-sampling system.py/reactive.py + this session's project scripts/figures).
SESSION TOOLS (project, tools/chorismate_mutase/, uncommitted): recalibrate_evb.py, run_midpoint_equil.py,
   run_midpoint_fep.py (--direction both|toward_product|toward_substrate), generate_midpoint_jobs.py (--ns/--time-h),
   generate_midpoint_fep_jobs.py (10 PARALLEL jobs default), bench_aqueous_throughput.py, generate_aqueous_fep_jobs.py.
   QM TS geom on MN5: chorismate_mutase/qm_reference/runs_stageB/ts_gas/optts.{out,gbw}.

## 2026-06-29 (cont.) — CHARGE COMPARISON: all our runs used the SAME charges (RESP); Q6 is NOT an independent charge test
Extracted per-state charges from the two charge models we have in hand and compared Δq=q_P-q_R:
 - OURS = OpenFF-RESP (evb_inputs_3R4R/resp_charges.npz, HF/6-31G* RESP).
 - Q6 .fep [change_charges] (q6_enzyme/chorismate.fep) AND Q6 CHO.lib residue library.
RESULT: Q6 charges are BYTE-IDENTICAL to our RESP (RMSD 0.0000 e, max|Δ|=0.0000, all 24 atoms, both states).
 Confirmed independently: gas_recal_gaff.py docstring states GAFFTemplateGenerator "honors the preset RESP
 partial charges" -> the GAFF2 recalibration ALSO used RESP charges (GAFF changed only LJ/bonded).
*** CORRECTION to prior records: the memory/protocol called "Q6 GAFF" an INDEPENDENT charge-model cross-check.
 It is NOT — when I built the Q6 inputs I assigned our RESP charges to the Q residue; only LJ/bonded came from
 GAFF. So EVERY chorismate EVB we have run (EVBOpenMM-OpenFF, EVBOpenMM-GAFF2, Q6-GAFF2) used the SAME RESP
 charge set. The charge model has NEVER been varied. This does not change Q6's role as an independent
 ENGINE/boundary cross-check (still valid: different code, GAFF LJ, droplet+LRF), but it does mean charges are
 even more clearly the SINGLE untested variable — we have exactly ONE charge model, not two. ***
OUR Δq baseline (figures/charge_reorg_dq_baseline.png; ready to overlay OPLS-AA/M when SI arrives):
 big movers |Δq|>0.3 e = C4 -0.88 (breaking C-O, loses charge), C6 +0.71 (forming C-C, gains), C3 +0.36,
 C8 +0.39; reactive-atom Δq large; the Arg-gripped carboxylates (C1/O1/O2 and C8/O4/O5) barely change
 (|Δq|<=0.04 except C8/O6) -> our model moves charge mostly on the reactive backbone, little on the gripped
 carboxylates. Σ|Δq| total reorg = 4.41 e. THE test: does OPLS-AA/M put MORE Δq on the carboxylates (which sit
 in the enzyme's preorganized cationic field) -> that would be the electrostatic catalysis our RESP misses.

## 2026-06-29 (cont.) — PATH B: our model REPRODUCES Åqvist's catalytic mechanism (weakens the charge hypothesis)
The Wilkins/Åqvist 2024 SI (ct3c01105_si_001.pdf) contains ONLY DFT TS geometries — NO per-atom charges; the
paper has no charge table either. Their per-state OPLS-AA/M charges are unpublished. BUT the paper states the
catalytic mechanism explicitly: "...results in a LARGE NEGATIVE CHARGE on the ether oxygen. In BsCM, Arg90
provides a positive charge to counterbalance the large negative charge on this ether oxygen."
TESTED that claim directly against our pose-12 EVB reaction trajectory (enzyme/runs_p12_traj/seed01/
enz_reaction_stride5.dcd, 107 frames reactant->product; charges from the bundle state_system.xml; O3 charge
interpolated by reaction progress ξ from C4-O3 elongation). RESULT — our model reproduces it, qualitatively
AND quantitatively:
 - catalytic Arg90 (chain C) is the closest Arg to ether-O3 (mean 3.38 Å guanidinium centroid);
 - O3 develops a large negative charge along the reaction: q(O3) −0.31 → −0.60 e (Δq −0.29);
 - Arg90→O3 H-bond MAINTAINED <3.5 Å in 100% of frames (~2.7 Å, holds as O3 charges up);
 - O3···Arg90 sidechain Coulomb energy grows from −24 (reactant) to −37 kcal/mol (product), ΔE = −15 kcal/mol
   → Arg90 increasingly STABILIZES the developing negative charge, exactly as Åqvist describes.
 figures/arg90_o3_mechanism.png.
INTERPRETATION: the substrate CHARGE SET is NOT the missing ingredient — our RESP charges put the negative
charge on O3 correctly, and our Arg90 is geometrically engaged and electrostatically stabilizing the TS/product
by a large amount. This WEAKENS the "charges are the untested variable" hypothesis (the planned OPLS-AA/M proxy
would likely give the same qualitative picture). The barrier is STILL too high (~34 vs exp 15.4) DESPITE this
stabilization being present → something is counteracting it (reactant also stabilized? H12 transfer 52 vs
Åqvist 86.8? reorganization cost? another active-site residue destabilizing?).
*** NEXT (decisive): the FULL active-site electrostatic decomposition — substrate↔environment interaction energy
for TS/product vs reactant, ENZYME vs WATER (mirrors the paper's Table 2 ΔU‡rs). One term (O3-Arg90) being right
doesn't prove the NET is catalytic; the enzyme−water difference of the TOTAL substrate-environment electrostatics
is the actual catalysis test. Caveat: single seed, 107 frames — confirm on more seeds/the WIDE runs. ***

## 2026-06-29 (cont.) — FULL DECOMPOSITION: the blocker is POSE/preorganization, NOT charges
Ran the substrate↔environment electrostatic decomposition (ΔU_rs reactant→product, per-residue) on two
enzyme trajectories. Local trajs are solvent-stripped except TSA (which kept water). Substrate is −2 e in BOTH
states so distant/monopole terms cancel in the reactant→product difference → direct Coulomb ΔU is local & valid.
RESULTS:
 - DOCKED pose 12 (enzyme/runs_p12_traj): substrate↔protein ΔU_rs = −3.1 kcal/mol (weak). Arg90 −14.4 nearly
   CANCELLED by Arg63 +6.7, Glu78 +4.1, Gln69 +3.8.
 - CRYSTALLOGRAPHIC TSA pose (enzyme/tsa_results, 3ZP4-derived, solvated): substrate↔protein ΔU_rs = −10.3
   kcal/mol (3× more catalytic). Arg90 −18.2 AND Arg63 −7.5 (Arg63 FLIPS sign: destabilizing in the docked pose,
   stabilizing in the crystal pose → the docked pose mis-orients the substrate vs the charged-residue
   constellation). Active-site water opposes (substrate↔water ΔU_rs = +20.9, 12Å) — the protein field must beat
   solvation, the Warshel picture.
 figures/preorg_pose_comparison.png, preorg_vs_barrier.png.
*** THE DECOMPOSITION EXPLAINS THE BARRIER SPREAD (corrected pipeline, locked α=104/H12=52): ***
 - TSA crystallographic pose: dG! = 19.5, dG0 = −18.3 kcal/mol  → CATALYTIC (below water 24.4, near exp 15.4).
 - Docked poses (weak −3 preorg): dG! ~31-47.
 i.e. better electrostatic preorganization → lower barrier; same charges, same calibration, ONLY the pose differs.
RESOLUTION OF THE BsCM BARRIER PUZZLE: the residual "enzyme barrier too high" was a POSE/structural-
preorganization problem, NOT the substrate charge set (which reproduces Åqvist's O3/Arg90 mechanism, path B
part 1), NOT sampling, NOT the engine. The crystallographic (3ZP4 TSA-derived) binding mode IS catalytic
(dG! ≈ 19.5 vs water 24, exp 15.4); the Vina-docked poses were sub-optimally preorganized (net −3, Arg63
mis-oriented) → spuriously high barriers. The OPLS-AA/M charge chase (task #52) is therefore NOT the lever —
the substrate charges are fine; the lever is the BINDING POSE.
CAVEATS (state honestly): ΔU_rs is interaction ENERGY at the diabatic endpoints, single seed (TSA s1, pose-12
seed01), not the free-energy barrier; the bulk-WATER reference (aqueous traj) was stripped so the full
enzyme−water subtraction isn't closed locally; the +4 kcal overshoot of TSA dG! vs exp 15.4 could be H12 (ours
52 vs Åqvist 86.8), residual pose, or sampling. NEXT: multi-seed TSA-pose EVB (converge the ~19.5) + confirm
across the WIDE-vs-TSA spread; the OPLS proxy (task #52) is DEMOTED.

## 2026-07-01 — TSA barrier is ALREADY CONVERGED across the 3 existing seeds (no new compute)
Before launching the proposed multi-seed TSA run, re-analyzed the THREE existing TSA-pose raw profiles
(enzyme/tsa_results/s{1,2,3}.evb_profile.csv) through the corrected pipeline (load_profile_raw alpha_run=197
-> analyze_evb_ground, locked alpha=104/H12=52). bsc72 is over quota, so the free re-analysis comes first.
RESULT (3 seeds):
  s1: dG! = 19.54  dG0 = -18.26
  s2: dG! = 19.10  dG0 = -18.76
  s3: dG! = 21.58  dG0 = -16.65
  mean dG! = 20.08 ± 1.33 ;  mean dG0 = -17.89 ± 1.10   (exp: dG! 15.4 enzyme / 24.5 water ; dG0 -13.2)
*** The seed-to-seed SD is only 1.3 kcal/mol -> the TSA-pose barrier is CONVERGED. A new 5-seed run would NOT
move it: the ~4.7 kcal overshoot vs exp 15.4 is SYSTEMATIC (H12 52 vs Åqvist 86.8, and/or residual pose),
not statistical scatter. No new compute launched -- the multi-seed convergence the plan called for already
lives in the data. figures/tsa_multiseed_convergence.png. ***
HEADLINE (converged): BsCM is catalytic in our EVB model FROM THE CRYSTALLOGRAPHIC (3ZP4 TSA-derived) POSE:
dG! = 20.1 ± 1.3 (below water 24.5, catalytic), dG0 = -17.9 ± 1.1. Docked poses (~31-47) were sub-optimally
preorganized. The residual +4.7 vs exp is NOT reducible by more seeds; it is a systematic knob (H12 / pose).

## 2026-07-01 (cont.) — H12-SENSITIVITY: the +4.7 residual was H12=52 sitting at the low edge; enzyme barrier brackets exp
Free/local sweep (no compute). Convention AUDITED first (reproduce-known-good rule): aqueous raw profiles
(runs_aq_3R4R/a-94.7_h86.8_s{1..10}, 10 reps) de-bake with alpha_run=-94.7 (their own baked alpha, per run_config.json)
-> reproduces documented baseline (median alpha=100/H12=56, dG! 26/dG0 -12.5); alpha_run=197 gives nonsense (dG0=-196),
confirming -94.7 is the aqueous convention. Enzyme TSA de-bakes with alpha_run=197 (its baked alpha). BOTH -> bare eps2;
same PHYSICAL alpha applied to each = correct transfer.
METHOD: for each H12 in [40..90], re-fit aqueous alpha (pooled 10 reps) to exp (24.5/-13.2), record aqueous residual,
then transfer (alpha(H12),H12) to enzyme TSA (pooled 3 seeds).
RESULTS:
 - Aqueous CONSTRAINS H12: residual minimises at H12~55-60 (alpha~98-100), residual<2 only in H12 in [55,60]. Our old
   locked H12=52 sat at the LOW EDGE (aqueous residual ~4). Åqvist's H12=86.8 badly OVER-couples OUR surface (aqueous
   residual ~14, aqueous barrier collapses to 11.5) -> H12 is FF/charge-SPECIFIC, NOT borrowable across force fields.
 - Across the aqueous-admissible band H12 55-60: enzyme dG! = 16.3 / 14.9 / 13.9 (±~1) -> BRACKETS exp 15.4 exactly.
   The earlier +4.7 "overshoot" (dG! 20.1 at H12=52) was simply H12=52 being at the low edge; at the aqueous-preferred
   H12~57 the enzyme barrier lands on experiment WITHOUT any enzyme-specific tuning (alpha/H12 fit to AQUEOUS only).
 *** REMAINING residual = enzyme dG0 ~ -22 to -23 (too exergonic vs solution exp -13.2 by ~9 kcal), and it does NOT
   improve with H12. The TSA (3ZP4 TS-analog-derived) pose OVER-STABILIZES the product state -> a POSE/product-state
   residual, consistent with (and pointing back to) the electrostatic-preorganization picture, NOT a calibration knob. ***
figures/h12_sensitivity.png (3 panels: enzyme dG! vs H12 + admissible band; aqueous residual+alpha vs H12; enzyme dG0 vs H12).
HEADLINE UPDATE: BsCM enzyme dG! is quantitatively catalytic and ON experiment (14-16 across the aqueous-admissible H12
55-60) with a purely aqueous-calibrated, transferred EVB. The barrier puzzle is fully closed. The one open item is the
over-exergonic enzyme dG0 (-22 vs -13), which is a product-pose effect, not H12.

## 2026-07-01 (LATE) — *** RETRACTION: matched LONG (2 ns/window) runs show the enzyme is NOT catalytic ***
User flagged that the genuinely LONG production (2 ns/window) runs live on MN5, not locally — my earlier
"resolved/catalytic" analysis used SHORT local runs (100 ps enzyme TSA + 10 ps aqueous), a sampling MISMATCH.
Pulled the matched pair from /gpfs/projects/bsc72/mfloor/chorismate_groundstate/ via marenostrum_transfer:
  - aqueous: runs_aqueous_fep/{forward,backward}_s{1..5}  (2 ns/window, 0.5 fs, bundle_periodic_3R4R, baked a=197) job 42443545 COMPLETED
  - enzyme:  runs_fep/{forward,backward}_s{1..5}           (2 ns/window, bundle_tsa_2fs, baked a=197), seeded from
             CONVERGED reactant/product endpoints (generate_fep_jobs.py) -- the PROPER seeding, NOT the TS-analog pose.
Copied locally to tools/chorismate_mutase/runs_long_fep/{aqueous,enzyme}/ (CSVs only).
FROM-SCRATCH FIT (no priors), de-bake alpha_run=197, free-fit (alpha,H12) to exp 24.5/-13.2 on the 2 ns aqueous:
  per-profile median alpha=106.5 H12=51 (IQR alpha 104-108 / H12 49-52); pooled-bidirectional alpha=106 H12=50.
  aqueous @locked: dG! = 24.5±2.1, dG0 = -12.4±2.8  -> reproduces exp PERFECTLY. Calibration ROBUST (matches every
  other route ~104-106/50-52). This part is solid.
TRANSFER to the 2 ns enzyme (no refit):
  ENZYME dG! = 37.8±4.8  (forward 41.0 / backward 34.6),  dG0 = -9.6 (fwd -5.7 / bwd -13.5).
  -> ANTI-CATALYTIC: barrier ABOVE water (24.5), not below. Catalytic lowering = +13 (exp is -9.1).
*** THE "TSA POSE IS CATALYTIC, dG!~20" CONCLUSION FROM EARLIER TODAY IS RETRACTED. *** Root cause: the short
tsa_results (100 ps) were seeded DIRECTLY from the artificial TS-analog crystal geometry (run_enzyme.sh, no
--seed-positions) and under-sampled, so the substrate stayed pinned near the ideal TS -> artificially LOW barrier.
The matched long runs, seeded from RELAXED endpoints + 2 ns sampling, let the substrate relax to its real basin
-> barrier 38, anti-catalytic. Consistent with the docked poses (31-47) and independent Q6 (anti-catalytic).
CAVEAT (do not overclaim the number): fwd/bwd hysteresis is LARGE (dG! 41 vs 35; dG0 -6 vs -14) -> even 2 ns is
not fully converged, so 38 is soft (~34-41). But the qualitative verdict is robust: even the low end (34) >> water
(24), so the model does NOT lower the barrier. Backward dG0 (-13.5) matches exp; forward (-5.7) lags -> thermodynamics
plausibly OK once converged, catalysis is NOT reproduced.
STANDING PROBLEM (unchanged from 2026-06-29, minus the false TSA hope): thermodynamics ~right, BARRIER not catalytic.
Cleared: charges (Q6=RESP, mechanism reproduced), calibration (robust 106/50). The model misses the barrier lowering.
figures/long_fep_matched_barrier.png.

## 2026-07-01 (LATE-2) — MIDPOINT (lambda=0.5-equilibrated) FEP confirms: enzyme anti-catalytic, SEEDING-INSENSITIVE
Pulled the lambda=0.5-equilibrated FEP from MN5 (chorismate_groundstate/{aqueous,enzyme}/runs_midfep, 2 ns/window,
baked alpha=104): Stage-A equilibrates at lambda=0.5, Stage-B runs two OUTWARD sweeps (toward_substrate + toward_product)
per seed. Combined the two half-sweeps per seed (combine_evb_profiles, de-bake alpha_run=104), analyzed at the LOCKED
2ns-aqueous fit (alpha=106/H12=50).
RESULTS (matched 2ns, same lock as the endpoint runs):
  AQUEOUS midpoint: dG! = 24.7 ± 0.6   dG0 = -16.4 ± 0.3   (n=5; TIGHT, = exp 24.5)
  ENZYME  midpoint: dG! = 35.8 ± 1.0   dG0 = -16.1 ± 1.8   (n=3/5 resolved a TS; tight)
SEEDING-INSENSITIVITY (all at alpha=106/H12=50, 2ns): water dG! 24.5(endpoint)/24.7(midpoint); enzyme dG!
37.8(endpoint, fwd41/bwd35)/35.8(midpoint). The enzyme barrier is ~36-38 REGARDLESS of seeding -> the anti-catalytic
barrier is NOT a seeding or hysteresis artifact; it is the model's genuine prediction. Midpoint seeding also converges
MUCH tighter (enzyme ±1.0 vs endpoint ±4.8) -- as the user predicted, it lands between the endpoint hysteresis values
and stays anti-catalytic. Convergence runs would only interpolate 35<->41 and remain anti-catalytic -> not worth compute.
VERDICT (solid, matched, seeding-insensitive): our EVB does NOT reproduce BsCM catalysis. Enzyme dG! ~36 vs water ~24.6
(exp enzyme 15.4). Catalytic lowering = +11..+13 (WRONG SIGN; exp -9.1). Thermodynamics ~ok (dG0 -14..-17 vs exp -13).
Cleared: charges (Q6=RESP, mechanism), calibration (106/50 robust), sampling/seeding (endpoint==midpoint). The model
misses the barrier lowering -- this is now a robust negative result, not a sampling question. figures/seeding_insensitive_barrier.png.

## 2026-07-01 (LATE-3) — TS RESP charges computed (local); Warshel charge-trick set up
Experiment (user): test whether the missing catalysis is the TS CHARGE DISTRIBUTION, via a "tricked" product charge
set q_P' = 2*q_TS - q_R so the 2-state EVB crossing-point average ½(q_R+q_P') = q_TS (true TS RESP charges).
Computed q_TS LOCALLY & FREE (no cluster), same recipe as reactant/product (Multiwfn two-stage RESP, HF/6-31G* SP on
the gas B3LYP-D3 TS geometry from qm_reference/runs_stageB/ts_gas/optts, geometry index 38): ORCA 6.1.1 (38 s) ->
orca_2mkl molden -> qmbio.parameterization.fit_resp_charges (7,18,1 two-stage). esp.chg net -2.000. Saved
evb_inputs_3R4R/ts_and_tricked_charges.npz (q_ts, q_reactant, q_product, q_product_tricked, dev_ts).
TS DEVIATION from the EVB linear-mix average dev = q_TS - ½(q_R+q_P):
  max|dev| = 0.503 e at C6 (forming C2-C6 bond); RMS 0.174 e (24 atoms).
  reactive/gripped atoms: C6* -0.503, C3 -0.279, C2* +0.254, O3(ether) -0.231, C10 -0.269, C9 +0.299.
  -> confirms the earlier CHELPG note (~0.5 e at C6). The linear mix genuinely MIS-REPRESENTS the TS charges; the
     ether O3 (Arg90-gripped) is 0.23 e MORE NEGATIVE at the true TS than the mix gives -> a preorganized Arg90(+)
     would stabilize that extra charge in the enzyme but not in water = candidate for the missing catalysis.
  q_P' = 2*q_TS - q_R differs from true q_P by up to ~1.0 e at these atoms (Delta q_P = 2*dev), net preserved -2.
figures/ts_charge_deviation.png. NEXT (needs cluster + user go): rebuild aqueous+enzyme bundles with product charges
= q_P' (preset-charge path), recalibrate alpha/H12 on the 2ns aqueous, transfer to 2ns enzyme, check if dG! drops
below water. NOTE: q_TS here is GAS-phase RESP (matches R/P convention); an enzyme/solution-polarized TS charge set
is a possible refinement if the gas trick is inconclusive.

## 2026-07-01 — Cluster space: archived long-FEP trajectories MN5 -> easyshare (chorismate HD home established)
bsc72 group near quota (gpfs_projects 106.95/107.67 TB = 99%; gpfs_scratch OVER 57.32/57.26, 5.5d grace) -- group-
wide, NOT our project (our MN5 footprint was ~40G). Archived the definitive long 2ns-FEP trajectories (the matched
anti-catalytic result) off MN5:
 SRC: /gpfs/projects/bsc72/mfloor/chorismate_groundstate (39G, incl runs_fep 10x2.8G coordinates.dcd + runs_gs)
 DEST: bsc_desktop:/media/martin/easyshare/chorismate_mutase/chorismate_groundstate  (easyshare = NEW chorismate HD home)
 rsync from bsc_desktop pulling marenostrum_transfer; 41.3GB/664 files, exit 0; verify (rsync -aHn --ignore-existing)
 empty = every source file present on dest. Then deleted 31 *.dcd (38.3GB) from MN5 -> 39G->181M, reclaimed ~38.8G.
 KEPT on MN5: seed npy (final_positions/box), evb_profile.csv (40), bundles, run scripts -> can relaunch. Trajectories
 recoverable from easyshare if geometric analysis needed. Data kept: full archive at easyshare/chorismate_mutase.

## 2026-07-01 (LATE-4) — Tricked-charge bundles BUILT + verified (ready to launch midpoint track)
User approved the experiment on the lambda=0.5 midpoint track, same sim time. Built tricked inputs
evb_inputs_3R4R_tricked/ (resp_charges.npz state1=q_R unchanged, state2=q_P'=2*q_TS-q_R; max|Δ vs true product|
=1.006 e at C6). Rebuilt both bundles LOCALLY (openmm env, openff 0.16.10), matching baseline box protocol:
 - aqueous: bundle_periodic_3R4R_tricked (box 2.4nm, cutoff 1.0, padding 1.2)
 - enzyme:  enzyme/bundle_tsa_2fs_tricked (box 7.5nm, cutoff 1.0, padding 1.2, constraints=hbonds, no HMR; FF-consistent 5742 atoms/24 reactive)
VERIFIED product substrate charges: tricked product == q_P' (max|Δ|=0.0000), tricked reactant == q_R (0.0000),
baseline product == q_P (0.0000); tricked-vs-baseline product moves 1.006 e at C6; net -2.000 both. So the ONLY
difference vs the baseline midpoint runs is the 24 product-substrate charges. Bundles ready; jobs to replicate
run_midpoint_{aqueous,enzyme}.sh (Stage A lambda=0.5 25ns equil, 5 seeds) + run_midfep_{aqueous,enzyme}.sh
(Stage B 2ns/window bidirectional) pointed at the tricked bundles. Awaiting launch go (bsc72 over quota).

## 2026-07-01 (LATE-5) — Tricked-charge midpoint track LAUNCHED (Wave 1 = Stage A)
Local CPU smoke: aqueous tricked bundle finite/stable (E=-18290 kJ/mol after min+50 steps); enzyme validated on GPU
directly (we don't run production locally). Staged tricked bundles+scripts to MN5 chorismate_groundstate/{aqueous,enzyme}.
Submitted Wave 1 (Stage A, lambda=0.5 25ns equil, 5 seeds) on acc via marenostrum_acc:
  aqueous job 42775224 (cm_midT_aq, array 1-5) ; enzyme job 42775226 (cm_midT_enz, array 1-5)
Scripts run_midpoint_{aqueous,enzyme}_trick.sh: identical to baseline midpoint EXCEPT bundle=*_tricked, run-dir=
runs_midpoint_trick. Wave 2 (Stage B, run_midfep_*_trick.sh, 2ns/window bidirectional) seeds from runs_midpoint_trick/
mid_sN/final_pos_nm.npy -> submit after Stage A completes. Then: refit alpha/H12 on tricked aqueous, transfer to tricked
enzyme, compare dG! to baseline midpoint 35.8 and exp 15.4.

## 2026-07-04 — Warshel charge-trick LRA: the TS charge model flips the catalysis sign

**Setup.** Midpoint (λ=0.5) charge-trick Stage B completed (aq ~12h/enz ~16.5h, 40k
samples/window). The standard R→P EVB analyzer is INAPPLICABLE to the trick (product
q_P'=2q_TS−q_R is fictitious → dG0 undefined, basin-finder fails). Switched to LRA on
the λ=0.5 (TS) and λ=1 (reactant) ensembles. Identity: q_TS=½(q_R+q_P') ⇒
E(q_TS)−E(q_R)=½·dE_full (library compute_per_residue_delta_e), so
dG_elec(R→TS)=¼[⟨dE⟩_λ1+⟨dE⟩_λ0.5]. Δq net-neutral (short-ranged; 1.0 nm cutoff valid).
New: run_lra_sampling.py, analyze_lra_trick.py, compare_lra_trick_vs_baseline.py.

**Result (dG_elec(R→TS), enz−water, 5 seeds each):**
- TRICK (true q_TS):     water −5.0,  enzyme −44.7  → **−39.7** bare / −22.9 scaled = **CATALYTIC**
- BASELINE (½(q_R+q_P)): water +0.5,  enzyme +45.9  → **+45.5** bare / +29.3 scaled = **ANTI-CAT**

Enzyme flips +46 → −45. Baseline anti-cat MATCHES the mapping-FEP barrier (35.8 > 24.5) →
the persistent anti-catalysis is an ARTIFACT of the 2-state EVB linear charge interpolation
being wrong at the Claisen TS. Dominated by ARG325 (−23), ARG242/351/180.
Audit: corr(qTS−qR, qmid−qR)=+0.36; opposite sign at 6 atoms (worst C8, 0.50e).

**Caveats.** Qualitative sign flip only. Magnitudes are unscreened bare-LRA (~4× vs exp
catalytic −9.1); sensitive amplifier dominated by a few atoms near arginines; q_TS gas-phase RESP.
Figures: figures/lra_trick_ts_electrostatics.png, figures/lra_trick_vs_baseline_signflip.png.
Jobs 42918099/100 (trick), 42920200/201 (baseline).

## 2026-07-04 — Coupled 3-state RESP: can a joint fit fix the 2-state EVB charges?

**Idea (MF).** Fit q_R and q_P jointly so each reproduces its own QM ESP AND the EVB
mix ½(q_R+q_P) reproduces the TS QM ESP — fixing the interpolation error without a
fictitious product (unlike the charge trick, which sacrifices the product endpoint).

**Pipeline (new code).** prep_multistate_esp.py (MK surface grid + orca_vpot ESP for
R/P/TS → multistate_esp.npz) + fit_coupled_resp.py (restrained-LSQ coupled solver +
w_TS Pareto scan). TS lacked a clean density → fresh HF/6-31G(d) SP on the TS geom
(matches R/P level). Validated: my RESP reproduces reference q_R/q_P/q_TS at RRMS~0.006,
RMSD~0.06e.

**Result.** Baseline EVB mix ½(q_R+q_P) fits the TS ESP at RRMS 0.051 (~9× the 0.006
floor) — the interpolation error, quantified. w_TS Pareto: at the w≈0.3 knee the TS-ESP
error drops 3× (0.051→0.018) while the product ESP degrades only 0.0044→0.0076 (still
excellent). Cheap because the TS is satisfied by moving BURIED atoms (C8: +0.03→<−1e)
that the surface ESP leaves underdetermined — and C8 is the same atom that drove the LRA
sign flip. So the coupled fit is the right fix: physical product endpoint kept + TS
corrected. Figure figures/coupled_resp_pareto.png.

**Caveat.** Single-stage RESP, no H-equivalencing (fine for mapping tension; production
charges need two-stage + equivalencing). Next: firm up charges (two-stage), rebuild one
aqueous+enzyme bundle at w≈0.3, re-run LRA to confirm catalytic WITH a valid endpoint.

### 2026-08-02 — FF AUDIT: SCAAS "fullopls" bundles are OPLS-CHARGES-on-GAFF-LJ, NOT full OPLS-AA/M
User flagged "you mixed FF in the last OPLSAA version." CONFIRMED by direct audit of the actual bundles on
MN5 (chorismate_scaas_bench/enzyme/opls_fullff/):
  - bundle_enzyme_droplet_30A_fullopls (the superseded 16.6 run), its _clean (the current -3.7 val50 run),
    AND bundle_enzyme_droplet_30A_fullRESP_clean: ligand carboxyl-C sigma=0.340nm/eps=0.086kcal = GAFF `c`,
    NOT OPLS ffld (0.375/0.105). => ligand LJ is GAFF, only the CHARGES are OPLS/RESP.
  - Protein: AMBER ff14SB (polar-H LJ 0.1069nm/0.0657kJ exact; EVBPreparation.force_field default 'amber14'
    never overridden). Water TIP3P. Single stock NonbondedForce => Lorentz-Berthelot cross-terms.
  - Root: SCAAS droplet bundles built with `--set-charges-from-ffld` (charges only); the full patch_opls_bundle
    sigma/eps+bonded route was only applied to the PERIODIC/PME bundles (re-audit those separately).
VERDICT: "full OPLS-AA/M rescues BsCM" is a MISLABEL — it's an OPLS-CHARGES rescue on a GAFF skeleton (the
"charges-on-GAFF hybrid" the project meant to avoid). The RESP-vs-OPLS control (OPLS -3.7 vs RESP +8.0) is
STILL VALID (identical GAFF LJ + AMBER protein, only charges swapped => charge set is the causal variable).
But NO SCAAS result is an OPLS force-field validation, and OPLS-charges-on-GAFF-LJ is a physically
inconsistent pairing (untested barrier effect). No LJ combining-rule bug (GAFF+AMBER both LB, consistent).
ACTION: consistent full-OPLS-AA/M rebuild DEFERRED pending the user's full OPLS-AA/M library implementation;
re-run the chorismate SCAAS campaign on that before any FF claim. See memory project_opls_integration.

## 2026-08-03 — MPS GPU-packing benchmark (full-OPLS BsCM enzyme droplet)

System: enzyme SCAAS droplet, 11859 atoms, radius 30 Å, cpp SCAAS backend, 2 fs / hmass=3,
one H100 (acc) + realistic 20-core slot, OMP_NUM_THREADS=20/N. Job 44114827 (acc_debug).
Single-seed reference: 267 ns/day (job 44112951). Measured aggregate throughput vs sims/GPU:

| N/GPU | aggregate ns/day | per-proc | per-proc eff | GPU-h/seed (50.4 ns) |
|-------|------------------|----------|--------------|----------------------|
| 1     | 263              | 263      | 100%         | 4.60                 |
| 2     | 450              | 225      | 85%          | 2.69                 |
| 3     | 561              | 187      | 71%          | 2.16                 |
| 4     | 630              | 157      | 60%          | 1.92                 |
| 6     | 716              | 119      | 45%          | 1.69                 |

A single 12k-atom droplet under-fills the H100; packing scales aggregate throughput 2.7× by N=6.
Per-sim efficiency crosses the 50% floor between N=4 (60%) and N=6 (45%). Per the 50%-efficiency
rule, **N=4/GPU is the largest allowed packing** (60% per-proc), cutting GPU-hours 2.4× (4.60→1.92
GPU-h/seed) vs unpacked while a seed still finishes in ~7.7 h. N=6 squeezes another ~12% GPU-h but
violates the 50% floor and stretches wall to ~10 h/seed. MPS sharing is fair (per-proc uniform to
<1%). Recommendation: pack 4–5 seeds/GPU for the enzyme transfer + RESP control. Whole 30-seed
campaign: ~138 GPU-h unpacked → ~58 GPU-h at N=4. Figure: figures/mps_packing_benchmark.png;
data: mps_packing_benchmark.csv. NOTE: system/H100-specific — project data, not library.

## 2026-08-08 — Protocol rewritten for the SCAAS-droplet / GS-seeded method (PBC-PME era superseded)

`docs/bscm_evb_protocol.md` was rewritten from the ground up for the current method: genuine full-OPLS-AA/M
force field, ground-state PBC sampling carved into 30 Å SCAAS droplets (`carve_gs_to_droplet.py`, FF/charge
guarded, SUB-anchored `image_molecules`, `verify_droplet_solvation.py` gate), aqueous-calibrated (α,H₁₂)
transferred no-refit. The **PBC-PME / `bundle_tsa_2fs` / WIDE-FEP era** (α=104/106, dG‡≈38, the +66→−13
α-bookkeeping saga) is now superseded and lives only here + git history.

**Why the rewrite:** a comparability audit (user-requested) found the enzyme and water arms were NOT
treated identically, invalidating every catalysis number until fixed:
- enzyme ran **2 fs + HMR**, water ran **1 fs no-HMR** — I had "matched the aqueous protocol" off a stale
  local script showing 2 fs; the real water ref was 1 fs. → EVB must ALWAYS be 1 fs (Morse coordinate too
  stiff; HMR only lightens X-H, not the heavy-atom reactive bond). Added a **library warning** in
  `system.py::set_state_lambdas` (warns once if dt>1 fs; tests in `test_ground_state_md_system.py`).
- nonbonded cutoff differed (water 6.2 nm vs enzyme 2 nm). → both re-run at **3 nm = sphere radius**
  (a 6 nm/no-cutoff sum on a net −2 solute oscillates ±100 with cutoff). Water recalibrated at 3 nm/1 fs:
  **α=119/H₁₂=74, ΔG‡=24.8** (was 100/69 at the old cutoff — calibration is protocol-specific).
- solute-COM restraint: kept on water (holds solute in sphere), dropped on enzyme (pocket holds it) — a
  deliberate, noted asymmetry (its translational-entropy effect gets its own future experiment).

**Results under the comparable protocol:** OPLS-protein enzyme ΔG‡ = **41 ± 20 (anti**, water 24.8; badly
under-converged, per-droplet scatter 17→68). Fixing the protocol barely moved it (47→41) → protocol was not
the cause. The one "catalytic" result (Amber protein + OPLS ligand, ΔG‡ 16.9) was **REJECTED on
comparability**: its water ref used a 2 nm solute cutoff while its enzyme raised the solute channel to 6 nm
— asymmetric long-range stabilization of the −2 dianion that lowers the enzyme barrier by the cutoff
mismatch itself (very likely a cutoff artifact; also 2 fs+HMR, 0.2+0.4 windows). Clean Amber-vs-OPLS test at
the identical protocol running (job 44415724).

**Also found:** the OPLS enzyme bundle was built from the **extended pose (C2–C6 5.04 Å)**, not the
`tsa_complex` near-attack pose (2.36 Å); but a 20 ns reactant GS from the NAC pose (job 44331995) relaxes
C2–C6 → 5.7 Å in 2 ns (0% near-attack) → **the modelled pocket does not preorganize the NAC** (both poses
converge to the unreactive conformer). SLURM gotcha logged: nested-heredoc-through-ssh mangled `$COMMON`
→ a run silently used argparse defaults (0.2+0.4, α112/42) — write SLURM locally + rsync, and always
confirm the *logged* protocol after launch.
