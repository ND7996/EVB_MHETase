# BsCM chorismate→prephenate — EVB catalysis protocol (SCAAS droplet, GS-seeded)

**System / objective.** Predict *Bacillus subtilis* chorismate mutase (BsCM) catalysis with EVBOpenMM:
the intramolecular, **charge-conserving** Claisen rearrangement of the chorismate dianion. Calibrate
(α, H₁₂) in an aqueous SCAAS droplet to the experimental aqueous barrier, transfer **with no refit** to
the enzyme droplet, and report **catalysis = ΔG‡(water) − ΔG‡(enzyme)**. Targets: aqueous ΔG‡ ≈ 24.5,
enzyme ΔG‡ ≈ 15.4, ΔG° ≈ −13.2 kcal/mol → catalysis ≈ +9.1.

**This is a *difference* deliverable → the water and enzyme arms MUST be treated identically** (guide
rule #10). §1.5 is the enforced matched-arms contract; violating it invalidates the number. This protocol
supersedes the PBC-PME/2 fs era (that history lives in `EXPERIMENTS_LOG.md`).

---

## 0. Status (as of 2026-08-08)

Each element is **[VALIDATED]** (evidence cited), **[TESTING]** (pending result), or **[PROPOSED]**
(acceptance criterion). *not observed ≠ ruled out.*

### Scorecard

| quantity | ours | target | source | status |
|---|---|---|---|---|
| aqueous ΔG‡ (OPLS, 3 nm/1 fs) | 24.8 ± 1.5 | 24.5 | exp | ✓ |
| aqueous ΔG° | −13.3 ± 1.8 | −13.2 | exp | ✓ |
| enzyme ΔG‡ (OPLS protein, comparable) | 41 ± 20 | 15.4 | exp | ✗ anti + under-converged |
| catalysis (water−enzyme, OPLS protein) | −16 | +9.1 | exp | ✗ anti |

### Dashboard

| Element | Status | Evidence (V) / pending (T) / acceptance (P) |
|---|---|---|
| Genuine full-OPLS-AA/M force field | **VALIDATED** | SUB carboxyl-C σ=0.375/ε=0.439 (OPLS ffld, not GAFF 0.340); FF/charge guard 0/0/0 vs the sampled bundle. `carve_gs_to_droplet.py::guard_reconstruction_matches_bundle` |
| SCAAS carve pipeline (PBC frame → droplet) | **VALIDATED** | build from bundle CIFs (not from_prepared_bundle) + **SUB-anchored `image_molecules`** + serialize; solvation gate 96–99% deep-bulk. `carve_gs_to_droplet.py`, `verify_droplet_solvation.py` |
| Aqueous OPLS calibration (3 nm/1 fs) **α=119 / H₁₂=74** | **VALIDATED** | job 44345033 (10 seeds, +COM); `aq3nm_agg.py` → ΔG‡ 24.8/ΔG° −13.3 (exp). `figures/opls_aqueous_reaction_curves_3nm.png` |
| 1 fs enforcement in library | **VALIDATED** | `set_state_lambdas` warns once if dt>1 fs; tests `test_two_fs_timestep_warns`/`_one_fs…` PASS (uncommitted) |
| Matched-arms comparability contract (§1.5) | **VALIDATED (requirement)** | audited enzyme vs water: only environment + COM may differ; all else identical |
| Enzyme ΔG‡ (OPLS protein, comparable) | **VALIDATED (anti) / under-converged** | job 44367418 (3 nm/1 fs/no-HMR/no-COM/0.8+1.6) @ α=119/H₁₂=74: **41.4 ± 19.5** (fwd 42.4±17) → anti; per-droplet scatter 17→68 |
| Pocket does NOT preorganize the NAC | **VALIDATED** | 20 ns reactant GS from the 2.36 Å near-attack pose (job 44331995) relaxes C2–C6 → 5.7 Å in 2 ns, 0% near-attack. Both poses converge to the unreactive conformer |
| Amber-protein "catalytic" run (16.9) is NOT comparable | **VALIDATED (rejected)** | its water ref used 2 nm solute cutoff, its enzyme raised the solute channel to 6 nm → asymmetric −2-dianion stabilization = likely artifact; also 2 fs+HMR, 0.2+0.4. jobs 43378478/43383357 |
| Protein-FF isolation: Amber vs OPLS at identical protocol | **TESTING** | job 44415724 (Amber protein + OPLS ligand, 3 nm/1 fs/no-HMR/no-COM/0.8+1.6, no channel raise, shared water 24.8). Pending: catalytic or anti? |
| Converged enzyme barrier (enough replicas) | **PROPOSED** | accept when per-seed SEM of ΔG‡ < ~3 kcal (needs ≫6 GS-carved droplets; current ±20 over 6) |

**Verdict gate.** Do not attribute catalysis-vs-anti to the **protein force field** until the Amber-protein
comparable run (44415724) is analysed at α=119/H₁₂=74 against the shared water 24.8. Do not report a
converged enzyme ΔG‡ until per-seed scatter is controlled (currently ±20 over 6 droplets).

---

## 1. Method principles

1. **2-state EVB, mapping-FEP.** α (gas shift → ΔG°), H₁₂ (coupling → barrier); EVB ground =
   ½[(ε₁+ε₂+α) − √((ε₁−ε₂−α)²+4H₁₂²)]. **α and H₁₂ are analysis-time (post-hoc); the sampling is
   α/H₁₂-independent** — so any α/H₁₂ may be passed at run time and the profile re-analysed at the
   calibrated values.
2. **SCAAS spherical droplet** (radius R = 30 Å) with a fixed/neutralized periphery; `enable_scaas`
   supplies the boundary. The reacting dianion sits at the sphere centre.
3. **No-refit transfer:** calibrate (α, H₁₂) in the aqueous droplet, apply unchanged to the enzyme.
   Because the aqueous arm has **no protein**, the *same* aqueous calibration is the correct reference
   for **any** enzyme force-field variant (OPLS-protein, Amber-protein) — only the enzyme arm changes.
4. **Seed the enzyme FEP from ground-state PBC MD** carved into droplets (§Stage 2–3); the aqueous
   arm uses its own self-contained heat-up. Seeding is the one method-legitimate asymmetry besides COM.

### 1.5 Matched-arms comparability contract (ENFORCE before every enzyme/water comparison)

The catalysis number is a **difference**, so these MUST be byte-identical between the water and enzyme
runs. Verify each from the run **logs**, not from the launch script (guide rule #11):

| knob | required value | how it broke before |
|---|---|---|
| force field + ligand charges + LJ | genuine OPLS-AA/M, SUB σ=0.375 | Amber-vs-OPLS mixed protein FFs; "fullopls" was once GAFF-LJ |
| reactive Morse (C4–O3, C2–C6) | r0 0.1437/0.1565, De 212.9/293.7, α 24.07/18.57 | chain A (water) vs L (enzyme) label only — values identical |
| **timestep** | **1 fs — NEVER 2 fs** (library warns) | enzyme ran 2 fs, water 1 fs |
| **HMR** | **OFF (hmass 0) — ever** | enzyme ran hmass 3.0 |
| **nonbonded cutoff** | **3 nm (= sphere radius), uniform, both arms; NO `--solute-channel-cutoff-nm`** | water 6.2 nm vs enzyme 2 nm; Amber enzyme raised channel to 6 nm (−2 dianion artifact) |
| λ schedule | 21 windows, step ∓0.05 | matched |
| per-window sampling | 0.8 ns eq + 1.6 ns prod | enzyme once ran defaults 0.2+0.4 (mangled `$COMMON`) |
| water model | TIP3P | matched |
| droplet radius | 30 Å | matched |
| α / H₁₂ (analysis) | the aqueous-fitted pair (currently 119/74) | RESP-fit 100/69 was wrongly applied to OPLS |
| **deliberate asymmetries (allowed)** | water: `--solute-com-k 5.0` (holds solute in sphere). enzyme: **no COM** (pocket holds it). Seeding: enzyme from GS-carved droplets, water self-heat. | COM entropy effect is small and gets its own experiment; note it, don't hide it |

---

## 2. Stage — aqueous OPLS calibration [VALIDATED]
Build the aqueous OPLS droplet (`bundle_droplet_30A_fullopls`, genuine ffld LJ + OPLS charges). Run
`run_droplet_fep.py` — 10 seeds, forward λ:1→0, **`--solute-cutoff-nm 3.0 --window-eq-ns 0.8
--window-prod-ns 1.6 --timestep-fs 1.0 --hmass 0.0 --solute-com-k 5.0`**. Aggregate (`aq3nm_agg.py`):
Åqvist single-(α,H₁₂) fit on the 10-replica averaged profile to exp 24.5/−13.2 → **α=119, H₁₂=74**.
*Re-run whenever the cutoff/timestep/FF changes — the calibration is protocol-specific.*

## 3. Stage — ground-state PBC sampling + carve → droplets [VALIDATED]
GS: `run_gs_endpoint_pbc.py` (periodic OPLS enzyme bundle, `restrict_integration_to_endpoint(regular_ff=True)`,
**1 fs** production with checkpoint-restart net, graded restrained equilibration). 3 reactant + 3 product
seeds × 200 ns. Carve decorrelated frames with `carve_gs_to_droplet.py` (§VALIDATED pipeline above);
**each droplet must pass `verify_droplet_solvation.py` (≥95% deep-bulk)** before use. Do **[VALIDATED]**
FF/charge guard on the carve. *Caveat: on the reactant diabat the forming C2–C6 relaxes to ~5 Å; the
modelled pocket does not hold the near-attack conformation (see dashboard).*

## 4. Stage — enzyme droplet mapping-FEP [VALIDATED (anti)/under-converged]
`run_enzyme_droplet_fep.py` per droplet: forward (reactant droplets, λ:1→0) + reverse (product droplets,
λ:0→1). **Settings from §1.5, verbatim.** Edit each droplet's `scaas_metadata.json`
`nonbonded_cutoff_nm`→3.0 (the runner reads the cutoff from metadata; it has no CLI override). Analyse at
the aqueous α/H₁₂. Current: ΔG‡ 41 ± 20 (anti), badly under-converged.

## 5. Stage — protein-FF isolation & converged verdict [TESTING/PROPOSED]
Run each enzyme FF variant at the identical §1.5 protocol against the **shared** aqueous 24.8; the only
difference is the protein FF (+ the noted seeding). Accept a protein-FF claim only when both variants are
comparable. Accept a converged ΔG‡ only when the per-seed SEM < ~3 kcal (⇒ many more carved droplets).

## Validation checklist
- [VALIDATED] genuine OPLS FF (guard 0/0/0); aqueous reproduces exp (α=119/H₁₂=74, ΔG‡ 24.8).
- [VALIDATED] every droplet passes the ≥95% deep-bulk solvation gate.
- [VALIDATED] §1.5 matched-arms contract audited (only environment + COM differ).
- [VALIDATED] library refuses/ warns EVB > 1 fs.
- [TESTING] Amber-vs-OPLS protein FF at identical protocol (44415724).
- [PROPOSED] converged enzyme ΔG‡ (per-seed SEM < 3 kcal).

## Known approximations / limitations
- 2-state EVB, fixed diabatic charges — no electronic polarization; a charge-conserving pericyclic
  reaction gives the environment little electrostatic handle.
- SCAAS finite droplet + neutralized periphery is not PBC-PME; the 3 nm cutoff truncates the −2 dianion
  at the sphere boundary (deliberate — a 6 nm/no-cutoff sum on a net −2 solute oscillates ±100 with cutoff).
- The modelled reactant complex does not preorganize the near-attack conformation (relaxes to ~5 Å);
  BsCM catalysis is *attributed* to NAC preorganization, so this is a standing model gap, **not observed
  to be corrected by any pose/FF tried** (not the same as ruled in/out).
- Enzyme ΔG‡ is under-converged (±20 over 6 GS-carved droplets); the barrier is soft, the anti *sign*
  is (so far) robust.

## Provenance
- **Library:** `evbopenmm`, MN5 editable install `/gpfs/projects/bsc72/mfloor/EVBOpenMM_oplsaam_enz/src`
  (use the SAME lib for water and enzyme). 1 fs warning in `system.py::set_state_lambdas` (local, uncommitted).
- **Runners:** `run_droplet_fep.py` (water; `--solute-cutoff-nm` overrides cutoff), `run_enzyme_droplet_fep.py`
  (enzyme; cutoff comes from `scaas_metadata.json`, no CLI override — edit the metadata),
  `run_gs_endpoint_pbc.py` (GS), `carve_gs_to_droplet.py` (carve, FF-guarded).
- **Bundles (MN5):** aqueous `opls_fullff_v2/bundle_droplet_30A_fullopls`; periodic enzyme
  `opls_pbc_gs/bundle_periodic_opls_enz` (extended pose) & `…_nac` (2.36 Å NAC pose); Amber-protein
  enzyme droplet `enzyme/opls_fullff/bundle_enzyme_droplet_30A_fullopls`.
- **Run dirs (MN5):** water `opls_fullff_v2/runs_aq_3nm`; enzyme `enz_fep_gsseed/probe3nm_out`;
  Amber test `enz_fep_gsseed/amber3nm_out`.
- **Env:** `/gpfs/projects/bsc72/conda_envs/openmm_cuda/bin/python`; `EVBOPENMM_SCAAS_EXPERIMENTAL_DEVICE_UPDATE=1`.

### Analysis: use the library barrier extractor (never hand-roll)
Extract ΔG‡/ΔG° from `analyze_evb_ground(raw, offsets=(0,α), coupling=((0,H),(H,0)), reference="raw")`
via its returned **`dg_dagger_kcal_mol` / `dg0_kcal_mol`**, and gate on **`has_barrier` / `profile_shape`**
(commit `d4df1de`: rate-limiting TS + flat/multi-max flags). Do NOT hand-roll `max(g) − min(reactant
quartile)` — the global max grabs spurious edge peaks on noisy profiles and inflates the barrier. (Checked
2026-08-09: hand-rolled agreed here only because every profile was a clean `double_well`; it would have
lied on a multi-max one.) The α/H₁₂ fit uses the same extractor on the 10-replica averaged profile.

### Reproducibility gotchas (cost real time — do exactly this)
- **NEVER build SLURM via nested heredoc through ssh** — the quoting mangles `$COMMON`/`$DIR` and the run
  silently uses argparse **defaults** (0.2+0.4, α112/42). Write the script **locally**, `rsync` it, then `sbatch`.
- **Always confirm the *logged* protocol after launch** (`grep 'ns/window\|HMR\|cutoff\|alpha=' …out`) — the
  launch script is not proof; the log is.
- **Carve imaging must anchor `image_molecules` on SUB**, not a protein chain — SUB is at a subunit
  interface, so a chain anchor leaves it off-centre and the sphere comes out under-solvated (35% bulk).
- **Enzyme cutoff is set via `scaas_metadata.json`**, not a CLI flag; do **not** use
  `--solute-channel-cutoff-nm` (it re-introduces the reacting-dianion cutoff asymmetry).
- **Verify what you were handed:** a "fullopls" bundle may be OPLS-charges-on-GAFF-LJ — check SUB σ (0.375
  OPLS vs 0.340 GAFF) before trusting it as a force-field result.
- System-dependent throughput (~50 ns/replica ≈ 5 h at 1 fs on H100) lives in `EXPERIMENTS_LOG.md`.
