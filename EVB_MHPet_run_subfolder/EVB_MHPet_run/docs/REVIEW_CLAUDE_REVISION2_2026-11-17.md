# Review of the second updated Claude archive

This review concerns `MHETase_two_step_EVB_Claude_handoff_updated (1).zip`. The existing reviewed runners and MHETase-only proposal were retained; older README/driver/target copies from the archive did not overwrite them. New analysis tools and small supplied reports were integrated with the corrections below. No new physical MD production, GPU equilibration or calibration was executed in this review.

## Useful additions

- MBAR/BAR analysis of saved two-state mapping energies, adjacent overlap, gap statistical inefficiency, effective sample estimates and forward/reverse exponential averaging.
- Shared-intermediate energy comparisons and classical dispersion-correction comparisons.
- Additional supplied intermediate topology/local-relaxation/DFT-fragment comparisons and leg-2 short stress reports.
- Paper-pattern verification and SI vector-figure extraction scripts, source-transcription checks, deletion-analysis candidates and an author-data request draft. The draft has not been sent.
- Conditional two-leg level arithmetic, now reporting replica SD and SEM separately.

## Corrections made before integration

**Shared-I offset:** the supplied assembler added an endpoint energy offset to the leg-2 reaction free energy and barrier height. A uniform shift of every leg-2 energy cancels from its within-leg barrier/reaction difference. It must not be added again when levelling the local profile on I. The supplied endpoint comparisons also show a geometry-dependent difference (−0.641 versus −0.364 kcal/mol); that is a Hamiltonian mismatch, not proof of one common energy zero. A sampled free-energy transformation or matched Hamiltonians are needed for a physical combined profile. The revised assembler rejects nonzero post-hoc offset/dispersion corrections and labels its output conditional bookkeeping, not a validated joint PMF. Its explicit consistency acknowledgement does not itself resolve the mismatch.

**Uncertainty:** the original assembler silently omitted unknown SDs when adding uncertainties and could print NaN or accept infinity. The revised version rejects non-finite fitted energies, preserves unknown uncertainty as JSON null, reports SD and SEM separately and checks fit/model/leg identity. Replica fit variation excludes target, force-field and shared-I systematic error. Independence of legs is an explicit propagation assumption. No apparent-barrier uncertainty is invented from a maximum of mean levels.

**Sampling diagnostics:** the revised tool rejects too-short/non-finite/invalid schedules, duplicate replica paths/seeds and mixed leg/model/temperature data. It uses stable log-sum-exp work estimates, checks both directions of neighbouring MBAR overlap and flags BAR failures. Strict JSON converts unavailable estimates to null. It does not establish convergence or rule out slow coordinates orthogonal to the gap. Only locally generated trusted pickle records should be loaded. PyMBAR 4 is now included in the environment.

**Local minimizer:** the supplied R/P choices reused intermediate C6 atom selection despite an unused alternative-name dictionary. This diagnostic is now restricted to I until R/P identity mapping is validated; existing outputs are preserved. Local minimization is not equilibration or a QM check.

**Source verification:** hard-coded second transcriptions are not an independent re-read by the code. The literature checker is labelled accordingly. Future PDF verification/extraction outputs now record source SHA256 hashes. Pattern hits alone do not validate a complete composite claim: a regex for “10 ps” does not confirm a first-4-ps discard. SI vector curves are figure-derived, not the authors' raw WHAM values; the extraction does not evaluate cubic Bezier interior extrema. Overlapping time-block variability is sensitivity, not independent-replica SEM.

## Claims that remain supplied, not independently confirmed

The new ZIP still contains no article or SI PDF. Its “25/25” text-match report includes contexts but no source-file hashes. It cannot replace independent inspection of the source documents. New +11.58/−22.04 kcal/mol figure-derived reaction targets are retained as an alternative supplied record in `docs/claude_revision2/pinto2021_targets_supplied.json`; the earlier canonical calibration targets were not silently changed.

Near-equilibrium Morse/harmonic stiffness agreement does not establish dissociation/proton-transfer energetics, soft-pair transferability or OPLS-to-Amber compatibility. Likewise, similar interface torsion coverage does not prove a complete physically correct torsion model; reported uncovered intermediate torsions need justification. The new relaxation/DFT comparison is useful evidence of a geometry discrepancy, not proof that the whole enzyme intermediate is correct.

The supplied small relative dispersion corrections apply to the particular state boxes tested. They do not establish volume independence across NPT-equilibrated replicas. New stress tests remain only 12 production steps/window at a few lambdas; they do not demonstrate long stability or window overlap.

Deletion-analysis values are single-structure energy contributions, not experimental mutation free energies. An energy-gap TS position is not numerically comparable to the paper's geometric xi4 coordinate without a sampled mapping between the coordinates. Target-matched cycle closure is arithmetic, not independent validation.

## What is still required

The remaining physical milestones are unchanged: verify source targets, validate I/protonation/analogue terms, choose a calibration reference route, execute GPU and longer both-leg stability checks, equilibrate, sample at least three independent replicas per leg, establish overlap/effective sampling and calibrate alpha/H12. Then resolve the shared-I Hamiltonian mismatch and validate combined analysis and uncertainty. No physical MHETase barrier is established by these new scripts.

See `docs/claude_revision2/review_provenance.json` for archive identity and independently executed analysis checks. The proposal remains MHETase-only.

Independent checks completed: **42 tests pass** (including recovery of a synthetic known free energy, poor-overlap flags, correlated-sample effects, invalid-input rejection and SD/SEM/offset arithmetic). The prior 30 tests continue to pass. New force fields or physical reference data were not validated by these tests.
