# Selective integration of the third Claude handoff

The reviewed GitHub runtime fixes are retained. This merge adds useful tools from `MHETase_two_step_EVB_Claude_handoff_updated (2).zip` without adopting its older equilibration/sampling/fitting files or its unsupported post-hoc offset correction.

## Included

- PDF file provenance (SHA256, byte size and page count), supplied source-hash records and an aggregate verification runner.
- An optional ESI table parser. Its synthetic-PDF test accepts matching values and rejects a deliberately changed value. This demonstrates tested parser behavior, not validation against the absent original ESI.
- An **experimental opt-in** parameter record using literature Morse dissociation energies with native bonded-state equilibrium lengths/curvatures. The common scaffold builder reads explicit per-pair overrides when selected by `--params`; the default parameter file, sampler, fitter and model fingerprint remain unchanged.
- Selected supplied native-intermediate probe and paper-verification reports, explicitly labelled as unverified supplied evidence.

## Deliberately excluded

- The ZIP's older NVT, sampler and fitter code. GitHub retains disabled barostat frequency during NVT, conservative timestep defaults, run identity/provenance checks, strict replica/data checks and safe fit JSON serialization.
- The default-model switch. The experimental potential has not been independently rebuilt/stress-tested here and is not yet supported as a selected production sampling/fitting model. Default-model FEP records must not be mixed with experimental scaffold results.
- The assembler's offset sign change. Uniform whole-leg energy shifts cancel from within-leg free energies. An actual I-Hamiltonian transformation requires appropriate ensemble free-energy sampling, not a Gaussian-probe mean.

## Physical limitations

Matching r0 and the second derivative does not make Morse and harmonic potentials identical away from the minimum. The supplied native probe reports mean −0.172 and SD 0.089 kcal/mol across 16 randomly displaced configurations. These are local-probe statistics, not an equilibrated ensemble, a thermodynamic correction or a barrier uncertainty. The shared-I consistency problem remains unresolved.

The source-hash records improve traceability, but the original PDFs are absent. With no `--esi` PDF, the literature checker only compares typed transcriptions. Text-pattern/figure checks are not full semantic verification; figure-derived quantities remain approximate. Source parsing dependencies are optional and separate from the MD environment.

No new physical MD, GPU run, calibration or independent-replica enzyme result was performed in this merge. Existing scientific readiness limits continue to apply. See `docs/claude_revision3/merge_provenance.json` and its test log.

Validation: 46 tests run, 45 passed and one real-PDF integration test skipped. The prior tests remain passing. The native parameter option was checked for positive finite values/unit consistency and opt-in selection; no new native-variant scaffold or MD stability run is claimed.
