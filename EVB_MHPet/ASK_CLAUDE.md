> Historical handoff request. Current runnable status: [README.md](README.md); reviewed limitations: [docs/REVIEW_2026-11-17.md](docs/REVIEW_2026-11-17.md).

# Request to Claude

Please inspect this actual bundle and help complete a scientifically defensible **two-step MHETase deacylation EVB/FEP setup using EVBOpenMM at the upstream source revision linked in UPSTREAM_REFERENCES.md**. Do not replace it with a toy model or merely force a chosen barrier.

## Intended mechanism

Follow the Pinto2021 branch: AEI (RS1) -> paper TS3 -> TI2 (PS1=RS2) -> paper TS4 -> regenerated Ser + TPA (PS2). These are two elementary events within deacylation, not acylation plus deacylation. The user's current scope excludes calcium; do not add it or make adding it the primary blocker.

## What is supplied and what must not be assumed

- R and P are full geometry/classical-system candidates. The relay/path PDB is NOT a validated TI2 minimum or TS.
- STP25/STM27/TPA17 fragment charges and harmonic parameters exist. They do NOT supply a complete reactive Hamiltonian, validated full I microstate or calibrated couplings.
- The STM unit is charge-2 versus STP-1. Choose a method-matched His/Asp proton microstate and conserve all nuclei and total charge. Pinto SI describes His/Asp redistribution; the HIP snapshot is not automatically the correct TI2 state. Do not compensate a missing proton transfer by adding a counterion.
- Gaussian jobs provide optimized capped fragments/ESP information, not enzyme TS/path data or demonstrated RESP-fit provenance. The older18-atom xTB TPA XYZ is excluded from parameter mapping.
- TS structures are reference/validation data; separate TS force-field libraries are not automatically required.
- The exact second local barrier and per-leg reaction free energies are unverified. Unknowns in the plan remain null.

## References and numerical limits

Pinto DOI10.1021/acscatal.1c02444: reported rate-limiting barrier19.35 +/-0.15kcal/mol; SI xi3 formation profile, small xi4 local collapse barrier approximately2kcal/mol. The xi4 graph's23-24kcal/mol height relative to final products is NOT its local forward TI2 activation barrier. The publisher main text was inaccessible in the previous audit, so verify any more precise second barrier from a proper source.

Pedro/Platero-Rochart DOI10.1021/acs.jcim.3c00772:18.22kcal/mol is an overall DFTB3/MM sMD/Jarzynski reference, not two local Pinto B3LYP/MM barriers. Do not mix these methods/targets into one parameter fit.

## Requested output

1. Give a file-by-file audit: present, candidate-only, missing, and whether each missing item can be constructed from these files or needs new QM/MM calculations/author data.
2. Specify the full R/I/P structures, proton/atom mappings, charge assignments and force-field corrections required. Validate or replace the I path candidate; do not relabel it as a confirmed TI2/TS.
3. List the genuinely missing reactive parameters: bond/order changes, Morse/soft-pair/exclusion/constraint/nonbonded treatment and H12/alpha for both legs. For every number, give provenance or a calculation/fitting procedure. Never fabricate a literature value.
4. Identify the necessary reference geometries/energies/free-energy data for both events, including exact local barriers and reaction free energies. Explain why two barriers alone do not determine four independent H12/alpha parameters.
5. Inspect the upstream EVBOpenMM source at the pinned revision in `UPSTREAM_REFERENCES.md` and implement/test the missing R/I and I/P adapters only when the required inputs are justified. The System API accepts multiple states, while its convenient mapping-profile function requires two; a two-leg route needs shared-I energy alignment and validation.
6. Provide concrete preparation, relaxation, diagnostic FEP and analysis commands. Preserve the readiness gate wherever inputs remain absent. Label provisional experiments as provisional; distinguish code execution, calibration and physical validation.

All modifications and outputs should remain inside this EVB_MHPet folder. Keep generated trajectories/large Systems out of source control. Summarize precisely what I must obtain from the lab and which calculations are still required.
