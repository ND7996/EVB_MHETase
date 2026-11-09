# Historical toy diagnostic and bulk-reference planning

Historical toy-result files mentioned below were removed from the current checkout at the user’s request. The current model and retained native-reference fixtures are described in [VOTH_REFERENCE_CALIBRATION.md](VOTH_REFERENCE_CALIBRATION.md).


This record describes the earlier toy-model diagnostic. The current two-water backend is now [Voth-reference-calibrated](VOTH_REFERENCE_CALIBRATION.md); the complete bulk-water implementation/experimental validation remains separate.

## Scope correction

The current seven-atom H5O2+ example is an isolated-cluster **software model with illustrative parameters**, not a validated model of liquid-water proton transfer. R and P label alternative localized diabatic bond graphs. They are not established, physically metastable reactant/product species. Endpoint-exchange symmetry does not establish a barrier, a transition state at the origin, or two separate thermodynamic basins.

For a shared-proton system, define the structural coordinates explicitly:

```text
R_OO = distance(O1,O2)
delta = distance(O1,H2) - distance(O2,H2)
```

Delta=0 describes equal O–H distances. Whether this is a minimum, a barrier or part of a more complicated multidimensional surface depends on the potential, other coordinates, constraints and environment. A quantum proton distribution or an experimental spectrum is not interchangeable with a classical potential-energy slice or free-energy profile.

## What changed in the executable workflow

`python scripts/check_proton_sharing.py --open` is the new physical-coordinate diagnostic, run before interpreting mapping-FEP outputs. It needs no existing FEP data or plotting package. Its config is `configs/proton_sharing_scan.json`; generated scans go to new numbered `outputs/proton_sharing_scan` directories. The script:

- Evaluates the lower two-state energy of the **existing** model at fixed O–O separations 0.24, 0.27 and 0.30 nm and an odd, symmetric delta grid.
- Keeps the oxygens and axial bridging proton fixed; independently relaxes the four spectator hydrogens at each point when configured.
- Uses the analytical constant-coupling mixing weights to combine diagonal forces for spectator optimization, with offset fixed to zero.
- Reports optimizer residuals/status, central finite-difference curvature, exchange asymmetry and whether a slice minimum lies at the grid boundary.
- Leaves failed points disconnected and never forces the curve to have a central minimum or maximum.

The O–O/grid choices are diagnostics, **not values extracted from a paper**. The result is a constrained classical potential slice, not an activation free energy, unconstrained equilibrium geometry, full Hessian, IR spectrum or nuclear-quantum calculation. Local curvature alone does not prove a stationary minimum/TS in the full space. Boundary minima require a wider scan before locating a basin. No diagonal parameters, charges, Morse constants or coupling were changed or fitted to make the test pass. Existing FEP fingerprints remain compatible because the model inputs/builder were not modified.

## Executed result: the current model fails the intended physical check

At the existing illustrative H12=2.390057 kcal/mol, all 123 constrained optimizations met the configured success/gradient criteria. The central neighborhoods were locally concave at all three O–O separations. At R_OO=0.24 nm, the center is 13.224 kcal/mol above that slice's minimum near |delta|=0.042 nm. At 0.27 and 0.30 nm, minima lie on the selected delta-grid edges; no localized minimum is inferred beyond the grid.

These values diagnose the **illustrative potential**, not real-water barriers. They are also different observables from the ~16 kcal/mol mapping-FEP free-energy estimate. This result does not establish agreement with the spectroscopy or a calibrated proton-sharing model. Evidence: `validation/proton_sharing/`.

## Isolated-cluster literature: Asmis et al.

Asmis, K. R. et al., “Gas-Phase Infrared Spectrum of the Protonated Water Dimer,” Science 299, 1375–1377 (2003), DOI `10.1126/science.1081634`, is the background reference suggested in the discussion for the shared-proton/Zundel description. Publisher, DOI, PubMed and attempted author-site access returned proxy HTTP 403 in this environment; **the article/SI and exact quantitative claims have not been independently checked here**.

Do not extract an arbitrary barrier from that citation or claim to reproduce its spectrum. A quantitative cluster model needs matched electronic-structure/PES and structural information; spectral comparison needs an explicitly documented vibrational/nuclear-quantum treatment and the experimental conditions. Uploading the paper/SI is necessary to finish that source-specific validation. A delocalized proton probability is not, by itself, proof of a single-well classical slice for every constrained geometry.

## Physical liquid-water reference: the Voth route

Following the supervisor's recommendation to use Voth/Hynes work for a real water test, the **selected prospective bulk reference** is the Voth group's documented MS-EVB/MS-RMD implementation, not a rebranded cluster. Voth's 2006 review, “Computer simulation of proton solvation and transport in aqueous and biomolecular systems,” Acc. Chem. Res. 39, 143–150, DOI `10.1021/ar0402098`, supplies the background citation; its publisher full text remains inaccessible here. Hynes-specific papers should be selected and checked before using their numerical results; no unverified Hynes barrier is assigned.

The official [RAPTOR source](https://github.com/uchicago-voth/raptor/tree/4e6d4f8081887fff973861fcb846540579de9547), README, installation notes, manual and single-proton example were actually retrieved and inspected. The native `tests/1H3O_256Wat` example contains **770 atoms: 255 H2O + one H3O+ + one Cl−**, with 256 oxygen centers total and net charge zero. It is a periodic finite-concentration counterion-containing reference, not an isolated cluster or pure-water autoionization model. The source specifies EVB 3.2, geometry-dependent off-diagonal coupling, exchange-charge contributions, multistate proton pathways, and long-range electrostatics. Copying only its hydronium charges or a coupling amplitude into the toy model would not reproduce it.

The source README cites Kaiser et al., “Molecular Dynamics Simulation of Complex Reactivity with the Rapid Approach for Proton Transport and Other Reactions (RAPTOR) Software Package,” J. Phys. Chem. B 128, 4959–4974 (2024), and Yamashita et al., “Computationally Efficient Multiconfigurational Reactive Molecular Dynamics,” J. Chem. Theory Comput. 8, 4863–4875 (2012). These bibliographic entries were checked in the official README, not independently read as full papers. File hashes and source-version details are in `validation/voth_reference_source_audit.json`.

## Next steps before calling any result a physical water benchmark

1. Read the selected papers/SI; choose the exact model/version, composition, thermodynamic conditions and observables. Separate a cluster spectroscopy test from a condensed-phase transport benchmark.
2. Reproduce a documented native reference with a matched LAMMPS/RAPTOR build and permitted upstream use, preserving its model terms, solvent, counterion and electrostatics. The reviewed README/INSTALLATION name different historical releases/package layouts; reconcile them rather than combine snippets. The native example contains run templates, so it is not a ready-to-submit cluster job.
3. Validate state/energy/force conventions and dynamic state selection before porting a model to OpenMM. Current EVBOpenMM support must be tested against every required MS-EVB 3.2 term; no equivalent OpenMM port has been established here.
4. Compare proton-sharing/O–O distributions, proton-solvation structure and appropriate charge-delocalization observables. For transport, use the center of excess charge and review periodic unwrapping, finite-size/concentration effects, thermostat influence and statistically supported sampling.
5. Use independent repeats/block uncertainty; distinguish classical from nuclear-quantum predictions. If reporting a PMF, define its coordinate(s), conditioning and basin interpretation before extracting any barrier. There is no universal “few kcal/mol” target across these different systems.

**Historical status before the reference-calibration implementation:** the toy cluster diagnostic and native-source audit were completed. A physically calibrated cluster force field, a native bulk-water simulation and a validated OpenMM bulk-water implementation are **not completed**. MHETase inputs were not modified; water parameters are not transferable to enzyme reaction chemistry.
