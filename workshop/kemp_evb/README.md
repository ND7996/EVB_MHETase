# Kemp elimination workshop: what EVB means in Q6 and OpenMM

**30-minute talk + 30-minute practical.** The scientific subject is EVB: diabatic states, charges/bond changes, state offset, coupling, mapping/FEP and free-energy analysis. Q6 and OpenMM are implementations of that model, not different reaction theories.

The case study is Listov et al., Nature (2025), [DOI:10.1038/s41586-025-09136-2](https://doi.org/10.1038/s41586-025-09136-2). The authors ran their enzyme EVB calculations with Q6. Here we teach the same two-state idea through an **executed, reduced Kemp-core OpenMM model**, whose eigenvalues are checked against the user's EVBOpenMM code. Saved demonstration results are included.

**The reduced teaching exercise is not the full enzyme Hamiltonian or a reproduction of the paper's activation free energies.** Full Q6 → EVBOpenMM porting remains a separate task: the provided library does not implement Q6 LRF, the supplied input bundle has empty templates, and archived Qfep analysis settings are now recovered but transfer/reference validation remains incomplete.

- [PowerPoint](Kemp_EVB_workshop.pptx), [PDF](Kemp_EVB_workshop.pdf), [slides and speaker notes](SLIDES.md).
- [Hands-on commands](HANDS_ON.md).
- [Q6 versus OpenMM: similarities and differences](COMPARISON.md).
- [Published paper results versus our demonstrations](../../Kemp_EVB/docs/PAPER_AND_DEMO_RESULTS.md).
- [Recorded results and limitations](../../Kemp_EVB/demo_results/README.md).
- [Full project README](../../Kemp_EVB/README.md), [whole-system port plan](../../Kemp_EVB/docs/OPENMM_PORT_PLAN.md).
- [Sources](SOURCES.md).

## Pre-work

Install Conda and create `Kemp_EVB/environment.yml` before the session. Install the local EVBOpenMM checkout with `python -m pip install -e /path/to/EVBOpenMM`. No Rosetta installation is needed for these exercises. A browser opens the offline interactive viewer.

Prepared Amber inputs for the default case allow the protein smoke to run without AmberTools. To regenerate them or build other cases, create `Kemp_EVB/environment-amber.yml` and install the same EVBOpenMM checkout into that environment. AmberTools is needed only to build the Amber topology/coordinate files. OpenMM subsequently reads those files directly. This optional vacuum classical smoke is separate from reaction EVB.

## Teaching sequence

Talk: reaction and states (5 min), matrix/mixing/coupling (6), mapping versus adiabatic dynamics and analysis (5), Q6/OpenMM implementation differences (4), paper inputs and evidence (5), live-demo scope and reproducibility (5).

Practical: identify bonds/charges from real FEP inputs (5), run input audit (5), execute the OpenMM EVB core and interact with coupling/offset (10), inspect the native Morse energy convention (5), inspect the optional Amber/OpenMM trajectory and discuss full-port requirements (5).

Run package installation and optional Amber build before the session; a slow participant can inspect the included recorded files. Do not present the five-atom potential curve as a sampled reaction profile or the classical protein DCD as a reactive EVB trajectory.

## Full-enzyme relaxation through production

The full-enzyme EVBOpenMM adaptation now includes minimization, heating, equilibration and checkpointed mapping production. Its native square-root LJ coefficient conversion is corrected and regression-tested. Earlier full-enzyme prototype results are superseded. This uses a changed finite-droplet boundary, with no exact Q6 or calibrated-barrier reproduction claim.

After the installation pre-work, run from `Kemp_EVB`:

```bash
python scripts/full_enzyme.py --mode run --config configs/full_enzyme_short.json
```

Append `--resume` to continue the same run. Inspect the saved DCD/PDB, energy traces and progress under `runs/full_enzyme_short`. The short preset has one replica and 21 windows; it is a workflow test. CPU runtime can exceed the 30-minute practical, so use recorded full-system results for the live workshop. The reduced five-atom exercise remains the interactive EVB fundamentals exercise.

Longer lengths and platform settings are documented in the [Kemp README](../../Kemp_EVB/README.md); [scientific validation and limitations](../../Kemp_EVB/docs/FULL_ENZYME_ADAPTATION.md) remain separate from execution.

### Reconstruct with recovered author analysis settings

```bash
python scripts/full_enzyme.py --mode profile --bins 18 --open
```

From `Kemp_EVB`, this reuses the completed21-window short records without new dynamics. The newly supplied archive contains H12=100.4 kcal/mol and native alpha−110; with the Morse convention correction the total P offset is−65.5. The default route mixes energies per frame before bin averaging. The short-run estimate about9.57 kcal/mol at18 coarse bins is not a fit to13.2 or established reproduction. Finer coverage and physical transfer/reference calibration remain unvalidated. Saved source comparison results are available for the practical.


### Archived QFEP input: current source evidence

The newly uploaded Kemp_variants.zip supplies the original analysis input. Its reactive FEP matches the Des27 input after Q-index mapping. [Recovered values, energy conventions and analysis formula order](../../Kemp_EVB/docs/ARCHIVED_QFEP_PARAMETERS.md). Prefer the default source-parameter profile route to the earlier illustrative H12=10 or target-fit exercises. Explain that a source-based comparison is still not exact Q6 reproduction or convergence evidence.

## Workshop parameter combinations: no additional simulation required

From `Kemp_EVB`, using the completed short-run energies:

```bash
python scripts/full_enzyme.py --mode scan --open
```

The offline viewer offers25 coupling/offset pairs and five refined matches to13.2 kcal/mol for the uploaded short run. Select curves in the dropdown or table; compare them with the archived baseline. The selected example holds alpha−110 and uses H12≈88.72. Reaction ΔG is also visible and differs between matching pairs. This is an explicit workshop target-matching exercise, not independent prediction or convergence evidence. No longer simulation is needed for the exercise.

Suggested5-minute activity: find two different pairs with the same forward barrier, compare their reaction free energies, then explain why one barrier does not uniquely determine two parameters. Use [the saved viewer](../../Kemp_EVB/demo_results/workshop_parameter_scan/scan.html) if a participant has not completed sampling. Download/open it locally; no external scripts or plotting dependencies are required.

### Explain the grey curve and the TS coordinate

The in-plot legend identifies grey dashed as the archived baseline (H12=100.4, alpha−110) on the same saved energies, blue as the selected candidate and red as the chosen target. Diamond/open-circle markers show the binned profile maxima; they are not validated molecular transition states. Read the original/corrected gaps and bin-width check above the plot.

Raw x=0 and offset-corrected x=0 are diagonal-energy equalities, not requirements for a free-energy maximum. For a presentation origin at the selected estimate, check **Centre selected profile maximum at x = 0 (display only)**. The same horizontal shift is applied to both curves and the original coordinates remain stored. Ask participants why the archived maximum need not also land at0. No energy, coupling, barrier or sampling result changes when the checkbox is toggled. [Illustration](../../Kemp_EVB/demo_results/workshop_parameter_scan/reading_axes.png).
