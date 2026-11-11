# Kemp elimination workshop: what EVB means in Q6 and OpenMM

**30-minute talk + 30-minute practical.** The scientific subject is EVB: diabatic states, charges/bond changes, state offset, coupling, mapping/FEP and free-energy analysis. Q6 and OpenMM are implementations of that model, not different reaction theories.

The case study is Listov et al., Nature (2025), [DOI:10.1038/s41586-025-09136-2](https://doi.org/10.1038/s41586-025-09136-2). The authors ran their enzyme EVB calculations with Q6. Here we teach the same two-state idea through an **executed, reduced Kemp-core OpenMM model**, whose eigenvalues are checked against the user's EVBOpenMM code. Saved demonstration results are included.

**The reduced teaching exercise is not the full enzyme Hamiltonian or a reproduction of the paper's activation free energies.** Full Q6 → EVBOpenMM porting remains a separate task: the provided library does not implement Q6 LRF, the supplied input bundle has empty templates, and calibrated Qfep settings have not been recovered.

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

### Optional: reconstruct the completed short-run profile

```bash
python scripts/full_enzyme.py --mode profile --coupling 10 --offset 0 --open
```

Run from `Kemp_EVB` after the 21-window short workflow completes. This reuses the saved raw energies and writes HTML/SVG/CSV without new dynamics or Matplotlib. The supplied coupling/extra offset are illustrative, not calibrated paper parameters. Missing bins remain gaps; read the generated summary before interpreting any conditional barrier estimate.
