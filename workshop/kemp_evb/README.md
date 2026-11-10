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

## Full-enzyme experimental extension

The selected extension imports all enzyme/solvent atoms and native state changes into EVBOpenMM with a changed finite-droplet electrostatics/boundary model. It has a separate validation track; no exact Q6 or published-barrier reproduction is claimed. From `Kemp_EVB`, after installing the documented environment and EVBOpenMM:

```bash
python scripts/full_enzyme.py --mode validate
python scripts/full_enzyme.py --mode trial
```

Use the saved teaching exercises for the scheduled 30-minute practical; the full-system construction/trial duration depends on hardware. The full trial writes a DCD, topology and diagonal energies, but its 90 total steps cannot yield a free-energy barrier. Read [the validation status](../../Kemp_EVB/docs/FULL_ENZYME_ADAPTATION.md) before extending it.
