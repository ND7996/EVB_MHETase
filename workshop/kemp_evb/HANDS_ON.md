# Practical: same EVB concept, different engines

Complete installation before the practical:

```bash
cd /home/hp/nayanika/github/EVB_MHETase/Kemp_EVB
conda env create -f environment.yml
conda activate kemp-openmm
python -m pip install -e /home/hp/nayanika/github/EVBOpenMM
```

## 1. Identify reactant and product (0–5 min)

Open `inputs/q6/Des27_7_IN/Des27_7_IN.fep`.

- Reactant: 5-nitrobenzisoxazole + Asp162 carboxylate.
- Product: ring-opened nitrile/phenoxide + protonated Asp162.
- Break substrate CH–HT and OR–NR; form Asp OD1–HT. C–N bond character and other bonded/nonbonded terms also change.

Find Q atom 13: it maps to PDB serial 4014, HT. Q atom 21 maps to serial 2526, Asp162 OD1. FEP comments referring to residue 100 are stale; check the actual PDB identities. The complete 22-atom reactive region has charge −1 in both states.

## 2. Audit the deposited inputs (5–10 min)

```bash
python scripts/kemp_protocol.py --mode audit
```

Find the four cases, reactive charges and source-empty files. Why does the audit say `full_paper_evb_reproduction_ready: false` even though native topologies/FEP files are present? Explain the missing Qfep calibration/reconstruction settings and Q6 LRF support. Do not substitute Amber parameters for the native OPLS state definitions.

## 3. Run the OpenMM EVB core (10–20 min)

```bash
python scripts/kemp_protocol.py --mode evb-demo
xdg-open runs/Des27_7_IN/evb_teaching/teaching_evb.html
```

OpenMM evaluates VR, VP and the coupled lower potential for 81 imposed geometries. The result is checked against EVBOpenMM's two-state energy calculation. Only five reactive atoms and selected published bonded terms are included; this is not a full-enzyme calculation or free-energy profile.

Use the offline sliders to vary coupling and extra offset. Observe the avoided crossing, lower surface and state mixing. Do not infer a physical barrier. To recompute a different illustrative combination in OpenMM:

```bash
python scripts/kemp_protocol.py --mode evb-demo --coupling 20 --offset -10 --output-dir runs/teaching_combination_02
```

Compare `teaching_evb.csv` and `teaching_summary.json`. Which inputs were taken from the paper, which were chosen only for teaching, and which force-field/environment contributions are missing? The x-axis is an imposed geometric path, not simulation time, FEP lambda or a measured reaction coordinate.

If a run directory already exists, choose a new `--output-dir` or use the recorded [HTML](../../Kemp_EVB/demo_results/evb_teaching/teaching_evb.html).

## 4. Native energy-zero convention (20–25 min)

```bash
python scripts/kemp_protocol.py --mode reactive-demo
xdg-open runs/Des27_7_IN/morse_components/morse_components.svg
```

Q6 uses a −De Morse minimum. OpenMM can implement that exact algebra. Three components have native depths 91.75, 91.0 and 138.25 kcal/mol. Why is +44.5 kcal/mol needed on P if changing only these terms to zero-minimum Morse wells? This is reference-energy bookkeeping, not a target activation barrier.

## 5. Optional Amber/OpenMM demonstration (25–30 min)

The prepared Amber files for the default case are included. No AmberTools installation or build step is needed to show them in OpenMM:

```bash
python scripts/kemp_protocol.py --mode amber-smoke --run
```

Rebuilding the topology or preparing another case requires the optional AmberTools environment described in the project README.

Load `runs/Des27_7_IN/amber_smoke/topology.pdb`, then `trajectory.dcd` in VMD. Inspect `trace.csv` and `run_summary.json`. This is a real restrained-vacuum classical Amber/OpenMM test, **not a reaction movie or enzyme EVB result**. The pre-minimization structure has severe close contacts, visible in the LEaP warnings and high initial forces; use the summary to distinguish preparation from equilibration.

Recorded [topology](../../Kemp_EVB/demo_results/amber_smoke/topology.pdb), [DCD](../../Kemp_EVB/demo_results/amber_smoke/trajectory.dcd), and [trace](../../Kemp_EVB/demo_results/amber_smoke/trace.csv) are provided if there is not time to run live. Avoid overwriting an existing run: use a fresh `--output-dir` for the smoke stage.

Discussion: what additional implementation and validation is needed before showing a full Kemp EVB activation free energy from EVBOpenMM?

## Full-enzyme experimental extension

The selected extension imports all enzyme/solvent atoms and native state changes into EVBOpenMM with a changed finite-droplet electrostatics/boundary model. It has a separate validation track; no exact Q6 or published-barrier reproduction is claimed. From `Kemp_EVB`, after installing the documented environment and EVBOpenMM:

```bash
python scripts/full_enzyme.py --mode validate
python scripts/full_enzyme.py --mode trial
```

Use the saved teaching exercises for the scheduled 30-minute practical; the full-system construction/trial duration depends on hardware. The full trial writes a DCD, topology and diagonal energies, but its 90 total steps cannot yield a free-energy barrier. Read [the validation status](../../Kemp_EVB/docs/FULL_ENZYME_ADAPTATION.md) before extending it.
