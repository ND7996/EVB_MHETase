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

## Full-enzyme relaxation through production

The full-enzyme EVBOpenMM adaptation now includes minimization, heating, equilibration and checkpointed mapping production. Its native square-root LJ coefficient conversion is corrected and regression-tested. Earlier full-enzyme prototype results are superseded. This uses a changed finite-droplet boundary, with no exact Q6 or calibrated-barrier reproduction claim.

After the installation pre-work, run from `Kemp_EVB`:

```bash
python scripts/full_enzyme.py --mode run --config configs/full_enzyme_smoke.json --output-dir runs/workshop_full_enzyme
```

Append `--resume` to continue the same run. Inspect the saved DCD/PDB, energy traces and progress under `runs/workshop_full_enzyme`. This smoke preset has one replica and three windows; it tests all stages. Run it alongside the interactive exercise after installation; keep the recorded results available if the lab hardware is slower. The separate 21-window short preset takes longer. The reduced five-atom exercise remains the interactive EVB fundamentals exercise.

Longer lengths and platform settings are documented in the [Kemp README](../../Kemp_EVB/README.md); [scientific validation and limitations](../../Kemp_EVB/docs/FULL_ENZYME_ADAPTATION.md) remain separate from execution.

### Optional: reconstruct the completed short-run profile

```bash
python scripts/full_enzyme.py --mode profile --coupling 10 --offset 0 --open
```

Run from `Kemp_EVB` after the 21-window short workflow completes. This reuses the saved raw energies and writes HTML/SVG/CSV without new dynamics or Matplotlib. The supplied coupling/extra offset are illustrative, not calibrated paper parameters. Missing bins remain gaps; read the generated summary before interpreting any conditional barrier estimate.

### Target-fitting exercise (not model validation)

```bash
python scripts/full_enzyme.py --mode target-fit --target-barrier 13.2 --coupling 10 --bins 18 --open
```

This intentionally fits one extra offset at a fixed illustrative coupling. Show the resulting reaction free energy and the unfitted comparison, not just the matched barrier. The uploaded example needs an extra offset−224.516 kcal/mol and implies reaction ΔG−172.923 kcal/mol. Both lack independent reference calibration. Explain why matching one number cannot validate the entire curve and why coarsening40 unresolved bins to18 connected bins does not create new sampling.
