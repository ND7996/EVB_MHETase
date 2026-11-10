# Corrected full-enzyme workflow test

These files replace the earlier full-enzyme prototype outputs, which used an incorrect ordinary Lennard–Jones epsilon conversion. No physical activation barrier is inferred.

The current test imports all 6,330 atoms, performs constrained minimization, configured heating and equilibration, and completes three mapping windows. It runs 480 MD steps at 0.25 fs (0.12 ps), collecting five energy samples per window, with one seed. This is an end-to-end execution test, not equilibrated scientific production. The iteration-limited minimization did not reach the requested maximum-force threshold; see relaxation.json.

A timed pause during relaxation and a deliberate interruption during production were resumed successfully. The final database contained exactly 15 distinct samples, five per window. That checks restart integrity; it does not prove scientific convergence.

For visualization load topology.pdb, then trajectory.dcd, then trajectory_resume.dcd. The first DCD contains steps 20–220; the second contains steps 240–480. Empty pre-dynamics output files were omitted. Segment JSON files preserve the original runtime filenames and committed step ranges; a production interruption occurred after committed step 220 and before the next committed sample.

energies.csv contains diagonal and active mapping energies. trace.csv and trace_resume.csv contain potential/kinetic energy, temperature and speed. Raw diagonal energies use the EVBOpenMM zero-minimum Morse convention. model.json, provenance.json and validation.json document the changed droplet model and checks. No Q6 local reaction field or exact reproduction is claimed.

To repeat from Kemp_EVB after installation:

```bash
python scripts/full_enzyme.py --mode run --config configs/full_enzyme_smoke.json --output-dir runs/full_enzyme_smoke
```
