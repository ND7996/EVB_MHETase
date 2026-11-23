# Tutorials

Runnable EVBOpenMM tutorials, meant to be shared with collaborators as small,
focused examples.

## Reading order

Work through these in sequence — the first builds the EVB foundations with the
hood open, the second carries the same reaction into a production boundary.

1. **`01_gas_phase_sn2`** — gas-phase SN2 EVB mapping-FEP on the CH3Cl/Cl-
   model reaction. The foundational walkthrough: it lays out the EVB theory
   (two diabatic states, the mixed ground-state surface, mapping-FEP) and shows
   how the library assembles a reactive system force by force. Start here.

2. **`02_pme_solvent_sn2`** — the same SN2 reaction in a periodic water box with
   PME (Ewald) electrostatics. This is the production boundary condition:
   long-range electrostatics in reciprocal space, one exact PME force per
   diabatic state. It reuses the chemistry, atom map, and reactive Morse bond
   from tutorial 01 and changes only the boundary.

## Reference / appendix

Not part of the numbered sequence — consult it when you need to produce the
QM-derived inputs a reactive EVB setup consumes.

- **`morse_resp_derivation`** — how the per-reaction QM inputs are produced:
  fitting the reactive **Morse** bond from a QM dissociation scan and deriving
  per-state **RESP** charges. Worked from small curated examples.

## Keeping these in sync with the library

The notebooks are executed against the library in this repository and their cell
outputs are committed. They exercise the real public API end to end, so a failed
re-run is the signal that a call has drifted. After any library API change,
refresh them with:

```bash
jupyter nbconvert --to notebook --execute --inplace \
  tutorials/01_gas_phase_sn2/**/*.ipynb \
  tutorials/02_pme_solvent_sn2/**/*.ipynb
```
