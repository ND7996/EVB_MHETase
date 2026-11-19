# EVBOpenMM library changes needed for intramolecular EVB (chorismate, and general)

Analysis of what the EVBOpenMM library (`src/evbopenmm/`, branch
`feature/periodic-pme-electrostatics`) needs to support the chorismate→prephenate
EVB — written so the changes stay **general for any EVB setup**, not chorismate
hacks. Chorismate is just the first system that exercises the
intramolecular / bond-rearranging case beyond SN2's two-fragment swap.

## Capability audit (what the SN2-era code already does vs what blocks us)

| Capability | Status | Evidence |
|---|---|---|
| **N reactive bonds, distinct Morse each** | ✅ already general | `_resolve_reactive_morse_parameters` (system.py ~1872) accepts a single `MorseBondParameter` *or* a `Mapping[pair → MorseBondParameter]`; `replace_reactive_bonds_with_morse` loops over all forming/breaking pairs. So O7–C5 (break) + C1–C9 (form) with different Morse is supported as-is. |
| **Periodic PME, per-state** | ✅ already general | `solvate_periodic_box_states(...)` (system.py ~3769): padding/box_size, neutralize, ionic_strength, ewald_error_tolerance, `electrostatics_mode="per_state"|"mixed"`. One PME `NonbondedForce` per state with that state's charges. |
| **Per-state substrate topology** | ❌ blocked | `ligand_sdf_files: Mapping[residue → one SDF]`; one OpenFF `Molecule` per residue name (openff.py ~109), registered once and reused for **all** states. A single residue that is chorismate in state 1 and prephenate in state 2 (different bonds → different angles/dihedrals/types) cannot be expressed. |
| **Per-atom / per-state charges (RESP)** | ❌ blocked | Charges are **always recomputed** via `ligand.assign_partial_charges(method)` (openff.py:127); SDF-embedded partial charges are overwritten. `charge_method` default `am1bcc`; only a net `ligand_charges` per residue. No hook for QM (RESP/CHELPG) per-atom charges, and none per state. |

SN2 works only because its two fragments are **distinct residues** (CH3Cl, Cl⁻),
each with its own SDF, its own AM1-BCC charges, and an invariant internal
topology — the methyl never changes bonding. Real enzyme chemistry (Claisen,
proton transfer, ring formation, …) changes the substrate's bonding **and**
charges between diabatic states, which the current API cannot represent.

## Change A — per-state ligand parameterization (topology)

**Goal (general):** let each diabatic state parameterize a residue from its own
molecular graph, so the bonded terms (and which angles/dihedrals exist) are
correct per state. Needed by any reaction whose substrate bonding changes
between states.

**Why it's tractable:** `build_state_systems` (system.py:6890) already builds each
state independently: `ff.createSystem(self._modellers[state].topology)`. The
SMIRNOFF template generator matches a topology residue to a registered `Molecule`
by **graph isomorphism**. So:
1. allow `ligand_sdf_files[residue]` to be a per-state mapping
   `{state_name: sdf}` **or** a single SDF (current behaviour, unchanged);
2. load each distinct per-state `Molecule` and register **all** of them with the
   one SMIRNOFF generator (openff.py ~140 already takes a `molecules` list — add
   both graphs);
3. make `_apply_reference_bonds_from_openff` add **each state's** molecule bonds
   to **that state's** topology (today it applies one reference molecule to all);
4. each state's `createSystem` then self-selects the matching graph by
   isomorphism → correct per-state bonded params **and** per-state charges.

The reactive-bond detection (`get_forming_breaking_bond_pairs`, the reactant-vs-
product topology diff) then naturally finds O7–C5 as breaking and C1–C9 as
forming, and feeds the already-general per-pair Morse path.

**API sketch (backward-compatible):**
```python
ligand_sdf_files = {
    "SUB": {"reactant": "chorismate.sdf", "product": "prephenate.sdf"},   # per-state
    "WAT": "water.sdf",                                                    # single (unchanged)
}
```

**Integration points:** `parameterizer/openff.py::parameterize_with_openff`
(loop ~109, generator registration ~140); `system.py::_apply_reference_bonds_
from_openff` (~6744) and `build_state_systems` (~6836); the residue-target /
`ligand_sdf_files` normalisation in `__init__` and `prep/preparation.py`.

## Change B — preset / explicit per-atom charges (RESP)

**Goal (general):** let a residue (optionally per state) carry explicit per-atom
charges (QM RESP/CHELPG, or any external set) instead of a recomputed method.
This is the rigorous EVB standard (Warshel/Q use fixed per-state charges, not
AM1-BCC) and what our QM pipeline produces.

**Design:** add a charge mode `charge_method="preset"` (a.k.a. `"from_sdf"`):
- when set (globally or per `ligand_sdf_files` entry), **skip**
  `assign_partial_charges` and use the partial charges OpenFF already read from
  the SDF (`Molecule.partial_charges`), still validating the sum against
  `ligand_charges` (openff.py `_validate_partial_charge_sum`);
- composes with Change A: each per-state SDF carries that state's RESP charges
  (we already embed them as `_TriposPartialCharge` + an `RESP_CHARGES` SD prop).

Optionally also accept an explicit array hook
`partial_charges: Mapping[residue → Sequence[float]]` (or per `(residue, state)`)
for callers who don't want to round-trip through an SDF.

**Integration point:** `parameterizer/openff.py:121-131` (`_entry_charge_method`
→ branch on a `"preset"` sentinel that bypasses `assign_partial_charges`).

## Why this keeps the library general (not a chorismate special-case)

Both changes are **capability generalisations**, not system-specific code:
- A turns "one topology per residue" into "one topology per (residue, state)",
  with the single-SDF form preserved → covers every bond-rearranging EVB.
- B turns "charges are always a computed method" into "charges may be a computed
  method *or* a supplied set" → covers every QM-charge EVB workflow.

The SN2 study (single SDF per residue, `am1bcc`) must remain **bit-identical** —
that is the backward-compat regression test for both changes.

## Staged plan (stacked PRs, tests alongside)

1. **PR-B (charges first, smaller):** `charge_method="preset"` honoring SDF
   partial charges + sum validation. Test: a single-residue molecule with known
   embedded charges round-trips into the per-state PME force unchanged; SN2
   `am1bcc` path bit-identical.
2. **PR-A (per-state topology):** per-state `ligand_sdf_files`, multi-graph
   SMIRNOFF registration, per-state bond application. Tests: chorismate
   reactant/product each get the correct distinct bonded terms; reactive-bond
   diff yields {O7–C5 break, C1–C9 form}; SN2 unchanged.
3. **Integration:** build the chorismate 2-state EVB end-to-end (per-state SDFs +
   RESP + the two Morse + periodic PME), confirm a finite λ=0.5 energy and a
   `step(50)`; then calibrate α/H₁₂ to (ΔG‡=24.5, ΔG°=−13.2).

Ask before the first edit to each library function (house rule); SN2 bit-identity
is the gate for merging each PR.
