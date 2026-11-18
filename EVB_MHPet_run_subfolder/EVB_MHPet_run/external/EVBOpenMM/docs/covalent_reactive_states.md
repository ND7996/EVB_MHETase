# Reactive states no standard residue template covers

Every worked example in this repository has a reaction that standard templates already
describe: a proton hopping between protonation variants (`ASH`/`ASP`, `HIE`/`HIP`), or a
rearrangement inside a free OpenFF ligand. Both diabats stay template-coverable, so
`ForceField.createSystem` succeeds without help.

That stops being true as soon as the reaction **changes covalent connectivity between
residues** — a nucleophile attacking a substrate carbonyl, a covalent adduct forming, a
centre rehybridising. `createSystem` matches residue templates; a serine whose Oγ carries
an extra external bond to another chain matches nothing, and no amount of
`reactive_residue_names` helps (that flag relaxes two diagnostics, and its residue
signature compares *intra*-residue bonds only, so a cross-residue bond is invisible to it
either way).

This note is the recipe for that case.

## 1. Author residue templates for the changed state

Write one XML defining a template per residue whose topology or charges differ, and load
it on top of the preset:

```python
evb = EVBSystem(
    reactant="vb1.pdb",
    product="vb2.pdb",
    force_field=("amber14", "tetrahedral_intermediate.xml"),
    atom_mapping=mapping,
    reactive_morse_parameters=morse,
    softpair_parameters_by_atom_type=soft_pair,
    auto_build_forces=False,
)
```

Only the changed state needs templates; the other typically stays 100% stock.

**Reuse existing atom types wherever chemistry allows.** A type that already exists
brings its bonded parameters and LJ with it. Retyping an sp² carbonyl carbon to a generic
sp³ carbon, or a carbonyl oxygen to a carboxylate oxygen, usually needs no new types at
all — only new *residue templates* that reference them.

Where a template's atom gains a bond into another residue, declare it:

```xml
<ExternalBond atomName="OG"/>
```

An atom may carry more than one (a backbone C bonded both to the next residue's N and to
the incoming nucleophile needs two).

Templates are matched by graph, and a modified residue can be ambiguous against its stock
counterpart. Name it explicitly:

```python
system = ff.createSystem(topology, residueTemplates={residue: "SER_ACYL"})
```

## 2. Expect to supply the bonded terms your retyping orphaned

**This is the step that bites.** Retyping an atom silently invalidates *every* bonded term
it participated in, not just the ones near the new bond. If the resulting atom-class
combination has no parameter, OpenMM's bonded generators **skip it without raising** —
`createSystem` returns successfully and the term does not exist.

Audit rather than trusting that silence:

```python
from evbopenmm.forces import audit_dropped_bonded_terms

report = audit_dropped_bonded_terms(system, topology)
assert report.ok, report.describe(topology)
```

In practice a single sp²→sp³ retyping dropped both a bond (the oxyanion C–O, whose class
pair did not exist) and a backbone angle two bonds away from the reaction. Neither was
reported by `createSystem`.

Copy values from the corresponding term in the *other* diabat wherever the chemistry is
unchanged — a backbone angle that merely inherited a retyped neighbour should keep its
original constants, not an invented analogue.

## 3. Carry the transferring atom explicitly

When an atom moves between residues, it belongs to a different residue in each state's
PDB, so the two files no longer share an atom order. That is expected and supported —
map it explicitly:

```python
mapping[("reactant", "A", 266, "HG")] = ("product", "A", 94, "HE2")
```

Never map by index when the order differs.

## 4. Build the forces in the canonical order

```python
from evbopenmm.forces import promote_reactive_constraints_to_bonds

for state_system in state_systems.values():          # BEFORE EVBSystem exists
    promote_reactive_constraints_to_bonds(state_system, reactive_pairs)

evb.build_reactive_forces(mm_cutoff_distance=..., qm_cutoff_distance=...)
```

`promote_reactive_constraints_to_bonds` matters whenever a reactive bond involves
hydrogen: under `constraints=HBonds` it becomes a constraint, disappears from the
`HarmonicBondForce`, and is therefore invisible to reactive-bond detection — so it is
silently left out of the Morse setup while the energy gap still looks finite. Promoting
it makes the bond explicit, which requires a timestep of ≤ 1 fs.

`build_reactive_forces` runs the rest in order, including the state-dependent exclusion
patch that `auto_build_forces` does not.

## 5. Validate before running anything

```python
evb.validate_diabat_topology(raise_on_error=True)
```

This audits each diabat's System against its own bond graph, for both dropped bonded
terms and missing 1-2 / 1-3 exclusions. Hand-assembled states are otherwise trusted
verbatim — `_validate_prebuilt_state_system` compares particle count and masses only.

A stale exclusion list is the expensive failure here. The forming bond makes its
neighbours 1-3; if they are not excluded they keep interacting at full Coulomb, and in a
product diabat carrying formal charges that repulsion can be strong enough to drive the
reacting fragments apart — so the reaction is never sampled, while the energy gap, and
hence the free energy, stays perfectly finite.

Check the soft-pair too:

```python
from evbopenmm.forces import check_soft_pair_at_bond_distances

check_soft_pair_at_bond_distances(
    [("O", "C", 0.1431), ("N", "H", 0.1014)],
    parameters_by_atom_type=soft_pair,
)
```

A forming heavy-atom bond should land around 1 kcal/mol. A pair involving the
transferring hydrogen evaluates to a few tens at its bonded r0 and is still healthy --
for a *breaking* bond r0 is a worst case, since the soft-pair acts in the state where the
atoms have already separated. Hundreds means the soft-pair has rebuilt the wall it exists
to remove.

## Checklist

1. Custom XML templates for the changed state; reuse existing atom types.
2. `<ExternalBond>` for every cross-residue bond.
3. `residueTemplates=` to disambiguate.
4. Supply bonded terms orphaned by retyping — and audit for the ones you missed.
5. Map a transferring atom explicitly; do not assume shared atom order.
6. `promote_reactive_constraints_to_bonds` first, ≤ 1 fs.
7. `build_reactive_forces`.
8. `validate_diabat_topology` and `check_soft_pair_at_bond_distances`.
