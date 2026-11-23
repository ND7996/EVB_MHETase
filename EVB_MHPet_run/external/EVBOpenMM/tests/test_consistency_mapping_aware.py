"""The FF-consistency check must align particles across diabatic states via the EVB
atom mapping, not raw index -- proton-transfer EVB orders atoms differently per state
(the transferring proton lives in a different residue), and the scaffold aligns them
through the mapping. Tests the comparison primitive directly."""
from __future__ import annotations

import openmm

from evbopenmm import EVBSystem


def _nb_system(charges):
    system = openmm.System()
    nb = openmm.NonbondedForce()
    for q in charges:
        system.addParticle(1.0)
        nb.addParticle(q, 0.3, 0.5)
    system.addForce(nb)
    return system


def test_default_raw_index_comparison_unchanged():
    a = _nb_system([0.1, 0.2, 0.3])
    b = _nb_system([0.1, 0.2, 0.3])
    assert EVBSystem._compare_nonbonded_consistency(
        {"a": a, "b": b}, set(), 1e-6, 1e-6) == []


def test_reordered_state_flagged_without_aligner_consistent_with_aligner():
    # state b is state a with particles 1 and 2 swapped (an atom reordering between diabats)
    a = _nb_system([0.10, 0.20, 0.30, 0.40])
    b = _nb_system([0.10, 0.30, 0.20, 0.40])

    raw = EVBSystem._compare_nonbonded_consistency({"a": a, "b": b}, set(), 1e-6, 1e-6)
    assert any(m["kind"] == "particle" for m in raw), "raw-index compare should flag the swap"

    perm = {0: 0, 1: 2, 2: 1, 3: 3}  # how a's index maps into b

    def aligner(ref_name, other_name, ref_index):
        return perm[ref_index] if other_name == "b" else ref_index

    aligned = EVBSystem._compare_nonbonded_consistency(
        {"a": a, "b": b}, set(), 1e-6, 1e-6, index_aligner=aligner)
    assert aligned == [], f"mapping-aware compare should be consistent, got {aligned}"


def test_unmapped_atom_is_reported():
    a = _nb_system([0.10, 0.20])
    b = _nb_system([0.10, 0.20])

    def aligner(ref_name, other_name, ref_index):
        return None if (other_name == "b" and ref_index == 1) else ref_index

    out = EVBSystem._compare_nonbonded_consistency(
        {"a": a, "b": b}, set(), 1e-6, 1e-6, index_aligner=aligner)
    assert any(m["kind"] == "unmapped" and m["atom"] == 1 for m in out)
