from __future__ import annotations

from evbopenmm.forces import (
    collect_forming_breaking_bond_pairs_by_index,
    parameter_sequences_close,
    summarize_bonded_terms,
)
from evbopenmm.models import BondedTermEntry


def _pair(left, right):
    return tuple(sorted((left, right)))


def test_parameter_sequences_close_handles_nested_tuples() -> None:
    left = ((1, 2.0, 3.0), (4, 5.0, 6.0))
    right = ((1.0, 2.0 + 5e-7, 3.0), (4.0, 5.0, 6.0 - 5e-7))

    assert parameter_sequences_close(left, right, 1e-6)
    assert not parameter_sequences_close(left, ((1, 2.0, 3.0),), 1e-6)


def test_summarize_bonded_terms_splits_identical_conflicting_and_partial() -> None:
    atom_a = ("state_1", "A", 1, "A")
    atom_b = ("state_1", "A", 1, "B")
    atom_c = ("state_1", "A", 1, "C")
    atom_d = ("state_1", "A", 1, "D")

    identical_key = _pair(atom_a, atom_b)
    conflicting_key = _pair(atom_b, atom_c)
    partial_key = _pair(atom_c, atom_d)

    comparison = summarize_bonded_terms(
        force_name="bonds",
        terms_by_state={
            "state_1": {
                identical_key: BondedTermEntry(parameters=(0.10, 100.0), original_indices=(0, 1)),
                conflicting_key: BondedTermEntry(parameters=(0.12, 120.0), original_indices=(1, 2)),
                partial_key: BondedTermEntry(parameters=(0.14, 140.0), original_indices=(2, 3)),
            },
            "state_2": {
                identical_key: BondedTermEntry(parameters=(0.10, 100.0), original_indices=(0, 1)),
                conflicting_key: BondedTermEntry(parameters=(0.13, 120.0), original_indices=(1, 2)),
            },
        },
        tolerance=1e-6,
    )

    assert identical_key in comparison.universal_identical
    assert conflicting_key in comparison.universal_conflicting
    assert partial_key in comparison.partial


def test_collect_forming_breaking_bond_pairs_by_index_uses_directional_layout() -> None:
    state_atom_references = {
        "state_1": (
            ("state_1", "A", 1, "A"),
            ("state_1", "A", 1, "B"),
            ("state_1", "A", 1, "C"),
        ),
        "state_2": (
            ("state_2", "A", 1, "A"),
            ("state_2", "A", 1, "B"),
            ("state_2", "A", 1, "C"),
        ),
    }
    state_bond_terms_by_index = {
        "state_1": {
            (0, 1): BondedTermEntry(parameters=(0.10, 100.0), original_indices=(0, 1)),
        },
        "state_2": {
            (1, 2): BondedTermEntry(parameters=(0.11, 110.0), original_indices=(1, 2)),
        },
    }

    pairs = collect_forming_breaking_bond_pairs_by_index(
        reference_state="state_1",
        comparison_states=("state_2",),
        state_atom_references=state_atom_references,
        state_bond_terms_by_index=state_bond_terms_by_index,
        atom_reference_from_index=lambda state_name, atom_index: state_atom_references[state_name][atom_index],
        canonical_pair_key=_pair,
    )

    assert len(pairs) == 2
    assert _pair(state_atom_references["state_1"][0], state_atom_references["state_1"][1]) in pairs
    assert _pair(state_atom_references["state_1"][1], state_atom_references["state_1"][2]) in pairs

