"""Convert the audited compressed MHETase R/P map to workflow JSON records.

This utility is prepared but intentionally not executed. Its output is only an
atom-correspondence payload; it does not make a run-ready EVB model. Passing the
full map to EVBSystem initially seeds every mapped atom into its QM selection,
so callers must explicitly set the audited active-site QM region immediately
after construction and before building forces or creating a Context.
"""
from __future__ import annotations

import gzip
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parent.parent
SOURCE = ROOT / "mhetase_full_atom_mapping.json.gz"
OUTPUT = Path(__file__).resolve().parent / "atom_mapping_records.json"
EXPECTED_PAIRS = 73_608
EXPECTED_REACTIVE = {
    2597: (("R", "1", 183, "C1"), ("P", "Z", 1, "C1")),
    2598: (("R", "1", 183, "O2"), ("P", "Z", 1, "O2")),
    2599: (("R", "1", 183, "O1"), ("P", "1", 183, "OG")),
    68233: (("R", "1", 20616, "O"), ("P", "Z", 1, "OH")),
    68234: (("R", "1", 20616, "H1"), ("P", "Z", 1, "HH")),
    68235: (("R", "1", 20616, "H2"), ("P", "1", 183, "HG")),
}


def _reference(value: list[object], expected_state: str) -> tuple[str, str, int, str]:
    if len(value) != 4:
        raise ValueError(f"Expected a four-field AtomReference, received {value!r}")
    state, chain, residue_id, atom_name = value
    if state != expected_state or not isinstance(chain, str) or not chain.strip():
        raise ValueError(f"Invalid {expected_state} AtomReference: {value!r}")
    if isinstance(residue_id, bool) or not isinstance(residue_id, int):
        raise ValueError(f"Residue ID must be an integer: {value!r}")
    if not isinstance(atom_name, str) or not atom_name.strip():
        raise ValueError(f"Atom name is missing: {value!r}")
    return expected_state, chain.strip(), residue_id, atom_name.strip()


def main() -> None:
    with gzip.open(SOURCE, "rt", encoding="utf-8") as handle:
        source = json.load(handle)
    pairs = source.get("pairs")
    if not isinstance(pairs, list) or len(pairs) != EXPECTED_PAIRS:
        raise ValueError(f"Expected {EXPECTED_PAIRS} pairs; got {len(pairs) if isinstance(pairs, list) else 'invalid'}")

    records = []
    seen_r: set[tuple[str, str, int, str]] = set()
    seen_p: set[tuple[str, str, int, str]] = set()
    observed_reactive: dict[int, tuple[tuple[str, str, int, str], tuple[str, str, int, str]]] = {}
    for pair in pairs:
        if not isinstance(pair, list) or len(pair) != 2:
            raise ValueError(f"Invalid mapping pair: {pair!r}")
        r_ref = _reference(pair[0], "R")
        p_ref = _reference(pair[1], "P")
        if r_ref in seen_r or p_ref in seen_p:
            raise ValueError(f"Duplicate mapping endpoint: {r_ref!r} -> {p_ref!r}")
        seen_r.add(r_ref)
        seen_p.add(p_ref)
        for serial, expected in EXPECTED_REACTIVE.items():
            if r_ref == expected[0]:
                observed_reactive[serial] = (r_ref, p_ref)
        records.append(
            {
                "source": {"state_name": "R", "chain_id": r_ref[1], "residue_id": r_ref[2], "atom_name": r_ref[3]},
                "target": {"state_name": "P", "chain_id": p_ref[1], "residue_id": p_ref[2], "atom_name": p_ref[3]},
            }
        )

    if observed_reactive != EXPECTED_REACTIVE:
        raise ValueError(f"Reactive-center correspondence mismatch: {observed_reactive!r}")
    output = {
        "status": "mapping payload only; do not execute as an EVB setup",
        "source_map": str(SOURCE),
        "mapping_method": "preserved atom correspondence from the audited R/P pair list",
        "atom_count_each_state": EXPECTED_PAIRS,
        "pair_count": len(records),
        "all_reference_endpoints_unique": True,
        "required_followup": "Reset EVBSystem QM atoms to the resolved active-site QM set immediately after constructor mapping and before force construction or Context creation.",
        "atom_mapping": records,
    }
    OUTPUT.write_text(json.dumps(output, separators=(",", ":")) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
