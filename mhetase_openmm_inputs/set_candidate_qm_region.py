"""Apply the deposited 38-explicit-atom QM-region candidate to an EVBSystem.

Prepared helper only; it does not construct systems, add forces, or run a
simulation. Call it on an already constructed EVBSystem before adding any
nonbonded force partition or creating a Context. The input candidate and the
paper's reported 39-atom count remain subject to the documented discrepancy.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any


QM_SPEC = Path(__file__).with_name("qm_region_candidate.json")


def apply_candidate_qm_region(evb_system: Any) -> tuple[tuple[str, str, int, str], ...]:
    """Validate mapped R/P references and set the 38-atom explicit-mask candidate.

    This expects a constructed EVBSystem whose full R/P atom map has already
    been loaded. It intentionally does not build forces or create a Context.
    """
    spec = json.loads(QM_SPEC.read_text(encoding="utf-8"))
    r_refs = tuple(tuple(ref) for ref in spec["explicit_atom_references_R"])
    p_refs = tuple(tuple(ref) for ref in spec["mapped_P_references_verified_against_full_mapping"])
    if len(r_refs) != 38 or len(p_refs) != 38 or spec.get("count") != 38:
        raise ValueError("QM candidate must contain exactly 38 R and 38 P atom references.")
    if len(set(r_refs)) != 38 or len(set(p_refs)) != 38:
        raise ValueError("QM candidate contains duplicate atom references.")

    available_r = set(evb_system.state_atom_references("R"))
    available_p = set(evb_system.state_atom_references("P"))
    missing_r = set(r_refs) - available_r
    missing_p = set(p_refs) - available_p
    if missing_r or missing_p:
        raise ValueError(f"QM references absent from loaded topology: R={sorted(missing_r)}, P={sorted(missing_p)}")

    canonical = evb_system.atom_canonical_labels
    mismatches = [(r, p) for r, p in zip(r_refs, p_refs) if canonical.get(r) != canonical.get(p)]
    if mismatches:
        raise ValueError(f"QM R/P references do not share canonical mapped identities: {mismatches}")

    selected = evb_system.set_qm_atoms(r_refs)
    if len(selected) != 38:
        raise RuntimeError(f"Expected 38 canonical QM atoms after assignment, received {len(selected)}.")
    return tuple(selected)

