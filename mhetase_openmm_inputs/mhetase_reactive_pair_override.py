"""MHETase-specific reactive-pair filter for the checked-out EVBOpenMM API.

This is a preparation artifact only. It imports no structures, constructs no
EVBSystem, evaluates no forces, and runs no simulation when imported. Use this
subclass only after the product-state System and all parameter/topology audits
are complete.

Why it exists
------------
The Amber-derived R System contains a harmonic H1-H2 term that encodes the
attacking water's geometry. EVBOpenMM's stock pair detector treats every
HarmonicBondForce entry as a candidate chemical reactive pair. This subclass
checks that the stock detector sees exactly the four chemical endpoint pairs
plus that one audited auxiliary pair, then filters only the auxiliary pair
from chemical Morse/soft-pair detection.

The original prebuilt state Systems are not edited. Consequently,
``add_bond_forces()`` retains H1-H2 as an R-only lambda-weighted harmonic
contribution, while ``add_state_dependent_onethree_exclusion_patches()`` still
sees the full R/P bond inventories and can handle their actual exclusion
differences. This behavior must be verified against the future R/P Systems
before use; do not infer correctness from this source alone.
"""

from __future__ import annotations

import gzip
import json
import os
import sys
from pathlib import Path
from types import MappingProxyType
from typing import Iterable, Mapping

def _ensure_evbopenmm_source_on_path() -> None:
    """Require imports to resolve from the user's checked-out EVBOpenMM source."""
    source = Path(os.environ.get("EVBOPENMM_SRC", r"D:\EVBOpenMM\src")).resolve()
    package_init = (source / "evbopenmm" / "__init__.py").resolve()
    if not package_init.is_file():
        raise ImportError(
            f"EVBOpenMM source checkout not found at {source}; set EVBOPENMM_SRC "
            "to the repository's src directory."
        )
    # Make the configured checkout authoritative rather than silently accepting
    # an unrelated installed package with the same import name.
    sys.path[:] = [entry for entry in sys.path if Path(entry or ".").resolve() != source]
    sys.path.insert(0, str(source))
    import evbopenmm
    if Path(evbopenmm.__file__).resolve() != package_init:
        raise ImportError(
            f"Imported EVBOpenMM from {evbopenmm.__file__}, expected checkout {package_init}."
        )


_ensure_evbopenmm_source_on_path()

from evbopenmm.system import EVBSystem
from evbopenmm.types import AtomReference

EXPECTED_MAPPING_PAIRS = 73_608
DEFAULT_MAPPING_PATH = Path(__file__).resolve().parents[1] / "mhetase_full_atom_mapping.json.gz"
DEFAULT_QM_REGION_PATH = Path(__file__).resolve().parent / "qm_region_candidate.json"

EXPECTED_REACTIVE_MAPPING = {
    ("R", "1", 183, "C1"): ("P", "Z", 1, "C1"),
    ("R", "1", 183, "O2"): ("P", "Z", 1, "O2"),
    ("R", "1", 183, "O1"): ("P", "1", 183, "OG"),
    ("R", "1", 20616, "O"): ("P", "Z", 1, "OH"),
    ("R", "1", 20616, "H1"): ("P", "Z", 1, "HH"),
    ("R", "1", 20616, "H2"): ("P", "1", 183, "HG"),
}


def _checked_reference(raw, expected_state: str) -> tuple[str, str, int, str]:
    if not isinstance(raw, list) or len(raw) != 4:
        raise ValueError(f"Invalid AtomReference in compressed map: {raw!r}")
    state, chain, residue_id, atom_name = raw
    if state != expected_state:
        raise ValueError(f"Expected {expected_state} reference, got {raw!r}")
    if not isinstance(chain, str) or not chain.strip():
        raise ValueError(f"Invalid chain ID in AtomReference: {raw!r}")
    if isinstance(residue_id, bool) or not isinstance(residue_id, int):
        raise ValueError(f"Residue ID must be an integer: {raw!r}")
    if not isinstance(atom_name, str) or not atom_name.strip():
        raise ValueError(f"Invalid atom name in AtomReference: {raw!r}")
    return expected_state, chain.strip(), residue_id, atom_name.strip()


def load_full_atom_mapping(
    path: str | Path = DEFAULT_MAPPING_PATH,
) -> dict[AtomReference, AtomReference]:
    """Load the audited compressed pair list as EVBOpenMM's tuple-keyed map.

    This performs input validation only when explicitly called. It does not
    construct an EVBSystem or write an output artifact. The parent constructor
    then checks that every reference belongs to the supplied state structures.
    """
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        payload = json.load(handle)
    raw_pairs = payload.get("pairs")
    if not isinstance(raw_pairs, list) or len(raw_pairs) != EXPECTED_MAPPING_PAIRS:
        count = len(raw_pairs) if isinstance(raw_pairs, list) else "invalid"
        raise ValueError(f"Expected {EXPECTED_MAPPING_PAIRS:,} mapping pairs; got {count}.")

    mapping: dict[AtomReference, AtomReference] = {}
    seen_targets = set()
    for item in raw_pairs:
        if not isinstance(item, list) or len(item) != 2:
            raise ValueError(f"Invalid R/P mapping pair: {item!r}")
        r_ref = _checked_reference(item[0], "R")
        p_ref = _checked_reference(item[1], "P")
        if r_ref in mapping or p_ref in seen_targets:
            raise ValueError(f"Duplicate mapping endpoint: {r_ref!r} -> {p_ref!r}")
        mapping[r_ref] = p_ref
        seen_targets.add(p_ref)

    if len(mapping) != EXPECTED_MAPPING_PAIRS:
        raise ValueError(f"Map contains only {len(mapping):,} unique R references.")
    for r_ref, p_ref in EXPECTED_REACTIVE_MAPPING.items():
        if mapping.get(r_ref) != p_ref:
            raise ValueError(
                f"Reactive-center mapping mismatch for {r_ref!r}: "
                f"found {mapping.get(r_ref)!r}, expected {p_ref!r}."
            )
    return mapping


def load_candidate_qm_region(
    path: str | Path = DEFAULT_QM_REGION_PATH,
) -> tuple[AtomReference, ...]:
    """Load the deposited 38-explicit-atom qmmask candidate as R references.

    This does not claim to resolve the article's reported 39-atom count or
    reconstruct Amber's QM/MM link atoms. The returned references are for the
    EVBOpenMM force partition only; set them immediately after construction
    and before adding any forces.
    """
    payload = json.loads(Path(path).read_text(encoding="utf-8"))
    refs = payload.get("explicit_atom_references_R")
    expected_count = 38
    if payload.get("count") != expected_count or not isinstance(refs, list) or len(refs) != expected_count:
        raise ValueError(
            f"Expected the unresolved deposited 38-atom mask candidate; "
            f"metadata count={payload.get('count')!r}, reference count="
            f"{len(refs) if isinstance(refs, list) else 'invalid'}."
        )
    normalized = tuple(_checked_reference(ref, "R") for ref in refs)
    if len(set(normalized)) != expected_count:
        raise ValueError("The 38-atom QM-region candidate contains duplicate references.")
    return normalized


class MHETaseEVBSystem(EVBSystem):
    """Two-state R/P EVBSystem with the water geometry pair kept nonreactive."""

    def __init__(self, *state_pdbs, auto_build_forces: bool = False, **kwargs):
        if auto_build_forces:
            raise ValueError(
                "MHETase requires auto_build_forces=False, followed by the explicit "
                "build_reactive_forces() sequence so state-dependent exclusions are added."
            )
        if kwargs.get("evb_initial_state") != "R":
            raise ValueError(
                "Pass evb_initial_state='R' explicitly; the project Hamiltonian order "
                "and reference diabat are [R, P]."
            )
        expected_reactive_residues = frozenset({"SMT", "TPA", "SER"})
        supplied_reactive_residues = frozenset(
            kwargs.get("reactive_residue_names", expected_reactive_residues)
        )
        if supplied_reactive_residues != expected_reactive_residues:
            raise ValueError(
                "Pass reactive_residue_names={'SMT', 'TPA', 'SER'} so EVBOpenMM "
                "compares the intramolecular topology changes in the reactive residues."
            )
        kwargs["reactive_residue_names"] = expected_reactive_residues
        atom_mapping = kwargs.get("atom_mapping")
        if not isinstance(atom_mapping, Mapping) or len(atom_mapping) != EXPECTED_MAPPING_PAIRS:
            raise ValueError(
                "Pass the complete one-direction R-to-P AtomReference mapping "
                f"({EXPECTED_MAPPING_PAIRS:,} entries); partial or omitted maps are not accepted."
            )
        prebuilt = kwargs.get("prebuilt_state_systems")
        if not isinstance(prebuilt, Mapping) or set(prebuilt) != {"R", "P"}:
            raise ValueError(
                "Pass audited prebuilt_state_systems with exactly the R and P OpenMM Systems."
            )
        super().__init__(*state_pdbs, auto_build_forces=False, **kwargs)
        if tuple(self.state_names) != ("R", "P"):
            raise ValueError(
                f"MHETase reactive-pair override requires ordered states ('R', 'P'); got {self.state_names!r}."
            )

    @staticmethod
    def _pair(*atoms):
        """Return a two-AtomReference tuple; canonicalize via the instance later."""
        return tuple(atoms)

    def get_forming_breaking_bond_pairs(
        self,
        *,
        reference_state: str | None = None,
        comparison_states: Iterable[str] | None = None,
        prefer_index_pairs: bool = True,
    ) -> Mapping:
        """Return only the four chemical bond changes after strict raw-map checks."""
        if reference_state not in (None, "R"):
            raise ValueError("The MHETase two-state input order is R -> P; reference_state must be 'R'.")
        if comparison_states is not None and tuple(comparison_states) != ("P",):
            raise ValueError("The MHETase two-state input order is R -> P; comparison_states must be ('P',).")
        raw = super().get_forming_breaking_bond_pairs(
            reference_state="R",
            comparison_states=("P",),
            prefer_index_pairs=prefer_index_pairs,
        )

        r = "R"
        expected_raw = {
            self._normalize_reactive_pair(self._pair((r, "1", 183, "C1"), (r, "1", 183, "O1"))),
            self._normalize_reactive_pair(self._pair((r, "1", 20616, "O"), (r, "1", 20616, "H2"))),
            self._normalize_reactive_pair(self._pair((r, "1", 183, "C1"), (r, "1", 20616, "O"))),
            self._normalize_reactive_pair(self._pair((r, "1", 183, "O1"), (r, "1", 20616, "H2"))),
        }
        auxiliary = self._normalize_reactive_pair(
            self._pair((r, "1", 20616, "H1"), (r, "1", 20616, "H2"))
        )

        normalized_raw = {
            self._normalize_reactive_pair(pair): state_entries
            for pair, state_entries in raw.items()
        }
        expected_all = expected_raw | {auxiliary}
        if set(normalized_raw) != expected_all:
            missing = expected_all - set(normalized_raw)
            unexpected = set(normalized_raw) - expected_all
            raise RuntimeError(
                "Unexpected raw MHETase R/P harmonic-bond difference set; do not "
                "filter or build EVB until the state Systems are audited. "
                f"Missing={missing!r}; unexpected={unexpected!r}."
            )
        if set(normalized_raw[auxiliary]) != {"R"}:
            raise RuntimeError(
                "The H1-H2 auxiliary water geometry term must be present in R only; "
                f"observed states={tuple(normalized_raw[auxiliary])!r}."
            )
        return MappingProxyType(
            {pair: entries for pair, entries in normalized_raw.items() if pair != auxiliary}
        )


__all__ = [
    "MHETaseEVBSystem",
    "load_full_atom_mapping",
    "load_candidate_qm_region",
]
