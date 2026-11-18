"""Verify SCAAS forces classify as universal in the adiabatic mask.

SCAAS sphere restraints, charge correction, and polarisation are
**state-independent** geometric restraints — they constrain the solvent
shell around a fixed center, regardless of which diabatic state the
solute is in. So when ``enable_scaas`` registers them, they go into
``state=None`` force groups and the adiabatic mask helper must place
them in the universal mask. They contribute to ``E_-(x)`` with weight 1
(``w_1 + w_2 = 1``), unaffected by the mixing.

This test loads the small aqueous SN2 fixture, calls ``enable_scaas``
with the fixture's metadata, and asserts that every ``scaas_*`` force
group sits in the U mask and never in S1/S2. Skipped when the SCAAS
cpp backend isn't loadable.
"""

from __future__ import annotations

import json
from pathlib import Path

import openmm
import pytest
from openmm import unit

from evbopenmm import EVBSystem
from evbopenmm.prep import PreparedBundle

from _backend_markers import requires_scaas_cpp_backend
from _sn2_morse import SN2_MORSE_PARAMETERS


_FIXTURE_DIR = Path(__file__).resolve().parent / "fixtures" / "sn2" / "aqueous"


def _load_aqueous_evb() -> tuple[EVBSystem, dict]:
    bundle = PreparedBundle.from_parameter_bundle_json(
        _FIXTURE_DIR / "parameter_bundle.json", base_dir=_FIXTURE_DIR
    )
    evb = EVBSystem.from_prepared_bundle(
        bundle, reactive_morse_parameters=SN2_MORSE_PARAMETERS
    )
    metadata = json.loads((_FIXTURE_DIR / "scaas_metadata.json").read_text(encoding="utf-8"))
    return evb, metadata


def _enable_scaas(evb: EVBSystem, metadata: dict) -> dict:
    center = openmm.Vec3(*metadata["sphere_center_nm"]) * unit.nanometer
    return evb.enable_scaas(
        solvent_radius_angstrom=float(metadata["sphere_radius_angstrom"]),
        center=center,
        polarisation=True,
        charge_correction=True,
        pol_update_steps=100,
        backend="cpp",
    )


@requires_scaas_cpp_backend
def test_scaas_forces_register_in_universal_group() -> None:
    evb, metadata = _load_aqueous_evb()
    _enable_scaas(evb, metadata)

    scaas_groups = [
        (group_id, term)
        for group_id, (state, term) in evb._force_group_definitions.items()
        if "scaas" in term
    ]
    assert scaas_groups, "expected at least one scaas_* force group after enable_scaas"
    for _group_id, term in scaas_groups:
        # Sanity: the term must be one of the known SCAAS labels.
        assert term in {"scaas_radial", "scaas_polarisation", "scaas_shell_fix"}, term

    for group_id, _term in scaas_groups:
        state = evb._force_group_definitions[group_id][0]
        assert state is None, (
            f"SCAAS force group {group_id} has state={state!r}; expected None "
            "(SCAAS terms are state-independent geometric restraints)."
        )


@requires_scaas_cpp_backend
def test_scaas_groups_in_universal_mask_only() -> None:
    evb, metadata = _load_aqueous_evb()
    _enable_scaas(evb, metadata)

    u_mask, s1_mask, s2_mask = evb._adiabatic_force_group_masks()
    state_mask = s1_mask | s2_mask

    for group_id, (_state, term) in evb._force_group_definitions.items():
        if "scaas" not in term:
            continue
        bit = 1 << int(group_id)
        assert u_mask & bit, (
            f"SCAAS group {group_id} ({term!r}) is missing from the universal mask "
            f"(U={u_mask:#x}, group bit={bit:#x})."
        )
        assert not (state_mask & bit), (
            f"SCAAS group {group_id} ({term!r}) leaked into a state-specific mask "
            f"(S1|S2={state_mask:#x}, group bit={bit:#x})."
        )
