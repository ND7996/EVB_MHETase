"""``attach_scaas`` must never be a silent no-op.

The failure it guards against: a droplet run calls ``solvate_scaas_sphere_states`` (which only
adds the waters) and then ``attach_scaas``, but never ``enable_scaas`` (which builds the radial
wall / shell-fix and the runtime). The old code returned silently, so the simulation ran with
**no boundary potential at all** — the droplet evaporated and the solute desolvated, with nothing
in the output to say so. The same happens if ``enable_scaas`` is called *before* a force rebuild,
which discards its forces.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest
from openmm import Vec3, unit

from evbopenmm import EVBSystem
from evbopenmm.prep import PreparedBundle

from _sn2_morse import SN2_MORSE_PARAMETERS

_FIXTURE_DIR = Path(__file__).resolve().parent / "fixtures" / "sn2" / "aqueous"


class _DummySimulation:
    """The guard must reject before it ever touches the simulation."""


def _load_aqueous_evb():
    bundle = PreparedBundle.from_parameter_bundle_json(
        _FIXTURE_DIR / "parameter_bundle.json", base_dir=_FIXTURE_DIR
    )
    evb = EVBSystem.from_prepared_bundle(bundle, reactive_morse_parameters=SN2_MORSE_PARAMETERS)
    metadata = json.loads((_FIXTURE_DIR / "scaas_metadata.json").read_text(encoding="utf-8"))
    return evb, metadata


def test_attach_without_enable_raises() -> None:
    """The exact bug: solvate + attach, no enable -> must fail loudly, not run unbounded."""
    evb, _ = _load_aqueous_evb()
    with pytest.raises(RuntimeError, match="enable_scaas.*never called"):
        evb.attach_scaas(_DummySimulation())


def test_attach_without_enable_is_allowed_when_not_required() -> None:
    """Pipelines that legitimately run without SCAAS (periodic PME) opt out explicitly."""
    evb, _ = _load_aqueous_evb()
    evb.attach_scaas(_DummySimulation(), required=False)  # must not raise


def test_attach_after_force_rebuild_raises_with_ordering_hint() -> None:
    """enable_scaas before a rebuild is silently undone; the error must say so."""
    evb, metadata = _load_aqueous_evb()
    evb.enable_scaas(
        solvent_radius_angstrom=float(metadata["sphere_radius_angstrom"]),
        center=Vec3(*metadata["sphere_center_nm"]) * unit.nanometer,
    )
    assert evb._scaas_runtime is not None
    evb._reset_evb_force_handles()  # what solvate_* / build_reactive_forces do internally
    with pytest.raises(RuntimeError, match="discarded by a force rebuild"):
        evb.attach_scaas(_DummySimulation())


def test_attach_proceeds_when_runtime_present(monkeypatch) -> None:
    """Correct order (enable after the last force build) passes the guard through."""
    evb, metadata = _load_aqueous_evb()
    evb.enable_scaas(
        solvent_radius_angstrom=float(metadata["sphere_radius_angstrom"]),
        center=Vec3(*metadata["sphere_center_nm"]) * unit.nanometer,
    )
    seen = {}
    monkeypatch.setattr(
        EVBSystem,
        "_attach_scaas_to_simulation",
        lambda self, simulation, *, initialize=True: seen.update(
            simulation=simulation, initialize=initialize
        ),
    )
    sim = _DummySimulation()
    evb.attach_scaas(sim, initialize=True)
    assert seen == {"simulation": sim, "initialize": True}


def test_diagnostics_report_disabled_before_enable() -> None:
    """get_scaas_diagnostics is the cheap pre-launch assertion a run script can gate on."""
    evb, _ = _load_aqueous_evb()
    assert evb.get_scaas_diagnostics()["enabled"] is False
