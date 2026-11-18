"""Tests for the robust reactive-EVB equilibration helper (sampling.equilibrate_reactive_evb).

We don't need a full EVB scaffold to exercise the helper's logic: it only calls
``evb_system.set_state_lambdas(simulation, lambda_state)`` plus standard ``Simulation``
methods. So we drive a tiny, very stable harmonic 2-particle ``Simulation`` (Reference
platform) and a stub ``evb_system``. The NaN-fallback paths are made deterministic by
monkeypatching the module-level ``scan_positions_nm``.
"""
from __future__ import annotations

import openmm
import pytest
from openmm import app, unit

import evbopenmm.sampling.equilibration as equil
from evbopenmm.sampling import equilibrate_reactive_evb


class _StubEVB:
    """Minimal stand-in: records set_state_lambdas calls, no scaffold needed."""

    def __init__(self) -> None:
        self.calls = []

    def set_state_lambdas(self, simulation, lambda_values):
        self.calls.append(lambda_values)
        return {"reactant": 1.0, "product": 0.0}


def _stable_simulation(timestep_fs: float = 1.0) -> app.Simulation:
    system = openmm.System()
    system.addParticle(12.0 * unit.dalton)
    system.addParticle(16.0 * unit.dalton)
    bond = openmm.HarmonicBondForce()
    bond.addBond(0, 1, 0.12 * unit.nanometer, 2000.0 * unit.kilojoules_per_mole / unit.nanometer ** 2)
    system.addForce(bond)
    topology = app.Topology()
    chain = topology.addChain()
    res = topology.addResidue("LIG", chain)
    topology.addAtom("A", app.Element.getBySymbol("C"), res)
    topology.addAtom("B", app.Element.getBySymbol("O"), res)
    integrator = openmm.LangevinMiddleIntegrator(300.0 * unit.kelvin, 1.0 / unit.picosecond, timestep_fs * unit.femtosecond)
    sim = app.Simulation(topology, system, integrator, openmm.Platform.getPlatformByName("Reference"))
    sim.context.setPositions([openmm.Vec3(0.0, 0.0, 0.0), openmm.Vec3(0.125, 0.0, 0.0)] * unit.nanometer)
    return sim


def _all_finite(sim) -> bool:
    pos = sim.context.getState(getPositions=True).getPositions()
    _, nonfinite = equil.scan_positions_nm(pos)
    return nonfinite == 0


def test_happy_path_stable():
    evb = _StubEVB()
    sim = _stable_simulation(timestep_fs=1.0)
    res = equilibrate_reactive_evb(
        evb, sim, lambda_state=1.0,
        temperatures_k=(50.0, 150.0, 300.0), ps_per_stage=(0.02, 0.02, 0.02),
        timestep_fs=1.0, minimize_iterations=200, chunk_ps=0.01,
    )
    assert res["stable"] is True
    assert res["final_timestep_fs"] == 1.0
    assert res["nan_retries_used"] == 0
    assert res["stages_completed"] == 3
    assert res["lambda_state"] == 1.0
    assert evb.calls  # lambda was asserted
    assert _all_finite(sim)


def test_happy_path_midpoint_lambda():
    evb = _StubEVB()
    sim = _stable_simulation(timestep_fs=1.0)
    res = equilibrate_reactive_evb(
        evb, sim, lambda_state=0.5, ps_per_stage=(0.02, 0.02, 0.02),
        timestep_fs=1.0, minimize_iterations=200, chunk_ps=0.01,
    )
    assert res["stable"] is True and res["nan_retries_used"] == 0
    assert _all_finite(sim)


def test_nan_fallback_restarts_at_smaller_timestep(monkeypatch):
    """Report non-finite on the FIRST scan only -> helper drops to nan_retry dt and restarts."""
    evb = _StubEVB()
    sim = _stable_simulation(timestep_fs=1.0)
    state = {"n": 0}
    real_scan = equil.scan_positions_nm

    def fake_scan(positions):
        state["n"] += 1
        if state["n"] == 1:           # first chunk of the first attempt: pretend NaN
            return (0.0, 1)
        return real_scan(positions)    # everything after: truthfully finite

    monkeypatch.setattr(equil, "scan_positions_nm", fake_scan)
    res = equilibrate_reactive_evb(
        evb, sim, lambda_state=1.0, ps_per_stage=(0.02, 0.02, 0.02),
        timestep_fs=1.0, nan_retry_timestep_fs=0.5, max_nan_retries=1,
        minimize_iterations=200, chunk_ps=0.01,
    )
    assert res["stable"] is True
    assert res["nan_retries_used"] == 1
    assert res["final_timestep_fs"] == 0.5


def test_nan_retries_exhausted_raises(monkeypatch):
    evb = _StubEVB()
    sim = _stable_simulation(timestep_fs=1.0)
    monkeypatch.setattr(equil, "scan_positions_nm", lambda positions: (0.0, 1))  # always NaN
    with pytest.raises(RuntimeError, match="non-finite coordinates"):
        equilibrate_reactive_evb(
            evb, sim, lambda_state=1.0, ps_per_stage=(0.02,), temperatures_k=(50.0,),
            timestep_fs=1.0, max_nan_retries=0, minimize_iterations=200, chunk_ps=0.01,
        )
