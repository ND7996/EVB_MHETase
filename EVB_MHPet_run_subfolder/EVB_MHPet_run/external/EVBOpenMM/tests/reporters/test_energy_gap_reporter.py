"""Unit tests for EnergyGapReporter.

Uses a tiny 2-particle OpenMM System with a CustomBondForce whose energy
depends on Context parameters ``w_vb1`` and ``w_vb2``. A FakeEVB stands
in for evbopenmm.EVBSystem: its ``set_state_lambdas`` method just pokes
those Context parameters, giving the reporter two distinguishable
energies without needing the full EVBSystem construction machinery.
"""
from __future__ import annotations

import math
import os
from pathlib import Path

import numpy as np
import openmm
import pytest
from openmm import app, unit

from evbopenmm.reporters import EnergyGapReporter
from evbopenmm.reporters.energy_gap import (
    block_averaged_sem,
    load_gap_samples,
    running_mean,
)


# ---------------------------------------------------------------------------
# Fake EVBSystem — minimum surface the reporter needs
# ---------------------------------------------------------------------------


class _FakeEVB:
    """A minimum EVBSystem stand-in matching the real 2-state contract.

    ``set_state_lambdas(sim, w)`` takes a scalar ``w`` interpreted as the
    weight on ``vb1``; complement ``1-w`` goes on ``vb2`` (identical to
    ``evbopenmm.EVBSystem.set_state_lambdas``'s scalar-input branch).

    Toggles Context parameters ``w_vb1`` / ``w_vb2`` on the underlying
    simulation so a CustomBondForce with ``energy = w_vb1*(r-r0a)^2 +
    w_vb2*(r-r0b)^2`` returns different values for the two probes.
    """

    def __init__(self, scaffold: openmm.System | None = None):
        self.evb_scaffold = scaffold
        self.set_history: list[float] = []

    def set_state_lambdas(self, sim, w: float) -> None:
        w = float(w)
        sim.context.setParameter("w_vb1", w)
        sim.context.setParameter("w_vb2", 1.0 - w)
        self.set_history.append(w)


def _make_two_state_sim() -> tuple[app.Simulation, _FakeEVB]:
    """Two particles, one CustomBondForce with parameters w_vb1 / w_vb2.
    r0(vb1)=0.15 nm; r0(vb2)=0.20 nm. At r=0.17 nm the two U differ."""
    system = openmm.System()
    for _ in range(2):
        system.addParticle(1.0 * unit.amu)
    top = app.Topology()
    chain = top.addChain()
    res = top.addResidue("XXX", chain)
    top.addAtom("A", app.Element.getBySymbol("C"), res)
    top.addAtom("B", app.Element.getBySymbol("C"), res)
    force = openmm.CustomBondForce(
        "w_vb1*(r-r0a)^2 + w_vb2*(r-r0b)^2"
    )
    force.addGlobalParameter("w_vb1", 1.0)
    force.addGlobalParameter("w_vb2", 0.0)
    force.addPerBondParameter("r0a")
    force.addPerBondParameter("r0b")
    force.addBond(0, 1, [0.15, 0.20])
    force.setForceGroup(0)
    system.addForce(force)
    integrator = openmm.LangevinMiddleIntegrator(300 * unit.kelvin,
                                                  1.0 / unit.picosecond,
                                                  1.0 * unit.femtoseconds)
    sim = app.Simulation(top, system, integrator, openmm.Platform.getPlatformByName("Reference"))
    sim.context.setPositions([openmm.Vec3(0.0, 0.0, 0.0),
                              openmm.Vec3(0.17, 0.0, 0.0)])
    return sim, _FakeEVB(scaffold=system)


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------


def test_reporter_writes_header_and_rows(tmp_path: Path):
    sim, evb = _make_two_state_sim()
    csv = tmp_path / "gap.csv"
    reporter = EnergyGapReporter(
        csv,
        evb_system=evb,
        mapping_lambda=1.0,
        probe_hi_lambda=1.0,
        probe_lo_lambda=0.0,
        sample_every_steps=5,
        timestep_ps=0.001,
    )
    sim.reporters.append(reporter)
    sim.step(20)
    reporter.close()

    lines = csv.read_text().splitlines()
    assert lines[0].startswith("step,time_ps,U_hi_kj_mol,U_lo_kj_mol,dU_kj_mol")
    assert len(lines) == 1 + 4          # header + 20/5 rows
    row1 = lines[1].split(",")
    assert int(row1[0]) == 5
    # r=0.17: U_hi = (0.02)^2 = 4e-4 nm^2  → kJ/mol=... doesn't matter
    # for exactness; check U_hi > 0, U_lo > 0, dU nonzero.
    u_hi, u_lo, du = float(row1[2]), float(row1[3]), float(row1[4])
    assert u_hi > 0.0
    assert u_lo > 0.0
    assert not math.isclose(u_hi, u_lo)
    assert math.isclose(du, u_hi - u_lo, rel_tol=1e-6, abs_tol=1e-10)


def test_reporter_restores_mapping_lambda(tmp_path: Path):
    """After each sample, w_vb1/w_vb2 must be back to the mapping values."""
    sim, evb = _make_two_state_sim()
    reporter = EnergyGapReporter(
        tmp_path / "gap.csv",
        evb_system=evb,
        mapping_lambda=0.5,
        probe_hi_lambda=1.0,
        probe_lo_lambda=0.0,
        sample_every_steps=5,
        timestep_ps=0.001,
    )
    sim.reporters.append(reporter)
    sim.step(10)
    reporter.close()

    # Last set_state_lambdas call must be the mapping (probe_hi → probe_lo → mapping)
    assert evb.set_history[-1] == 0.5
    # Context also reflects the mapping
    assert math.isclose(sim.context.getParameter("w_vb1"), 0.5)
    assert math.isclose(sim.context.getParameter("w_vb2"), 0.5)


def test_reporter_per_force_group(tmp_path: Path):
    """per_force_group=True emits U_hi_g0/U_lo_g0/dU_g0 columns matching the totals."""
    sim, evb = _make_two_state_sim()
    csv = tmp_path / "gap.csv"
    reporter = EnergyGapReporter(
        csv,
        evb_system=evb,
        mapping_lambda=1.0,
        probe_hi_lambda=1.0,
        probe_lo_lambda=0.0,
        sample_every_steps=5,
        timestep_ps=0.001,
        per_force_group=True,
    )
    sim.reporters.append(reporter)
    sim.step(10)
    reporter.close()

    lines = csv.read_text().splitlines()
    header = lines[0].split(",")
    assert "U_hi_g0_kj_mol" in header
    assert "U_lo_g0_kj_mol" in header
    assert "dU_g0_kj_mol" in header
    # Only one group is used → group 0 U should equal the total U.
    row = lines[1].split(",")
    idx_hi = header.index("U_hi_kj_mol")
    idx_lo = header.index("U_lo_kj_mol")
    idx_g0_hi = header.index("U_hi_g0_kj_mol")
    idx_g0_lo = header.index("U_lo_g0_kj_mol")
    assert math.isclose(float(row[idx_hi]), float(row[idx_g0_hi]), rel_tol=1e-10)
    assert math.isclose(float(row[idx_lo]), float(row[idx_g0_lo]), rel_tol=1e-10)


def test_analysis_helpers_running_mean_and_block_sem():
    rng = np.random.default_rng(42)
    x = rng.normal(loc=5.0, scale=1.0, size=1024)
    rm = running_mean(x)
    assert rm.shape == x.shape
    assert math.isclose(rm[-1], x.mean(), rel_tol=1e-12)
    sem = block_averaged_sem(x)
    # first row = full-length block (no coarsening) → std/sqrt(N)
    assert sem.shape[1] == 2
    assert sem[0, 0] == 1024
    assert math.isclose(sem[0, 1], x.std(ddof=1) / math.sqrt(1024), rel_tol=1e-10)
    # SEM at coarser blocks should be finite and comparable in magnitude
    assert np.all(np.isfinite(sem[:, 1]))
    assert np.all(sem[:, 1] > 0)


def test_load_gap_samples_roundtrip(tmp_path: Path):
    sim, evb = _make_two_state_sim()
    csv = tmp_path / "gap.csv"
    reporter = EnergyGapReporter(
        csv,
        evb_system=evb,
        mapping_lambda=1.0,
        probe_hi_lambda=1.0,
        probe_lo_lambda=0.0,
        sample_every_steps=2,
        timestep_ps=0.001,
    )
    sim.reporters.append(reporter)
    sim.step(20)
    reporter.close()

    d = load_gap_samples(csv)
    assert set(d.keys()) >= {"step", "time_ps", "U_hi_kj_mol", "U_lo_kj_mol", "dU_kj_mol"}
    assert len(d["step"]) == 10
    assert d["step"].dtype == np.int64 or d["step"].dtype == np.int32
    # dU = hi - lo
    np.testing.assert_allclose(d["dU_kj_mol"], d["U_hi_kj_mol"] - d["U_lo_kj_mol"], atol=1e-10)


def test_append_mode_does_not_rewrite_header(tmp_path: Path):
    sim, evb = _make_two_state_sim()
    csv = tmp_path / "gap.csv"
    r1 = EnergyGapReporter(csv, evb_system=evb,
                           mapping_lambda=1.0,
                           probe_hi_lambda=1.0, probe_lo_lambda=0.0,
                           sample_every_steps=5, timestep_ps=0.001)
    sim.reporters.append(r1); sim.step(10); r1.close(); sim.reporters.clear()

    n1 = len(csv.read_text().splitlines())

    # Reopen in append mode and add more rows
    sim2, evb2 = _make_two_state_sim()
    r2 = EnergyGapReporter(csv, evb_system=evb2,
                           mapping_lambda=1.0,
                           probe_hi_lambda=1.0, probe_lo_lambda=0.0,
                           sample_every_steps=5, timestep_ps=0.001,
                           append=True)
    sim2.reporters.append(r2); sim2.step(10); r2.close()

    lines = csv.read_text().splitlines()
    # Header + N1 data rows + more data rows; header appears exactly once.
    assert sum(1 for l in lines if l.startswith("step,time_ps")) == 1
    assert len(lines) > n1
