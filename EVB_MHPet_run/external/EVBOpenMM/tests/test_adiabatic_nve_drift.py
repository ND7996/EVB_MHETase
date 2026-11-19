"""NVE energy-drift regression on the SN2 gas-phase adiabatic surface.

The Hellmann–Feynman force used by the adiabatic CustomIntegrator is
analytically conservative — total energy ``E_total = KE + E_-`` should be
preserved by velocity-Verlet up to floating-point and finite-timestep
errors. This test runs a short NVE trajectory on the SN2 gas fixture and
asserts that the linear drift of ``E_total`` is well below 0.5 kJ/mol/ps,
the threshold agreed in the A4 plan.

The full empirical sweep (0.5 / 1.0 / 2.0 fs, 5 ps each) is run by
``tools/adiabatic/nve_drift_benchmark.py`` and written up in
``docs/sn2_adiabatic_drift_benchmark.md``. This file is the in-CI
regression — it skips gracefully when CUDA is not available.
"""

from __future__ import annotations

import math
from pathlib import Path

import openmm
import pytest
from openmm import app, unit

from evbopenmm import EVBSystem
from evbopenmm.prep import PreparedBundle
from evbopenmm.sampling import build_nve_adiabatic_integrator

from _sn2_morse import SN2_MORSE_PARAMETERS


_FIXTURE_DIR = Path(__file__).resolve().parent / "fixtures" / "sn2" / "gas"


def _cuda_available() -> bool:
    return any(
        openmm.Platform.getPlatform(i).getName() == "CUDA"
        for i in range(openmm.Platform.getNumPlatforms())
    )


def _load_sn2_gas_evb() -> EVBSystem:
    bundle = PreparedBundle.from_parameter_bundle_json(
        _FIXTURE_DIR / "parameter_bundle.json",
        base_dir=_FIXTURE_DIR,
    )
    return EVBSystem.from_prepared_bundle(
        bundle, reactive_morse_parameters=SN2_MORSE_PARAMETERS
    )


def _read_e_minus_kj(integrator: openmm.CustomIntegrator) -> float:
    e_u = float(integrator.getGlobalVariableByName("E_U"))
    e_s1 = float(integrator.getGlobalVariableByName("E_S1"))
    e_s2 = float(integrator.getGlobalVariableByName("E_S2"))
    denom = float(integrator.getGlobalVariableByName("denom"))
    alpha = float(integrator.getGlobalVariableByName("alpha_kj"))
    return 0.5 * ((e_u + e_s1) + (e_u + e_s2) + alpha - denom)


def _linear_slope(times: list[float], values: list[float]) -> float:
    n = len(times)
    if n < 2:
        raise ValueError("At least two samples required for a slope estimate.")
    sum_t = sum(times)
    sum_e = sum(values)
    sum_tt = sum(t * t for t in times)
    sum_te = sum(t * e for t, e in zip(times, values))
    denom = n * sum_tt - sum_t * sum_t
    if denom == 0.0:
        raise ValueError("Degenerate time array (zero variance).")
    return (n * sum_te - sum_t * sum_e) / denom


@pytest.mark.skipif(not _cuda_available(), reason="CUDA platform unavailable")
def test_nve_energy_drift_below_threshold_at_half_fs() -> None:
    """At dt=0.5 fs the adiabatic NVE total energy should be near-conserved.

    Sampled over ~2 ps with E_total = KE + E_-. A 0.5 kJ/mol/ps linear-drift
    threshold catches obvious bugs (sign errors, stale-force reuse, missed
    constraint correction) while staying loose enough to survive the
    floating-point noise of a 6-atom NVE on CUDA.
    """

    evb = _load_sn2_gas_evb()
    masks = evb._adiabatic_force_group_masks()
    timestep_fs = 0.5
    n_steps = 4000  # 2 ps
    sample_stride = 200  # every 100 fs -> 20 samples
    coupling_amplitude_kj_mol = 20.0  # ≈5 kcal/mol H12
    diabatic_offset_kj_mol = 0.0

    integrator = build_nve_adiabatic_integrator(
        timestep=timestep_fs * unit.femtosecond,
        force_group_masks=masks,
        coupling_amplitude_kj_mol=coupling_amplitude_kj_mol,
        coupling_width_per_kj2_mol2=0.0,
        diabatic_offset_kj_mol=diabatic_offset_kj_mol,
    )
    topology = evb._modellers[evb._evb_system_source_state].topology
    simulation = app.Simulation(
        topology,
        evb._evb_system_scaffold,
        integrator,
        openmm.Platform.getPlatformByName("CUDA"),
    )
    simulation.context.setPositions(evb.evb_initial_positions)
    # Minimise on a single diabatic surface — minimising at λ_1=λ_2=1 finds
    # an unphysical V_1+V_2-V_shared minimum (mid-reactive geometry) and
    # poisons the dynamics. Then switch to λ=(1, 1) for adiabatic mixing.
    evb._apply_indicator_lambdas(
        simulation.context, active_state=evb._evb_system_source_state
    )
    simulation.minimizeEnergy(maxIterations=200)
    full_indicator = {state: 1.0 for state in evb.state_names}
    evb._apply_context_lambdas(simulation.context, full_indicator)
    simulation.context.setVelocitiesToTemperature(300.0 * unit.kelvin, 1234)

    times_ps: list[float] = []
    e_total: list[float] = []
    for sample_idx in range(n_steps // sample_stride):
        simulation.step(sample_stride)
        ke = float(
            simulation.context.getState(getEnergy=True)
            .getKineticEnergy()
            .value_in_unit(unit.kilojoules_per_mole)
        )
        e_minus = _read_e_minus_kj(integrator)
        times_ps.append((sample_idx + 1) * sample_stride * timestep_fs * 1e-3)
        e_total.append(ke + e_minus)

    drift_kj_mol_per_ps = _linear_slope(times_ps, e_total)
    mean_e = sum(e_total) / len(e_total)
    rms_fluct = math.sqrt(
        sum((e - mean_e) ** 2 for e in e_total) / max(len(e_total) - 1, 1)
    )

    # The 0.5 kJ/mol/ps threshold is the regression bar. The natural drift
    # at 0.5 fs is typically several orders of magnitude smaller; we keep the
    # threshold loose so the test is robust to platform numerics.
    assert abs(drift_kj_mol_per_ps) < 0.5, (
        f"NVE drift {drift_kj_mol_per_ps:.4f} kJ/mol/ps exceeds the 0.5 kJ/mol/ps "
        f"threshold (mean E={mean_e:.2f} kJ/mol, rms fluctuation {rms_fluct:.3f} kJ/mol)."
    )
