from __future__ import annotations

import math

import pytest

from evbopenmm.scaas import (
    build_q6_radial_boundary_parameters,
    q6_default_morse_depth,
    q6_default_morse_width,
    q6_radial_boundary_energy_kcal_mol,
)


def _reference_q6_effective_boundary_angstrom(
    *,
    solvent_radius_angstrom: float,
    temperature_kelvin: float,
    radial_force_kcal_mol_a2: float,
) -> float:
    kb_kcal_mol_k = 0.00198720425864083
    shift_angstrom = math.sqrt((kb_kcal_mol_k * float(temperature_kelvin)) / float(radial_force_kcal_mol_a2))
    return float(solvent_radius_angstrom) - shift_angstrom


def _reference_q6_radial_boundary_energy_kcal_mol(
    *,
    radius_angstrom: float,
    effective_boundary_angstrom: float,
    radial_force_kcal_mol_a2: float,
    morse_depth_kcal_mol: float,
    morse_width_per_angstrom: float,
) -> float:
    delta = float(radius_angstrom) - float(effective_boundary_angstrom)
    if delta > 0.0:
        return 0.5 * float(radial_force_kcal_mol_a2) * delta * delta - float(morse_depth_kcal_mol)
    exp_term = math.exp(float(morse_width_per_angstrom) * delta)
    return float(morse_depth_kcal_mol) * (exp_term * exp_term - 2.0 * exp_term)


def test_build_q6_radial_boundary_parameters_matches_manual_formula() -> None:
    params = build_q6_radial_boundary_parameters(
        solvent_radius_angstrom=25.0,
        temperature_kelvin=300.0,
        radial_force_kcal_mol_a2=60.0,
    )

    expected_r0 = _reference_q6_effective_boundary_angstrom(
        solvent_radius_angstrom=25.0,
        temperature_kelvin=300.0,
        radial_force_kcal_mol_a2=60.0,
    )
    expected_de = 0.26 * math.exp(-0.19 * (25.0 - 15.0)) + 0.74
    expected_alpha = 0.2 / (1.0 + math.exp(0.4 * (25.0 - 25.0))) + 0.3

    assert params.effective_boundary_angstrom == pytest.approx(expected_r0, rel=0.0, abs=1e-12)
    assert params.morse_depth_kcal_mol == pytest.approx(expected_de, rel=0.0, abs=1e-12)
    assert params.morse_width_per_angstrom == pytest.approx(expected_alpha, rel=0.0, abs=1e-12)
    assert params.morse_depth_kcal_mol == pytest.approx(q6_default_morse_depth(25.0), rel=0.0, abs=1e-12)
    assert params.morse_width_per_angstrom == pytest.approx(q6_default_morse_width(25.0), rel=0.0, abs=1e-12)


@pytest.mark.parametrize("radius_angstrom", (24.2, 24.8, 25.0, 25.3, 26.1))
def test_q6_radial_boundary_energy_matches_piecewise_reference(radius_angstrom: float) -> None:
    energy = q6_radial_boundary_energy_kcal_mol(
        radius_angstrom=radius_angstrom,
        effective_boundary_angstrom=24.75,
        radial_force_kcal_mol_a2=40.0,
        morse_depth_kcal_mol=0.85,
        morse_width_per_angstrom=0.31,
    )
    reference = _reference_q6_radial_boundary_energy_kcal_mol(
        radius_angstrom=radius_angstrom,
        effective_boundary_angstrom=24.75,
        radial_force_kcal_mol_a2=40.0,
        morse_depth_kcal_mol=0.85,
        morse_width_per_angstrom=0.31,
    )
    assert energy == pytest.approx(reference, rel=0.0, abs=1e-12)


def test_q6_radial_boundary_energy_is_continuous_at_effective_boundary() -> None:
    params = build_q6_radial_boundary_parameters(
        solvent_radius_angstrom=25.0,
        temperature_kelvin=300.0,
        radial_force_kcal_mol_a2=60.0,
    )
    r0 = params.effective_boundary_angstrom
    energy_at_boundary = q6_radial_boundary_energy_kcal_mol(
        radius_angstrom=r0,
        effective_boundary_angstrom=r0,
        radial_force_kcal_mol_a2=params.radial_force_kcal_mol_a2,
        morse_depth_kcal_mol=params.morse_depth_kcal_mol,
        morse_width_per_angstrom=params.morse_width_per_angstrom,
    )
    energy_inside = q6_radial_boundary_energy_kcal_mol(
        radius_angstrom=r0 - 1.0e-8,
        effective_boundary_angstrom=r0,
        radial_force_kcal_mol_a2=params.radial_force_kcal_mol_a2,
        morse_depth_kcal_mol=params.morse_depth_kcal_mol,
        morse_width_per_angstrom=params.morse_width_per_angstrom,
    )
    energy_outside = q6_radial_boundary_energy_kcal_mol(
        radius_angstrom=r0 + 1.0e-8,
        effective_boundary_angstrom=r0,
        radial_force_kcal_mol_a2=params.radial_force_kcal_mol_a2,
        morse_depth_kcal_mol=params.morse_depth_kcal_mol,
        morse_width_per_angstrom=params.morse_width_per_angstrom,
    )

    assert energy_at_boundary == pytest.approx(-params.morse_depth_kcal_mol, rel=0.0, abs=1e-12)
    assert energy_inside == pytest.approx(energy_at_boundary, rel=0.0, abs=1e-7)
    assert energy_outside == pytest.approx(energy_at_boundary, rel=0.0, abs=1e-7)
