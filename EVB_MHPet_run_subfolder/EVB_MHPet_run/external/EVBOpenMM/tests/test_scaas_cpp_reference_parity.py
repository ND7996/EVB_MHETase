from __future__ import annotations

import numpy as np
import openmm
import pytest

from evbopenmm import _scaas_cpp
from evbopenmm.scaas_contract import SCAAS_REFERENCE_PARITY_CONTRACT
from evbopenmm.scaas import (
    SCAASShellDefinition,
    SCAASWaterMolecule,
    _compute_polarization_update_python,
)


def _sample_geometry(case: str) -> tuple[np.ndarray, tuple[SCAASWaterMolecule, ...], tuple[SCAASShellDefinition, ...], tuple[float, float, float]]:
    molecules = (
        SCAASWaterMolecule(oxygen_index=0, hydrogen1_index=1, hydrogen2_index=2, residue_name="HOH", residue_id=1),
        SCAASWaterMolecule(oxygen_index=3, hydrogen1_index=4, hydrogen2_index=5, residue_name="HOH", residue_id=2),
        SCAASWaterMolecule(oxygen_index=6, hydrogen1_index=7, hydrogen2_index=8, residue_name="HOH", residue_id=3),
    )
    if case == "baseline":
        positions_nm = np.array(
            [
                [0.95, 0.00, 0.00],
                [1.02, 0.06, 0.00],
                [1.02, -0.06, 0.00],
                [1.25, 0.15, 0.05],
                [1.32, 0.20, 0.09],
                [1.32, 0.10, 0.01],
                [0.70, -0.10, 0.00],
                [0.77, -0.04, 0.03],
                [0.77, -0.16, -0.03],
            ],
            dtype=np.float64,
        )
        shells = (
            SCAASShellDefinition(index=1, outer_radius_nm=1.8, thickness_nm=0.3, cstb=0.15),
            SCAASShellDefinition(index=2, outer_radius_nm=1.2, thickness_nm=0.3, cstb=-0.10),
        )
        center_nm = (0.0, 0.0, 0.0)
    elif case == "shifted_center":
        positions_nm = np.array(
            [
                [0.62, 0.18, 0.02],
                [0.69, 0.24, 0.05],
                [0.69, 0.12, -0.01],
                [1.08, 0.42, 0.12],
                [1.15, 0.47, 0.15],
                [1.15, 0.36, 0.08],
                [1.36, -0.05, 0.10],
                [1.44, 0.00, 0.13],
                [1.43, -0.11, 0.06],
            ],
            dtype=np.float64,
        )
        shells = (
            SCAASShellDefinition(index=1, outer_radius_nm=1.7, thickness_nm=0.25, cstb=0.20),
            SCAASShellDefinition(index=2, outer_radius_nm=1.25, thickness_nm=0.25, cstb=-0.05),
        )
        center_nm = (0.15, 0.10, 0.0)
    elif case == "tie_break":
        positions_nm = np.array(
            [
                [1.00, 0.00, 0.00],
                [1.07, 0.06, 0.00],
                [1.07, -0.06, 0.00],
                [0.00, 1.00, 0.00],
                [0.06, 1.07, 0.00],
                [-0.06, 1.07, 0.00],
                [-1.00, 0.00, 0.00],
                [-1.07, 0.06, 0.00],
                [-1.07, -0.06, 0.00],
            ],
            dtype=np.float64,
        )
        shells = (
            SCAASShellDefinition(index=1, outer_radius_nm=1.6, thickness_nm=0.4, cstb=0.10),
        )
        center_nm = (0.0, 0.0, 0.0)
    else:
        raise ValueError(f"Unknown geometry case '{case}'.")
    return positions_nm, molecules, shells, center_nm


@pytest.mark.parametrize("geometry_case", ["baseline", "shifted_center", "tie_break"])
@pytest.mark.parametrize("update_correction", [False, True])
@pytest.mark.parametrize(
    ("charge_correction", "step", "update_interval"),
    [
        (False, 5, 10),
        (True, 10, 10),
        (True, 25, 5),
    ],
)
def test_cpp_reference_update_matches_python(
    geometry_case: str,
    update_correction: bool,
    charge_correction: bool,
    step: int,
    update_interval: int,
) -> None:
    ok, reason = _scaas_cpp.probe_reference_updater()
    if not ok:
        pytest.skip(f"native reference updater unavailable: {reason}")

    positions_nm, molecules, shells, center_nm = _sample_geometry(geometry_case)

    theta_corr_start = np.linspace(0.05, -0.02, num=len(shells), dtype=np.float64)
    theta_acc_start = np.linspace(0.30, -0.10, num=len(shells), dtype=np.float64)

    active_py, targets_py, corrections_py, theta_corr_py, theta_acc_py = _compute_polarization_update_python(
        positions_nm=positions_nm,
        molecules=molecules,
        shells=shells,
        center_nm=center_nm,
        update_correction=update_correction,
        charge_correction=charge_correction,
        step=step,
        update_interval=update_interval,
        theta_corr=theta_corr_start.tolist(),
        theta_corr_accumulator=theta_acc_start.tolist(),
    )

    theta_corr_cpp = np.array(theta_corr_start, copy=True)
    theta_acc_cpp = np.array(theta_acc_start, copy=True)
    active_cpp, targets_cpp, corrections_cpp = _scaas_cpp.run_reference_update(
        positions_nm=positions_nm,
        oxygen_indices=np.array([mol.oxygen_index for mol in molecules], dtype=np.int32),
        hydrogen1_indices=np.array([mol.hydrogen1_index for mol in molecules], dtype=np.int32),
        hydrogen2_indices=np.array([mol.hydrogen2_index for mol in molecules], dtype=np.int32),
        shell_outer_radius_nm=np.array([shell.outer_radius_nm for shell in shells], dtype=np.float64),
        shell_thickness_nm=np.array([shell.thickness_nm for shell in shells], dtype=np.float64),
        shell_cstb=np.array([shell.cstb for shell in shells], dtype=np.float64),
        center_nm=center_nm,
        update_correction=update_correction,
        charge_correction=charge_correction,
        step=step,
        update_interval=update_interval,
        theta_corr=theta_corr_cpp,
        theta_corr_accumulator=theta_acc_cpp,
    )

    np.testing.assert_allclose(
        active_cpp,
        np.asarray(active_py),
        rtol=0.0,
        atol=float(SCAAS_REFERENCE_PARITY_CONTRACT.active_abs_tol),
    )
    np.testing.assert_allclose(
        targets_cpp,
        np.asarray(targets_py),
        rtol=0.0,
        atol=float(SCAAS_REFERENCE_PARITY_CONTRACT.theta_target_abs_tol),
    )
    np.testing.assert_allclose(
        corrections_cpp,
        np.asarray(corrections_py),
        rtol=0.0,
        atol=float(SCAAS_REFERENCE_PARITY_CONTRACT.theta_correction_abs_tol),
    )
    np.testing.assert_allclose(
        theta_corr_cpp,
        np.asarray(theta_corr_py),
        rtol=0.0,
        atol=float(SCAAS_REFERENCE_PARITY_CONTRACT.theta_corr_state_abs_tol),
    )
    np.testing.assert_allclose(
        theta_acc_cpp,
        np.asarray(theta_acc_py),
        rtol=0.0,
        atol=float(SCAAS_REFERENCE_PARITY_CONTRACT.theta_accumulator_abs_tol),
    )


def _make_test_polarization_force(molecules: tuple[SCAASWaterMolecule, ...]) -> openmm.CustomCompoundBondForce:
    force = openmm.CustomCompoundBondForce(3, "active * 0.5 * k * (theta - theta0 - theta_corr)^2")
    force.addPerBondParameter("active")
    force.addPerBondParameter("theta0")
    force.addPerBondParameter("theta_corr")
    force.addGlobalParameter("k", 1.0)
    for molecule in molecules:
        force.addBond(
            (molecule.oxygen_index, molecule.hydrogen1_index, molecule.hydrogen2_index),
            (0.0, 0.0, 0.0),
        )
    return force


def test_bulk_set_polarization_bonds_matches_python_loop() -> None:
    ok, reason = _scaas_cpp.probe_bulk_parameter_updater()
    if not ok:
        pytest.skip(f"native bulk updater unavailable: {reason}")

    _, molecules, _, _ = _sample_geometry("baseline")
    n_molecules = len(molecules)
    oxygen = np.array([molecule.oxygen_index for molecule in molecules], dtype=np.int32)
    h1 = np.array([molecule.hydrogen1_index for molecule in molecules], dtype=np.int32)
    h2 = np.array([molecule.hydrogen2_index for molecule in molecules], dtype=np.int32)
    active = np.array([1.0, 0.0, 1.0], dtype=np.float64)
    targets = np.array([0.15, 0.0, 0.45], dtype=np.float64)
    corrections = np.array([0.02, 0.0, -0.03], dtype=np.float64)

    force_python = _make_test_polarization_force(molecules)
    force_cpp = _make_test_polarization_force(molecules)

    for bond_idx, molecule in enumerate(molecules):
        force_python.setBondParameters(
            bond_idx,
            (molecule.oxygen_index, molecule.hydrogen1_index, molecule.hydrogen2_index),
            (float(active[bond_idx]), float(targets[bond_idx]), float(corrections[bond_idx])),
        )

    _scaas_cpp.run_bulk_set_polarization_bonds(
        force=force_cpp,
        oxygen_indices=oxygen,
        hydrogen1_indices=h1,
        hydrogen2_indices=h2,
        active=active,
        targets=targets,
        corrections=corrections,
    )

    assert force_cpp.getNumBonds() == n_molecules
    for bond_idx in range(n_molecules):
        particles_py, params_py = force_python.getBondParameters(bond_idx)
        particles_cpp, params_cpp = force_cpp.getBondParameters(bond_idx)
        assert tuple(int(value) for value in particles_cpp) == tuple(int(value) for value in particles_py)
        np.testing.assert_allclose(
            np.asarray(params_cpp),
            np.asarray(params_py),
            rtol=0.0,
            atol=float(SCAAS_REFERENCE_PARITY_CONTRACT.bond_parameter_abs_tol),
        )
