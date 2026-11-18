from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np

from evbopenmm.scaas_contract import SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT


def _load_module():
    module_path = Path(__file__).resolve().parents[1] / "tools" / "scaas" / "lockstep_device_update_divergence.py"
    spec = importlib.util.spec_from_file_location("lockstep_device_update_divergence", module_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Unable to import lockstep module from {module_path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)  # type: ignore[assignment]
    return module


def test_vector_diff_stats_reports_expected_values() -> None:
    mod = _load_module()
    left = np.asarray(((1.0, 0.0, -1.0), (2.0, -2.0, 0.5)))
    right = np.asarray(((0.0, 0.0, -2.0), (1.0, -1.0, 0.5)))

    stats = mod._vector_diff_stats(left, right)

    assert stats["shape_equal"] is True
    assert stats["component_max_abs_diff"] == 1.0
    assert stats["component_mean_abs_diff"] == 2.0 / 3.0
    assert stats["component_rms_diff"] == np.sqrt(2.0 / 3.0)
    assert stats["atom_norm_max_abs_diff"] == np.sqrt(2.0)
    assert stats["atom_norm_mean_abs_diff"] == np.sqrt(2.0)


def test_snapshot_difference_includes_position_velocity_force_metrics() -> None:
    mod = _load_module()
    left = {
        "step": 7,
        "positions_nm": np.asarray(((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))),
        "velocities_nm_ps": np.asarray(((0.5, 0.0, 0.0), (0.0, 0.0, 0.0))),
        "forces_kj_mol_nm": np.asarray(((1.0, 2.0, 3.0), (0.0, 1.0, 0.0))),
        "potential_energy_kj_mol": 10.0,
        "effective_energy_kj_mol": 11.0,
        "reaction_coordinate_kj_mol": -2.0,
        "diagnostics": {
            "polarisation_updates": 5,
            "last_polarisation_update_step": 7,
            "theta_corr": (0.2, -0.1),
        },
    }
    right = {
        "step": 7,
        "positions_nm": np.asarray(((0.0, 0.0, 0.0), (1.1, 1.0, 1.0))),
        "velocities_nm_ps": np.asarray(((0.0, 0.0, 0.0), (0.0, 0.0, 0.0))),
        "forces_kj_mol_nm": np.asarray(((1.0, 2.0, 2.0), (0.0, 1.0, 0.0))),
        "potential_energy_kj_mol": 10.5,
        "effective_energy_kj_mol": 11.5,
        "reaction_coordinate_kj_mol": -1.0,
        "diagnostics": {
            "polarisation_updates": 5,
            "last_polarisation_update_step": 7,
            "theta_corr": (0.3, -0.05),
        },
    }

    diff = mod._snapshot_difference(left, right)

    assert diff["step"] == 7
    assert diff["position_component_max_abs_diff_nm"] == 0.10000000000000009
    assert diff["velocity_component_max_abs_diff_nm_ps"] == 0.5
    assert diff["force_component_max_abs_diff_kj_mol_nm"] == 1.0
    assert diff["potential_energy_abs_diff_kj_mol"] == 0.5
    assert diff["effective_energy_abs_diff_kj_mol"] == 0.5
    assert diff["reaction_coordinate_abs_diff_kj_mol"] == 1.0
    assert diff["theta_corr_max_abs_diff"] == 0.09999999999999998
    assert diff["polarisation_updates_equal"] is True
    assert diff["last_polarisation_update_step_equal"] is True


def test_detect_divergence_reports_threshold_breakers() -> None:
    mod = _load_module()

    class Args:
        position_tol_nm = 1.0e-3
        velocity_tol_nm_ps = 1.0e-3
        force_component_tol_kj_mol_nm = 1.0e-3
        theta_tol_rad = float(SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT.theta_tol_rad)
        potential_energy_tol_kj_mol = float(SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT.potential_energy_tol_kj_mol)
        effective_energy_tol_kj_mol = float(SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT.effective_energy_tol_kj_mol)
        reaction_coordinate_tol_kj_mol = float(
            SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT.reaction_coordinate_tol_kj_mol
        )

    comparison = {
        "position_shape_equal": True,
        "velocity_shape_equal": True,
        "force_shape_equal": True,
        "position_component_max_abs_diff_nm": 2.0e-3,
        "velocity_component_max_abs_diff_nm_ps": 0.0,
        "force_component_max_abs_diff_kj_mol_nm": 2.0e-3,
        "theta_corr_max_abs_diff": 0.0,
        "potential_energy_abs_diff_kj_mol": 0.02,
        "effective_energy_abs_diff_kj_mol": 0.0,
        "reaction_coordinate_abs_diff_kj_mol": 0.0,
        "polarisation_updates_equal": False,
        "last_polarisation_update_step_equal": True,
    }

    reasons = mod._detect_divergence(comparison, Args())

    assert "position_component_max_abs_diff_nm" in reasons
    assert "force_component_max_abs_diff_kj_mol_nm" in reasons
    assert "potential_energy_abs_diff_kj_mol" in reasons
    assert "polarisation_updates_equal" in reasons


def test_detect_divergence_allows_documented_energy_only_noise_margin() -> None:
    mod = _load_module()

    class Args:
        position_tol_nm = float(SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT.position_tol_nm)
        velocity_tol_nm_ps = float(SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT.velocity_tol_nm_ps)
        force_component_tol_kj_mol_nm = float(SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT.force_component_tol_kj_mol_nm)
        theta_tol_rad = float(SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT.theta_tol_rad)
        potential_energy_tol_kj_mol = float(SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT.potential_energy_tol_kj_mol)
        effective_energy_tol_kj_mol = float(SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT.effective_energy_tol_kj_mol)
        reaction_coordinate_tol_kj_mol = float(
            SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT.reaction_coordinate_tol_kj_mol
        )

    comparison = {
        "position_shape_equal": True,
        "velocity_shape_equal": True,
        "force_shape_equal": True,
        "position_component_max_abs_diff_nm": 0.0,
        "velocity_component_max_abs_diff_nm_ps": 0.0,
        "force_component_max_abs_diff_kj_mol_nm": 0.0,
        "theta_corr_max_abs_diff": 0.0,
        "potential_energy_abs_diff_kj_mol": 0.01171875,
        "effective_energy_abs_diff_kj_mol": 0.01171875,
        "reaction_coordinate_abs_diff_kj_mol": 0.01171875,
        "polarisation_updates_equal": True,
        "last_polarisation_update_step_equal": True,
    }

    reasons = mod._detect_divergence(comparison, Args())

    assert reasons == []


def test_named_scalar_abs_diffs_reports_per_key_and_max() -> None:
    mod = _load_module()

    diffs = mod._named_scalar_abs_diffs(
        {"a": 1.0, "b": -2.0},
        {"a": 1.25, "b": -1.5},
    )

    assert diffs == {"a": 0.25, "b": 0.5}
    assert mod._max_named_scalar_abs_diff(diffs) == 0.5
