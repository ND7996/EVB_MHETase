from __future__ import annotations

import importlib.util
import math
from pathlib import Path

import numpy as np


def _load_module():
    module_path = Path(__file__).resolve().parents[1] / "tools" / "scaas" / "compare_device_update_shared_trajectory.py"
    spec = importlib.util.spec_from_file_location("compare_device_update_shared_trajectory", module_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Unable to import shared trajectory compare module from {module_path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)  # type: ignore[assignment]
    return module


def test_frame_difference_reports_expected_scalar_and_theta_diffs() -> None:
    mod = _load_module()
    left = {
        "step": 12,
        "potential_energy_kj_mol": 3.0,
        "effective_energy_kj_mol": 5.0,
        "reaction_coordinate_kj_mol": -2.0,
        "forces_kj_mol_nm": np.asarray(((1.0, 0.0, -1.0), (2.0, -2.0, 0.5))),
        "diagnostics": {
            "polarisation_updates": 4,
            "last_polarisation_update_step": 12,
            "theta_corr": (0.1, -0.2),
        },
    }
    right = {
        "step": 12,
        "potential_energy_kj_mol": 2.5,
        "effective_energy_kj_mol": 7.5,
        "reaction_coordinate_kj_mol": -1.0,
        "forces_kj_mol_nm": np.asarray(((0.0, 0.0, -2.0), (1.0, -1.0, 0.5))),
        "diagnostics": {
            "polarisation_updates": 4,
            "last_polarisation_update_step": 12,
            "theta_corr": (0.15, -0.1),
        },
    }

    diff = mod._frame_difference(left, right)

    assert diff["step"] == 12
    assert diff["potential_energy_abs_diff_kj_mol"] == 0.5
    assert diff["effective_energy_abs_diff_kj_mol"] == 2.5
    assert diff["reaction_coordinate_abs_diff_kj_mol"] == 1.0
    assert diff["force_shape_equal"] is True
    assert diff["force_component_max_abs_diff_kj_mol_nm"] == 1.0
    assert diff["force_component_mean_abs_diff_kj_mol_nm"] == 2.0 / 3.0
    assert diff["force_component_rms_diff_kj_mol_nm"] == math.sqrt(2.0 / 3.0)
    assert diff["force_atom_norm_max_abs_diff_kj_mol_nm"] == math.sqrt(2.0)
    assert diff["force_atom_norm_mean_abs_diff_kj_mol_nm"] == math.sqrt(2.0)
    assert diff["theta_corr_max_abs_diff"] == 0.1
    assert diff["theta_corr_mean_abs_diff"] == 0.075
    assert diff["polarisation_updates_equal"] is True
    assert diff["last_polarisation_update_step_equal"] is True


def test_summarize_frame_differences_accumulates_stats() -> None:
    mod = _load_module()
    summary = mod._summarize_frame_differences(
        (
            {
                "step": 11,
                "potential_energy_abs_diff_kj_mol": 1.0,
                "effective_energy_abs_diff_kj_mol": 2.0,
                "reaction_coordinate_abs_diff_kj_mol": 3.0,
                "force_shape_equal": True,
                "force_component_max_abs_diff_kj_mol_nm": 0.5,
                "force_component_mean_abs_diff_kj_mol_nm": 0.25,
                "force_component_rms_diff_kj_mol_nm": 0.3,
                "force_atom_norm_max_abs_diff_kj_mol_nm": 1.5,
                "force_atom_norm_mean_abs_diff_kj_mol_nm": 1.0,
                "theta_corr_max_abs_diff": 0.2,
                "theta_corr_mean_abs_diff": 0.1,
                "polarisation_updates_equal": True,
                "last_polarisation_update_step_equal": True,
            },
            {
                "step": 12,
                "potential_energy_abs_diff_kj_mol": 3.0,
                "effective_energy_abs_diff_kj_mol": 4.0,
                "reaction_coordinate_abs_diff_kj_mol": 5.0,
                "force_shape_equal": True,
                "force_component_max_abs_diff_kj_mol_nm": 1.5,
                "force_component_mean_abs_diff_kj_mol_nm": 0.75,
                "force_component_rms_diff_kj_mol_nm": 0.9,
                "force_atom_norm_max_abs_diff_kj_mol_nm": 2.5,
                "force_atom_norm_mean_abs_diff_kj_mol_nm": 2.0,
                "theta_corr_max_abs_diff": 0.4,
                "theta_corr_mean_abs_diff": 0.3,
                "polarisation_updates_equal": False,
                "last_polarisation_update_step_equal": True,
            },
        )
    )

    assert summary["frame_count"] == 2
    assert summary["potential_energy_abs_diff_kj_mol"]["mean"] == 2.0
    assert summary["effective_energy_abs_diff_kj_mol"]["max"] == 4.0
    assert summary["reaction_coordinate_abs_diff_kj_mol"]["min"] == 3.0
    assert summary["force_shape_equal_all"] is True
    assert summary["force_component_max_abs_diff_kj_mol_nm"]["mean"] == 1.0
    assert summary["force_component_mean_abs_diff_kj_mol_nm"]["max"] == 0.75
    assert summary["force_component_rms_diff_kj_mol_nm"]["min"] == 0.3
    assert summary["force_atom_norm_max_abs_diff_kj_mol_nm"]["max"] == 2.5
    assert summary["force_atom_norm_mean_abs_diff_kj_mol_nm"]["mean"] == 1.5
    assert summary["theta_corr_max_abs_diff"]["mean"] == 0.30000000000000004
    assert summary["theta_corr_mean_abs_diff"]["max"] == 0.3
    assert summary["polarisation_updates_equal_all"] is False
    assert summary["last_polarisation_update_step_equal_all"] is True
    assert summary["final_frame"]["step"] == 12
    assert summary["tolerance_contract"]["within_contract"] is False
    assert "polarisation_updates_equal_all" in summary["tolerance_contract"]["failures"]


def test_summarize_frame_differences_skips_nonfinite_scalars() -> None:
    mod = _load_module()
    summary = mod._summarize_frame_differences(
        (
            {
                "step": 1,
                "potential_energy_abs_diff_kj_mol": math.nan,
                "effective_energy_abs_diff_kj_mol": 1.5,
                "reaction_coordinate_abs_diff_kj_mol": math.nan,
                "force_shape_equal": True,
                "force_component_max_abs_diff_kj_mol_nm": 0.2,
                "force_component_mean_abs_diff_kj_mol_nm": math.nan,
                "force_component_rms_diff_kj_mol_nm": 0.1,
                "force_atom_norm_max_abs_diff_kj_mol_nm": 0.3,
                "force_atom_norm_mean_abs_diff_kj_mol_nm": math.nan,
                "theta_corr_max_abs_diff": 0.2,
                "theta_corr_mean_abs_diff": math.nan,
                "polarisation_updates_equal": True,
                "last_polarisation_update_step_equal": True,
            },
        )
    )

    assert summary["potential_energy_abs_diff_kj_mol"]["count"] == 0
    assert summary["effective_energy_abs_diff_kj_mol"]["mean"] == 1.5
    assert summary["reaction_coordinate_abs_diff_kj_mol"]["max"] is None
    assert summary["force_shape_equal_all"] is True
    assert summary["force_component_max_abs_diff_kj_mol_nm"]["mean"] == 0.2
    assert summary["force_component_mean_abs_diff_kj_mol_nm"]["count"] == 0
    assert summary["force_component_rms_diff_kj_mol_nm"]["mean"] == 0.1
    assert summary["force_atom_norm_max_abs_diff_kj_mol_nm"]["mean"] == 0.3
    assert summary["force_atom_norm_mean_abs_diff_kj_mol_nm"]["count"] == 0
    assert summary["theta_corr_max_abs_diff"]["mean"] == 0.2
    assert summary["theta_corr_mean_abs_diff"]["count"] == 0
    assert summary["tolerance_contract"]["within_contract"] is False
