from __future__ import annotations

import importlib.util
from argparse import Namespace
from pathlib import Path


def _load_module():
    module_path = Path(__file__).resolve().parents[1] / "tools" / "scaas" / "validate_q6_parity.py"
    spec = importlib.util.spec_from_file_location("validate_q6_parity", module_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Unable to import validate_q6_parity module from {module_path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)  # type: ignore[assignment]
    return module


def test_compare_sampled_records_accepts_within_contract_noise() -> None:
    mod = _load_module()

    left = (
        {
            "step": 10,
            "potential_kj_mol": 1.0,
            "scaas_polarisation_kj_mol": 2.0,
            "shell_1_count": 4.0,
            "shell_1_mean_theta_deg": 45.0,
            "shell_1_mean_radius_nm": 1.2,
            "shell_1_theta_corr_deg": 0.0,
            "polarisation_updates": 1.0,
            "last_polarisation_update_step": 10.0,
        },
    )
    right = (
        {
            "step": 10,
            "potential_kj_mol": 1.011,
            "scaas_polarisation_kj_mol": 2.005,
            "shell_1_count": 4.0,
            "shell_1_mean_theta_deg": 45.0 + 5.0e-8,
            "shell_1_mean_radius_nm": 1.2 + 5.0e-8,
            "shell_1_theta_corr_deg": 0.0,
            "polarisation_updates": 1.0,
            "last_polarisation_update_step": 10.0,
        },
    )

    comparison = mod.compare_sampled_records(left, right)

    assert comparison["shared_steps"] == 1
    assert comparison["tolerance_contract"]["sampled_metrics"]["within_contract"] is True
    assert comparison["tolerance_contract"]["diagnostics"]["within_contract"] is True


def test_compare_sampled_records_flags_shell_count_and_theta_corr_regressions() -> None:
    mod = _load_module()

    left = (
        {
            "step": 10,
            "shell_1_count": 4.0,
            "shell_1_theta_corr_deg": 0.0,
            "polarisation_updates": 1.0,
            "last_polarisation_update_step": 10.0,
        },
    )
    right = (
        {
            "step": 10,
            "shell_1_count": 5.0,
            "shell_1_theta_corr_deg": 1.0e-3,
            "polarisation_updates": 1.0,
            "last_polarisation_update_step": 10.0,
        },
    )

    comparison = mod.compare_sampled_records(left, right)

    assert comparison["tolerance_contract"]["sampled_metrics"]["within_contract"] is False
    assert "shell_1_count" in comparison["tolerance_contract"]["sampled_metrics"]["failures"]
    assert comparison["tolerance_contract"]["diagnostics"]["within_contract"] is False
    assert "theta_max_abs_diff" in comparison["tolerance_contract"]["diagnostics"]["failures"]


def test_resolve_matrix_execution_mode_auto_prefers_lockstep_for_verlet() -> None:
    mod = _load_module()
    args = Namespace(matrix_execution_mode="auto", integrator_kind="verlet")

    mode = mod.resolve_matrix_execution_mode(args, matrix_mode=True)

    assert mode == "lockstep"


def test_resolve_matrix_execution_mode_auto_falls_back_to_independent_for_langevin() -> None:
    mod = _load_module()
    args = Namespace(matrix_execution_mode="auto", integrator_kind="langevin")

    mode = mod.resolve_matrix_execution_mode(args, matrix_mode=True)

    assert mode == "independent"


def test_resolve_matrix_execution_mode_non_matrix_forces_independent() -> None:
    mod = _load_module()
    args = Namespace(matrix_execution_mode="shared_start", integrator_kind="verlet")

    mode = mod.resolve_matrix_execution_mode(args, matrix_mode=False)

    assert mode == "independent"


def test_select_reference_platform_prefers_reference_label() -> None:
    mod = _load_module()

    reference = mod._select_reference_platform(("CPU", "Reference", "CUDA"))

    assert reference == "Reference"


def test_summarize_lockstep_frame_differences_tracks_contract() -> None:
    mod = _load_module()

    summary = mod.summarize_lockstep_frame_differences(
        (
            {
                "step": 10,
                "position_shape_equal": True,
                "position_component_max_abs_diff_nm": 0.0,
                "velocity_shape_equal": True,
                "velocity_component_max_abs_diff_nm_ps": 0.0,
                "force_shape_equal": True,
                "force_component_max_abs_diff_kj_mol_nm": 0.0,
                "force_component_mean_abs_diff_kj_mol_nm": 0.0,
                "force_component_rms_diff_kj_mol_nm": 0.0,
                "force_atom_norm_max_abs_diff_kj_mol_nm": 0.0,
                "force_atom_norm_mean_abs_diff_kj_mol_nm": 0.0,
                "potential_energy_abs_diff_kj_mol": 1.0e-3,
                "effective_energy_abs_diff_kj_mol": 1.0e-3,
                "reaction_coordinate_abs_diff_kj_mol": 1.0e-3,
                "theta_corr_max_abs_diff": 0.0,
                "theta_corr_mean_abs_diff": 0.0,
                "polarisation_updates_equal": True,
                "last_polarisation_update_step_equal": True,
            },
        )
    )

    assert summary["frame_count"] == 1
    assert summary["tolerance_contract"]["within_contract"] is True
    assert summary["first_divergent_frame"] is None


def test_summarize_lockstep_frame_differences_reports_first_divergent_frame() -> None:
    mod = _load_module()

    summary = mod.summarize_lockstep_frame_differences(
        (
            {
                "step": 10,
                "position_shape_equal": True,
                "position_component_max_abs_diff_nm": 0.0,
                "velocity_shape_equal": True,
                "velocity_component_max_abs_diff_nm_ps": 0.0,
                "force_shape_equal": True,
                "force_component_max_abs_diff_kj_mol_nm": 0.0,
                "force_component_mean_abs_diff_kj_mol_nm": 0.0,
                "force_component_rms_diff_kj_mol_nm": 0.0,
                "force_atom_norm_max_abs_diff_kj_mol_nm": 0.0,
                "force_atom_norm_mean_abs_diff_kj_mol_nm": 0.0,
                "potential_energy_abs_diff_kj_mol": 0.0,
                "effective_energy_abs_diff_kj_mol": 0.0,
                "reaction_coordinate_abs_diff_kj_mol": 0.0,
                "theta_corr_max_abs_diff": 0.0,
                "theta_corr_mean_abs_diff": 0.0,
                "polarisation_updates_equal": True,
                "last_polarisation_update_step_equal": True,
            },
            {
                "step": 11,
                "position_shape_equal": True,
                "position_component_max_abs_diff_nm": 0.0,
                "velocity_shape_equal": True,
                "velocity_component_max_abs_diff_nm_ps": 0.0,
                "force_shape_equal": True,
                "force_component_max_abs_diff_kj_mol_nm": 1.0,
                "force_component_mean_abs_diff_kj_mol_nm": 0.1,
                "force_component_rms_diff_kj_mol_nm": 0.2,
                "force_atom_norm_max_abs_diff_kj_mol_nm": 0.3,
                "force_atom_norm_mean_abs_diff_kj_mol_nm": 0.1,
                "potential_energy_abs_diff_kj_mol": 0.0,
                "effective_energy_abs_diff_kj_mol": 0.0,
                "reaction_coordinate_abs_diff_kj_mol": 0.0,
                "theta_corr_max_abs_diff": 0.0,
                "theta_corr_mean_abs_diff": 0.0,
                "polarisation_updates_equal": True,
                "last_polarisation_update_step_equal": True,
            },
        )
    )

    assert summary["tolerance_contract"]["within_contract"] is False
    assert summary["first_divergent_frame"] is not None
    assert summary["first_divergent_frame"]["step"] == 11
    assert "force_component_max_abs_diff_kj_mol_nm" in summary["first_divergent_frame"]["failures"]
