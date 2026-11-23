from __future__ import annotations

from evbopenmm.scaas_contract import (
    OBSERVED_CUDA_LOCKSTEP_ENERGY_SPLIT_KJ_MOL,
    SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT,
    SCAAS_DIAGNOSTICS_PARITY_CONTRACT,
    SCAAS_REFERENCE_PARITY_CONTRACT,
    diagnostics_contract_failures,
    frame_summary_contract_failures,
    lockstep_contract_failures,
)


def test_reference_parity_contract_is_strict() -> None:
    assert SCAAS_REFERENCE_PARITY_CONTRACT.active_abs_tol == 1.0e-12
    assert SCAAS_REFERENCE_PARITY_CONTRACT.theta_target_abs_tol == 1.0e-12
    assert SCAAS_REFERENCE_PARITY_CONTRACT.theta_correction_abs_tol == 1.0e-12
    assert SCAAS_REFERENCE_PARITY_CONTRACT.theta_corr_state_abs_tol == 1.0e-12
    assert SCAAS_REFERENCE_PARITY_CONTRACT.theta_accumulator_abs_tol == 1.0e-12
    assert SCAAS_REFERENCE_PARITY_CONTRACT.bond_parameter_abs_tol == 1.0e-12


def test_cuda_lockstep_energy_tolerance_covers_documented_noise_margin() -> None:
    assert SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT.potential_energy_tol_kj_mol > OBSERVED_CUDA_LOCKSTEP_ENERGY_SPLIT_KJ_MOL
    assert SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT.effective_energy_tol_kj_mol > OBSERVED_CUDA_LOCKSTEP_ENERGY_SPLIT_KJ_MOL
    assert (
        SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT.reaction_coordinate_tol_kj_mol
        > OBSERVED_CUDA_LOCKSTEP_ENERGY_SPLIT_KJ_MOL
    )


def test_diagnostics_contract_requires_exact_counters_and_theta() -> None:
    failures = diagnostics_contract_failures(
        theta_max_abs_diff=SCAAS_DIAGNOSTICS_PARITY_CONTRACT.theta_corr_abs_tol_rad * 2.0,
        updates_equal=False,
        last_step_equal=False,
    )

    assert "theta_max_abs_diff" in failures
    assert "updates_equal" in failures
    assert "last_step_equal" in failures


def test_lockstep_contract_flags_energy_regression_beyond_margin() -> None:
    comparison = {
        "position_shape_equal": True,
        "velocity_shape_equal": True,
        "force_shape_equal": True,
        "position_component_max_abs_diff_nm": 0.0,
        "velocity_component_max_abs_diff_nm_ps": 0.0,
        "force_component_max_abs_diff_kj_mol_nm": 0.0,
        "theta_corr_max_abs_diff": 0.0,
        "potential_energy_abs_diff_kj_mol": SCAAS_CUDA_LOCKSTEP_TOLERANCE_CONTRACT.potential_energy_tol_kj_mol * 2.0,
        "effective_energy_abs_diff_kj_mol": 0.0,
        "reaction_coordinate_abs_diff_kj_mol": 0.0,
        "polarisation_updates_equal": True,
        "last_polarisation_update_step_equal": True,
    }

    failures = lockstep_contract_failures(comparison)

    assert failures == ["potential_energy_abs_diff_kj_mol"]


def test_frame_summary_contract_uses_same_energy_margin() -> None:
    summary = {
        "potential_energy_abs_diff_kj_mol": {"max": OBSERVED_CUDA_LOCKSTEP_ENERGY_SPLIT_KJ_MOL},
        "effective_energy_abs_diff_kj_mol": {"max": OBSERVED_CUDA_LOCKSTEP_ENERGY_SPLIT_KJ_MOL},
        "reaction_coordinate_abs_diff_kj_mol": {"max": OBSERVED_CUDA_LOCKSTEP_ENERGY_SPLIT_KJ_MOL},
        "force_component_max_abs_diff_kj_mol_nm": {"max": 0.0},
        "theta_corr_max_abs_diff": {"max": 0.0},
        "force_shape_equal_all": True,
        "polarisation_updates_equal_all": True,
        "last_polarisation_update_step_equal_all": True,
    }

    assert frame_summary_contract_failures(summary) == []
