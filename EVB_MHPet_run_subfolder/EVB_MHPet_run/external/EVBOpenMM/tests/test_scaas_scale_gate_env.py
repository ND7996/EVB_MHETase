from __future__ import annotations

import importlib.util
from pathlib import Path


def _load_scale_gate_module():
    module_path = Path(__file__).resolve().parents[1] / "tools" / "scaas" / "scale_device_kernel_gate.py"
    spec = importlib.util.spec_from_file_location("scale_device_kernel_gate", module_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Unable to import scale gate module from {module_path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)  # type: ignore[assignment]
    return module


def test_device_update_mode_default_clears_overrides_and_restores(monkeypatch) -> None:
    gate = _load_scale_gate_module()
    monkeypatch.setenv(gate.DISABLE_ENV_FLAG, "1")
    monkeypatch.setenv(gate.LEGACY_OPTIN_ENV_FLAG, "1")

    with gate.device_update_mode(False):
        assert gate.DISABLE_ENV_FLAG not in gate.os.environ
        assert gate.LEGACY_OPTIN_ENV_FLAG not in gate.os.environ

    assert gate.os.environ[gate.DISABLE_ENV_FLAG] == "1"
    assert gate.os.environ[gate.LEGACY_OPTIN_ENV_FLAG] == "1"


def test_device_update_mode_optin_sets_legacy_flag_and_restores(monkeypatch) -> None:
    gate = _load_scale_gate_module()
    monkeypatch.setenv(gate.DISABLE_ENV_FLAG, "1")
    monkeypatch.delenv(gate.LEGACY_OPTIN_ENV_FLAG, raising=False)

    with gate.device_update_mode(True):
        assert gate.DISABLE_ENV_FLAG not in gate.os.environ
        assert gate.os.environ[gate.LEGACY_OPTIN_ENV_FLAG] == "1"

    assert gate.os.environ[gate.DISABLE_ENV_FLAG] == "1"
    assert gate.LEGACY_OPTIN_ENV_FLAG not in gate.os.environ


def test_compare_parity_reports_contract_failures_for_theta_drift() -> None:
    gate = _load_scale_gate_module()

    comparison = gate.compare_parity(
        {
            "polarisation_updates": 4,
            "last_polarisation_update_step": 120,
            "theta_corr": (0.0, 0.0),
        },
        {
            "polarisation_updates": 4,
            "last_polarisation_update_step": 120,
            "theta_corr": (1.0e-3, 0.0),
        },
    )

    assert comparison["updates_equal"] is True
    assert comparison["last_step_equal"] is True
    assert comparison["tolerance_contract"]["within_contract"] is False
    assert "theta_max_abs_diff" in comparison["tolerance_contract"]["failures"]
