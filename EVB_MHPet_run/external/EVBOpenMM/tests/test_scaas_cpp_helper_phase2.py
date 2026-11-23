from __future__ import annotations

import ctypes
from pathlib import Path

from evbopenmm import _scaas_cpp


def test_candidate_plugin_libraries_honors_explicit_env(monkeypatch) -> None:
    explicit = "/tmp/nonexistent_scaas_plugin.so"
    monkeypatch.setenv("EVBOPENMM_SCAAS_PLUGIN_LIBRARY", explicit)
    candidates = _scaas_cpp.candidate_plugin_libraries()
    assert candidates[0] == Path(explicit)


def test_find_plugin_library_prefers_active_environment_over_repo_build(monkeypatch, tmp_path) -> None:
    env_plugins = tmp_path / "env_plugins"
    env_plugins.mkdir()
    repo_root = tmp_path / "repo"
    repo_plugin_dir = repo_root / "build" / "scaas-plugin"
    repo_plugin_dir.mkdir(parents=True)

    env_plugin = env_plugins / "libOpenMMSCAAS.so"
    repo_plugin = repo_plugin_dir / "libOpenMMSCAAS.so"
    env_plugin.write_bytes(b"env")
    repo_plugin.write_bytes(b"repo")

    monkeypatch.delenv("EVBOPENMM_SCAAS_PLUGIN_LIBRARY", raising=False)
    monkeypatch.delenv("EVBOPENMM_SCAAS_PLUGIN_DIR", raising=False)
    monkeypatch.setattr(_scaas_cpp, "_environment_plugin_directories", lambda: (env_plugins,))
    monkeypatch.setattr(_scaas_cpp, "_environment_library_directories", lambda: ())
    monkeypatch.setattr(_scaas_cpp, "_repo_root", lambda: repo_root)

    assert _scaas_cpp.find_plugin_library() == env_plugin


def test_find_plugin_library_uses_openmm_default_plugins_directory(monkeypatch, tmp_path) -> None:
    default_plugins = tmp_path / "openmm-default" / "plugins"
    default_plugins.mkdir(parents=True)
    plugin_path = default_plugins / "libOpenMMSCAAS.so"
    plugin_path.write_bytes(b"default")

    repo_root = tmp_path / "repo"
    repo_plugin_dir = repo_root / "build" / "scaas-plugin"
    repo_plugin_dir.mkdir(parents=True)
    (repo_plugin_dir / "libOpenMMSCAAS.so").write_bytes(b"repo")

    monkeypatch.delenv("EVBOPENMM_SCAAS_PLUGIN_LIBRARY", raising=False)
    monkeypatch.delenv("EVBOPENMM_SCAAS_PLUGIN_DIR", raising=False)
    monkeypatch.delenv("OPENMM_PLUGIN_DIR", raising=False)
    monkeypatch.setattr(_scaas_cpp, "_default_openmm_plugin_directory", lambda: default_plugins)
    monkeypatch.setattr(_scaas_cpp, "_repo_root", lambda: repo_root)

    assert _scaas_cpp.find_plugin_library() == plugin_path


def test_probe_reports_missing_library(monkeypatch, tmp_path) -> None:
    missing = tmp_path / "no_plugin_here.so"
    monkeypatch.setenv("EVBOPENMM_SCAAS_PLUGIN_LIBRARY", str(missing))
    ok, reason = _scaas_cpp.probe_scaas_plugin()
    assert ok is False
    assert "not found" in reason.lower()


class _FakeForceWithGlobals:
    def __init__(self, names_and_values: list[tuple[str, float]]) -> None:
        self._names_and_values = list(names_and_values)

    def getNumGlobalParameters(self) -> int:
        return len(self._names_and_values)

    def getGlobalParameterName(self, index: int) -> str:
        return self._names_and_values[index][0]

    def getGlobalParameterDefaultValue(self, index: int) -> float:
        return self._names_and_values[index][1]


def test_derive_charge_correction_diagnostics_from_force_globals() -> None:
    force = _FakeForceWithGlobals(
        [
            ("scaas_update_interval", 100.0),
            ("scaas_charge_correction", 1.0),
        ]
    )

    payload = _scaas_cpp._derive_charge_correction_diagnostics(
        force=force,
        report_count=250000,
        last_step=350000,
    )

    assert payload["charge_correction_enabled"] is True
    assert payload["update_interval_steps"] == 100
    assert payload["charge_correction_updates"] == 3500
    assert payload["last_charge_correction_update_step"] == 350000


def test_derive_charge_correction_diagnostics_handles_disabled_correction() -> None:
    force = _FakeForceWithGlobals(
        [
            ("scaas_update_interval", 100.0),
            ("scaas_charge_correction", 0.0),
        ]
    )

    payload = _scaas_cpp._derive_charge_correction_diagnostics(
        force=force,
        report_count=250000,
        last_step=350000,
    )

    assert payload["charge_correction_enabled"] is False
    assert payload["charge_correction_updates"] == 0
    assert payload["last_charge_correction_update_step"] is None


def test_reference_updater_probe_returns_status_and_reason() -> None:
    ok, reason = _scaas_cpp.probe_reference_updater()
    assert isinstance(ok, bool)
    assert isinstance(reason, str)
    assert len(reason) > 0


def test_bulk_parameter_updater_probe_returns_status_and_reason() -> None:
    ok, reason = _scaas_cpp.probe_bulk_parameter_updater()
    assert isinstance(ok, bool)
    assert isinstance(reason, str)
    assert len(reason) > 0


def test_cuda_native_runtime_probe_returns_status_and_reason() -> None:
    ok, reason = _scaas_cpp.probe_cuda_native_runtime()
    assert isinstance(ok, bool)
    assert isinstance(reason, str)
    assert len(reason) > 0


def test_cuda_native_runtime_trigger_probe_returns_status_and_reason() -> None:
    ok, reason = _scaas_cpp.probe_cuda_native_runtime_trigger()
    assert isinstance(ok, bool)
    assert isinstance(reason, str)
    assert len(reason) > 0


def test_trigger_cuda_native_runtime_update_invokes_ctypes_entrypoint(monkeypatch) -> None:
    force = object()
    context = object()
    captured: dict[str, object] = {}

    def fake_fn(force_ptr, context_ptr, step_value):
        captured["force_ptr"] = force_ptr
        captured["context_ptr"] = context_ptr
        captured["step_value"] = step_value
        return 0

    def fake_ptr(obj):
        if obj is force:
            return ctypes.c_void_p(101)
        if obj is context:
            return ctypes.c_void_p(202)
        raise AssertionError("unexpected object passed to SWIG pointer helper")

    monkeypatch.setattr(_scaas_cpp, "probe_cuda_native_runtime_trigger", lambda: (True, "ok"))
    monkeypatch.setattr(_scaas_cpp, "_get_cuda_runtime_trigger_update_function", lambda: fake_fn)
    monkeypatch.setattr(_scaas_cpp, "_as_void_pointer_from_swig", fake_ptr)

    _scaas_cpp.trigger_cuda_native_runtime_update(force=force, context=context, step=77)

    assert captured["force_ptr"].value == 101
    assert captured["context_ptr"].value == 202
    assert captured["step_value"].value == 77


def test_trigger_cuda_native_runtime_update_raises_for_missing_registration(monkeypatch) -> None:
    monkeypatch.setattr(_scaas_cpp, "probe_cuda_native_runtime_trigger", lambda: (True, "ok"))
    monkeypatch.setattr(_scaas_cpp, "_get_cuda_runtime_trigger_update_function", lambda: (lambda *_args: 2))
    monkeypatch.setattr(_scaas_cpp, "_as_void_pointer_from_swig", lambda _obj: ctypes.c_void_p(1))

    try:
        _scaas_cpp.trigger_cuda_native_runtime_update(force=object(), context=object(), step=5)
    except RuntimeError as exc:
        assert "not registered" in str(exc).lower()
    else:
        raise AssertionError("expected trigger helper to raise for unregistered runtime")
