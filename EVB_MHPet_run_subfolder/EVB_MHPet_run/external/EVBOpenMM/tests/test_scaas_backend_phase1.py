from __future__ import annotations

import openmm
import pytest

from evbopenmm.scaas import (
    CppSCAASBackendController,
    SCAASConfig,
    SCAASRuntime,
    _is_charge_correction_update_step,
    build_scaas_backend_controller,
    resolve_scaas_backend,
    summarize_runtime,
)


def _minimal_runtime(*, backend_name: str = "cpp") -> SCAASRuntime:
    config = SCAASConfig(
        center_nm=(0.0, 0.0, 0.0),
        solvent_radius_nm=1.8,
        temperature_kelvin=300.0,
        shell_radius_nm=1.5,
        shell_force_kj_mol_nm2=100.0,
        excluded_force_kj_mol_nm2=200.0,
        radial_force_kj_mol_nm2=600.0,
        morse_depth_kj_mol=3.0,
        morse_width_per_nm=3.0,
        polarisation_enabled=False,
        charge_correction_enabled=False,
        polarisation_force_kj_mol_rad2=0.0,
        pol_update_steps=100,
        water_density_per_a3=0.0334,
        water_dipole_ea=0.49,
        dielectric_constant=78.4,
        solvent_residue_names=("HOH",),
    )
    return SCAASRuntime(
        config=config,
        solvent_molecules=tuple(),
        shells=tuple(),
        radial_force=openmm.CustomExternalForce("0"),
        shell_fix_force=None,
        polarisation_force=None,
        excluded_atom_indices=tuple(),
        shell_atom_indices=tuple(),
        frozen_atom_indices=tuple(),
        backend_name=backend_name,
    )


@pytest.mark.parametrize("backend_name", ("python", "auto", "legacy"))
def test_resolve_backend_rejects_removed_public_values(backend_name: str) -> None:
    with pytest.raises(ValueError, match="only accepts 'cpp'"):
        resolve_scaas_backend(backend_name)


def test_resolve_backend_cpp_raises_when_unavailable(monkeypatch) -> None:
    monkeypatch.setattr(
        "evbopenmm.scaas.is_scaas_cpp_backend_available",
        lambda: (False, "mock_unavailable"),
    )
    with pytest.raises(NotImplementedError):
        resolve_scaas_backend("cpp")


def test_resolve_backend_cpp_when_available(monkeypatch) -> None:
    monkeypatch.setattr(
        "evbopenmm.scaas.is_scaas_cpp_backend_available",
        lambda: (True, "mock_available"),
    )
    resolution = resolve_scaas_backend("cpp")
    assert resolution.selected_backend == "cpp"
    assert resolution.used_fallback is False


@pytest.mark.parametrize("backend_name", ("python", "auto", "legacy"))
def test_backend_controller_factory_rejects_removed_public_values(backend_name: str) -> None:
    with pytest.raises(ValueError, match="only accepts 'cpp'"):
        build_scaas_backend_controller(backend_name)


def test_summarize_runtime_includes_backend_and_extra_diagnostics() -> None:
    runtime = _minimal_runtime(backend_name="cpp")
    payload = summarize_runtime(runtime, extra_diagnostics={"polarisation_updates": 7})
    assert payload["enabled"] is True
    assert payload["backend"] == "cpp"
    assert payload["polarisation_updates"] == 7


def test_charge_correction_update_step_helper_respects_interval() -> None:
    assert _is_charge_correction_update_step(
        step=100,
        update_correction=True,
        charge_correction=True,
        update_interval=100,
        shell_count=3,
    ) is True
    assert _is_charge_correction_update_step(
        step=101,
        update_correction=True,
        charge_correction=True,
        update_interval=100,
        shell_count=3,
    ) is False
    assert _is_charge_correction_update_step(
        step=100,
        update_correction=False,
        charge_correction=True,
        update_interval=100,
        shell_count=3,
    ) is False


class _FakePlatform:
    def __init__(self, name: str) -> None:
        self._name = name

    def getName(self) -> str:
        return self._name


class _FakeContext:
    def __init__(self, *, platform_name: str) -> None:
        self._platform = _FakePlatform(platform_name)
        self._parameters = {"scaas_enable": 1.0}

    def getPlatform(self):
        return self._platform

    def getParameter(self, name: str) -> float:
        if name not in self._parameters:
            raise KeyError(name)
        return float(self._parameters[name])

    def setParameter(self, name: str, value: float) -> None:
        self._parameters[name] = float(value)


class _FakeSimulation:
    def __init__(self, *, system: object, platform_name: str) -> None:
        self.system = system
        self.context = _FakeContext(platform_name=platform_name)
        self.reporters: list[object] = []
        self.currentStep = 0


def _runtime_with_polarization() -> SCAASRuntime:
    runtime = _minimal_runtime(backend_name="cpp")
    runtime.config = SCAASConfig(
        center_nm=runtime.config.center_nm,
        solvent_radius_nm=runtime.config.solvent_radius_nm,
        temperature_kelvin=runtime.config.temperature_kelvin,
        shell_radius_nm=runtime.config.shell_radius_nm,
        shell_force_kj_mol_nm2=runtime.config.shell_force_kj_mol_nm2,
        excluded_force_kj_mol_nm2=runtime.config.excluded_force_kj_mol_nm2,
        radial_force_kj_mol_nm2=runtime.config.radial_force_kj_mol_nm2,
        morse_depth_kj_mol=runtime.config.morse_depth_kj_mol,
        morse_width_per_nm=runtime.config.morse_width_per_nm,
        polarisation_enabled=True,
        charge_correction_enabled=False,
        polarisation_force_kj_mol_rad2=10.0,
        pol_update_steps=20,
        water_density_per_a3=runtime.config.water_density_per_a3,
        water_dipole_ea=runtime.config.water_dipole_ea,
        dielectric_constant=runtime.config.dielectric_constant,
        solvent_residue_names=runtime.config.solvent_residue_names,
    )
    force = openmm.CustomCompoundBondForce(3, "0")
    force.addGlobalParameter("scaas_enable", 1.0)
    force.addPerBondParameter("active")
    force.addPerBondParameter("theta_target")
    force.addPerBondParameter("theta_corr")
    runtime.polarisation_force = force
    return runtime


def test_cpp_backend_prefers_native_cuda_runtime_when_registered(monkeypatch) -> None:
    import evbopenmm._scaas_cpp as _scaas_cpp

    runtime = _runtime_with_polarization()
    simulation = _FakeSimulation(system=object(), platform_name="CUDA")
    controller = CppSCAASBackendController()

    monkeypatch.setattr(_scaas_cpp, "probe_cuda_native_runtime", lambda: (True, "ok"))
    monkeypatch.setattr(_scaas_cpp, "is_cuda_native_runtime_registered", lambda force: True)
    monkeypatch.setattr(
        _scaas_cpp,
        "get_cuda_native_runtime_diagnostics",
        lambda force: {"polarisation_updates": 3, "theta_corr": (0.1,), "profiling": {"compute_stage": "native"}},
    )

    controller.attach(simulation, runtime=runtime, evb_scaffold=simulation.system, initialize=False)
    assert simulation.reporters == []
    diagnostics = controller.diagnostics(simulation)
    assert diagnostics["polarisation_updates"] == 3
    assert diagnostics["profiling"]["compute_stage"] == "native"


def test_cpp_backend_falls_back_to_reporter_when_native_not_registered(monkeypatch) -> None:
    import evbopenmm._scaas_cpp as _scaas_cpp

    runtime = _runtime_with_polarization()
    simulation = _FakeSimulation(system=object(), platform_name="CUDA")
    controller = CppSCAASBackendController()

    monkeypatch.setattr(_scaas_cpp, "probe_cuda_native_runtime", lambda: (True, "ok"))
    monkeypatch.setattr(_scaas_cpp, "is_cuda_native_runtime_registered", lambda force: False)

    controller.attach(simulation, runtime=runtime, evb_scaffold=simulation.system, initialize=False)
    assert len(simulation.reporters) == 1
