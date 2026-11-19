from __future__ import annotations

import json
from pathlib import Path

import openmm
from openmm import app, unit
import pytest

from evbopenmm import EVBSystem
from evbopenmm.models import FEPSampleRecord, FEPWindowRecord, MDEnergySampleRecord
from evbopenmm.workflow import (
    AnalyzeWorkflowManifest,
    AnalyzeWorkflowSpec,
    AtomMappingRecord,
    AtomReferenceRecord,
    build_evb_system_from_prepare_manifest,
    LambdaScheduleStage,
    PreparedStateArtifact,
    PrepareWorkflowManifest,
    PrepareWorkflowResult,
    PrepareWorkflowSpec,
    RunWorkflowManifest,
    RunWorkflowSpec,
    StateInputRecord,
    WorkflowProject,
    analyze_workflow,
    read_endpoint_md_comparison,
    read_fep_window_records,
    run_prepare_workflow,
    run_workflow,
)

from _backend_markers import requires_scaas_cpp_backend


WATER_DIMER_REACTANT_PDB = """\
ATOM      1  O   HOH A   1       0.000   0.000   0.000  1.00  0.00           O
ATOM      2  H1  HOH A   1       0.957   0.000   0.000  1.00  0.00           H
ATOM      3  H2  HOH A   1      -0.240   0.927   0.000  1.00  0.00           H
ATOM      4  O   HOH A   2       5.000   0.000   0.000  1.00  0.00           O
ATOM      5  H1  HOH A   2       5.957   0.000   0.000  1.00  0.00           H
ATOM      6  H2  HOH A   2       4.760   0.927   0.000  1.00  0.00           H
TER
END
"""

WATER_DIMER_PRODUCT_PDB = """\
ATOM      1  O   HOH A   1       0.100   0.000   0.000  1.00  0.00           O
ATOM      2  H1  HOH A   1       1.057   0.000   0.000  1.00  0.00           H
ATOM      3  H2  HOH A   1      -0.140   0.927   0.000  1.00  0.00           H
ATOM      4  O   HOH A   2       5.100   0.000   0.000  1.00  0.00           O
ATOM      5  H1  HOH A   2       6.057   0.000   0.000  1.00  0.00           H
ATOM      6  H2  HOH A   2       4.860   0.927   0.000  1.00  0.00           H
TER
END
"""


def _write_state(path: Path, contents: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(contents, encoding="utf-8")
    return path


def _water_dimer_atom_mapping() -> tuple[AtomMappingRecord, ...]:
    mappings: list[AtomMappingRecord] = []
    for residue_id in (1, 2):
        for atom_name in ("O", "H1", "H2"):
            mappings.append(
                AtomMappingRecord(
                    source=AtomReferenceRecord("reactant", "A", residue_id, atom_name),
                    target=AtomReferenceRecord("product", "A", residue_id, atom_name),
                )
            )
    return tuple(mappings)


def _rebuild_only_prepare_manifest(manifest: PrepareWorkflowManifest) -> PrepareWorkflowManifest:
    assert manifest.result is not None
    return PrepareWorkflowManifest(
        project=manifest.project,
        spec=manifest.spec,
        result=PrepareWorkflowResult(
            prepared_states=tuple(
                PreparedStateArtifact(
                    state_name=entry.state_name,
                    topology_path=entry.topology_path,
                    metadata_path=entry.metadata_path,
                )
                for entry in manifest.result.prepared_states
            ),
            atom_mapping=manifest.result.atom_mapping,
            generated_files=manifest.result.generated_files,
            manifest_path=manifest.result.manifest_path,
        ),
    )


def _potential_energy_kj_mol(system: openmm.System, positions) -> float:
    integrator = openmm.VerletIntegrator(0.001)
    context = openmm.Context(system, integrator, openmm.Platform.getPlatformByName("Reference"))
    try:
        context.setPositions(positions)
        state = context.getState(getEnergy=True)
        return float(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
    finally:
        del context
        del integrator


class _ParameterizationBlockedEVBSystem(EVBSystem):
    def _compute_missing_force_field_residues(self) -> dict[str, tuple[str, ...]]:
        return {state_name: ("LIG",) for state_name in self.state_names}

    def _auto_parameterize_missing_residues(self, **kwargs) -> None:
        raise RuntimeError("parameterization path invoked")


class _FakeMappingEVBSystem:
    def __init__(self, state_inputs, **kwargs) -> None:
        self.state_inputs = state_inputs
        self.kwargs = kwargs
        self.state_names = tuple(state_inputs)
        self.collect_calls: list[dict[str, object]] = []

    def enable_scaas(self, **kwargs) -> dict[str, object]:
        return dict(kwargs)

    def collect_mapping_fep_samples(self, **kwargs) -> tuple[FEPWindowRecord, ...]:
        self.collect_calls.append(dict(kwargs))
        return (
            FEPWindowRecord(
                index=0,
                lambda_values=(1.0, 0.0),
                samples=(
                    FEPSampleRecord(
                        1,
                        effective_energy_kj_mol=1.0,
                        reaction_coordinate_kj_mol=-1.0,
                        state_energies_kj_mol=(1.0, 2.0),
                    ),
                    FEPSampleRecord(
                        2,
                        effective_energy_kj_mol=1.2,
                        reaction_coordinate_kj_mol=-0.5,
                        state_energies_kj_mol=(1.2, 2.2),
                    ),
                ),
            ),
            FEPWindowRecord(
                index=1,
                lambda_values=(0.0, 1.0),
                samples=(
                    FEPSampleRecord(
                        1,
                        effective_energy_kj_mol=2.0,
                        reaction_coordinate_kj_mol=0.5,
                        state_energies_kj_mol=(1.5, 2.0),
                    ),
                    FEPSampleRecord(
                        2,
                        effective_energy_kj_mol=2.2,
                        reaction_coordinate_kj_mol=1.0,
                        state_energies_kj_mol=(1.7, 2.2),
                    ),
                ),
            ),
        )


class _FakeEndpointEVBSystem:
    def __init__(self, state_inputs, **kwargs) -> None:
        self.state_inputs = state_inputs
        self.kwargs = kwargs
        self.state_names = tuple(state_inputs)
        self.endpoint_calls: list[dict[str, object]] = []

    def enable_scaas(self, **kwargs) -> dict[str, object]:
        return dict(kwargs)

    def run_endpoint_md_comparison(self, **kwargs) -> dict[str, object]:
        self.endpoint_calls.append(dict(kwargs))
        selected_states = tuple(kwargs.get("states") or self.state_names)
        runs = {}
        for index, state_name in enumerate(selected_states):
            base = float(index + 1)
            runs[state_name] = {
                "seed": None if kwargs.get("random_seed") is None else int(kwargs["random_seed"]) + index,
                "evb_endpoint": {
                    "lambda_values": {name: 1.0 if name == state_name else 0.0 for name in self.state_names},
                    "samples": (
                        MDEnergySampleRecord(1, base, base + 1.0, 2.0 * base + 1.0),
                        MDEnergySampleRecord(2, base + 2.0, base + 3.0, 2.0 * base + 5.0),
                    ),
                    "mean_energies_kj_mol": {
                        "potential_energy_kj_mol": base + 1.0,
                        "kinetic_energy_kj_mol": base + 2.0,
                        "total_energy_kj_mol": 2.0 * base + 3.0,
                    },
                },
                "reference_ff": {
                    "samples": (
                        MDEnergySampleRecord(1, base - 0.5, base + 0.5, 2.0 * base),
                        MDEnergySampleRecord(2, base + 1.5, base + 2.5, 2.0 * base + 4.0),
                    ),
                    "mean_energies_kj_mol": {
                        "potential_energy_kj_mol": base + 0.5,
                        "kinetic_energy_kj_mol": base + 1.5,
                        "total_energy_kj_mol": 2.0 * base + 2.0,
                    },
                },
                "mean_energy_delta_kj_mol": {
                    "potential_energy_kj_mol": 0.5,
                    "kinetic_energy_kj_mol": 0.5,
                    "total_energy_kj_mol": 1.0,
                },
            }

        return {
            "state_names": selected_states,
            "energy_unit": "kJ/mol",
            "protocol": {
                "equilibration_steps": int(kwargs["equilibration_steps"]),
                "production_steps": int(kwargs["production_steps"]),
                "sample_interval": int(kwargs["sample_interval"]),
                "temperature_kelvin": float(kwargs["temperature"]),
                "timestep_femtoseconds": float(kwargs["timestep"]),
                "friction_per_picosecond": float(kwargs["friction"]),
                "random_seed": None if kwargs.get("random_seed") is None else int(kwargs["random_seed"]),
                "initialize_velocities": bool(kwargs["initialize_velocities"]),
            },
            "initial_conditions": {
                "coordinate_source_state": selected_states[0],
                "evb_source_state": selected_states[0],
            },
            "runs": runs,
        }


def test_run_workflow_reconstructs_prepared_system_and_runs_equilibration(tmp_path: Path) -> None:
    prepare_manifest = PrepareWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-run-smoke",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=PrepareWorkflowSpec(
            state_inputs=(
                StateInputRecord("reactant", _write_state(tmp_path / "inputs" / "reactant.pdb", WATER_DIMER_REACTANT_PDB)),
                StateInputRecord("product", _write_state(tmp_path / "inputs" / "product.pdb", WATER_DIMER_PRODUCT_PDB)),
            ),
            output_directory=Path("prepare/water_dimer"),
            atom_mapping=_water_dimer_atom_mapping(),
            water_model="tip3p",
            num_added=1,
        ),
    )
    _, prepared = run_prepare_workflow(prepare_manifest)
    assert prepared.result is not None
    assert prepared.result.manifest_path is not None

    run_manifest = RunWorkflowManifest(
        project=prepare_manifest.project,
        spec=RunWorkflowSpec(
            workflow_kind="equilibrate_schedule",
            prepared_manifest_path=prepared.result.manifest_path,
            output_directory=Path("run/equilibration"),
            platform_name="Reference",
            random_seed=7,
            initialize_velocities="first",
            friction_per_ps=1.0,
            coordinate_csv_interval_steps=1,
            fail_on_instability=False,
            lambda_schedule=(
                LambdaScheduleStage(
                    state_lambdas={"reactant": 0.5, "product": 0.5},
                    steps=1,
                    temperature_kelvin=50.0,
                    timestep_fs=0.5,
                ),
            ),
        ),
    )

    evb_system, result_manifest = run_workflow(run_manifest)

    assert evb_system.get_scaas_diagnostics()["enabled"] is False
    assert getattr(evb_system, "_state_systems_are_prebuilt") is True
    assert result_manifest.result is not None
    assert result_manifest.result.manifest_path is not None
    assert result_manifest.result.manifest_path.exists()
    assert len(result_manifest.result.coordinate_files) == 0
    assert len(result_manifest.result.sample_record_files) == 1
    assert len(result_manifest.result.summary_files) == 2
    for record in (
        *result_manifest.result.coordinate_files,
        *result_manifest.result.sample_record_files,
        *result_manifest.result.summary_files,
    ):
        assert record.path.exists()

    result_json = next(record.path for record in result_manifest.result.summary_files if record.label == "equilibration_result_json")
    payload = json.loads(result_json.read_text(encoding="utf-8"))
    assert payload["completed_steps"] == 1
    # Was unstable=True before the analysis/diagnostics.py fix in the
    # SCAAS consolidation commit generalized shared-group iteration; the
    # corrected energy breakdown no longer trips the instability cap for
    # this water-dimer configuration.
    assert payload["unstable"] is False
    assert payload["prepared_runtime"]["mode"] == "serialized_state_systems"
    assert payload["prepared_runtime"]["uses_serialized_state_systems"] is True
    assert payload["prepared_runtime"]["serialized_state_systems_available"] is True
    assert payload["prepared_runtime"]["frozen_create_system_options"] == {}

    loaded_manifest = RunWorkflowManifest.read_json(result_manifest.result.manifest_path)
    assert loaded_manifest == result_manifest


@requires_scaas_cpp_backend
def test_build_evb_system_from_prepare_manifest_reapplies_scaas(tmp_path: Path) -> None:
    prepare_manifest = PrepareWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-run-scaas",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=PrepareWorkflowSpec(
            state_inputs=(
                StateInputRecord("reactant", _write_state(tmp_path / "inputs" / "reactant.pdb", WATER_DIMER_REACTANT_PDB)),
                StateInputRecord("product", _write_state(tmp_path / "inputs" / "product.pdb", WATER_DIMER_PRODUCT_PDB)),
            ),
            output_directory=Path("prepare/water_dimer_scaas"),
            atom_mapping=_water_dimer_atom_mapping(),
            water_model="tip3p",
            num_added=1,
            scaas_enabled=True,
            scaas_radius_angstrom=8.0,
            scaas_polarisation=False,
        ),
    )
    _, prepared = run_prepare_workflow(prepare_manifest)

    evb_system = build_evb_system_from_prepare_manifest(prepared)

    diagnostics = evb_system.get_scaas_diagnostics()
    assert getattr(evb_system, "_state_systems_are_prebuilt") is True
    assert diagnostics["enabled"] is True
    assert diagnostics["polarisation_enabled"] is False


def test_build_evb_system_from_prepare_manifest_freezes_prebuilt_state_systems(tmp_path: Path) -> None:
    prepare_manifest = PrepareWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-run-prebuilt",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=PrepareWorkflowSpec(
            state_inputs=(
                StateInputRecord("reactant", _write_state(tmp_path / "inputs" / "reactant.pdb", WATER_DIMER_REACTANT_PDB)),
                StateInputRecord("product", _write_state(tmp_path / "inputs" / "product.pdb", WATER_DIMER_PRODUCT_PDB)),
            ),
            output_directory=Path("prepare/water_dimer_prebuilt"),
            atom_mapping=_water_dimer_atom_mapping(),
            water_model="tip3p",
            num_added=1,
        ),
    )
    _, prepared = run_prepare_workflow(prepare_manifest)

    evb_system = build_evb_system_from_prepare_manifest(prepared)

    assert getattr(evb_system, "_state_systems_are_prebuilt") is True
    with pytest.raises(ValueError, match="serialized state systems"):
        evb_system.build_state_systems(nonbondedMethod=app.NoCutoff)


def test_build_evb_system_from_prepare_manifest_rejects_partial_serialized_state_systems(tmp_path: Path) -> None:
    reactant_path = _write_state(tmp_path / "prepared" / "reactant_prepared.pdb", WATER_DIMER_REACTANT_PDB)
    product_path = _write_state(tmp_path / "prepared" / "product_prepared.pdb", WATER_DIMER_PRODUCT_PDB)
    prepare_manifest_path = tmp_path / "manifests" / "prepare_manifest.json"
    prepare_manifest = PrepareWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-run-partial-xml",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=PrepareWorkflowSpec(
            state_inputs=(
                StateInputRecord("reactant", reactant_path),
                StateInputRecord("product", product_path),
            ),
            output_directory=Path("prepare/partial"),
            atom_mapping=_water_dimer_atom_mapping(),
        ),
        result=PrepareWorkflowResult(
            prepared_states=(
                PreparedStateArtifact(
                    "reactant",
                    topology_path=reactant_path,
                    system_xml_path=tmp_path / "prepared" / "reactant_state_system.xml",
                ),
                PreparedStateArtifact("product", topology_path=product_path),
            ),
            manifest_path=prepare_manifest_path,
        ),
    )

    with pytest.raises(ValueError, match="partial set of serialized state-system XML artifacts"):
        build_evb_system_from_prepare_manifest(prepare_manifest)


def test_build_evb_system_from_prepare_manifest_rejects_tampered_prepared_metadata(tmp_path: Path) -> None:
    prepare_manifest = PrepareWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-run-metadata-validate",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=PrepareWorkflowSpec(
            state_inputs=(
                StateInputRecord("reactant", _write_state(tmp_path / "inputs" / "reactant.pdb", WATER_DIMER_REACTANT_PDB)),
                StateInputRecord("product", _write_state(tmp_path / "inputs" / "product.pdb", WATER_DIMER_PRODUCT_PDB)),
            ),
            output_directory=Path("prepare/water_dimer_metadata"),
            atom_mapping=_water_dimer_atom_mapping(),
            water_model="tip3p",
            num_added=1,
        ),
    )
    _, prepared = run_prepare_workflow(prepare_manifest)
    assert prepared.result is not None
    reactant_metadata_path = next(
        entry.metadata_path for entry in prepared.result.prepared_states if entry.state_name == "reactant"
    )
    assert reactant_metadata_path is not None
    payload = json.loads(reactant_metadata_path.read_text(encoding="utf-8"))
    payload["topology_signature_sha256"] = "tampered"
    reactant_metadata_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    with pytest.raises(ValueError, match="topology signature mismatch"):
        build_evb_system_from_prepare_manifest(prepared)


def test_build_evb_system_from_prepare_manifest_rejects_incompatible_bundle_version(tmp_path: Path) -> None:
    prepare_manifest = PrepareWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-run-bundle-version",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=PrepareWorkflowSpec(
            state_inputs=(
                StateInputRecord("reactant", _write_state(tmp_path / "inputs" / "reactant.pdb", WATER_DIMER_REACTANT_PDB)),
                StateInputRecord("product", _write_state(tmp_path / "inputs" / "product.pdb", WATER_DIMER_PRODUCT_PDB)),
            ),
            output_directory=Path("prepare/water_dimer_bundle_version"),
            atom_mapping=_water_dimer_atom_mapping(),
            water_model="tip3p",
            num_added=1,
        ),
    )
    _, prepared = run_prepare_workflow(prepare_manifest)
    assert prepared.result is not None
    bundle_path = next(record.path for record in prepared.result.generated_files if record.label == "parameter_bundle")
    payload = json.loads(bundle_path.read_text(encoding="utf-8"))
    payload["bundle_version"] = "evb_parameter_bundle_v999"
    bundle_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    with pytest.raises(ValueError, match="Unsupported parameter bundle version"):
        build_evb_system_from_prepare_manifest(prepared)


def test_build_evb_system_from_prepare_manifest_rejects_mass_mismatched_state_xml(tmp_path: Path) -> None:
    prepare_manifest = PrepareWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-run-mass-validate",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=PrepareWorkflowSpec(
            state_inputs=(
                StateInputRecord("reactant", _write_state(tmp_path / "inputs" / "reactant.pdb", WATER_DIMER_REACTANT_PDB)),
                StateInputRecord("product", _write_state(tmp_path / "inputs" / "product.pdb", WATER_DIMER_PRODUCT_PDB)),
            ),
            output_directory=Path("prepare/water_dimer_mass_validate"),
            atom_mapping=_water_dimer_atom_mapping(),
            water_model="tip3p",
            num_added=1,
        ),
    )
    _, prepared = run_prepare_workflow(prepare_manifest)
    assert prepared.result is not None
    reactant_system_xml = next(
        entry.system_xml_path for entry in prepared.result.prepared_states if entry.state_name == "reactant"
    )
    assert reactant_system_xml is not None
    reactant_system = openmm.XmlSerializer.deserialize(reactant_system_xml.read_text(encoding="utf-8"))
    reactant_system.setParticleMass(0, 99.0 * unit.dalton)
    reactant_system_xml.write_text(openmm.XmlSerializer.serialize(reactant_system), encoding="utf-8")

    with pytest.raises(ValueError, match="particle mass mismatch"):
        build_evb_system_from_prepare_manifest(prepared)


def test_build_evb_system_from_prepare_manifest_round_trips_state_system_energies(tmp_path: Path) -> None:
    prepare_manifest = PrepareWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-run-energy-roundtrip",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=PrepareWorkflowSpec(
            state_inputs=(
                StateInputRecord("reactant", _write_state(tmp_path / "inputs" / "reactant.pdb", WATER_DIMER_REACTANT_PDB)),
                StateInputRecord("product", _write_state(tmp_path / "inputs" / "product.pdb", WATER_DIMER_PRODUCT_PDB)),
            ),
            output_directory=Path("prepare/water_dimer_energy_roundtrip"),
            atom_mapping=_water_dimer_atom_mapping(),
            water_model="tip3p",
            num_added=1,
        ),
    )
    _, prepared = run_prepare_workflow(prepare_manifest)

    prebuilt = build_evb_system_from_prepare_manifest(prepared)
    rebuilt = build_evb_system_from_prepare_manifest(_rebuild_only_prepare_manifest(prepared))

    prebuilt_state_systems = prebuilt.build_state_systems()
    rebuilt_state_systems = rebuilt.build_state_systems()
    for state_name in prebuilt.state_names:
        positions = prebuilt.states[state_name].positions
        prebuilt_energy = _potential_energy_kj_mol(prebuilt_state_systems[state_name], positions)
        rebuilt_energy = _potential_energy_kj_mol(rebuilt_state_systems[state_name], positions)
        assert pytest.approx(rebuilt_energy, rel=1e-12, abs=1e-9) == prebuilt_energy


def test_build_evb_system_from_prepare_manifest_avoids_parameterization_path_with_serialized_systems(
    tmp_path: Path,
) -> None:
    prepare_manifest = PrepareWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-run-no-parameterization",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=PrepareWorkflowSpec(
            state_inputs=(
                StateInputRecord("reactant", _write_state(tmp_path / "inputs" / "reactant.pdb", WATER_DIMER_REACTANT_PDB)),
                StateInputRecord("product", _write_state(tmp_path / "inputs" / "product.pdb", WATER_DIMER_PRODUCT_PDB)),
            ),
            output_directory=Path("prepare/water_dimer_no_parameterization"),
            atom_mapping=_water_dimer_atom_mapping(),
            water_model="tip3p",
            num_added=1,
        ),
    )
    _, prepared = run_prepare_workflow(prepare_manifest)

    evb_system = build_evb_system_from_prepare_manifest(prepared, evb_system_factory=_ParameterizationBlockedEVBSystem)

    assert isinstance(evb_system, _ParameterizationBlockedEVBSystem)
    assert getattr(evb_system, "_state_systems_are_prebuilt") is True


def test_build_evb_system_from_prepare_manifest_fallback_rebuild_still_hits_parameterization_gate(
    tmp_path: Path,
) -> None:
    prepare_manifest = PrepareWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-run-parameterization-fallback",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=PrepareWorkflowSpec(
            state_inputs=(
                StateInputRecord("reactant", _write_state(tmp_path / "inputs" / "reactant.pdb", WATER_DIMER_REACTANT_PDB)),
                StateInputRecord("product", _write_state(tmp_path / "inputs" / "product.pdb", WATER_DIMER_PRODUCT_PDB)),
            ),
            output_directory=Path("prepare/water_dimer_parameterization_fallback"),
            atom_mapping=_water_dimer_atom_mapping(),
            water_model="tip3p",
            num_added=1,
        ),
    )
    _, prepared = run_prepare_workflow(prepare_manifest)

    with pytest.raises(RuntimeError, match="parameterization path invoked"):
        build_evb_system_from_prepare_manifest(
            _rebuild_only_prepare_manifest(prepared),
            evb_system_factory=_ParameterizationBlockedEVBSystem,
        )


def test_run_workflow_collects_mapping_records_and_feeds_analyze_stage(tmp_path: Path) -> None:
    reactant_path = _write_state(tmp_path / "prepared" / "reactant_prepared.pdb", WATER_DIMER_REACTANT_PDB)
    product_path = _write_state(tmp_path / "prepared" / "product_prepared.pdb", WATER_DIMER_PRODUCT_PDB)
    prepare_manifest_path = tmp_path / "manifests" / "prepare_manifest.json"
    prepare_manifest = PrepareWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-run-mapping",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=PrepareWorkflowSpec(
            state_inputs=(
                StateInputRecord("reactant", reactant_path),
                StateInputRecord("product", product_path),
            ),
            output_directory=Path("prepare/mapping"),
            atom_mapping=_water_dimer_atom_mapping(),
        ),
        result=PrepareWorkflowResult(
            prepared_states=(
                PreparedStateArtifact("reactant", topology_path=reactant_path),
                PreparedStateArtifact("product", topology_path=product_path),
            ),
            manifest_path=prepare_manifest_path,
        ),
    )
    prepare_manifest.write_json(prepare_manifest_path)

    run_manifest = RunWorkflowManifest(
        project=prepare_manifest.project,
        spec=RunWorkflowSpec(
            workflow_kind="mapping_fep_evb_profile",
            prepared_manifest_path=prepare_manifest_path,
            output_directory=Path("run/mapping_profile"),
            random_seed=11,
            temperature_kelvin=75.0,
            timestep_fs=0.25,
            friction_per_ps=1.5,
            equilibration_steps=0,
            production_steps=2,
            sample_interval=1,
            lambda_schedule=(
                LambdaScheduleStage(state_lambdas={"reactant": 1.0, "product": 0.0}),
                LambdaScheduleStage(state_lambdas={"reactant": 0.0, "product": 1.0}),
            ),
        ),
    )

    evb_system, result_manifest = run_workflow(run_manifest, evb_system_factory=_FakeMappingEVBSystem)

    assert isinstance(evb_system, _FakeMappingEVBSystem)
    assert len(evb_system.collect_calls) == 1
    collect_kwargs = evb_system.collect_calls[0]
    assert collect_kwargs["lambda_schedule"] == (
        {"reactant": 1.0, "product": 0.0},
        {"reactant": 0.0, "product": 1.0},
    )
    assert collect_kwargs["temperature"] == 75.0
    assert collect_kwargs["timestep"] == 0.25
    assert collect_kwargs["friction"] == 1.5

    assert result_manifest.result is not None
    assert len(result_manifest.result.coordinate_files) == 0
    assert len(result_manifest.result.sample_record_files) == 1
    assert len(result_manifest.result.summary_files) == 1

    record_path = result_manifest.result.sample_record_files[0].path
    assert record_path.exists()
    records = read_fep_window_records(record_path)
    assert len(records) == 2
    assert tuple(window.index for window in records) == (0, 1)
    assert tuple(sample.md_step for sample in records[0].samples) == (1, 2)

    summary_path = result_manifest.result.summary_files[0].path
    summary_payload = json.loads(summary_path.read_text(encoding="utf-8"))
    assert summary_payload["workflow_kind"] == "mapping_fep_evb_profile"
    assert summary_payload["sample_counts"] == [2, 2]
    assert summary_payload["prepared_runtime"]["mode"] == "prepared_pdb_rebuild"
    assert summary_payload["prepared_runtime"]["uses_serialized_state_systems"] is False
    assert summary_payload["prepared_runtime"]["serialized_state_systems_available"] is False

    analyze_manifest = AnalyzeWorkflowManifest(
        project=prepare_manifest.project,
        spec=AnalyzeWorkflowSpec(
            analysis_kind="evb_profile",
            run_manifest_path=result_manifest.result.manifest_path,
            output_directory=Path("analyze/mapping_profile"),
            n_gap_bins=4,
            min_points_per_bin=1,
            alpha_kcal_mol=0.5,
            hij_kcal_mol=1.0,
        ),
    )
    analysis, analyze_result_manifest = analyze_workflow(analyze_manifest)

    assert analysis["state_names"] == ("reactant", "product")
    assert analyze_result_manifest.result is not None
    assert len(analyze_result_manifest.result.table_files) == 4
    assert len(analyze_result_manifest.result.report_files) == 2


def test_run_workflow_writes_endpoint_comparison_records_and_summaries(tmp_path: Path) -> None:
    reactant_path = _write_state(tmp_path / "prepared" / "reactant_prepared.pdb", WATER_DIMER_REACTANT_PDB)
    product_path = _write_state(tmp_path / "prepared" / "product_prepared.pdb", WATER_DIMER_PRODUCT_PDB)
    prepare_manifest_path = tmp_path / "manifests" / "prepare_manifest.json"
    prepare_manifest = PrepareWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-run-endpoint",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=PrepareWorkflowSpec(
            state_inputs=(
                StateInputRecord("reactant", reactant_path),
                StateInputRecord("product", product_path),
            ),
            output_directory=Path("prepare/endpoint"),
            atom_mapping=_water_dimer_atom_mapping(),
        ),
        result=PrepareWorkflowResult(
            prepared_states=(
                PreparedStateArtifact("reactant", topology_path=reactant_path),
                PreparedStateArtifact("product", topology_path=product_path),
            ),
            manifest_path=prepare_manifest_path,
        ),
    )
    prepare_manifest.write_json(prepare_manifest_path)

    run_manifest = RunWorkflowManifest(
        project=prepare_manifest.project,
        spec=RunWorkflowSpec(
            workflow_kind="endpoint_md_comparison",
            prepared_manifest_path=prepare_manifest_path,
            output_directory=Path("run/endpoint"),
            states=("product",),
            random_seed=5,
            initialize_velocities="never",
            temperature_kelvin=125.0,
            timestep_fs=0.5,
            friction_per_ps=2.0,
            equilibration_steps=1,
            production_steps=2,
            sample_interval=1,
        ),
    )

    evb_system, result_manifest = run_workflow(run_manifest, evb_system_factory=_FakeEndpointEVBSystem)

    assert isinstance(evb_system, _FakeEndpointEVBSystem)
    assert len(evb_system.endpoint_calls) == 1
    endpoint_kwargs = evb_system.endpoint_calls[0]
    assert endpoint_kwargs["states"] == ("product",)
    assert endpoint_kwargs["initialize_velocities"] is False
    assert endpoint_kwargs["temperature"] == 125.0
    assert endpoint_kwargs["timestep"] == 0.5
    assert endpoint_kwargs["friction"] == 2.0

    assert result_manifest.result is not None
    assert len(result_manifest.result.coordinate_files) == 0
    assert len(result_manifest.result.sample_record_files) == 1
    assert len(result_manifest.result.summary_files) == 2

    record_path = result_manifest.result.sample_record_files[0].path
    record_payload = read_endpoint_md_comparison(record_path)
    assert record_payload["state_names"] == ("product",)
    assert record_payload["runs"]["product"]["seed"] == 5
    assert tuple(sample.md_step for sample in record_payload["runs"]["product"]["evb_endpoint"]["samples"]) == (1, 2)

    summary_json = next(
        record.path for record in result_manifest.result.summary_files if record.label == "endpoint_comparison_summary_json"
    )
    summary_payload = json.loads(summary_json.read_text(encoding="utf-8"))
    assert summary_payload["workflow_kind"] == "endpoint_md_comparison"
    assert summary_payload["state_names"] == ["product"]
    assert summary_payload["prepared_runtime"]["mode"] == "prepared_pdb_rebuild"
    assert summary_payload["runs"][0]["mean_energy_delta_kj_mol"]["total_energy_kj_mol"] == 1.0

    summary_csv = next(
        record.path for record in result_manifest.result.summary_files if record.label == "endpoint_comparison_summary_csv"
    )
    assert summary_csv.exists()
