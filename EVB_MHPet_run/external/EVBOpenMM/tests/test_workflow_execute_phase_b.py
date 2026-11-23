from __future__ import annotations

from dataclasses import replace
import shutil
from pathlib import Path

from evbopenmm.models import FEPSampleRecord, FEPWindowRecord
from evbopenmm.workflow import (
    AnalyzeWorkflowManifest,
    PrepareWorkflowManifest,
    RunWorkflowManifest,
    StageFileRecord,
    execute_analyze,
    execute_manifest,
    execute_run,
    load_workflow_manifest,
)

from _backend_markers import requires_scaas_cpp_backend


FIXTURE_ROOT = Path(__file__).resolve().parent / "fixtures" / "phase_b_water_dimer_workflow"


class _ExecutionMappingEVBSystem:
    def __init__(self, state_inputs, **kwargs) -> None:
        self.state_inputs = state_inputs
        self.kwargs = kwargs
        self.state_names = tuple(state_inputs)

    def enable_scaas(self, **kwargs) -> dict[str, object]:
        return dict(kwargs)

    def collect_mapping_fep_samples(self, **kwargs) -> tuple[FEPWindowRecord, ...]:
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


def test_load_workflow_manifest_returns_typed_records() -> None:
    prepare_manifest = load_workflow_manifest(
        FIXTURE_ROOT / "outputs" / "prepare" / "water_dimer" / "manifests" / "prepare_manifest.json"
    )
    run_manifest = load_workflow_manifest(
        FIXTURE_ROOT / "outputs" / "run" / "mapping_profile" / "manifests" / "run_manifest.json"
    )
    analyze_manifest = load_workflow_manifest(
        FIXTURE_ROOT / "outputs" / "analyze" / "profile" / "manifests" / "analyze_manifest.json"
    )

    assert isinstance(prepare_manifest, PrepareWorkflowManifest)
    assert isinstance(run_manifest, RunWorkflowManifest)
    assert isinstance(analyze_manifest, AnalyzeWorkflowManifest)


@requires_scaas_cpp_backend
def test_execute_helpers_run_archived_phase_b_fixture_manifests(tmp_path: Path) -> None:
    prepare_template = PrepareWorkflowManifest.read_json(
        FIXTURE_ROOT / "outputs" / "prepare" / "water_dimer" / "manifests" / "prepare_manifest.json"
    )
    state_inputs = tuple(
        replace(entry, pdb_path=FIXTURE_ROOT / "inputs" / entry.pdb_path.name)
        for entry in prepare_template.spec.state_inputs
    )
    prepare_manifest = replace(
        prepare_template,
        project=replace(prepare_template.project, project_root=tmp_path),
        spec=replace(prepare_template.spec, state_inputs=state_inputs),
        result=None,
    )
    prepare_input_path = tmp_path / "input_manifests" / "prepare_manifest.json"
    prepare_manifest.write_json(prepare_input_path)

    prepared_output = execute_manifest(prepare_input_path)

    assert isinstance(prepared_output, PrepareWorkflowManifest)
    assert prepared_output.result is not None
    assert prepared_output.result.manifest_path is not None
    assert prepared_output.result.manifest_path.exists()
    assert (
        tmp_path / "outputs" / "prepare" / "water_dimer" / "restart" / "stage_status.json"
    ).exists()

    run_template = RunWorkflowManifest.read_json(
        FIXTURE_ROOT / "outputs" / "run" / "mapping_profile" / "manifests" / "run_manifest.json"
    )
    run_manifest = replace(
        run_template,
        project=replace(run_template.project, project_root=tmp_path),
        spec=replace(
            run_template.spec,
            prepared_manifest_path=prepared_output.result.manifest_path,
        ),
        result=None,
    )
    run_input_path = tmp_path / "input_manifests" / "run_manifest.json"
    run_manifest.write_json(run_input_path)

    run_output = execute_run(run_input_path, evb_system_factory=_ExecutionMappingEVBSystem)

    assert run_output.result is not None
    assert run_output.result.manifest_path is not None
    assert run_output.result.manifest_path.exists()
    assert len(run_output.result.sample_record_files) == 1
    assert (
        tmp_path / "outputs" / "run" / "mapping_profile" / "restart" / "stage_status.json"
    ).exists()

    profile_template = AnalyzeWorkflowManifest.read_json(
        FIXTURE_ROOT / "outputs" / "analyze" / "profile" / "manifests" / "analyze_manifest.json"
    )
    profile_manifest = replace(
        profile_template,
        project=replace(profile_template.project, project_root=tmp_path),
        spec=replace(
            profile_template.spec,
            run_manifest_path=run_output.result.manifest_path,
        ),
        result=None,
    )
    profile_input_path = tmp_path / "input_manifests" / "analyze_profile_manifest.json"
    profile_manifest.write_json(profile_input_path)

    profile_output = execute_manifest(profile_input_path)

    assert isinstance(profile_output, AnalyzeWorkflowManifest)
    assert profile_output.result is not None
    assert profile_output.result.manifest_path is not None
    assert profile_output.result.manifest_path.exists()
    assert len(profile_output.result.table_files) == 4
    assert (
        tmp_path / "outputs" / "analyze" / "profile" / "restart" / "stage_status.json"
    ).exists()

    archived_replica_record = (
        FIXTURE_ROOT
        / "outputs"
        / "run"
        / "mapping_profile"
        / "artifacts"
        / "records"
        / "mapping_fep_evb_profile_window_records_replica_1.json"
    )
    replica_record_copy = run_output.result.sample_record_files[0].path.with_name(archived_replica_record.name)
    replica_record_copy.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(archived_replica_record, replica_record_copy)

    replica_template = AnalyzeWorkflowManifest.read_json(
        FIXTURE_ROOT / "outputs" / "analyze" / "profile_replicas" / "manifests" / "analyze_manifest.json"
    )
    replica_manifest = replace(
        replica_template,
        project=replace(replica_template.project, project_root=tmp_path),
        spec=replace(
            replica_template.spec,
            run_manifest_path=run_output.result.manifest_path,
            input_record_files=(
                StageFileRecord("replica_0_window_records", run_output.result.sample_record_files[0].path),
                StageFileRecord("replica_1_window_records", replica_record_copy),
            ),
        ),
        result=None,
    )
    replica_input_path = tmp_path / "input_manifests" / "analyze_replicas_manifest.json"
    replica_manifest.write_json(replica_input_path)

    replica_output = execute_analyze(replica_input_path)

    assert replica_output.result is not None
    assert replica_output.result.manifest_path is not None
    assert replica_output.result.manifest_path.exists()
    assert len(replica_output.result.table_files) == 1
    assert len(replica_output.result.report_files) == 2
    assert (
        tmp_path / "outputs" / "analyze" / "profile_replicas" / "restart" / "stage_status.json"
    ).exists()
