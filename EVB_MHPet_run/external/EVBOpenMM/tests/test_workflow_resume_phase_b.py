from __future__ import annotations

from pathlib import Path

from evbopenmm.workflow import (
    AnalyzeWorkflowManifest,
    AnalyzeWorkflowSpec,
    PrepareWorkflowManifest,
    PrepareWorkflowSpec,
    RunWorkflowManifest,
    RunWorkflowSpec,
    STAGE_STATUS_COMPLETED,
    STAGE_STATUS_FAILED,
    STAGE_STATUS_INTERRUPTED,
    StageFileRecord,
    StateInputRecord,
    SubstageStatusRecord,
    WorkflowProject,
    read_stage_resume_state,
    resolve_analyze_layout,
    resolve_prepare_layout,
    resolve_run_layout,
    stage_resume_state_from_manifest,
    stage_resume_state_path,
    write_stage_resume_state,
)


def _write_placeholder_state(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("END\n", encoding="utf-8")
    return path


def test_prepare_resume_state_round_trips_for_interrupted_partial_stage(tmp_path: Path) -> None:
    manifest = PrepareWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-resume-prepare",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=PrepareWorkflowSpec(
            state_inputs=(
                StateInputRecord("reactant", _write_placeholder_state(tmp_path / "inputs" / "reactant.pdb")),
                StateInputRecord("product", _write_placeholder_state(tmp_path / "inputs" / "product.pdb")),
            ),
            output_directory=Path("prepare/minimal"),
            water_model="tip3p",
            num_added=1,
        ),
    )
    layout = resolve_prepare_layout(manifest.project, manifest.spec)
    partial_restart = layout.restart_path("partial_solvation")
    state = stage_resume_state_from_manifest(
        manifest,
        status=STAGE_STATUS_INTERRUPTED,
        active_substage="solvate_states",
        substages=(
            SubstageStatusRecord("build_evb_system", STAGE_STATUS_COMPLETED),
            SubstageStatusRecord(
                "solvate_states",
                STAGE_STATUS_INTERRUPTED,
                restart_metadata_file=partial_restart,
                generated_files=(StageFileRecord("parameterization_log", layout.log_path("parameterization")),),
            ),
        ),
        restart_metadata_file=partial_restart,
        detail="Interrupted during solvent insertion.",
    )

    output_path = write_stage_resume_state(manifest, state)

    assert output_path == layout.restart_path("stage_status")
    assert stage_resume_state_path(manifest) == output_path
    assert read_stage_resume_state(manifest) == state


def test_run_resume_state_round_trips_for_failed_partial_stage(tmp_path: Path) -> None:
    prepared_manifest_path = tmp_path / "prepare" / "manifests" / "prepare_manifest.json"
    prepared_manifest_path.parent.mkdir(parents=True, exist_ok=True)
    prepared_manifest_path.write_text("{}", encoding="utf-8")
    manifest = RunWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-resume-run",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=RunWorkflowSpec(
            workflow_kind="mapping_fep_evb_profile",
            prepared_manifest_path=prepared_manifest_path,
            output_directory=Path("run/mapping"),
        ),
    )
    layout = resolve_run_layout(manifest.project, manifest.spec)
    window_restart = layout.restart_path("window_001")
    state = stage_resume_state_from_manifest(
        manifest,
        status=STAGE_STATUS_FAILED,
        active_substage="mapping_fep_evb_profile",
        substages=(
            SubstageStatusRecord("build_evb_system", STAGE_STATUS_COMPLETED),
            SubstageStatusRecord(
                "mapping_fep_evb_profile",
                STAGE_STATUS_FAILED,
                restart_metadata_file=window_restart,
                generated_files=(StageFileRecord("window_records", layout.record_path("partial_window_records")),),
            ),
        ),
        restart_metadata_file=window_restart,
        detail="Sampling failed during window 1.",
        error_message="RuntimeError: NaN encountered in effective energy.",
    )

    output_path = write_stage_resume_state(layout, state)

    assert output_path == layout.restart_path("stage_status")
    assert stage_resume_state_path(layout) == output_path
    assert read_stage_resume_state(output_path) == state


def test_analyze_resume_state_round_trips_for_interrupted_replica_stage(tmp_path: Path) -> None:
    run_manifest_path = tmp_path / "run" / "manifests" / "run_manifest.json"
    run_manifest_path.parent.mkdir(parents=True, exist_ok=True)
    run_manifest_path.write_text("{}", encoding="utf-8")
    manifest = AnalyzeWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-resume-analyze",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=AnalyzeWorkflowSpec(
            analysis_kind="evb_profile_replicas",
            run_manifest_path=run_manifest_path,
            output_directory=Path("analyze/profile_replicas"),
        ),
    )
    layout = resolve_analyze_layout(manifest.project, manifest.spec)
    replica_restart = layout.restart_path("replica_001")
    state = stage_resume_state_from_manifest(
        manifest,
        status=STAGE_STATUS_INTERRUPTED,
        active_substage="evb_profile_replicas",
        substages=(
            SubstageStatusRecord("load_input_records", STAGE_STATUS_COMPLETED),
            SubstageStatusRecord(
                "evb_profile_replicas",
                STAGE_STATUS_INTERRUPTED,
                restart_metadata_file=replica_restart,
                generated_files=(StageFileRecord("replica_0_report", layout.report_path("replica_0_partial")),),
            ),
        ),
        restart_metadata_file=replica_restart,
        detail="Interrupted after replica 0 completed.",
    )

    output_path = write_stage_resume_state(manifest, state)

    assert output_path == layout.restart_path("stage_status")
    assert stage_resume_state_path(manifest) == output_path
    assert read_stage_resume_state(layout) == state
