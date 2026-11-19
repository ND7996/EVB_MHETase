from __future__ import annotations

from pathlib import Path

from evbopenmm.workflow import (
    AnalyzeWorkflowManifest,
    AnalyzeWorkflowSpec,
    PREPARE_MANIFEST_TYPE,
    PROJECT_MANIFEST_TYPE,
    PrepareWorkflowManifest,
    PrepareWorkflowSpec,
    ProjectWorkflowManifest,
    ProjectWorkflowSpec,
    RunWorkflowManifest,
    RunWorkflowSpec,
    STAGE_STATUS_COMPLETED,
    STAGE_STATUS_FAILED,
    StageFileRecord,
    StateInputRecord,
    WorkflowProject,
    collect_workflow_status,
    resolve_project_stage_manifests,
    stage_resume_state_from_manifest,
    write_stage_resume_state,
)


def _write_placeholder_state(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("END\n", encoding="utf-8")
    return path


def test_collect_workflow_status_for_stage_manifest_reads_stage_status_file(tmp_path: Path) -> None:
    manifest = PrepareWorkflowManifest(
        project=WorkflowProject(
            workflow_name="status-stage",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=PrepareWorkflowSpec(
            state_inputs=(StateInputRecord("reactant", _write_placeholder_state(tmp_path / "inputs" / "reactant.pdb")),),
            output_directory=Path("prepare/minimal"),
        ),
    )
    manifest_path = tmp_path / "input_manifests" / "prepare_manifest.json"
    manifest.write_json(manifest_path)
    write_stage_resume_state(
        manifest,
        stage_resume_state_from_manifest(
            manifest,
            status=STAGE_STATUS_COMPLETED,
            detail="Prepare workflow completed successfully.",
        ),
    )

    report = collect_workflow_status(manifest_path)

    assert report.manifest_type == PREPARE_MANIFEST_TYPE
    assert report.workflow_name == "status-stage"
    assert len(report.stage_statuses) == 1
    summary = report.stage_statuses[0]
    assert summary.stage_name == "prepare"
    assert summary.status_exists is True
    assert summary.status == STAGE_STATUS_COMPLETED
    assert summary.detail == "Prepare workflow completed successfully."
    assert report.suggested_commands == ()


def test_collect_workflow_status_for_project_manifest_summarizes_stage_statuses(tmp_path: Path) -> None:
    template_project = WorkflowProject(
        workflow_name="status-template",
        project_root=tmp_path / "template_root",
        output_root=Path("outputs"),
    )
    prepare_template = PrepareWorkflowManifest(
        project=template_project,
        spec=PrepareWorkflowSpec(
            state_inputs=(
                StateInputRecord("reactant", _write_placeholder_state(tmp_path / "templates" / "reactant.pdb")),
                StateInputRecord("product", _write_placeholder_state(tmp_path / "templates" / "product.pdb")),
            ),
            output_directory=Path("prepare/minimal"),
        ),
    )
    run_template = RunWorkflowManifest(
        project=template_project,
        spec=RunWorkflowSpec(
            workflow_kind="mapping_fep_evb_profile",
            prepared_manifest_path=tmp_path / "templates" / "prepare_manifest.json",
            output_directory=Path("run/minimal"),
        ),
    )
    analyze_template = AnalyzeWorkflowManifest(
        project=template_project,
        spec=AnalyzeWorkflowSpec(
            analysis_kind="evb_profile",
            run_manifest_path=tmp_path / "templates" / "run_manifest.json",
            output_directory=Path("analyze/minimal"),
        ),
    )
    prepare_template_path = tmp_path / "templates" / "prepare_manifest.json"
    run_template_path = tmp_path / "templates" / "run_manifest.json"
    analyze_template_path = tmp_path / "templates" / "analyze_manifest.json"
    prepare_template.write_json(prepare_template_path)
    run_template.write_json(run_template_path)
    analyze_template.write_json(analyze_template_path)

    project_manifest = ProjectWorkflowManifest(
        project=WorkflowProject(
            workflow_name="status-project",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=ProjectWorkflowSpec(
            output_directory=Path("workflow/project"),
            prepare_manifest_path=prepare_template_path,
            run_manifest_path=run_template_path,
            analyze_manifest_files=(StageFileRecord("profile", analyze_template_path),),
        ),
    )
    project_manifest_path = tmp_path / "input_manifests" / "project_manifest.json"
    project_manifest.write_json(project_manifest_path)

    stage_plans = resolve_project_stage_manifests(project_manifest)
    for stage_plan in stage_plans:
        status = STAGE_STATUS_FAILED if stage_plan.stage_name == "analyze" else STAGE_STATUS_COMPLETED
        detail = "Analyze workflow failed." if stage_plan.stage_name == "analyze" else "Stage completed."
        write_stage_resume_state(
            stage_plan.manifest,
            stage_resume_state_from_manifest(
                stage_plan.manifest,
                status=status,
                detail=detail,
                error_message="RuntimeError: failed profile analysis." if stage_plan.stage_name == "analyze" else None,
            ),
        )

    report = collect_workflow_status(project_manifest_path)

    assert report.manifest_type == PROJECT_MANIFEST_TYPE
    assert report.workflow_name == "status-project"
    assert [summary.stage_name for summary in report.stage_statuses] == ["prepare", "run", "analyze"]
    assert [summary.label for summary in report.stage_statuses] == [
        "prepare",
        "mapping_fep_evb_profile",
        "profile",
    ]
    assert [summary.status for summary in report.stage_statuses] == [
        STAGE_STATUS_COMPLETED,
        STAGE_STATUS_COMPLETED,
        STAGE_STATUS_FAILED,
    ]
    assert report.stage_statuses[-1].error_message == "RuntimeError: failed profile analysis."
    assert [suggestion.kind for suggestion in report.suggested_commands] == [
        "recover_auto",
        "recover_from_stage",
        "recover_analyze_label",
    ]
    assert report.suggested_commands[-1].target_label == "profile"
    assert report.suggested_commands[-1].command.endswith(
        "recover --analyze-label profile " + str(project_manifest_path)
    )


def test_collect_workflow_status_for_project_manifest_lists_multiple_analyze_labels(tmp_path: Path) -> None:
    template_project = WorkflowProject(
        workflow_name="status-template",
        project_root=tmp_path / "template_root",
        output_root=Path("outputs"),
    )
    prepare_template = PrepareWorkflowManifest(
        project=template_project,
        spec=PrepareWorkflowSpec(
            state_inputs=(
                StateInputRecord("reactant", _write_placeholder_state(tmp_path / "templates" / "reactant.pdb")),
                StateInputRecord("product", _write_placeholder_state(tmp_path / "templates" / "product.pdb")),
            ),
            output_directory=Path("prepare/minimal"),
        ),
    )
    run_template = RunWorkflowManifest(
        project=template_project,
        spec=RunWorkflowSpec(
            workflow_kind="mapping_fep_evb_profile",
            prepared_manifest_path=tmp_path / "templates" / "prepare_manifest.json",
            output_directory=Path("run/minimal"),
        ),
    )
    profile_template = AnalyzeWorkflowManifest(
        project=template_project,
        spec=AnalyzeWorkflowSpec(
            analysis_kind="evb_profile",
            run_manifest_path=tmp_path / "templates" / "run_manifest.json",
            output_directory=Path("analyze/profile"),
        ),
    )
    replicas_template = AnalyzeWorkflowManifest(
        project=template_project,
        spec=AnalyzeWorkflowSpec(
            analysis_kind="evb_profile_replicas",
            run_manifest_path=tmp_path / "templates" / "run_manifest.json",
            output_directory=Path("analyze/profile_replicas"),
        ),
    )
    prepare_template_path = tmp_path / "templates" / "prepare_manifest.json"
    run_template_path = tmp_path / "templates" / "run_manifest.json"
    profile_template_path = tmp_path / "templates" / "analyze_profile_manifest.json"
    replicas_template_path = tmp_path / "templates" / "analyze_profile_replicas_manifest.json"
    prepare_template.write_json(prepare_template_path)
    run_template.write_json(run_template_path)
    profile_template.write_json(profile_template_path)
    replicas_template.write_json(replicas_template_path)

    project_manifest = ProjectWorkflowManifest(
        project=WorkflowProject(
            workflow_name="status-project-multi-analyze",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=ProjectWorkflowSpec(
            output_directory=Path("workflow/project"),
            prepare_manifest_path=prepare_template_path,
            run_manifest_path=run_template_path,
            analyze_manifest_files=(
                StageFileRecord("profile", profile_template_path),
                StageFileRecord("profile_replicas", replicas_template_path),
            ),
        ),
    )
    project_manifest_path = tmp_path / "input_manifests" / "project_manifest.json"
    project_manifest.write_json(project_manifest_path)

    stage_plans = resolve_project_stage_manifests(project_manifest)
    for stage_plan in stage_plans:
        status = STAGE_STATUS_FAILED if stage_plan.label == "profile_replicas" else STAGE_STATUS_COMPLETED
        write_stage_resume_state(
            stage_plan.manifest,
            stage_resume_state_from_manifest(
                stage_plan.manifest,
                status=status,
                detail=f"{stage_plan.label} status",
            ),
        )

    report = collect_workflow_status(project_manifest_path)

    assert [summary.label for summary in report.stage_statuses] == [
        "prepare",
        "mapping_fep_evb_profile",
        "profile",
        "profile_replicas",
    ]
    assert [summary.status for summary in report.stage_statuses] == [
        STAGE_STATUS_COMPLETED,
        STAGE_STATUS_COMPLETED,
        STAGE_STATUS_COMPLETED,
        STAGE_STATUS_FAILED,
    ]
    assert [suggestion.kind for suggestion in report.suggested_commands] == [
        "recover_auto",
        "recover_from_stage",
        "recover_analyze_label",
    ]
    assert report.suggested_commands[-1].target_label == "profile_replicas"
    assert report.suggested_commands[-1].command.endswith(
        "recover --analyze-label profile_replicas " + str(project_manifest_path)
    )


def test_collect_workflow_status_for_incomplete_stage_manifest_includes_resume_hints(tmp_path: Path) -> None:
    manifest = RunWorkflowManifest(
        project=WorkflowProject(
            workflow_name="status-stage-run",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=RunWorkflowSpec(
            workflow_kind="mapping_fep_evb_profile",
            prepared_manifest_path=tmp_path / "prepare_manifest.json",
            output_directory=Path("run/minimal"),
        ),
    )
    manifest_path = tmp_path / "input_manifests" / "run_manifest.json"
    manifest.write_json(manifest_path)

    report = collect_workflow_status(manifest_path)

    assert [suggestion.kind for suggestion in report.suggested_commands] == [
        "rerun_stage",
        "resume_stage",
    ]
    assert report.suggested_commands[0].command.endswith(f"run {manifest_path}")
    assert report.suggested_commands[1].command.endswith(f"resume {manifest_path}")
