from __future__ import annotations

from pathlib import Path

from evbopenmm.workflow import (
    AnalyzeWorkflowManifest,
    AnalyzeWorkflowSpec,
    PrepareWorkflowManifest,
    PrepareWorkflowSpec,
    RunWorkflowManifest,
    RunWorkflowSpec,
    StateInputRecord,
    WorkflowProject,
    ensure_stage_layout,
    layout_from_analyze_manifest,
    layout_from_prepare_manifest,
    layout_from_run_manifest,
    resolve_project_output_root,
)


def _project(tmp_path: Path) -> WorkflowProject:
    return WorkflowProject(
        workflow_name="phase-b-layout",
        project_root=tmp_path / "project",
        output_root=Path("outputs"),
    )


def test_resolve_project_output_root_uses_project_root_for_relative_output_root(tmp_path: Path) -> None:
    project = _project(tmp_path)

    assert resolve_project_output_root(project) == tmp_path / "project" / "outputs"


def test_prepare_layout_resolves_stage_directories_and_state_artifacts(tmp_path: Path) -> None:
    manifest = PrepareWorkflowManifest(
        project=_project(tmp_path),
        spec=PrepareWorkflowSpec(
            state_inputs=(
                StateInputRecord("state_1", tmp_path / "inputs" / "state_1.pdb"),
                StateInputRecord("state_2", tmp_path / "inputs" / "state_2.pdb"),
            ),
            output_directory=Path("prepare/job_001"),
        ),
    )

    layout = layout_from_prepare_manifest(manifest)

    assert layout.root == tmp_path / "project" / "outputs" / "prepare" / "job_001"
    assert layout.manifest_path() == layout.manifests_dir / "prepare_manifest.json"
    assert layout.log_path("prepare stage") == layout.logs_dir / "prepare_stage.log"
    assert layout.state_directory("state 1") == layout.state_artifacts_dir / "state_1"
    assert layout.state_artifact_path("state 1", "system xml", ".xml") == layout.state_directory("state 1") / "system_xml.xml"
    assert layout.shared_artifact_path("topology bundle", ".tar") == layout.shared_artifacts_dir / "topology_bundle.tar"


def test_run_layout_resolves_record_coordinate_and_restart_paths(tmp_path: Path) -> None:
    manifest = RunWorkflowManifest(
        project=_project(tmp_path),
        spec=RunWorkflowSpec(
            workflow_kind="mapping_fep_umbrella",
            prepared_manifest_path=tmp_path / "prepare" / "manifest.json",
            output_directory=Path("run/window_set"),
        ),
    )

    layout = layout_from_run_manifest(manifest)

    assert layout.root == tmp_path / "project" / "outputs" / "run" / "window_set"
    assert layout.coordinate_path("window 0") == layout.coordinate_artifacts_dir / "window_0.dcd"
    assert layout.record_path("sample records", ".csv") == layout.record_artifacts_dir / "sample_records.csv"
    assert layout.summary_path("run summary") == layout.summary_artifacts_dir / "run_summary.json"
    assert layout.restart_path("window 0") == layout.restart_dir / "window_0.json"


def test_analyze_layout_honors_absolute_output_directory(tmp_path: Path) -> None:
    absolute_output = tmp_path / "custom" / "analysis"
    manifest = AnalyzeWorkflowManifest(
        project=_project(tmp_path),
        spec=AnalyzeWorkflowSpec(
            analysis_kind="evb_profile",
            run_manifest_path=tmp_path / "run" / "manifest.json",
            output_directory=absolute_output,
        ),
    )

    layout = layout_from_analyze_manifest(manifest)

    assert layout.root == absolute_output
    assert layout.table_path("profile table") == absolute_output / "artifacts" / "tables" / "profile_table.csv"
    assert layout.plot_path("replica profile") == absolute_output / "artifacts" / "plots" / "replica_profile.png"
    assert layout.report_path("fit summary") == absolute_output / "artifacts" / "reports" / "fit_summary.json"


def test_ensure_stage_layout_creates_all_declared_directories(tmp_path: Path) -> None:
    manifest = RunWorkflowManifest(
        project=_project(tmp_path),
        spec=RunWorkflowSpec(
            workflow_kind="equilibrate_schedule",
            prepared_manifest_path=tmp_path / "prepare" / "manifest.json",
            output_directory=Path("run/equilibration"),
        ),
    )

    layout = ensure_stage_layout(layout_from_run_manifest(manifest))

    for directory in layout.directories():
        assert directory.is_dir()
