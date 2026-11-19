from __future__ import annotations

from pathlib import Path

import pytest

from evbopenmm.workflow import (
    AnalyzeWorkflowManifest,
    AnalyzeWorkflowResult,
    AnalyzeWorkflowSpec,
    PrepareWorkflowManifest,
    PrepareWorkflowResult,
    PrepareWorkflowSpec,
    ProjectWorkflowManifest,
    ProjectWorkflowResult,
    ProjectWorkflowSpec,
    RunWorkflowManifest,
    RunWorkflowResult,
    RunWorkflowSpec,
    WorkflowStageStatusSummary,
    WorkflowStatusReport,
    WorkflowProject,
)
from evbopenmm.workflow.cli import main


def _prepare_output_manifest(tmp_path: Path) -> PrepareWorkflowManifest:
    return PrepareWorkflowManifest(
        project=WorkflowProject("cli-test", output_root=Path("outputs"), project_root=tmp_path),
        spec=PrepareWorkflowSpec(state_inputs=(), output_directory=Path("prepare/minimal")),
        result=PrepareWorkflowResult(manifest_path=tmp_path / "outputs" / "prepare" / "manifest.json"),
    )


def _run_output_manifest(tmp_path: Path) -> RunWorkflowManifest:
    return RunWorkflowManifest(
        project=WorkflowProject("cli-test", output_root=Path("outputs"), project_root=tmp_path),
        spec=RunWorkflowSpec(
            workflow_kind="mapping_fep_evb_profile",
            prepared_manifest_path=tmp_path / "prepare_manifest.json",
            output_directory=Path("run/minimal"),
        ),
        result=RunWorkflowResult(manifest_path=tmp_path / "outputs" / "run" / "manifest.json"),
    )


def _analyze_output_manifest(tmp_path: Path) -> AnalyzeWorkflowManifest:
    return AnalyzeWorkflowManifest(
        project=WorkflowProject("cli-test", output_root=Path("outputs"), project_root=tmp_path),
        spec=AnalyzeWorkflowSpec(
            analysis_kind="evb_profile",
            run_manifest_path=tmp_path / "run_manifest.json",
            output_directory=Path("analyze/minimal"),
        ),
        result=AnalyzeWorkflowResult(manifest_path=tmp_path / "outputs" / "analyze" / "manifest.json"),
    )


def _project_output_manifest(tmp_path: Path) -> ProjectWorkflowManifest:
    return ProjectWorkflowManifest(
        project=WorkflowProject("cli-test", output_root=Path("outputs"), project_root=tmp_path),
        spec=ProjectWorkflowSpec(
            output_directory=Path("workflow/project"),
            prepare_manifest_path=tmp_path / "prepare_manifest.json",
        ),
        result=ProjectWorkflowResult(manifest_path=tmp_path / "outputs" / "workflow" / "project" / "manifests" / "project_manifest.json"),
    )


def test_cli_prepare_subcommand_prints_output_manifest_path(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    expected = _prepare_output_manifest(tmp_path)
    monkeypatch.setattr("evbopenmm.workflow.cli.execute_prepare", lambda path: expected)

    status = main(["prepare", str(tmp_path / "prepare_input.json")])

    captured = capsys.readouterr()
    assert status == 0
    assert captured.out.strip() == str(expected.result.manifest_path)
    assert captured.err == ""


def test_cli_execute_subcommand_uses_generic_dispatch(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    expected = _analyze_output_manifest(tmp_path)
    monkeypatch.setattr("evbopenmm.workflow.cli.execute_manifest", lambda path: expected)

    status = main(["execute", str(tmp_path / "analyze_input.json")])

    captured = capsys.readouterr()
    assert status == 0
    assert captured.out.strip() == str(expected.result.manifest_path)
    assert captured.err == ""


def test_cli_resume_subcommand_uses_restart_aware_executor(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    expected = _run_output_manifest(tmp_path)
    calls = {}

    def _resume(path: Path, *, force_rerun: bool = False):
        calls["path"] = path
        calls["force_rerun"] = force_rerun
        return expected, "use_existing"

    monkeypatch.setattr("evbopenmm.workflow.cli.execute_manifest_with_resume", _resume)

    status = main(["resume", "--force-rerun", str(tmp_path / "run_input.json")])

    captured = capsys.readouterr()
    assert status == 0
    assert captured.out.strip() == str(expected.result.manifest_path)
    assert captured.err == ""
    assert calls == {"path": tmp_path / "run_input.json", "force_rerun": True}


def test_cli_project_subcommand_uses_project_executor(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    expected = _project_output_manifest(tmp_path)
    calls = {}

    def _project(path: Path, *, force_rerun: bool = False, restart_policy: str = "cascade"):
        calls["path"] = path
        calls["force_rerun"] = force_rerun
        calls["restart_policy"] = restart_policy
        return expected

    monkeypatch.setattr("evbopenmm.workflow.cli.execute_project", _project)

    status = main(
        [
            "project",
            "--force-rerun",
            "--restart-policy",
            "stage_local",
            str(tmp_path / "project_input.json"),
        ]
    )

    captured = capsys.readouterr()
    assert status == 0
    assert captured.out.strip() == str(expected.result.manifest_path)
    assert captured.err == ""
    assert calls == {
        "path": tmp_path / "project_input.json",
        "force_rerun": True,
        "restart_policy": "stage_local",
    }


def test_cli_recover_subcommand_uses_auto_recovery_executor(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    expected = _project_output_manifest(tmp_path)
    calls = {}

    def _recover(
        path: Path,
        *,
        start_stage: str | None = None,
        analyze_label: str | None = None,
    ):
        calls["path"] = path
        calls["start_stage"] = start_stage
        calls["analyze_label"] = analyze_label
        return expected, "cascade"

    monkeypatch.setattr("evbopenmm.workflow.cli.recover_project_manifest", _recover)

    status = main(["recover", "--from-stage", "analyze", str(tmp_path / "project_input.json")])

    captured = capsys.readouterr()
    assert status == 0
    assert captured.out.strip() == str(expected.result.manifest_path)
    assert captured.err == ""
    assert calls == {
        "path": tmp_path / "project_input.json",
        "start_stage": "analyze",
        "analyze_label": None,
    }


def test_cli_recover_subcommand_supports_analyze_label_selection(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    expected = _project_output_manifest(tmp_path)
    calls = {}

    def _recover(
        path: Path,
        *,
        start_stage: str | None = None,
        analyze_label: str | None = None,
    ):
        calls["path"] = path
        calls["start_stage"] = start_stage
        calls["analyze_label"] = analyze_label
        return expected, "analyze_label:profile_replicas"

    monkeypatch.setattr("evbopenmm.workflow.cli.recover_project_manifest", _recover)

    status = main(
        [
            "recover",
            "--analyze-label",
            "profile_replicas",
            str(tmp_path / "project_input.json"),
        ]
    )

    captured = capsys.readouterr()
    assert status == 0
    assert captured.out.strip() == str(expected.result.manifest_path)
    assert captured.err == ""
    assert calls == {
        "path": tmp_path / "project_input.json",
        "start_stage": None,
        "analyze_label": "profile_replicas",
    }


def test_cli_status_subcommand_prints_json_report(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    report = WorkflowStatusReport(
        source_manifest_path=tmp_path / "project_input.json",
        manifest_type="project",
        workflow_name="cli-test",
        project_root=tmp_path,
        stage_statuses=(
            WorkflowStageStatusSummary(
                stage_name="prepare",
                label="prepare",
                manifest_type="prepare",
                input_manifest_path=tmp_path / "prepare_input_manifest.json",
                status_path=tmp_path / "outputs" / "prepare" / "restart" / "stage_status.json",
                status_exists=True,
                status="completed",
                stage_output_manifest_path=tmp_path / "outputs" / "prepare" / "manifest.json",
            ),
        ),
    )
    monkeypatch.setattr("evbopenmm.workflow.cli.collect_workflow_status", lambda path: report)

    status = main(["status", str(tmp_path / "project_input.json")])

    captured = capsys.readouterr()
    assert status == 0
    assert '"manifest_type": "project"' in captured.out
    assert '"status": "completed"' in captured.out
    assert '"suggested_commands": []' in captured.out
    assert captured.err == ""


def test_cli_run_subcommand_reports_errors(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    def _boom(path: Path) -> RunWorkflowManifest:
        raise ValueError("bad run manifest")

    monkeypatch.setattr("evbopenmm.workflow.cli.execute_run", _boom)

    status = main(["run", str(tmp_path / "run_input.json")])

    captured = capsys.readouterr()
    assert status == 1
    assert captured.out == ""
    assert "error: bad run manifest" in captured.err
