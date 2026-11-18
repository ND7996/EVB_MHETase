from __future__ import annotations

from dataclasses import replace
from pathlib import Path

from evbopenmm.workflow import (
    PrepareWorkflowManifest,
    PrepareWorkflowResult,
    PrepareWorkflowSpec,
    RESUME_ACTION_RERUN,
    RESUME_ACTION_RESUME,
    RESUME_ACTION_USE_EXISTING,
    STAGE_STATUS_COMPLETED,
    STAGE_STATUS_INTERRUPTED,
    StateInputRecord,
    WorkflowProject,
    execute_manifest_with_resume,
    resolve_prepare_layout,
    stage_resume_state_from_manifest,
    write_stage_resume_state,
)


def _write_placeholder_state(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("END\n", encoding="utf-8")
    return path


def _prepare_manifest(tmp_path: Path) -> PrepareWorkflowManifest:
    return PrepareWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-executor",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=PrepareWorkflowSpec(
            state_inputs=(
                StateInputRecord("reactant", _write_placeholder_state(tmp_path / "inputs" / "reactant.pdb")),
                StateInputRecord("product", _write_placeholder_state(tmp_path / "inputs" / "product.pdb")),
            ),
            output_directory=Path("prepare/minimal"),
        ),
    )


def test_executor_uses_existing_completed_output_manifest(
    monkeypatch,
    tmp_path: Path,
) -> None:
    input_manifest = _prepare_manifest(tmp_path)
    input_path = tmp_path / "input_manifests" / "prepare_manifest.json"
    input_manifest.write_json(input_path)

    layout = resolve_prepare_layout(input_manifest.project, input_manifest.spec)
    completed_output = replace(
        input_manifest,
        result=PrepareWorkflowResult(manifest_path=layout.manifest_path()),
    )
    completed_output.write_json(layout.manifest_path())
    write_stage_resume_state(
        input_manifest,
        stage_resume_state_from_manifest(
            completed_output,
            status=STAGE_STATUS_COMPLETED,
            detail="Prepare workflow completed successfully.",
        ),
    )

    def _unexpected_execute(path: Path):
        raise AssertionError("execute_manifest should not be called for completed outputs")

    monkeypatch.setattr("evbopenmm.workflow.executor.execute_manifest", _unexpected_execute)

    output_manifest, action = execute_manifest_with_resume(input_path)

    assert action == RESUME_ACTION_USE_EXISTING
    assert output_manifest == completed_output


def test_executor_reruns_when_no_stage_status_exists(
    monkeypatch,
    tmp_path: Path,
) -> None:
    input_manifest = _prepare_manifest(tmp_path)
    input_path = tmp_path / "input_manifests" / "prepare_manifest.json"
    input_manifest.write_json(input_path)

    expected_output = replace(
        input_manifest,
        result=PrepareWorkflowResult(manifest_path=tmp_path / "outputs" / "prepare" / "manifest.json"),
    )

    called = {}

    def _execute(path: Path, *, evb_system_factory=None):
        called["path"] = path
        return expected_output

    monkeypatch.setattr("evbopenmm.workflow.executor.execute_manifest", _execute)

    output_manifest, action = execute_manifest_with_resume(input_path)

    assert action == RESUME_ACTION_RERUN
    assert output_manifest == expected_output
    assert called["path"] == input_path


def test_executor_resumes_when_stage_status_is_interrupted(
    monkeypatch,
    tmp_path: Path,
) -> None:
    input_manifest = _prepare_manifest(tmp_path)
    input_path = tmp_path / "input_manifests" / "prepare_manifest.json"
    input_manifest.write_json(input_path)

    write_stage_resume_state(
        input_manifest,
        stage_resume_state_from_manifest(
            input_manifest,
            status=STAGE_STATUS_INTERRUPTED,
            active_substage="solvate_states",
            detail="Interrupted during solvent insertion.",
        ),
    )

    expected_output = replace(
        input_manifest,
        result=PrepareWorkflowResult(manifest_path=tmp_path / "outputs" / "prepare" / "manifest.json"),
    )

    called = {}

    def _execute(path: Path, *, evb_system_factory=None):
        called["path"] = path
        return expected_output

    monkeypatch.setattr("evbopenmm.workflow.executor.execute_manifest", _execute)

    output_manifest, action = execute_manifest_with_resume(input_path)

    assert action == RESUME_ACTION_RESUME
    assert output_manifest == expected_output
    assert called["path"] == input_path


def test_executor_force_rerun_ignores_completed_stage_status(
    monkeypatch,
    tmp_path: Path,
) -> None:
    input_manifest = _prepare_manifest(tmp_path)
    input_path = tmp_path / "input_manifests" / "prepare_manifest.json"
    input_manifest.write_json(input_path)

    write_stage_resume_state(
        input_manifest,
        stage_resume_state_from_manifest(
            input_manifest,
            status=STAGE_STATUS_COMPLETED,
            detail="Prepare workflow completed successfully.",
        ),
    )

    expected_output = replace(
        input_manifest,
        result=PrepareWorkflowResult(manifest_path=tmp_path / "outputs" / "prepare" / "manifest.json"),
    )

    def _execute(path: Path, *, evb_system_factory=None):
        return expected_output

    monkeypatch.setattr("evbopenmm.workflow.executor.execute_manifest", _execute)

    output_manifest, action = execute_manifest_with_resume(input_path, force_rerun=True)

    assert action == RESUME_ACTION_RERUN
    assert output_manifest == expected_output
