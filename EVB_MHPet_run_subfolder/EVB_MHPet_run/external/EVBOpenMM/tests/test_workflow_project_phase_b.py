from __future__ import annotations

from dataclasses import replace
from types import SimpleNamespace
from pathlib import Path

import openmm
import pytest
from openmm import app

from evbopenmm.models import FEPSampleRecord, FEPWindowRecord
from evbopenmm.workflow import (
    AnalyzeWorkflowManifest,
    AnalyzeWorkflowResult,
    PROJECT_ACTION_SKIPPED,
    PrepareWorkflowManifest,
    PrepareWorkflowResult,
    ProjectWorkflowManifest,
    ProjectWorkflowResult,
    ProjectWorkflowSpec,
    PROJECT_RESTART_POLICY_CASCADE,
    PROJECT_RESTART_POLICY_STAGE_LOCAL,
    RESUME_ACTION_RERUN,
    RESUME_ACTION_USE_EXISTING,
    RunWorkflowManifest,
    RunWorkflowResult,
    StageFileRecord,
    WorkflowStageStatusSummary,
    WorkflowStatusReport,
    WorkflowProject,
    execute_project_manifest,
    recover_project_manifest,
    suggest_project_restart_policy,
)


FIXTURE_ROOT = Path(__file__).resolve().parent / "fixtures" / "phase_b_water_dimer_workflow"


class _ProjectMappingEVBSystem:
    def __init__(self, state_inputs, **kwargs) -> None:
        self.state_inputs = dict(state_inputs)
        self.kwargs = kwargs
        self.state_names = tuple(self.state_inputs)
        self.pdb_paths = tuple(Path(path) for path in self.state_inputs.values())
        self.missing_residues = {}
        self.force_field_residue_names_list = ["HOH"]
        self.states = {
            state_name: _load_state(Path(path))
            for state_name, path in self.state_inputs.items()
        }
        self._atom_canonical_labels = {}
        for state_name in self.state_names:
            for atom_reference in self._state_atom_references(state_name):
                self._atom_canonical_labels[atom_reference] = atom_reference
        atom_mapping = kwargs.get("atom_mapping") or {}
        for source, target in atom_mapping.items():
            self._atom_canonical_labels[source] = source
            self._atom_canonical_labels[target] = source

    def solvate_states(self, **kwargs) -> dict[str, object]:
        return {"status": "solvated", **kwargs}

    def enable_scaas(self, **kwargs) -> dict[str, object]:
        return dict(kwargs)

    def build_state_systems(self, **kwargs) -> dict[str, openmm.System]:
        systems: dict[str, openmm.System] = {}
        for state_name, state in self.states.items():
            system = openmm.System()
            for atom in state.topology.atoms():
                mass = atom.element.mass.value_in_unit_system(openmm.unit.md_unit_system)
                system.addParticle(float(mass))
            systems[state_name] = system
        return systems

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

    def state_atom_references(self, state_name: str) -> tuple[tuple[str, str, int, str], ...]:
        references: list[tuple[str, str, int, str]] = []
        state = self.states[state_name]
        for atom in state.topology.atoms():
            references.append(
                (
                    state_name,
                    atom.residue.chain.id or "",
                    int(atom.residue.id),
                    (atom.name or "").strip(),
                )
            )
        return tuple(references)

    _state_atom_references = state_atom_references

    @property
    def atom_canonical_labels(self):
        return self._atom_canonical_labels


def _load_state(path: Path) -> SimpleNamespace:
    pdb = app.PDBFile(str(path))
    residue_names = {(atom.residue.name or "").strip() for atom in pdb.topology.atoms()}
    return SimpleNamespace(
        topology=pdb.topology,
        positions=pdb.positions,
        path=path,
        n_atoms=pdb.topology.getNumAtoms(),
        residue_names=residue_names,
    )


def _project_manifest(tmp_path: Path) -> ProjectWorkflowManifest:
    return ProjectWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-project-executor",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=ProjectWorkflowSpec(
            output_directory=Path("workflow/project"),
            prepare_manifest_path=(
                FIXTURE_ROOT / "outputs" / "prepare" / "water_dimer" / "manifests" / "prepare_manifest.json"
            ),
            run_manifest_path=(
                FIXTURE_ROOT / "outputs" / "run" / "mapping_profile" / "manifests" / "run_manifest.json"
            ),
            analyze_manifest_files=(
                StageFileRecord(
                    "profile",
                    FIXTURE_ROOT / "outputs" / "analyze" / "profile" / "manifests" / "analyze_manifest.json",
                ),
            ),
        ),
    )


def _template_only_project_manifest(tmp_path: Path) -> ProjectWorkflowManifest:
    template_root = tmp_path / "templates"
    prepare_spec = PrepareWorkflowManifest.read_json(
        FIXTURE_ROOT / "outputs" / "prepare" / "water_dimer" / "manifests" / "prepare_manifest.json"
    ).spec
    run_spec = RunWorkflowManifest.read_json(
        FIXTURE_ROOT / "outputs" / "run" / "mapping_profile" / "manifests" / "run_manifest.json"
    ).spec
    analyze_spec = AnalyzeWorkflowManifest.read_json(
        FIXTURE_ROOT / "outputs" / "analyze" / "profile" / "manifests" / "analyze_manifest.json"
    ).spec
    prepare_template = PrepareWorkflowManifest(
        project=WorkflowProject("template", output_root=Path("outputs"), project_root=template_root),
        spec=prepare_spec,
    )
    run_template = RunWorkflowManifest(
        project=WorkflowProject("template", output_root=Path("outputs"), project_root=template_root),
        spec=run_spec,
    )
    analyze_template = AnalyzeWorkflowManifest(
        project=WorkflowProject("template", output_root=Path("outputs"), project_root=template_root),
        spec=analyze_spec,
    )
    prepare_template_path = template_root / "prepare_manifest.json"
    run_template_path = template_root / "run_manifest.json"
    analyze_template_path = template_root / "analyze_manifest.json"
    prepare_template.write_json(prepare_template_path)
    run_template.write_json(run_template_path)
    analyze_template.write_json(analyze_template_path)
    return ProjectWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-project-policy",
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


def _template_project_manifest_with_two_analyze_stages(tmp_path: Path) -> ProjectWorkflowManifest:
    template_root = tmp_path / "templates"
    prepare_spec = PrepareWorkflowManifest.read_json(
        FIXTURE_ROOT / "outputs" / "prepare" / "water_dimer" / "manifests" / "prepare_manifest.json"
    ).spec
    run_spec = RunWorkflowManifest.read_json(
        FIXTURE_ROOT / "outputs" / "run" / "mapping_profile" / "manifests" / "run_manifest.json"
    ).spec
    profile_spec = AnalyzeWorkflowManifest.read_json(
        FIXTURE_ROOT / "outputs" / "analyze" / "profile" / "manifests" / "analyze_manifest.json"
    ).spec
    replica_spec = AnalyzeWorkflowManifest.read_json(
        FIXTURE_ROOT / "outputs" / "analyze" / "profile_replicas" / "manifests" / "analyze_manifest.json"
    ).spec
    prepare_template = PrepareWorkflowManifest(
        project=WorkflowProject("template", output_root=Path("outputs"), project_root=template_root),
        spec=prepare_spec,
    )
    run_template = RunWorkflowManifest(
        project=WorkflowProject("template", output_root=Path("outputs"), project_root=template_root),
        spec=run_spec,
    )
    profile_template = AnalyzeWorkflowManifest(
        project=WorkflowProject("template", output_root=Path("outputs"), project_root=template_root),
        spec=profile_spec,
    )
    replica_template = AnalyzeWorkflowManifest(
        project=WorkflowProject("template", output_root=Path("outputs"), project_root=template_root),
        spec=replica_spec,
    )
    prepare_template_path = template_root / "prepare_manifest.json"
    run_template_path = template_root / "run_manifest.json"
    profile_template_path = template_root / "analyze_profile_manifest.json"
    replica_template_path = template_root / "analyze_profile_replicas_manifest.json"
    prepare_template.write_json(prepare_template_path)
    run_template.write_json(run_template_path)
    profile_template.write_json(profile_template_path)
    replica_template.write_json(replica_template_path)
    return ProjectWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-project-multi-analyze",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=ProjectWorkflowSpec(
            output_directory=Path("workflow/project"),
            prepare_manifest_path=prepare_template_path,
            run_manifest_path=run_template_path,
            analyze_manifest_files=(
                StageFileRecord("profile", profile_template_path),
                StageFileRecord("profile_replicas", replica_template_path),
            ),
        ),
    )


def _with_manifest_path(manifest, output_path: Path):
    if isinstance(manifest, PrepareWorkflowManifest):
        return replace(manifest, result=PrepareWorkflowResult(manifest_path=output_path))
    if isinstance(manifest, RunWorkflowManifest):
        return replace(manifest, result=RunWorkflowResult(manifest_path=output_path))
    if isinstance(manifest, AnalyzeWorkflowManifest):
        return replace(manifest, result=AnalyzeWorkflowResult(manifest_path=output_path))
    raise TypeError(type(manifest).__name__)


def _project_output_manifest_for_recovery(tmp_path: Path) -> ProjectWorkflowManifest:
    return ProjectWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-project-policy",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=ProjectWorkflowSpec(
            output_directory=Path("workflow/project"),
            prepare_manifest_path=tmp_path / "prepare_manifest.json",
        ),
        result=ProjectWorkflowResult(
            manifest_path=tmp_path / "outputs" / "workflow" / "project" / "manifests" / "project_manifest.json",
        ),
    )


@pytest.mark.xfail(
    reason="Phase-B fixture manifests carry the generator machine's absolute input paths, so "
    "the executed manifest can't resolve inputs/reactant.pdb off that machine (fails in CI). "
    "Needs portable $PROJECT_ROOT manifest resolution (tracked); stage-resume behaviour is "
    "covered by test_workflow_execute/resume_phase_b.",
    strict=False,
)
def test_execute_project_manifest_chains_stage_templates_with_stage_level_resume(tmp_path: Path) -> None:
    project_manifest = _project_manifest(tmp_path)
    input_path = tmp_path / "input_manifests" / "project_manifest.json"
    project_manifest.write_json(input_path)

    first_output = execute_project_manifest(input_path, evb_system_factory=_ProjectMappingEVBSystem)

    assert first_output.result is not None
    assert first_output.result.manifest_path == (
        tmp_path / "outputs" / "workflow" / "project" / "manifests" / "project_manifest.json"
    )
    assert first_output.result.manifest_path.exists()
    assert [record.stage_name for record in first_output.result.stage_results] == ["prepare", "run", "analyze"]
    assert [record.action for record in first_output.result.stage_results] == ["rerun", "rerun", "rerun"]
    assert [record.label for record in first_output.result.stage_results] == [
        "prepare",
        "mapping_fep_evb_profile",
        "profile",
    ]
    for record in first_output.result.stage_results:
        assert record.output_manifest_path.exists()

    resolved_inputs = {record.label: record.path for record in first_output.result.resolved_input_manifests}
    run_input_manifest = RunWorkflowManifest.read_json(resolved_inputs["run_input_manifest"])
    analyze_input_manifest = AnalyzeWorkflowManifest.read_json(resolved_inputs["analyze_input_manifest_profile"])

    assert run_input_manifest.spec.prepared_manifest_path == first_output.result.stage_results[0].output_manifest_path
    assert analyze_input_manifest.spec.run_manifest_path == first_output.result.stage_results[1].output_manifest_path
    assert (
        tmp_path / "outputs" / "prepare" / "water_dimer" / "restart" / "stage_status.json"
    ).exists()
    assert (
        tmp_path / "outputs" / "run" / "mapping_profile" / "restart" / "stage_status.json"
    ).exists()
    assert (
        tmp_path / "outputs" / "analyze" / "profile" / "restart" / "stage_status.json"
    ).exists()

    second_output = execute_project_manifest(input_path, evb_system_factory=_ProjectMappingEVBSystem)

    assert second_output.result is not None
    assert [record.action for record in second_output.result.stage_results] == [
        "use_existing",
        "use_existing",
        "use_existing",
    ]


def test_execute_project_manifest_cascades_reruns_after_upstream_change(
    monkeypatch,
    tmp_path: Path,
) -> None:
    project_manifest = _template_only_project_manifest(tmp_path)
    input_path = tmp_path / "input_manifests" / "project_manifest.json"
    project_manifest.write_json(input_path)

    calls: list[tuple[str, bool]] = []

    def _execute(path: Path, *, force_rerun: bool = False, evb_system_factory=None):
        manifest_name = path.name
        if manifest_name.startswith("prepare_") or manifest_name == "prepare_input_manifest.json":
            manifest = PrepareWorkflowManifest.read_json(path)
            calls.append(("prepare", force_rerun))
            return _with_manifest_path(manifest, tmp_path / "outputs" / "prepare" / "manifest.json"), RESUME_ACTION_RERUN
        if manifest_name.startswith("run_") or manifest_name == "run_input_manifest.json":
            manifest = RunWorkflowManifest.read_json(path)
            calls.append(("run", force_rerun))
            action = RESUME_ACTION_RERUN if force_rerun else RESUME_ACTION_USE_EXISTING
            return _with_manifest_path(manifest, tmp_path / "outputs" / "run" / "manifest.json"), action
        manifest = AnalyzeWorkflowManifest.read_json(path)
        calls.append(("analyze", force_rerun))
        action = RESUME_ACTION_RERUN if force_rerun else RESUME_ACTION_USE_EXISTING
        return _with_manifest_path(manifest, tmp_path / "outputs" / "analyze" / "manifest.json"), action

    monkeypatch.setattr("evbopenmm.workflow.project.execute_manifest_with_resume", _execute)

    output_manifest = execute_project_manifest(
        input_path,
        restart_policy=PROJECT_RESTART_POLICY_CASCADE,
    )

    assert output_manifest.result is not None
    assert calls == [("prepare", False), ("run", True), ("analyze", True)]
    assert [record.action for record in output_manifest.result.stage_results] == [
        RESUME_ACTION_RERUN,
        RESUME_ACTION_RERUN,
        RESUME_ACTION_RERUN,
    ]


def test_execute_project_manifest_stage_local_policy_keeps_independent_reuse(
    monkeypatch,
    tmp_path: Path,
) -> None:
    project_manifest = _template_only_project_manifest(tmp_path)
    input_path = tmp_path / "input_manifests" / "project_manifest.json"
    project_manifest.write_json(input_path)

    calls: list[tuple[str, bool]] = []

    def _execute(path: Path, *, force_rerun: bool = False, evb_system_factory=None):
        manifest_name = path.name
        if manifest_name.startswith("prepare_") or manifest_name == "prepare_input_manifest.json":
            manifest = PrepareWorkflowManifest.read_json(path)
            calls.append(("prepare", force_rerun))
            return _with_manifest_path(manifest, tmp_path / "outputs" / "prepare" / "manifest.json"), RESUME_ACTION_RERUN
        if manifest_name.startswith("run_") or manifest_name == "run_input_manifest.json":
            manifest = RunWorkflowManifest.read_json(path)
            calls.append(("run", force_rerun))
            return _with_manifest_path(manifest, tmp_path / "outputs" / "run" / "manifest.json"), RESUME_ACTION_USE_EXISTING
        manifest = AnalyzeWorkflowManifest.read_json(path)
        calls.append(("analyze", force_rerun))
        return _with_manifest_path(manifest, tmp_path / "outputs" / "analyze" / "manifest.json"), RESUME_ACTION_USE_EXISTING

    monkeypatch.setattr("evbopenmm.workflow.project.execute_manifest_with_resume", _execute)

    output_manifest = execute_project_manifest(
        input_path,
        restart_policy=PROJECT_RESTART_POLICY_STAGE_LOCAL,
    )

    assert output_manifest.result is not None
    assert calls == [("prepare", False), ("run", False), ("analyze", False)]
    assert [record.action for record in output_manifest.result.stage_results] == [
        RESUME_ACTION_RERUN,
        RESUME_ACTION_USE_EXISTING,
        RESUME_ACTION_USE_EXISTING,
    ]


def test_execute_project_manifest_from_run_reruns_run_and_downstream(
    monkeypatch,
    tmp_path: Path,
) -> None:
    project_manifest = _template_only_project_manifest(tmp_path)
    input_path = tmp_path / "input_manifests" / "project_manifest.json"
    project_manifest.write_json(input_path)

    calls: list[tuple[str, bool]] = []

    def _execute(path: Path, *, force_rerun: bool = False, evb_system_factory=None):
        manifest_name = path.name
        if manifest_name.startswith("prepare_") or manifest_name == "prepare_input_manifest.json":
            manifest = PrepareWorkflowManifest.read_json(path)
            calls.append(("prepare", force_rerun))
            action = RESUME_ACTION_RERUN if force_rerun else RESUME_ACTION_USE_EXISTING
            return _with_manifest_path(manifest, tmp_path / "outputs" / "prepare" / "manifest.json"), action
        if manifest_name.startswith("run_") or manifest_name == "run_input_manifest.json":
            manifest = RunWorkflowManifest.read_json(path)
            calls.append(("run", force_rerun))
            action = RESUME_ACTION_RERUN if force_rerun else RESUME_ACTION_USE_EXISTING
            return _with_manifest_path(manifest, tmp_path / "outputs" / "run" / "manifest.json"), action
        manifest = AnalyzeWorkflowManifest.read_json(path)
        calls.append(("analyze", force_rerun))
        action = RESUME_ACTION_RERUN if force_rerun else RESUME_ACTION_USE_EXISTING
        return _with_manifest_path(manifest, tmp_path / "outputs" / "analyze" / "manifest.json"), action

    monkeypatch.setattr("evbopenmm.workflow.project.execute_manifest_with_resume", _execute)

    output_manifest = execute_project_manifest(input_path, start_stage="run")

    assert output_manifest.result is not None
    assert calls == [("prepare", False), ("run", True), ("analyze", True)]
    assert [record.action for record in output_manifest.result.stage_results] == [
        RESUME_ACTION_USE_EXISTING,
        RESUME_ACTION_RERUN,
        RESUME_ACTION_RERUN,
    ]


def test_execute_project_manifest_from_analyze_reruns_only_analyze_tail(
    monkeypatch,
    tmp_path: Path,
) -> None:
    project_manifest = _template_only_project_manifest(tmp_path)
    input_path = tmp_path / "input_manifests" / "project_manifest.json"
    project_manifest.write_json(input_path)

    calls: list[tuple[str, bool]] = []

    def _execute(path: Path, *, force_rerun: bool = False, evb_system_factory=None):
        manifest_name = path.name
        if manifest_name.startswith("prepare_") or manifest_name == "prepare_input_manifest.json":
            manifest = PrepareWorkflowManifest.read_json(path)
            calls.append(("prepare", force_rerun))
            action = RESUME_ACTION_RERUN if force_rerun else RESUME_ACTION_USE_EXISTING
            return _with_manifest_path(manifest, tmp_path / "outputs" / "prepare" / "manifest.json"), action
        if manifest_name.startswith("run_") or manifest_name == "run_input_manifest.json":
            manifest = RunWorkflowManifest.read_json(path)
            calls.append(("run", force_rerun))
            action = RESUME_ACTION_RERUN if force_rerun else RESUME_ACTION_USE_EXISTING
            return _with_manifest_path(manifest, tmp_path / "outputs" / "run" / "manifest.json"), action
        manifest = AnalyzeWorkflowManifest.read_json(path)
        calls.append(("analyze", force_rerun))
        action = RESUME_ACTION_RERUN if force_rerun else RESUME_ACTION_USE_EXISTING
        return _with_manifest_path(manifest, tmp_path / "outputs" / "analyze" / "manifest.json"), action

    monkeypatch.setattr("evbopenmm.workflow.project.execute_manifest_with_resume", _execute)

    output_manifest = execute_project_manifest(input_path, start_stage="analyze")

    assert output_manifest.result is not None
    assert calls == [("prepare", False), ("run", False), ("analyze", True)]
    assert [record.action for record in output_manifest.result.stage_results] == [
        RESUME_ACTION_USE_EXISTING,
        RESUME_ACTION_USE_EXISTING,
        RESUME_ACTION_RERUN,
    ]


def test_execute_project_manifest_analyze_label_reruns_only_matching_analyze_stage(
    monkeypatch,
    tmp_path: Path,
) -> None:
    project_manifest = _template_project_manifest_with_two_analyze_stages(tmp_path)
    input_path = tmp_path / "input_manifests" / "project_manifest.json"
    project_manifest.write_json(input_path)

    calls: list[tuple[str, bool]] = []

    def _execute(path: Path, *, force_rerun: bool = False, evb_system_factory=None):
        manifest_name = path.name
        if manifest_name.startswith("prepare_") or manifest_name == "prepare_input_manifest.json":
            manifest = PrepareWorkflowManifest.read_json(path)
            calls.append(("prepare", force_rerun))
            action = RESUME_ACTION_RERUN if force_rerun else RESUME_ACTION_USE_EXISTING
            return _with_manifest_path(manifest, tmp_path / "outputs" / "prepare" / "manifest.json"), action
        if manifest_name.startswith("run_") or manifest_name == "run_input_manifest.json":
            manifest = RunWorkflowManifest.read_json(path)
            calls.append(("run", force_rerun))
            action = RESUME_ACTION_RERUN if force_rerun else RESUME_ACTION_USE_EXISTING
            return _with_manifest_path(manifest, tmp_path / "outputs" / "run" / "manifest.json"), action
        manifest = AnalyzeWorkflowManifest.read_json(path)
        analyze_label = "profile_replicas" if "profile_replicas" in manifest_name else "profile"
        calls.append((f"analyze:{analyze_label}", force_rerun))
        action = RESUME_ACTION_RERUN if force_rerun else RESUME_ACTION_USE_EXISTING
        return (
            _with_manifest_path(manifest, tmp_path / "outputs" / "analyze" / analyze_label / "manifest.json"),
            action,
        )

    monkeypatch.setattr("evbopenmm.workflow.project.execute_manifest_with_resume", _execute)

    output_manifest = execute_project_manifest(input_path, analyze_label="profile_replicas")

    assert output_manifest.result is not None
    assert calls == [("prepare", False), ("run", False), ("analyze:profile_replicas", True)]
    assert [record.label for record in output_manifest.result.stage_results] == [
        "prepare",
        "mapping_fep_evb_profile",
        "profile",
        "profile_replicas",
    ]
    assert [record.action for record in output_manifest.result.stage_results] == [
        RESUME_ACTION_USE_EXISTING,
        RESUME_ACTION_USE_EXISTING,
        PROJECT_ACTION_SKIPPED,
        RESUME_ACTION_RERUN,
    ]


def test_suggest_project_restart_policy_prefers_stage_local_for_analyze_only_recovery() -> None:
    report = WorkflowStatusReport(
        source_manifest_path=Path("project_manifest.json"),
        manifest_type="project",
        workflow_name="phase-b-project-policy",
        stage_statuses=(
            WorkflowStageStatusSummary(
                stage_name="prepare",
                label="prepare",
                manifest_type="prepare",
                input_manifest_path=Path("prepare.json"),
                status_path=Path("prepare_status.json"),
                status_exists=True,
                status="completed",
            ),
            WorkflowStageStatusSummary(
                stage_name="run",
                label="mapping_fep_evb_profile",
                manifest_type="run",
                input_manifest_path=Path("run.json"),
                status_path=Path("run_status.json"),
                status_exists=True,
                status="completed",
            ),
            WorkflowStageStatusSummary(
                stage_name="analyze",
                label="profile",
                manifest_type="analyze",
                input_manifest_path=Path("analyze.json"),
                status_path=Path("analyze_status.json"),
                status_exists=True,
                status="failed",
            ),
        ),
    )

    assert suggest_project_restart_policy(report) == PROJECT_RESTART_POLICY_STAGE_LOCAL


def test_suggest_project_restart_policy_prefers_cascade_for_run_recovery() -> None:
    report = WorkflowStatusReport(
        source_manifest_path=Path("project_manifest.json"),
        manifest_type="project",
        workflow_name="phase-b-project-policy",
        stage_statuses=(
            WorkflowStageStatusSummary(
                stage_name="prepare",
                label="prepare",
                manifest_type="prepare",
                input_manifest_path=Path("prepare.json"),
                status_path=Path("prepare_status.json"),
                status_exists=True,
                status="completed",
            ),
            WorkflowStageStatusSummary(
                stage_name="run",
                label="mapping_fep_evb_profile",
                manifest_type="run",
                input_manifest_path=Path("run.json"),
                status_path=Path("run_status.json"),
                status_exists=True,
                status="interrupted",
            ),
        ),
    )

    assert suggest_project_restart_policy(report) == PROJECT_RESTART_POLICY_CASCADE


def test_recover_project_manifest_selects_policy_from_status_view(
    monkeypatch,
    tmp_path: Path,
) -> None:
    report = WorkflowStatusReport(
        source_manifest_path=tmp_path / "project_manifest.json",
        manifest_type="project",
        workflow_name="phase-b-project-policy",
        stage_statuses=(
            WorkflowStageStatusSummary(
                stage_name="prepare",
                label="prepare",
                manifest_type="prepare",
                input_manifest_path=tmp_path / "prepare.json",
                status_path=tmp_path / "prepare_status.json",
                status_exists=True,
                status="completed",
            ),
            WorkflowStageStatusSummary(
                stage_name="run",
                label="mapping_fep_evb_profile",
                manifest_type="run",
                input_manifest_path=tmp_path / "run.json",
                status_path=tmp_path / "run_status.json",
                status_exists=True,
                status="interrupted",
            ),
        ),
    )
    expected = _project_output_manifest_for_recovery(tmp_path)
    calls = {}

    monkeypatch.setattr("evbopenmm.workflow.status.collect_workflow_status", lambda path: report)

    def _execute(path: Path, *, force_rerun: bool = False, restart_policy: str = "cascade", evb_system_factory=None):
        calls["path"] = path
        calls["force_rerun"] = force_rerun
        calls["restart_policy"] = restart_policy
        return expected

    monkeypatch.setattr("evbopenmm.workflow.project.execute_project_manifest", _execute)

    output_manifest, restart_policy = recover_project_manifest(tmp_path / "project_manifest.json")

    assert output_manifest == expected
    assert restart_policy == PROJECT_RESTART_POLICY_CASCADE
    assert calls == {
        "path": tmp_path / "project_manifest.json",
        "force_rerun": False,
        "restart_policy": PROJECT_RESTART_POLICY_CASCADE,
    }


def test_recover_project_manifest_from_stage_bypasses_status_policy_selection(
    monkeypatch,
    tmp_path: Path,
) -> None:
    expected = _project_output_manifest_for_recovery(tmp_path)
    calls = {}

    def _execute(
        path: Path,
        *,
        force_rerun: bool = False,
        restart_policy: str = "cascade",
        start_stage: str | None = None,
        evb_system_factory=None,
    ):
        calls["path"] = path
        calls["force_rerun"] = force_rerun
        calls["restart_policy"] = restart_policy
        calls["start_stage"] = start_stage
        return expected

    monkeypatch.setattr(
        "evbopenmm.workflow.status.collect_workflow_status",
        lambda path: (_ for _ in ()).throw(AssertionError("status view should not be consulted")),
    )
    monkeypatch.setattr("evbopenmm.workflow.project.execute_project_manifest", _execute)

    output_manifest, recovery_mode = recover_project_manifest(
        tmp_path / "project_manifest.json",
        start_stage="run",
    )

    assert output_manifest == expected
    assert recovery_mode == "from_run"
    assert calls == {
        "path": tmp_path / "project_manifest.json",
        "force_rerun": False,
        "restart_policy": "cascade",
        "start_stage": "run",
    }


def test_recover_project_manifest_for_analyze_label_bypasses_status_policy_selection(
    monkeypatch,
    tmp_path: Path,
) -> None:
    expected = _project_output_manifest_for_recovery(tmp_path)
    calls = {}

    def _execute(
        path: Path,
        *,
        force_rerun: bool = False,
        restart_policy: str = "cascade",
        start_stage: str | None = None,
        analyze_label: str | None = None,
        evb_system_factory=None,
    ):
        calls["path"] = path
        calls["force_rerun"] = force_rerun
        calls["restart_policy"] = restart_policy
        calls["start_stage"] = start_stage
        calls["analyze_label"] = analyze_label
        return expected

    monkeypatch.setattr(
        "evbopenmm.workflow.status.collect_workflow_status",
        lambda path: (_ for _ in ()).throw(AssertionError("status view should not be consulted")),
    )
    monkeypatch.setattr("evbopenmm.workflow.project.execute_project_manifest", _execute)

    output_manifest, recovery_mode = recover_project_manifest(
        tmp_path / "project_manifest.json",
        analyze_label="profile_replicas",
    )

    assert output_manifest == expected
    assert recovery_mode == "analyze_label:profile_replicas"
    assert calls == {
        "path": tmp_path / "project_manifest.json",
        "force_rerun": False,
        "restart_policy": "cascade",
        "start_stage": None,
        "analyze_label": "profile_replicas",
    }
