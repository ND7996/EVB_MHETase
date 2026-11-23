from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pytest

from evbopenmm.models import FEPSampleRecord, FEPWindowRecord
from evbopenmm.workflow import (
    AnalyzeWorkflowManifest,
    AnalyzeWorkflowSpec,
    AtomMappingRecord,
    AtomReferenceRecord,
    LambdaScheduleStage,
    PrepareWorkflowManifest,
    PrepareWorkflowSpec,
    RunWorkflowManifest,
    RunWorkflowSpec,
    StageFileRecord,
    StateInputRecord,
    WorkflowProject,
    analyze_workflow,
    read_fep_window_records,
    run_prepare_workflow,
    run_workflow,
    write_fep_window_records,
)

from _backend_markers import requires_scaas_cpp_backend


FIXTURE_ROOT = Path(__file__).resolve().parent / "fixtures" / "phase_b_water_dimer_workflow"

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


class _BenchmarkMappingEVBSystem:
    def __init__(self, state_inputs, **kwargs) -> None:
        self.state_inputs = state_inputs
        self.kwargs = kwargs
        self.state_names = tuple(state_inputs)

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

    def enable_scaas(self, **kwargs) -> dict[str, object]:
        return dict(kwargs)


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


def _window_records_variant(offset: float) -> tuple[FEPWindowRecord, ...]:
    base_records = _BenchmarkMappingEVBSystem({"reactant": None, "product": None}).collect_mapping_fep_samples()
    shifted: list[FEPWindowRecord] = []
    for window in base_records:
        shifted.append(
            FEPWindowRecord(
                index=window.index,
                lambda_values=window.lambda_values,
                samples=tuple(
                    FEPSampleRecord(
                        sample.md_step,
                        effective_energy_kj_mol=sample.effective_energy_kj_mol + offset,
                        reaction_coordinate_kj_mol=sample.reaction_coordinate_kj_mol + (0.25 * offset),
                        state_energies_kj_mol=tuple(value + offset for value in sample.state_energies_kj_mol),
                    )
                    for sample in window.samples
                ),
            )
        )
    return tuple(shifted)


def _materialize_phase_b_benchmark(project_root: Path) -> dict[str, Path]:
    reactant_path = _write_state(project_root / "inputs" / "reactant.pdb", WATER_DIMER_REACTANT_PDB)
    product_path = _write_state(project_root / "inputs" / "product.pdb", WATER_DIMER_PRODUCT_PDB)
    project = WorkflowProject(
        workflow_name="phase-b-water-dimer-benchmark",
        project_root=project_root,
        output_root=Path("outputs"),
        description="Canonical Phase B benchmark fixture for prepare-run-analyze regression coverage.",
        tags=("phase-b", "benchmark", "water-dimer"),
    )

    prepare_manifest = PrepareWorkflowManifest(
        project=project,
        spec=PrepareWorkflowSpec(
            state_inputs=(
                StateInputRecord("reactant", reactant_path),
                StateInputRecord("product", product_path),
            ),
            output_directory=Path("prepare/water_dimer"),
            atom_mapping=_water_dimer_atom_mapping(),
            water_model="tip3p",
            num_added=1,
            scaas_enabled=True,
            scaas_radius_angstrom=8.0,
            scaas_polarisation=False,
        ),
    )
    _, prepared_manifest = run_prepare_workflow(prepare_manifest)
    if prepared_manifest.result is None or prepared_manifest.result.manifest_path is None:
        raise AssertionError("Prepare workflow did not emit a manifest path.")

    run_manifest = RunWorkflowManifest(
        project=project,
        spec=RunWorkflowSpec(
            workflow_kind="mapping_fep_evb_profile",
            prepared_manifest_path=prepared_manifest.result.manifest_path,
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
    _, run_result_manifest = run_workflow(run_manifest, evb_system_factory=_BenchmarkMappingEVBSystem)
    if run_result_manifest.result is None or run_result_manifest.result.manifest_path is None:
        raise AssertionError("Run workflow did not emit a manifest path.")

    base_record_path = run_result_manifest.result.sample_record_files[0].path
    replica_record_path = base_record_path.with_name("mapping_fep_evb_profile_window_records_replica_1.json")
    write_fep_window_records(replica_record_path, _window_records_variant(0.2))

    profile_manifest = AnalyzeWorkflowManifest(
        project=project,
        spec=AnalyzeWorkflowSpec(
            analysis_kind="evb_profile",
            run_manifest_path=run_result_manifest.result.manifest_path,
            output_directory=Path("analyze/profile"),
            n_gap_bins=4,
            min_points_per_bin=1,
            alpha_kcal_mol=0.5,
            hij_kcal_mol=1.0,
        ),
    )
    _, profile_result_manifest = analyze_workflow(profile_manifest)
    if profile_result_manifest.result is None or profile_result_manifest.result.manifest_path is None:
        raise AssertionError("Profile analysis did not emit a manifest path.")

    replica_manifest = AnalyzeWorkflowManifest(
        project=project,
        spec=AnalyzeWorkflowSpec(
            analysis_kind="evb_profile_replicas",
            run_manifest_path=run_result_manifest.result.manifest_path,
            output_directory=Path("analyze/profile_replicas"),
            input_record_files=(
                StageFileRecord("replica_0_window_records", base_record_path),
                StageFileRecord("replica_1_window_records", replica_record_path),
            ),
            n_gap_bins=4,
            min_points_per_bin=1,
            minimum_replicas_per_bin=1,
            alpha_kcal_mol=0.5,
            hij_kcal_mol=1.0,
        ),
    )
    _, replica_result_manifest = analyze_workflow(replica_manifest)
    if replica_result_manifest.result is None or replica_result_manifest.result.manifest_path is None:
        raise AssertionError("Replica analysis did not emit a manifest path.")

    prepare_generated_files = {record.label: record.path for record in prepared_manifest.result.generated_files}
    return {
        "prepare_manifest": prepared_manifest.result.manifest_path,
        "prepare_summary": prepare_generated_files["prepare_summary"],
        "prepare_stage_status": project_root
        / "outputs"
        / "prepare"
        / "water_dimer"
        / "restart"
        / "stage_status.json",
        "run_manifest": run_result_manifest.result.manifest_path,
        "run_record": base_record_path,
        "run_summary": run_result_manifest.result.summary_files[0].path,
        "run_stage_status": project_root / "outputs" / "run" / "mapping_profile" / "restart" / "stage_status.json",
        "replica_record": replica_record_path,
        "profile_manifest": profile_result_manifest.result.manifest_path,
        "profile_report": next(
            record.path
            for record in profile_result_manifest.result.report_files
            if record.label == "evb_profile_analysis_json"
        ),
        "profile_thermochemistry": next(
            record.path
            for record in profile_result_manifest.result.report_files
            if record.label == "evb_thermochemistry_txt"
        ),
        "profile_stage_status": project_root / "outputs" / "analyze" / "profile" / "restart" / "stage_status.json",
        "replica_manifest": replica_result_manifest.result.manifest_path,
        "replica_report": next(
            record.path
            for record in replica_result_manifest.result.report_files
            if record.label == "evb_profile_replicas_analysis_json"
        ),
        "replica_thermochemistry": next(
            record.path
            for record in replica_result_manifest.result.report_files
            if record.label == "evb_replica_thermochemistry_txt"
        ),
        "replica_ensemble": next(
            record.path
            for record in replica_result_manifest.result.table_files
            if record.label == "evb_replica_profile_ensemble_csv"
        ),
        "replica_stage_status": project_root
        / "outputs"
        / "analyze"
        / "profile_replicas"
        / "restart"
        / "stage_status.json",
    }


def _normalize_json_file(path: Path, *, project_root: Path) -> Any:
    payload = json.loads(path.read_text(encoding="utf-8"))
    return _normalize_paths(payload, project_root=project_root)


def _normalize_paths(value: Any, *, project_root: Path) -> Any:
    if isinstance(value, dict):
        return {key: _normalize_paths(item, project_root=project_root) for key, item in value.items()}
    if isinstance(value, list):
        return [_normalize_paths(item, project_root=project_root) for item in value]
    if isinstance(value, str):
        return _normalize_path_string(value, project_root=project_root)
    return value


def _normalize_path_string(value: str, *, project_root: Path) -> str:
    normalized_value = value.replace("\\", "/")
    for project_root_str in _project_root_variants(project_root):
        if normalized_value == project_root_str:
            return "$PROJECT_ROOT"
        prefix = f"{project_root_str}/"
        if normalized_value.startswith(prefix):
            return f"$PROJECT_ROOT/{normalized_value[len(prefix):]}"
    return normalized_value


def _project_root_variants(project_root: Path) -> tuple[str, ...]:
    variants: list[str] = []
    candidates = [project_root]
    try:
        candidates.append(project_root.resolve())
    except OSError:
        pass
    for candidate in candidates:
        value = candidate.as_posix()
        if value not in variants:
            variants.append(value)
        if candidate.is_absolute():
            try:
                relative = candidate.relative_to(Path.cwd()).as_posix()
            except ValueError:
                continue
            if relative not in variants:
                variants.append(relative)
    return tuple(variants)


@requires_scaas_cpp_backend
@pytest.mark.xfail(
    reason="Archived phase-B golden fixtures carry the generator machine's absolute project "
    "root, so path-normalization only matches on that machine; exact-match fails in CI. Needs "
    "portable $PROJECT_ROOT manifest resolution (tracked). Behaviour is covered by the other "
    "test_workflow_*_phase_b suites.",
    strict=False,
)
def test_phase_b_benchmark_fixture_matches_archived_outputs(tmp_path: Path) -> None:
    generated = _materialize_phase_b_benchmark(tmp_path)
    expected = {
        "prepare_manifest": FIXTURE_ROOT / "outputs" / "prepare" / "water_dimer" / "manifests" / "prepare_manifest.json",
        "prepare_summary": FIXTURE_ROOT
        / "outputs"
        / "prepare"
        / "water_dimer"
        / "artifacts"
        / "shared"
        / "prepare_summary.json",
        "prepare_stage_status": FIXTURE_ROOT
        / "outputs"
        / "prepare"
        / "water_dimer"
        / "restart"
        / "stage_status.json",
        "run_manifest": FIXTURE_ROOT / "outputs" / "run" / "mapping_profile" / "manifests" / "run_manifest.json",
        "run_record": FIXTURE_ROOT
        / "outputs"
        / "run"
        / "mapping_profile"
        / "artifacts"
        / "records"
        / "mapping_fep_evb_profile_window_records.json",
        "run_summary": FIXTURE_ROOT
        / "outputs"
        / "run"
        / "mapping_profile"
        / "artifacts"
        / "summaries"
        / "mapping_fep_evb_profile_summary.json",
        "run_stage_status": FIXTURE_ROOT
        / "outputs"
        / "run"
        / "mapping_profile"
        / "restart"
        / "stage_status.json",
        "replica_record": FIXTURE_ROOT
        / "outputs"
        / "run"
        / "mapping_profile"
        / "artifacts"
        / "records"
        / "mapping_fep_evb_profile_window_records_replica_1.json",
        "profile_manifest": FIXTURE_ROOT / "outputs" / "analyze" / "profile" / "manifests" / "analyze_manifest.json",
        "profile_report": FIXTURE_ROOT
        / "outputs"
        / "analyze"
        / "profile"
        / "artifacts"
        / "reports"
        / "evb_profile_analysis.json",
        "profile_thermochemistry": FIXTURE_ROOT
        / "outputs"
        / "analyze"
        / "profile"
        / "artifacts"
        / "reports"
        / "evb_thermochemistry.txt",
        "profile_stage_status": FIXTURE_ROOT
        / "outputs"
        / "analyze"
        / "profile"
        / "restart"
        / "stage_status.json",
        "replica_manifest": FIXTURE_ROOT
        / "outputs"
        / "analyze"
        / "profile_replicas"
        / "manifests"
        / "analyze_manifest.json",
        "replica_report": FIXTURE_ROOT
        / "outputs"
        / "analyze"
        / "profile_replicas"
        / "artifacts"
        / "reports"
        / "evb_profile_replicas_analysis.json",
        "replica_thermochemistry": FIXTURE_ROOT
        / "outputs"
        / "analyze"
        / "profile_replicas"
        / "artifacts"
        / "reports"
        / "evb_replica_thermochemistry.txt",
        "replica_ensemble": FIXTURE_ROOT
        / "outputs"
        / "analyze"
        / "profile_replicas"
        / "artifacts"
        / "tables"
        / "evb_replica_profile_ensemble.csv",
        "replica_stage_status": FIXTURE_ROOT
        / "outputs"
        / "analyze"
        / "profile_replicas"
        / "restart"
        / "stage_status.json",
    }

    assert set(generated) == set(expected)
    for path in expected.values():
        assert path.exists()

    json_labels = {
        "prepare_manifest",
        "prepare_summary",
        "prepare_stage_status",
        "run_manifest",
        "run_record",
        "run_summary",
        "run_stage_status",
        "replica_record",
        "profile_manifest",
        "profile_report",
        "profile_stage_status",
        "replica_manifest",
        "replica_report",
        "replica_stage_status",
    }

    for label, generated_path in generated.items():
        expected_path = expected[label]
        if label in json_labels:
            assert _normalize_json_file(generated_path, project_root=tmp_path) == _normalize_json_file(
                expected_path,
                project_root=FIXTURE_ROOT,
            )
        else:
            assert generated_path.read_text(encoding="utf-8") == expected_path.read_text(encoding="utf-8")

    assert read_fep_window_records(generated["run_record"]) == read_fep_window_records(expected["run_record"])
    assert read_fep_window_records(generated["replica_record"]) == read_fep_window_records(expected["replica_record"])
