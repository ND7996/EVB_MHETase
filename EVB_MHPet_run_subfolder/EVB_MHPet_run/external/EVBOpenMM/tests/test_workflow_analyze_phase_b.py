from __future__ import annotations

import json
from pathlib import Path

import pytest

from evbopenmm.models import FEPSampleRecord, FEPWindowRecord
from evbopenmm.workflow import (
    AnalyzeWorkflowManifest,
    AnalyzeWorkflowSpec,
    PrepareWorkflowManifest,
    PrepareWorkflowSpec,
    RunWorkflowManifest,
    RunWorkflowResult,
    RunWorkflowSpec,
    StageFileRecord,
    StateInputRecord,
    WorkflowProject,
    analyze_workflow,
    read_fep_window_records,
    write_fep_window_records,
)


def _write_placeholder_state(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("END\n", encoding="utf-8")
    return path


def _window_records() -> tuple[FEPWindowRecord, ...]:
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


def _window_records_variant(offset: float) -> tuple[FEPWindowRecord, ...]:
    base_records = _window_records()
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


def _prepare_manifest(tmp_path: Path) -> tuple[PrepareWorkflowManifest, Path]:
    manifest = PrepareWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-analyze-smoke",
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
    path = tmp_path / "manifests" / "prepare_manifest.json"
    manifest.write_json(path)
    return manifest, path


def _run_manifest(
    tmp_path: Path,
    *,
    prepare_manifest_path: Path,
    sample_record_path: Path | None = None,
) -> tuple[RunWorkflowManifest, Path]:
    result = None
    if sample_record_path is not None:
        result = RunWorkflowResult(
            sample_record_files=(StageFileRecord("mapping_window_records", sample_record_path),),
        )
    manifest = RunWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-analyze-smoke",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=RunWorkflowSpec(
            workflow_kind="mapping_fep_evb_profile",
            prepared_manifest_path=prepare_manifest_path,
            output_directory=Path("run/mapping"),
            temperature_kelvin=300.0,
        ),
        result=result,
    )
    path = tmp_path / "manifests" / "run_manifest.json"
    manifest.write_json(path)
    return manifest, path


def test_fep_window_record_json_round_trip(tmp_path: Path) -> None:
    window_records = _window_records()
    record_path = tmp_path / "records" / "windows.json"

    write_fep_window_records(record_path, window_records)

    assert read_fep_window_records(record_path) == window_records


def test_analyze_workflow_runs_mapping_fep_umbrella_from_run_manifest_records(tmp_path: Path) -> None:
    _, prepare_manifest_path = _prepare_manifest(tmp_path)
    record_path = tmp_path / "records" / "mapping_windows.json"
    write_fep_window_records(record_path, _window_records())
    _, run_manifest_path = _run_manifest(
        tmp_path,
        prepare_manifest_path=prepare_manifest_path,
        sample_record_path=record_path,
    )

    manifest = AnalyzeWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-analyze-smoke",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=AnalyzeWorkflowSpec(
            analysis_kind="mapping_fep_umbrella",
            run_manifest_path=run_manifest_path,
            output_directory=Path("analyze/mapping"),
            n_gap_bins=4,
            min_points_per_bin=1,
        ),
    )

    analysis, output_manifest = analyze_workflow(manifest)

    assert analysis["state_names"] == ("reactant", "product")
    assert output_manifest.result is not None
    assert len(output_manifest.result.table_files) == 3
    assert len(output_manifest.result.plot_files) == 0
    assert len(output_manifest.result.report_files) == 1
    for record in (*output_manifest.result.table_files, *output_manifest.result.report_files):
        assert record.path.exists()

    report_path = output_manifest.result.report_files[0].path
    payload = json.loads(report_path.read_text(encoding="utf-8"))
    assert payload["analysis_kind"] == "mapping_fep_umbrella"
    assert payload["state_names"] == ["reactant", "product"]


def test_analyze_workflow_runs_two_state_profile_with_explicit_input_files(tmp_path: Path) -> None:
    _, prepare_manifest_path = _prepare_manifest(tmp_path)
    record_path = tmp_path / "records" / "profile_windows.json"
    write_fep_window_records(record_path, _window_records())
    _, run_manifest_path = _run_manifest(tmp_path, prepare_manifest_path=prepare_manifest_path)

    manifest = AnalyzeWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-analyze-smoke",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=AnalyzeWorkflowSpec(
            analysis_kind="evb_profile",
            run_manifest_path=run_manifest_path,
            output_directory=Path("analyze/profile"),
            input_record_files=(StageFileRecord("explicit_window_records", record_path),),
            n_gap_bins=4,
            min_points_per_bin=1,
            alpha_kcal_mol=0.5,
            hij_kcal_mol=1.0,
        ),
    )

    analysis, output_manifest = analyze_workflow(manifest)

    assert analysis["state_names"] == ("reactant", "product")
    assert analysis["evb_parameters"]["diabatic_offsets_kcal_mol"] == (0.0, 0.5)
    assert analysis["evb_parameters"]["coupling_matrix_kcal_mol"] == ((0.0, 1.0), (1.0, 0.0))
    assert analysis["evb_parameters"]["reaction_coordinate_states"] == (0, 1)
    assert output_manifest.result is not None
    assert len(output_manifest.result.table_files) == 4
    assert len(output_manifest.result.plot_files) == 0
    assert len(output_manifest.result.report_files) == 2
    for record in (*output_manifest.result.table_files, *output_manifest.result.report_files):
        assert record.path.exists()

    report_names = {record.path.name for record in output_manifest.result.report_files}
    assert "evb_thermochemistry.txt" in report_names
    assert "evb_profile_analysis.json" in report_names


def test_analyze_workflow_runs_two_state_profile_replicas_with_explicit_input_files(tmp_path: Path) -> None:
    _, prepare_manifest_path = _prepare_manifest(tmp_path)
    record_path_0 = tmp_path / "records" / "profile_windows_rep_0.json"
    record_path_1 = tmp_path / "records" / "profile_windows_rep_1.json"
    write_fep_window_records(record_path_0, _window_records())
    write_fep_window_records(record_path_1, _window_records_variant(0.2))
    _, run_manifest_path = _run_manifest(tmp_path, prepare_manifest_path=prepare_manifest_path)

    manifest = AnalyzeWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-analyze-smoke",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=AnalyzeWorkflowSpec(
            analysis_kind="evb_profile_replicas",
            run_manifest_path=run_manifest_path,
            output_directory=Path("analyze/profile_replicas"),
            input_record_files=(
                StageFileRecord("replica_0_window_records", record_path_0),
                StageFileRecord("replica_1_window_records", record_path_1),
            ),
            n_gap_bins=4,
            min_points_per_bin=1,
            minimum_replicas_per_bin=1,
            alpha_kcal_mol=0.5,
            hij_kcal_mol=1.0,
        ),
    )

    analysis, output_manifest = analyze_workflow(manifest)

    assert len(analysis["replicas"]) == 2
    assert analysis["aggregate"]["replica_count"] == 2
    assert output_manifest.result is not None
    assert len(output_manifest.result.table_files) == 1
    assert len(output_manifest.result.plot_files) == 0
    assert len(output_manifest.result.report_files) == 2
    for record in (*output_manifest.result.table_files, *output_manifest.result.report_files):
        assert record.path.exists()

    report_names = {record.path.name for record in output_manifest.result.report_files}
    assert "evb_replica_thermochemistry.txt" in report_names
    assert "evb_profile_replicas_analysis.json" in report_names


def test_analyze_workflow_runs_single_fit_wrapper(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    _, prepare_manifest_path = _prepare_manifest(tmp_path)
    record_path = tmp_path / "records" / "fit_windows.json"
    write_fep_window_records(record_path, _window_records())
    _, run_manifest_path = _run_manifest(tmp_path, prepare_manifest_path=prepare_manifest_path)

    def _fake_fit_evb_parameters_nstate(**kwargs):
        best_couplings = {("reactant", "product"): 1.0}
        best_offsets = {"product": 0.5}
        best_analysis = kwargs["analyze_candidate"](best_couplings, best_offsets)
        return {
            "state_names": tuple(kwargs["state_names"]),
            "coupling_pattern": tuple(kwargs["coupling_pattern"]),
            "diabatic_offset_pattern": tuple(kwargs["diabatic_offset_pattern"]),
            "best_couplings_kcal_mol": best_couplings,
            "best_offsets_kcal_mol": best_offsets,
            "best_dg_dagger_kcal_mol": 5.0,
            "best_dg0_kcal_mol": -1.0,
            "objective_kcal2_mol2": 0.0,
            "target_dg_dagger_kcal_mol": kwargs["target_dg_dagger_kcal_mol"],
            "target_dg0_kcal_mol": kwargs["target_dg0_kcal_mol"],
            "weight_dg_dagger": kwargs["weight_dg_dagger"],
            "weight_dg0": kwargs["weight_dg0"],
            "optimizer": {"method": kwargs["scipy_method"], "success": True, "message": "ok", "nit": 1, "nfev": 1},
            "history": (
                {
                    "couplings_kcal_mol": best_couplings,
                    "offsets_kcal_mol": best_offsets,
                    "dg_dagger_kcal_mol": 5.0,
                    "dg0_kcal_mol": -1.0,
                    "objective_kcal2_mol2": 0.0,
                },
            ),
            "best_analysis": best_analysis,
            "warnings": tuple(),
        }

    monkeypatch.setattr(
        "evbopenmm.workflow.analyze.fit_evb_parameters_nstate",
        _fake_fit_evb_parameters_nstate,
    )

    manifest = AnalyzeWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-analyze-smoke",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=AnalyzeWorkflowSpec(
            analysis_kind="fit_evb_parameters",
            run_manifest_path=run_manifest_path,
            output_directory=Path("analyze/fit_single"),
            input_record_files=(StageFileRecord("fit_window_records", record_path),),
            n_gap_bins=4,
            min_points_per_bin=1,
            target_dg_dagger_kcal_mol=5.0,
            target_dg0_kcal_mol=-1.0,
            coupling_pattern=(("reactant", "product"),),
            coupling_bounds_kcal_mol=(0.0, 2.0),
        ),
    )

    analysis, output_manifest = analyze_workflow(manifest)

    assert analysis["best_couplings_kcal_mol"][("reactant", "product")] == 1.0
    assert analysis["best_offsets_kcal_mol"]["product"] == 0.5
    assert output_manifest.result is not None
    assert len(output_manifest.result.table_files) == 5
    assert len(output_manifest.result.report_files) == 2
    for record in (*output_manifest.result.table_files, *output_manifest.result.report_files):
        assert record.path.exists()


def test_analyze_workflow_runs_replica_fit_wrapper(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    _, prepare_manifest_path = _prepare_manifest(tmp_path)
    record_path_0 = tmp_path / "records" / "fit_rep_0.json"
    record_path_1 = tmp_path / "records" / "fit_rep_1.json"
    write_fep_window_records(record_path_0, _window_records())
    write_fep_window_records(record_path_1, _window_records_variant(0.2))
    _, run_manifest_path = _run_manifest(tmp_path, prepare_manifest_path=prepare_manifest_path)

    def _fake_fit_evb_parameters_replicas_nstate(**kwargs):
        best_couplings = {("reactant", "product"): 1.0}
        best_offsets = {"product": 0.5}
        replica_result = kwargs["analyze_candidate"](best_couplings, best_offsets)
        return {
            "state_names": tuple(kwargs["state_names"]),
            "replica_count": int(kwargs["replica_count"]),
            "coupling_pattern": tuple(kwargs["coupling_pattern"]),
            "diabatic_offset_pattern": tuple(kwargs["diabatic_offset_pattern"]),
            "best_couplings_kcal_mol": best_couplings,
            "best_offsets_kcal_mol": best_offsets,
            "best_dg_dagger_kcal_mol": 4.0,
            "best_dg0_kcal_mol": -2.0,
            "objective_kcal2_mol2": 0.0,
            "target_dg_dagger_kcal_mol": kwargs["target_dg_dagger_kcal_mol"],
            "target_dg0_kcal_mol": kwargs["target_dg0_kcal_mol"],
            "weight_dg_dagger": kwargs["weight_dg_dagger"],
            "weight_dg0": kwargs["weight_dg0"],
            "optimizer": {"method": kwargs["scipy_method"], "success": True, "message": "ok", "nit": 1, "nfev": 1},
            "history": (
                {
                    "couplings_kcal_mol": best_couplings,
                    "offsets_kcal_mol": best_offsets,
                    "dg_dagger_kcal_mol": 4.0,
                    "dg0_kcal_mol": -2.0,
                    "objective_kcal2_mol2": 0.0,
                },
            ),
            "best_analysis": replica_result,
            "best_replica_result": replica_result,
            "warnings": tuple(),
        }

    monkeypatch.setattr(
        "evbopenmm.workflow.analyze.fit_evb_parameters_replicas_nstate",
        _fake_fit_evb_parameters_replicas_nstate,
    )

    manifest = AnalyzeWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-analyze-smoke",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=AnalyzeWorkflowSpec(
            analysis_kind="fit_evb_parameters_replicas",
            run_manifest_path=run_manifest_path,
            output_directory=Path("analyze/fit_replicas"),
            input_record_files=(
                StageFileRecord("fit_replica_0_window_records", record_path_0),
                StageFileRecord("fit_replica_1_window_records", record_path_1),
            ),
            n_gap_bins=4,
            min_points_per_bin=1,
            minimum_replicas_per_bin=1,
            target_dg_dagger_kcal_mol=4.0,
            target_dg0_kcal_mol=-2.0,
            coupling_pattern=(("reactant", "product"),),
            coupling_bounds_kcal_mol=(0.0, 2.0),
        ),
    )

    analysis, output_manifest = analyze_workflow(manifest)

    assert analysis["replica_count"] == 2
    assert analysis["best_couplings_kcal_mol"][("reactant", "product")] == 1.0
    assert analysis["best_offsets_kcal_mol"]["product"] == 0.5
    assert output_manifest.result is not None
    assert len(output_manifest.result.table_files) == 2
    assert len(output_manifest.result.report_files) == 2
    for record in (*output_manifest.result.table_files, *output_manifest.result.report_files):
        assert record.path.exists()
