from __future__ import annotations

import json
from pathlib import Path

import pytest

from evbopenmm.workflow import (
    ANALYZE_MANIFEST_TYPE,
    PROJECT_MANIFEST_TYPE,
    PREPARE_MANIFEST_TYPE,
    RUN_MANIFEST_TYPE,
    AtomMappingRecord,
    AtomReferenceRecord,
    AnalyzeWorkflowManifest,
    AnalyzeWorkflowResult,
    AnalyzeWorkflowSpec,
    LambdaScheduleStage,
    LigandSdfInputRecord,
    PreparedStateArtifact,
    PrepareWorkflowManifest,
    PrepareWorkflowResult,
    PrepareWorkflowSpec,
    ProjectStageExecutionRecord,
    ProjectWorkflowManifest,
    ProjectWorkflowResult,
    ProjectWorkflowSpec,
    RunWorkflowManifest,
    RunWorkflowResult,
    RunWorkflowSpec,
    StageFileRecord,
    StateInputRecord,
    WorkflowProject,
)


def _project(tmp_path: Path) -> WorkflowProject:
    return WorkflowProject(
        workflow_name="water-dimer-phase-b",
        project_root=tmp_path / "project",
        output_root=tmp_path / "outputs",
        description="Phase B manifest contract fixture",
        tags=("phase-b", "smoke"),
    )


def test_prepare_manifest_round_trips_through_json_file(tmp_path: Path) -> None:
    manifest = PrepareWorkflowManifest(
        project=_project(tmp_path),
        spec=PrepareWorkflowSpec(
            state_inputs=(
                StateInputRecord("state_1", tmp_path / "inputs" / "state_1.pdb"),
                StateInputRecord("state_2", tmp_path / "inputs" / "state_2.pdb"),
            ),
            output_directory=Path("prepare"),
            force_field="amber14",
            atom_mapping=(
                AtomMappingRecord(
                    source=AtomReferenceRecord("state_1", "A", 1, "O"),
                    target=AtomReferenceRecord("state_2", "A", 1, "O"),
                ),
            ),
            ligand_charges={"LIG": 0.0},
            ligand_sdf_inputs=(
                LigandSdfInputRecord(
                    residue_name="LIG",
                    path=tmp_path / "ligands" / "ligand.sdf",
                    index=0,
                    charge_method="am1bcc",
                ),
            ),
            ligand_smiles={"ALT": "C"},
            smirnoff_forcefield="openff-2.2.0.offxml",
            charge_method="am1bcc",
            auto_build_forces=True,
            reference_state="state_1",
            force_field_files=(Path("amber14-all.xml"), Path("amber14/tip3p.xml")),
            parameterizer="openff",
            parameterizer_inputs=(StageFileRecord("ligand_sdf", tmp_path / "ligands" / "ligand.sdf"),),
            water_model="tip3p",
            solvent_padding_nm=1.2,
            ionic_strength_molar=0.15,
            neutralize=True,
            positive_ion="Na+",
            negative_ion="Cl-",
            num_added=12,
            solvent_residue_names=("HOH",),
            scaas_enabled=True,
            scaas_radius_angstrom=18.0,
            scaas_polarisation=False,
            scaas_backend="cpp",
        ),
        result=PrepareWorkflowResult(
            prepared_states=(
                PreparedStateArtifact(
                    state_name="state_1",
                    topology_path=tmp_path / "outputs" / "prepare" / "state_1.pdb",
                    system_xml_path=tmp_path / "outputs" / "prepare" / "state_1.xml",
                    positions_path=tmp_path / "outputs" / "prepare" / "state_1_positions.pdb",
                ),
                PreparedStateArtifact(
                    state_name="state_2",
                    topology_path=tmp_path / "outputs" / "prepare" / "state_2.pdb",
                    system_xml_path=tmp_path / "outputs" / "prepare" / "state_2.xml",
                ),
            ),
            generated_files=(StageFileRecord("prepare_log", tmp_path / "outputs" / "prepare" / "prepare.log"),),
            manifest_path=tmp_path / "outputs" / "prepare" / "prepare_manifest.json",
        ),
    )

    payload = manifest.to_dict()
    assert payload["manifest_type"] == PREPARE_MANIFEST_TYPE
    assert payload["project"]["manifest_version"] == "evb_workflow_v1"
    assert payload["spec"]["state_inputs"][0]["pdb_path"].endswith("state_1.pdb")
    assert payload["spec"]["atom_mapping"][0]["source"]["atom_name"] == "O"
    assert payload["spec"]["ligand_charges"]["LIG"] == 0.0
    assert payload["spec"]["ligand_sdf_inputs"][0]["path"].endswith("ligand.sdf")

    round_tripped = PrepareWorkflowManifest.from_dict(json.loads(manifest.to_json()))
    assert round_tripped == manifest

    manifest_path = tmp_path / "outputs" / "prepare" / "manifest.json"
    manifest.write_json(manifest_path)
    assert PrepareWorkflowManifest.read_json(manifest_path) == manifest


def test_run_manifest_round_trips_platform_and_lambda_schedule(tmp_path: Path) -> None:
    manifest = RunWorkflowManifest(
        project=_project(tmp_path),
        spec=RunWorkflowSpec(
            workflow_kind="mapping_fep_umbrella",
            prepared_manifest_path=tmp_path / "outputs" / "prepare" / "manifest.json",
            output_directory=Path("run/mapping"),
            states=("state_1", "state_2"),
            platform_name="CUDA",
            platform_properties={"Precision": "mixed", "DeviceIndex": "0"},
            integrator_name="LangevinMiddleIntegrator",
            random_seed=17,
            initialize_velocities="first",
            temperature_kelvin=300.0,
            timestep_fs=1.0,
            friction_per_ps=1.0,
            equilibration_steps=200,
            production_steps=5000,
            sample_interval=10,
            coordinate_report_interval_ps=0.02,
            coordinate_csv_interval_steps=5,
            fail_on_instability=True,
            lambda_schedule=(
                LambdaScheduleStage(
                    label="window_0",
                    state_lambdas={"state_1": 1.0, "state_2": 0.0},
                    steps=2000,
                    temperature_kelvin=300.0,
                    timestep_fs=1.0,
                ),
                LambdaScheduleStage(
                    label="window_1",
                    state_lambdas={"state_1": 0.5, "state_2": 0.5},
                    steps=2000,
                    temperature_kelvin=300.0,
                    timestep_fs=1.0,
                ),
            ),
        ),
        result=RunWorkflowResult(
            coordinate_files=(StageFileRecord("trajectory_dcd", tmp_path / "outputs" / "run" / "traj.dcd"),),
            sample_record_files=(StageFileRecord("window_records", tmp_path / "outputs" / "run" / "windows.csv"),),
            summary_files=(StageFileRecord("run_summary", tmp_path / "outputs" / "run" / "summary.json"),),
            manifest_path=tmp_path / "outputs" / "run" / "manifest.json",
        ),
    )

    payload = manifest.to_dict()
    assert payload["manifest_type"] == RUN_MANIFEST_TYPE
    assert payload["spec"]["platform_properties"]["Precision"] == "mixed"
    assert payload["spec"]["initialize_velocities"] == "first"
    assert payload["spec"]["lambda_schedule"][1]["state_lambdas"]["state_2"] == 0.5

    assert RunWorkflowManifest.from_dict(payload) == manifest

    manifest_path = tmp_path / "outputs" / "run" / "manifest.json"
    manifest.write_json(manifest_path)
    assert RunWorkflowManifest.read_json(manifest_path) == manifest


def test_analyze_manifest_round_trips_fitting_and_output_artifacts(tmp_path: Path) -> None:
    manifest = AnalyzeWorkflowManifest(
        project=_project(tmp_path),
        spec=AnalyzeWorkflowSpec(
            analysis_kind="fit_evb_parameters_replicas",
            run_manifest_path=tmp_path / "outputs" / "run" / "manifest.json",
            output_directory=Path("analyze/profile"),
            input_record_files=(
                StageFileRecord("window_records_rep_0", tmp_path / "outputs" / "run" / "rep_0.json"),
                StageFileRecord("window_records_rep_1", tmp_path / "outputs" / "run" / "rep_1.json"),
            ),
            reference_files=(tmp_path / "reference" / "target_profile.csv",),
            temperature_kelvin=300.0,
            skip_samples=25,
            n_gap_bins=40,
            min_points_per_bin=20,
            minimum_replicas_per_bin=2,
            alpha_kcal_mol=3.0,
            hij_kcal_mol=12.5,
            target_dg_dagger_kcal_mol=18.0,
            target_dg0_kcal_mol=-5.0,
            weight_dg_dagger=2.0,
            weight_dg0=0.5,
            coupling_pattern=(("reactant", "product"),),
            diabatic_offset_pattern=("product",),
            reaction_coordinate_states=(0, 1),
            coupling_bounds_kcal_mol=(0.0, 20.0),
            offset_bounds_kcal_mol=(-10.0, 10.0),
            scipy_method="Powell",
            scipy_tolerance=1.0e-3,
        ),
        result=AnalyzeWorkflowResult(
            table_files=(StageFileRecord("profile_csv", tmp_path / "outputs" / "analyze" / "profile.csv"),),
            plot_files=(StageFileRecord("profile_png", tmp_path / "outputs" / "analyze" / "profile.png"),),
            report_files=(StageFileRecord("summary_json", tmp_path / "outputs" / "analyze" / "summary.json"),),
            manifest_path=tmp_path / "outputs" / "analyze" / "manifest.json",
        ),
    )

    payload = manifest.to_dict()
    assert payload["manifest_type"] == ANALYZE_MANIFEST_TYPE
    assert payload["spec"]["skip_samples"] == 25
    assert payload["spec"]["reference_files"][0].endswith("target_profile.csv")
    assert payload["spec"]["minimum_replicas_per_bin"] == 2
    assert payload["spec"]["target_dg_dagger_kcal_mol"] == 18.0
    assert payload["spec"]["coupling_bounds_kcal_mol"] == [0.0, 20.0]
    assert payload["spec"]["coupling_pattern"] == [["reactant", "product"]]
    assert payload["spec"]["scipy_method"] == "Powell"

    assert AnalyzeWorkflowManifest.from_dict(json.loads(manifest.to_json())) == manifest


def test_project_manifest_round_trips_stage_templates_and_execution_results(tmp_path: Path) -> None:
    manifest = ProjectWorkflowManifest(
        project=_project(tmp_path),
        spec=ProjectWorkflowSpec(
            output_directory=Path("workflow/project"),
            prepare_manifest_path=tmp_path / "templates" / "prepare_manifest.json",
            run_manifest_path=tmp_path / "templates" / "run_manifest.json",
            analyze_manifest_files=(
                StageFileRecord("profile", tmp_path / "templates" / "analyze_profile_manifest.json"),
                StageFileRecord("replicas", tmp_path / "templates" / "analyze_replicas_manifest.json"),
            ),
        ),
        result=ProjectWorkflowResult(
            stage_results=(
                ProjectStageExecutionRecord(
                    stage_name="prepare",
                    label="prepare",
                    input_manifest_path=tmp_path / "workflow" / "project" / "manifests" / "prepare_input_manifest.json",
                    output_manifest_path=tmp_path / "outputs" / "prepare" / "manifest.json",
                    action="rerun",
                ),
                ProjectStageExecutionRecord(
                    stage_name="run",
                    label="mapping_fep_evb_profile",
                    input_manifest_path=tmp_path / "workflow" / "project" / "manifests" / "run_input_manifest.json",
                    output_manifest_path=tmp_path / "outputs" / "run" / "manifest.json",
                    action="use_existing",
                ),
            ),
            resolved_input_manifests=(
                StageFileRecord(
                    "prepare_input_manifest",
                    tmp_path / "workflow" / "project" / "manifests" / "prepare_input_manifest.json",
                ),
                StageFileRecord(
                    "run_input_manifest",
                    tmp_path / "workflow" / "project" / "manifests" / "run_input_manifest.json",
                ),
            ),
            manifest_path=tmp_path / "workflow" / "project" / "manifests" / "project_manifest.json",
        ),
    )

    payload = manifest.to_dict()
    assert payload["manifest_type"] == PROJECT_MANIFEST_TYPE
    assert payload["spec"]["output_directory"] == "workflow/project"
    assert payload["spec"]["analyze_manifest_files"][0]["label"] == "profile"
    assert payload["result"]["stage_results"][1]["action"] == "use_existing"

    assert ProjectWorkflowManifest.from_dict(json.loads(manifest.to_json())) == manifest

    manifest_path = tmp_path / "outputs" / "project" / "manifest.json"
    manifest.write_json(manifest_path)
    assert ProjectWorkflowManifest.read_json(manifest_path) == manifest


def test_prepare_manifest_type_validation_rejects_wrong_stage(tmp_path: Path) -> None:
    manifest = PrepareWorkflowManifest(
        project=_project(tmp_path),
        spec=PrepareWorkflowSpec(
            state_inputs=(StateInputRecord("state_1", tmp_path / "inputs" / "state_1.pdb"),),
            output_directory=Path("prepare"),
        ),
    )
    payload = manifest.to_dict()
    payload["manifest_type"] = RUN_MANIFEST_TYPE

    with pytest.raises(ValueError, match="manifest_type"):
        PrepareWorkflowManifest.from_dict(payload)
