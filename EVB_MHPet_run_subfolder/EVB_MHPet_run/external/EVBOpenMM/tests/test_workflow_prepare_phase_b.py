from __future__ import annotations

import json
from pathlib import Path
import openmm

from evbopenmm.workflow import (
    AtomMappingRecord,
    AtomReferenceRecord,
    PrepareWorkflowManifest,
    PrepareWorkflowSpec,
    StateInputRecord,
    WorkflowProject,
    run_prepare_workflow,
)

from _backend_markers import requires_scaas_cpp_backend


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


@requires_scaas_cpp_backend
def test_run_prepare_workflow_writes_manifest_summary_and_prepared_states(tmp_path: Path) -> None:
    reactant = _write_state(tmp_path / "inputs" / "reactant.pdb", WATER_DIMER_REACTANT_PDB)
    product = _write_state(tmp_path / "inputs" / "product.pdb", WATER_DIMER_PRODUCT_PDB)
    manifest = PrepareWorkflowManifest(
        project=WorkflowProject(
            workflow_name="phase-b-prepare-smoke",
            project_root=tmp_path,
            output_root=Path("outputs"),
        ),
        spec=PrepareWorkflowSpec(
            state_inputs=(
                StateInputRecord("reactant", reactant),
                StateInputRecord("product", product),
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

    evb_system, result_manifest = run_prepare_workflow(manifest)

    assert evb_system.states["reactant"].n_atoms == 9
    assert evb_system.states["product"].n_atoms == 9
    assert result_manifest.result is not None
    assert result_manifest.result.manifest_path is not None
    assert result_manifest.result.manifest_path.exists()
    assert len(result_manifest.result.prepared_states) == 2

    prepared_paths = {entry.state_name: entry.topology_path for entry in result_manifest.result.prepared_states}
    system_xml_paths = {entry.state_name: entry.system_xml_path for entry in result_manifest.result.prepared_states}
    assert prepared_paths["reactant"] is not None and prepared_paths["reactant"].exists()
    assert prepared_paths["product"] is not None and prepared_paths["product"].exists()
    assert system_xml_paths["reactant"] is not None and system_xml_paths["reactant"].exists()
    assert system_xml_paths["product"] is not None and system_xml_paths["product"].exists()
    prepared_reactant = openmm.app.PDBFile(str(prepared_paths["reactant"]))
    prepared_h1_x_nm = float(
        prepared_reactant.positions[1].value_in_unit(openmm.unit.nanometer).x
    )
    assert abs(prepared_h1_x_nm - 0.0957) < 1.0e-4
    reactant_system = openmm.XmlSerializer.deserialize(system_xml_paths["reactant"].read_text(encoding="utf-8"))
    product_system = openmm.XmlSerializer.deserialize(system_xml_paths["product"].read_text(encoding="utf-8"))
    assert reactant_system.getNumParticles() == 9
    assert product_system.getNumParticles() == 9

    generated_files = {record.label: record.path for record in result_manifest.result.generated_files}
    summary_path = generated_files["prepare_summary"]
    bundle_path = generated_files["parameter_bundle"]
    assert summary_path.exists()
    assert bundle_path.exists()
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    bundle = json.loads(bundle_path.read_text(encoding="utf-8"))
    assert summary["state_atom_counts"] == {"reactant": 9, "product": 9}
    assert summary["solvation"]["added_atom_count_per_state"] == 3
    assert summary["scaas"]["enabled"] is True
    assert summary["scaas"]["polarisation_enabled"] is False
    summary_states = {entry["state_name"]: entry for entry in summary["prepared_states"]}
    assert summary_states["reactant"]["system_xml_path"].endswith("artifacts/states/reactant/state_system.xml")
    assert summary_states["product"]["system_xml_path"].endswith("artifacts/states/product/state_system.xml")
    reactant_metadata_path = next(
        entry.metadata_path for entry in result_manifest.result.prepared_states if entry.state_name == "reactant"
    )
    assert reactant_metadata_path is not None
    reactant_metadata = json.loads(reactant_metadata_path.read_text(encoding="utf-8"))
    assert reactant_metadata["topology_signature_sha256"]
    assert bundle["bundle_type"] == "evb_parameter_bundle"
    assert bundle["bundle_version"] == "evb_parameter_bundle_v1"
    assert bundle["force_field"]["name"] == "amber14"
    assert bundle["force_field"]["create_system_options"] == {}
    assert bundle["artifacts"]["prepare_summary_path"].endswith("artifacts/shared/prepare_summary.json")
    assert bundle["artifacts"]["parameterization_directory"].endswith("artifacts/shared/parameterization")
    bundle_states = {entry["state_name"]: entry for entry in bundle["artifacts"]["prepared_states"]}
    assert bundle_states["reactant"]["system_xml_path"].endswith("artifacts/states/reactant/state_system.xml")
    assert bundle["software"]["openmm_version"]

    loaded_manifest = PrepareWorkflowManifest.read_json(result_manifest.result.manifest_path)
    assert loaded_manifest == result_manifest
