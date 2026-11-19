from __future__ import annotations

from pathlib import Path

import openmm
import pytest
from openmm import app, unit

from evbopenmm import EVBSystem
from evbopenmm.prep import PreparedBundle

FIXTURE_ROOT = Path(__file__).resolve().parent / "fixtures" / "phase_b_water_dimer_workflow"
ARCHIVED_BUNDLE_PATH = (
    FIXTURE_ROOT
    / "outputs"
    / "prepare"
    / "water_dimer"
    / "artifacts"
    / "shared"
    / "parameter_bundle.json"
)

# Scaffold potential energy at the archived fixture's evb_initial_positions
# on the Reference platform. The value is O(1e11) kJ/mol — physically absurd
# Drift regression lock against the archived Phase B water-dimer fixture. Any
# change in force-field assembly, atom ordering, or fixture regeneration will
# move this value.
FIXTURE_SCAFFOLD_ENERGY_KJ_MOL = -7.592385056971267


def _load_bundle() -> PreparedBundle:
    return PreparedBundle.from_parameter_bundle_json(ARCHIVED_BUNDLE_PATH, base_dir=FIXTURE_ROOT)


def _compute_scaffold_energy_kj_mol(evb_system: EVBSystem) -> float:
    scaffold = evb_system.evb_scaffold
    assert scaffold is not None, "auto_build_forces should have produced a scaffold"
    assert scaffold.getNumForces() > 0, "auto_build_forces should have attached forces"
    reference_state = evb_system.state_names[0]
    integrator = openmm.VerletIntegrator(0.001)
    simulation = app.Simulation(
        evb_system.states[reference_state].topology,
        scaffold,
        integrator,
        openmm.Platform.getPlatformByName("Reference"),
    )
    simulation.context.setPositions(evb_system.evb_initial_positions)
    return float(
        simulation.context.getState(getEnergy=True)
        .getPotentialEnergy()
        .value_in_unit(unit.kilojoules_per_mole)
    )


def test_bundle_rebases_archived_absolute_paths_to_fixture_root() -> None:
    bundle = _load_bundle()

    assert bundle.bundle_version == "evb_parameter_bundle_v1"
    assert bundle.state_names == ("reactant", "product")
    assert bundle.force_field_name == "amber14"

    topology_paths = bundle.state_topology_paths()
    xml_paths = bundle.state_system_xml_paths()
    for state_name in bundle.state_names:
        assert topology_paths[state_name].is_file(), (
            f"Rebased topology path for '{state_name}' should exist after base_dir override."
        )
        assert xml_paths[state_name].is_file(), (
            f"Rebased state_system_xml for '{state_name}' should exist after base_dir override."
        )

    mapping = bundle.atom_mapping_payload()
    assert mapping is not None
    assert all(source[0] == "product" and target[0] == "reactant" for source, target in mapping.items())


def test_from_prepared_bundle_pins_fixture_scaffold_energy() -> None:
    bundle = _load_bundle()
    evb_system = EVBSystem.from_prepared_bundle(bundle)

    energy = _compute_scaffold_energy_kj_mol(evb_system)

    assert energy == pytest.approx(
        FIXTURE_SCAFFOLD_ENERGY_KJ_MOL, rel=1e-12, abs=1e-6
    )


def test_from_prepared_bundle_matches_from_prepared_state_systems_energy() -> None:
    bundle = _load_bundle()

    evb_via_bundle = EVBSystem.from_prepared_bundle(bundle)
    evb_via_direct = EVBSystem.from_prepared_state_systems(
        bundle.state_topology_paths(),
        state_system_xmls=bundle.state_system_xml_paths(),
        force_field=bundle.force_field_name,
        atom_mapping=bundle.atom_mapping_payload(),
        evb_initial_state=bundle.evb_initial_state,
        auto_build_forces=bundle.auto_build_forces,
    )

    assert evb_via_bundle.state_names == evb_via_direct.state_names

    energy_bundle = _compute_scaffold_energy_kj_mol(evb_via_bundle)
    energy_direct = _compute_scaffold_energy_kj_mol(evb_via_direct)

    assert energy_bundle == pytest.approx(energy_direct, rel=1e-12, abs=1e-9)


def test_bundle_to_dict_round_trips_through_json() -> None:
    import json

    bundle = _load_bundle()
    serialized = bundle.to_dict()
    assert serialized["bundle_type"] == "evb_parameter_bundle"
    assert serialized["bundle_version"] == bundle.bundle_version
    assert serialized["state_names"] == list(bundle.state_names)
    assert json.dumps(serialized)

    prepared = serialized["artifacts"]["prepared_states"]
    assert {entry["state_name"] for entry in prepared} == set(bundle.state_names)
    for entry in prepared:
        assert Path(entry["topology_path"]).is_file()
        assert Path(entry["system_xml_path"]).is_file()


def test_to_dict_emits_project_root_so_base_dir_relocation_still_works(tmp_path: Path) -> None:
    import json

    # Loading a bundle, calling to_dict(), writing JSON back to disk, and
    # reloading with a different base_dir must still rebase artifact paths.
    # Without project.project_root in the serialized payload, base_dir is a
    # silent no-op and this relocation test fails.
    bundle = _load_bundle()
    assert bundle.stored_project_root is not None

    roundtrip_path = tmp_path / "roundtripped_bundle.json"
    roundtrip_path.write_text(json.dumps(bundle.to_dict()), encoding="utf-8")

    serialized = json.loads(roundtrip_path.read_text(encoding="utf-8"))
    assert serialized.get("project", {}).get("project_root") == str(bundle.stored_project_root)

    reloaded = PreparedBundle.from_parameter_bundle_json(roundtrip_path, base_dir=FIXTURE_ROOT)
    for entry in reloaded.prepared_states:
        assert entry.topology_path.is_file(), (
            f"Rebased topology path for '{entry.state_name}' should resolve after round-trip."
        )
        assert entry.system_xml_path.is_file()


def test_from_parameter_bundle_json_rejects_wrong_type(tmp_path: Path) -> None:
    import json

    bad_path = tmp_path / "bad.json"
    bad_path.write_text(
        json.dumps(
            {
                "bundle_type": "something_else",
                "bundle_version": "evb_parameter_bundle_v1",
                "state_names": [],
                "artifacts": {"prepared_states": []},
                "evb": {},
            }
        ),
        encoding="utf-8",
    )

    with pytest.raises(ValueError, match="Unsupported parameter bundle type"):
        PreparedBundle.from_parameter_bundle_json(bad_path)
