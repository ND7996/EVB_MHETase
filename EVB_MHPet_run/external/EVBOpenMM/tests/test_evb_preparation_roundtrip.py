from __future__ import annotations

from pathlib import Path

import openmm
import pytest
from openmm import app, unit

from evbopenmm import EVBSystem
from evbopenmm.prep import EVBPreparation, PreparedBundle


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


def _water_dimer_atom_mapping() -> dict[tuple[str, str, int, str], tuple[str, str, int, str]]:
    mapping: dict[tuple[str, str, int, str], tuple[str, str, int, str]] = {}
    for residue_id in (1, 2):
        for atom_name in ("O", "H1", "H2"):
            mapping[("reactant", "A", residue_id, atom_name)] = ("product", "A", residue_id, atom_name)
    return mapping


# Reference scaffold energy for the bare water-dimer preparation, computed
# with the Reference platform on the branch where EVBPreparation landed. Any
# future drift in force-field serialization, atom ordering, or scaffold
# assembly causes this assertion to fail — update this number only with a
# commit message explaining the cause of the change.
WATER_DIMER_SCAFFOLD_ENERGY_KJ_MOL = -1.0243727086395467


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


def test_evb_preparation_roundtrip_produces_pinned_reference_energy(tmp_path: Path) -> None:
    reactant = tmp_path / "reactant.pdb"
    product = tmp_path / "product.pdb"
    reactant.write_text(WATER_DIMER_REACTANT_PDB, encoding="utf-8")
    product.write_text(WATER_DIMER_PRODUCT_PDB, encoding="utf-8")

    preparation = EVBPreparation(
        state_inputs={"reactant": reactant, "product": product},
        atom_mapping=_water_dimer_atom_mapping(),
        auto_build_forces=True,
    )

    output_directory = tmp_path / "prepared"
    live_system, bundle = preparation.prepare(output_directory)

    bundle_path = output_directory / "parameter_bundle.json"
    assert bundle_path.is_file()
    assert (output_directory / "states" / "reactant" / "state_system.xml").is_file()
    assert (output_directory / "states" / "product" / "state_system.xml").is_file()

    reloaded_bundle = PreparedBundle.from_parameter_bundle_json(bundle_path)
    assert reloaded_bundle.state_names == bundle.state_names
    assert reloaded_bundle.force_field_name == bundle.force_field_name

    reloaded_system = EVBSystem.from_prepared_bundle(reloaded_bundle)
    assert reloaded_system.state_names == live_system.state_names

    live_energy = _compute_scaffold_energy_kj_mol(live_system)
    reloaded_energy = _compute_scaffold_energy_kj_mol(reloaded_system)

    assert live_energy == pytest.approx(
        WATER_DIMER_SCAFFOLD_ENERGY_KJ_MOL, rel=1e-12, abs=1e-9
    )
    assert reloaded_energy == pytest.approx(live_energy, rel=1e-12, abs=1e-9)


def test_evb_preparation_bundle_rebases_when_output_directory_is_relocated(tmp_path: Path) -> None:
    reactant = tmp_path / "reactant.pdb"
    product = tmp_path / "product.pdb"
    reactant.write_text(WATER_DIMER_REACTANT_PDB, encoding="utf-8")
    product.write_text(WATER_DIMER_PRODUCT_PDB, encoding="utf-8")

    original_output = tmp_path / "prepared"
    relocated_output = tmp_path / "prepared_moved"

    preparation = EVBPreparation(
        state_inputs={"reactant": reactant, "product": product},
        atom_mapping=_water_dimer_atom_mapping(),
        auto_build_forces=False,
    )
    preparation.prepare(original_output)

    import shutil

    shutil.move(str(original_output), str(relocated_output))

    bundle_path = relocated_output / "parameter_bundle.json"
    bundle = PreparedBundle.from_parameter_bundle_json(bundle_path, base_dir=relocated_output)

    for entry in bundle.prepared_states:
        assert entry.topology_path.is_file()
        assert entry.system_xml_path.is_file()

    reloaded_system = EVBSystem.from_prepared_bundle(bundle)
    assert reloaded_system.state_names == ("reactant", "product")
