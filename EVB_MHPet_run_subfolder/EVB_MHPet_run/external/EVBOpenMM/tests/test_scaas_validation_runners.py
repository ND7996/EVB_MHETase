from __future__ import annotations

import importlib.util
from argparse import Namespace
from pathlib import Path
import sys

import openmm
from openmm import XmlSerializer


def _load_module(relative_path: str, module_name: str):
    module_path = Path(__file__).resolve().parents[1] / relative_path
    spec = importlib.util.spec_from_file_location(module_name, module_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Unable to import module from {module_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)  # type: ignore[assignment]
    return module


def test_default_pure_solvent_assets_exist() -> None:
    common = _load_module("tools/scaas/validation/_common.py", "scaas_validation_common_test_assets")

    state_a, state_b = common.default_pure_solvent_state_paths()

    assert state_a.exists()
    assert state_b.exists()


def test_build_evb_system_auto_maps_pure_solvent() -> None:
    common = _load_module("tools/scaas/validation/_common.py", "scaas_validation_common_test_build")

    args = Namespace(
        system_kind="pure_solvent",
        water_seed_a=None,
        water_seed_b=None,
        state_a_name="state_a",
        state_b_name="state_b",
        reference_state=None,
        atom_mapping=[],
        ligand_charge=[],
        ligand_sdf=[],
        parameterization_output=None,
    )

    state_inputs = common.resolve_state_inputs(args)
    evb_system = common.build_evb_system(args, state_inputs)

    assert tuple(evb_system.state_names) == ("state_a", "state_b")
    assert len(evb_system.evb_initial_positions) == 3


def test_scaas_sphere_box_covers_offcenter_sphere() -> None:
    """Regression: the temporary solvation box must enclose the droplet sphere even when
    the sphere center is offset from the solute (e.g. an enzyme whose reactive substrate
    sits off-centre in the protein). Pre-fix the box was a fixed 2*(radius+buffer) cube
    centred by addSolvent on the solute, so an off-centre sphere poked outside the water
    -> a dry cap / under-solvated droplet."""
    from openmm import unit

    common = _load_module("tools/scaas/validation/_common.py", "scaas_validation_common_box")
    args = Namespace(
        system_kind="pure_solvent", water_seed_a=None, water_seed_b=None,
        state_a_name="state_a", state_b_name="state_b", reference_state=None,
        atom_mapping=[], ligand_charge=[], ligand_sdf=[], parameterization_output=None,
    )
    evb = common.build_evb_system(args, common.resolve_state_inputs(args))

    pos = [(p.x, p.y, p.z) for p in evb.evb_initial_positions]
    bbox_cx = 0.5 * (min(r[0] for r in pos) + max(r[0] for r in pos))
    offset_nm = 1.5                       # sphere center pushed well beyond the sphere radius
    center = openmm.Vec3(bbox_cx + offset_nm, pos[0][1], pos[0][2]) * unit.nanometer
    radius_a, buffer_a = 6.0, 2.0

    summary = evb.solvate_scaas_sphere_states(
        solvent_radius_angstrom=radius_a, center=center,
        sphere_buffer_angstrom=buffer_a, model="tip3p", rebuild_forces=False,
    )
    box = summary["temporary_box_size_nm"]
    margin_nm = (radius_a + buffer_a) / 10.0
    # the offset axis (x) must be wide enough to enclose center +/- margin about the solute
    assert box[0] / 2.0 + 1e-6 >= offset_nm + margin_nm, (box, offset_nm, margin_nm)
    # off-offset axes stay at the sphere-only size
    assert box[1] / 2.0 + 1e-6 >= margin_nm


def test_parse_atom_mapping_file_reads_entries(tmp_path: Path) -> None:
    common = _load_module("tools/scaas/validation/_common.py", "scaas_validation_common_test_mapping_file")

    mapping_file = tmp_path / "mapping.txt"
    mapping_file.write_text(
        "reactant:A:1:O=product:A:1:O\n"
        "reactant:A:1:H1=product:A:1:H1\n",
        encoding="utf-8",
    )

    parsed = common.parse_atom_mapping_file(mapping_file)

    assert parsed is not None
    assert parsed[("reactant", "A", 1, "O")] == ("product", "A", 1, "O")


def test_build_evb_system_accepts_prepared_state_system_xml(tmp_path: Path) -> None:
    common = _load_module("tools/scaas/validation/_common.py", "scaas_validation_common_test_prepared")

    args = Namespace(
        system_kind="pure_solvent",
        water_seed_a=None,
        water_seed_b=None,
        state_a_name="state_a",
        state_b_name="state_b",
        reference_state=None,
        atom_mapping=[],
        ligand_charge=[],
        ligand_sdf=[],
        prepared_state_system_xml=[],
        parameterization_output=None,
    )
    state_inputs = common.resolve_state_inputs(args)
    base = common.build_evb_system(args, state_inputs)
    systems = base.build_state_systems()
    xml_entries: list[str] = []
    for state_name, system in systems.items():
        xml_path = tmp_path / f"{state_name}.xml"
        xml_path.write_text(XmlSerializer.serialize(system), encoding="utf-8")
        xml_entries.append(f"{state_name}={xml_path}")

    args.prepared_state_system_xml = xml_entries
    prepared = common.build_evb_system(args, state_inputs)

    assert getattr(prepared, "_state_systems_are_prebuilt") is True
    assert tuple(prepared.build_state_systems().keys()) == ("state_a", "state_b")


def test_pbc_runner_parser_accepts_minimal_pure_solvent_args() -> None:
    module = _load_module("tools/scaas/validation/run_pbc_validation.py", "scaas_validation_pbc_runner_test")

    args = module.build_parser().parse_args(
        [
            "--system-kind",
            "pure_solvent",
            "--box-size-angstrom",
            "54.0",
            "--output-dir",
            "artifacts/scaas_validation/test_pbc",
        ]
    )

    assert args.system_kind == "pure_solvent"
    assert float(args.box_size_angstrom) == 54.0
    assert args.output_dir.endswith("test_pbc")


def test_pbc_runner_parser_accepts_prepared_periodic_system_flag() -> None:
    module = _load_module("tools/scaas/validation/run_pbc_validation.py", "scaas_validation_pbc_runner_test_prepared")

    args = module.build_parser().parse_args(
        [
            "--system-kind",
            "state_pair",
            "--state-a",
            "a.pdb",
            "--state-b",
            "b.pdb",
            "--prepare-periodic-system",
            "off",
            "--prepared-state-system-xml",
            "reactant=a.xml",
            "--prepared-state-system-xml",
            "product=b.xml",
            "--output-dir",
            "artifacts/scaas_validation/test_pbc_prepared",
        ]
    )

    assert args.prepare_periodic_system == "off"
    assert args.prepared_state_system_xml == ["reactant=a.xml", "product=b.xml"]


def test_pbc_runner_parser_accepts_atom_mapping_file() -> None:
    module = _load_module("tools/scaas/validation/run_pbc_validation.py", "scaas_validation_pbc_runner_test_mapping_file")

    args = module.build_parser().parse_args(
        [
            "--system-kind",
            "state_pair",
            "--state-a",
            "a.pdb",
            "--state-b",
            "b.pdb",
            "--atom-mapping-file",
            "mapping.txt",
            "--output-dir",
            "artifacts/scaas_validation/test_pbc_mapping_file",
        ]
    )

    assert args.atom_mapping_file == "mapping.txt"


def test_scaas_runner_parser_accepts_minimal_pure_solvent_args() -> None:
    module = _load_module("tools/scaas/validation/run_scaas_validation.py", "scaas_validation_scaas_runner_test")

    args = module.build_parser().parse_args(
        [
            "--system-kind",
            "pure_solvent",
            "--radius-angstrom",
            "20",
            "--output-dir",
            "artifacts/scaas_validation/test_scaas",
        ]
    )

    assert args.system_kind == "pure_solvent"
    assert float(args.radius_angstrom) == 20.0
    assert float(args.polarisation_force_kcal_mol_rad2) == 5.0


def test_scaas_runner_parser_accepts_prepared_state_system_xml() -> None:
    module = _load_module("tools/scaas/validation/run_scaas_validation.py", "scaas_validation_scaas_runner_test_prepared")

    args = module.build_parser().parse_args(
        [
            "--system-kind",
            "state_pair",
            "--state-a",
            "a.pdb",
            "--state-b",
            "b.pdb",
            "--radius-angstrom",
            "30",
            "--prepare-scaas-sphere",
            "off",
            "--prepared-state-system-xml",
            "reactant=a.xml",
            "--prepared-state-system-xml",
            "product=b.xml",
            "--output-dir",
            "artifacts/scaas_validation/test_scaas_prepared",
        ]
    )

    assert args.prepare_scaas_sphere == "off"
    assert args.prepared_state_system_xml == ["reactant=a.xml", "product=b.xml"]


def test_state_pair_parser_accepts_validation_solute_center_restraint() -> None:
    module = _load_module("tools/scaas/validation/run_scaas_validation.py", "scaas_validation_scaas_runner_test_center")

    args = module.build_parser().parse_args(
        [
            "--system-kind",
            "state_pair",
            "--state-a",
            "a.pdb",
            "--state-b",
            "b.pdb",
            "--radius-angstrom",
            "25",
            "--solute-center-restraint-kcal-mol-a2",
            "2.0",
            "--output-dir",
            "artifacts/scaas_validation/test_scaas_center",
        ]
    )

    assert args.system_kind == "state_pair"
    assert float(args.radius_angstrom) == 25.0
    assert float(args.solute_center_restraint_kcal_mol_a2) == 2.0


def test_validation_solute_center_restraint_helper_adds_centroid_force() -> None:
    common = _load_module("tools/scaas/validation/_common.py", "scaas_validation_common_test_center_force")

    system = openmm.System()
    for _ in range(6):
        system.addParticle(1.0)

    force = common.apply_validation_solute_center_restraint(
        system,
        atom_indices=(0, 1, 2, 3, 4, 5),
        reference_center_nm=(0.1, 0.2, 0.3),
        force_constant_kcal_mol_a2=2.0,
    )

    assert force is not None
    assert isinstance(force, openmm.CustomCentroidBondForce)
    assert system.getNumForces() == 1
    assert force.getNumGroups() == 1
    assert force.getNumBonds() == 1


def test_validation_solute_atom_indices_excludes_water(tmp_path: Path) -> None:
    common = _load_module("tools/scaas/validation/_common.py", "scaas_validation_common_test_solute_indices")

    pdb_path = tmp_path / "state.pdb"
    pdb_path.write_text(
        "\n".join(
            [
                "ATOM      1  CL1 CL  A   1       0.000   0.000   0.000  1.00  0.00          CL",
                "ATOM      2  O   HOH A   2       2.500   0.000   0.000  1.00  0.00           O",
                "ATOM      3  H1  HOH A   2       2.900   0.700   0.000  1.00  0.00           H",
                "ATOM      4  H2  HOH A   2       2.900  -0.700   0.000  1.00  0.00           H",
                "TER",
                "END",
                "",
            ]
        ),
        encoding="utf-8",
    )

    indices = common.validation_solute_atom_indices(
        {
            "system_kind": "state_pair",
            "state_a_name": "reactant",
            "state_b_name": "product",
            "state_a": str(pdb_path),
            "state_b": str(pdb_path),
        },
        reference_state="reactant",
    )

    assert indices == (0,)


def test_validation_solute_atom_indices_falls_back_to_all_atoms_for_water_only_state_pair(tmp_path: Path) -> None:
    common = _load_module("tools/scaas/validation/_common.py", "scaas_validation_common_test_solute_indices_water_pair")

    pdb_path = tmp_path / "water_pair.pdb"
    pdb_path.write_text(
        "\n".join(
            [
                "ATOM      1  O   HOH A   1       0.000   0.000   0.000  1.00  0.00           O",
                "ATOM      2  H1  HOH A   1       0.757   0.586   0.000  1.00  0.00           H",
                "ATOM      3  H2  HOH A   1      -0.757   0.586   0.000  1.00  0.00           H",
                "ATOM      4  O   HOH A   2       2.500   0.000   0.000  1.00  0.00           O",
                "ATOM      5  H1  HOH A   2       3.257   0.586   0.000  1.00  0.00           H",
                "ATOM      6  H2  HOH A   2       1.743   0.586   0.000  1.00  0.00           H",
                "TER",
                "END",
                "",
            ]
        ),
        encoding="utf-8",
    )

    indices = common.validation_solute_atom_indices(
        {
            "system_kind": "state_pair",
            "state_a_name": "reactant",
            "state_b_name": "product",
            "state_a": str(pdb_path),
            "state_b": str(pdb_path),
        },
        reference_state="reactant",
    )

    assert indices == (0, 1, 2, 3, 4, 5)


def test_scaas_force_group_names_include_validation_terms() -> None:
    common = _load_module("tools/scaas/validation/_common.py", "scaas_validation_common_test_force_names")

    class FakeEVBSystem:
        def get_evb_forces(self):
            return {
                "scaas_solvent_radial": object(),
                "validation_solute_center": object(),
                "bonded": object(),
            }

    assert common.scaas_force_group_names(FakeEVBSystem()) == (
        "scaas_solvent_radial",
        "validation_solute_center",
    )


def test_scaas_force_group_names_include_registered_validation_force_registry() -> None:
    common = _load_module("tools/scaas/validation/_common.py", "scaas_validation_common_test_force_registry")

    class FakeEVBSystem:
        def __init__(self) -> None:
            self._validation_forces = {
                "validation_solute_center": openmm.CustomExternalForce("0"),
            }

        def get_evb_forces(self):
            return {
                "scaas_solvent_radial": openmm.CustomExternalForce("0"),
            }

    assert common.scaas_force_group_names(FakeEVBSystem()) == (
        "scaas_solvent_radial",
        "validation_solute_center",
    )


def test_validation_solute_center_restraint_helper_uses_periodic_distance_when_requested() -> None:
    common = _load_module("tools/scaas/validation/_common.py", "scaas_validation_common_test_center_force_pbc")

    system = openmm.System()
    for _ in range(6):
        system.addParticle(1.0)

    force = common.apply_validation_solute_center_restraint(
        system,
        atom_indices=(0, 1, 2, 3, 4, 5),
        reference_center_nm=(0.1, 0.2, 0.3),
        force_constant_kcal_mol_a2=2.0,
        uses_periodic_boundary_conditions=True,
    )

    assert force is not None
    assert force.usesPeriodicBoundaryConditions()
    assert "periodicdistance" in force.getEnergyFunction()


def test_validation_solute_center_restraint_helper_tracks_force_on_evb_system() -> None:
    common = _load_module("tools/scaas/validation/_common.py", "scaas_validation_common_test_center_force_registry")

    class FakeEVBSystem:
        def __init__(self) -> None:
            self._validation_forces = {}

        def _register_force_to_group(self, force, *, term, state):
            force.setForceGroup(7)

    system = openmm.System()
    for _ in range(2):
        system.addParticle(1.0)
    fake_evb = FakeEVBSystem()

    force = common.apply_validation_solute_center_restraint(
        system,
        atom_indices=(0,),
        reference_center_nm=(0.0, 0.0, 0.0),
        force_constant_kcal_mol_a2=2.0,
        evb_system=fake_evb,
    )

    assert force is not None
    assert fake_evb._validation_forces["validation_solute_center"] is force
    assert force.getForceGroup() == 7
