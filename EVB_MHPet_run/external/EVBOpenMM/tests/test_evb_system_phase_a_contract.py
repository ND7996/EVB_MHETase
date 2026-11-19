from __future__ import annotations

from pathlib import Path

import openmm
import pytest
from openmm import app, unit

from evbopenmm import EVBSimulationSystem, EVBSystem

PUBLIC_PROPERTIES = (
    "states",
    "state_names",
    "pdb_paths",
    "residue_names_by_state",
    "atom_canonical_labels",
    "evb_scaffold",
    "missing_residues",
    "force_field_residue_names_list",
    "evb_initial_positions",
)

PUBLIC_METHODS = (
    "from_prepared_bundle",
    "set_qm_atoms",
    "clear_qm_atoms",
    "get_qm_atoms",
    "state_atom_references",
    "residue_bonds_by_state",
    "find_unmapped_atoms",
    "ensure_atom_mapping_complete",
    "build_evb_system",
    "add_vdw_forces",
    "get_forming_breaking_bond_pairs",
    "add_reactive_softpair_vdw_forces",
    "add_bond_forces",
    "add_angle_forces",
    "add_torsion_forces",
    "get_evb_forces",
    "enable_scaas",
    "disable_scaas",
    "attach_scaas",
    "get_scaas_diagnostics",
    "solvate_states",
    "solvate_scaas_sphere_states",
    "set_state_lambdas",
    "get_state_lambdas",
    "equilibrate_schedule",
    "run_endpoint_md_comparison",
    "collect_mapping_fep_samples",
    "analyze_mapping_fep_umbrella",
    "run_mapping_fep_umbrella",
    "analyze_evb_profile",
    "analyze_evb_profile_replicas",
    "run_mapping_fep_evb_profile",
    "aggregate_evb_profiles",
    "plot_evb_profile_replicas",
    "fit_evb_parameters",
    "fit_evb_parameters_replicas",
    "get_energy_breakdown",
    "debug_state_energy_differences",
    "parameterize_missing_residues",
    "build_state_systems",
    "compare_bonded_terms",
)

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
    path.write_text(contents, encoding="utf-8")
    return path


def _water_dimer_atom_mapping() -> dict[tuple[str, str, int, str], tuple[str, str, int, str]]:
    mapping: dict[tuple[str, str, int, str], tuple[str, str, int, str]] = {}
    for residue_id in (1, 2):
        for atom_name in ("O", "H1", "H2"):
            mapping[("reactant", "A", residue_id, atom_name)] = ("product", "A", residue_id, atom_name)
    return mapping


def test_evb_system_public_contract_members_exist() -> None:
    for name in PUBLIC_PROPERTIES:
        assert isinstance(getattr(EVBSystem, name), property)
    for name in PUBLIC_METHODS:
        assert callable(getattr(EVBSystem, name))


def test_evb_simulation_system_aliases_evb_system() -> None:
    assert EVBSimulationSystem is EVBSystem
    assert callable(EVBSimulationSystem.from_prepared_bundle)


def test_evb_system_water_dimer_contract_smoke(tmp_path: Path) -> None:
    reactant = _write_state(tmp_path / "reactant.pdb", WATER_DIMER_REACTANT_PDB)
    product = _write_state(tmp_path / "product.pdb", WATER_DIMER_PRODUCT_PDB)

    evb = EVBSystem(
        reactant=reactant,
        product=product,
        atom_mapping=_water_dimer_atom_mapping(),
        auto_build_forces=False,
    )

    assert evb.state_names == ("reactant", "product")
    assert tuple(path.name for path in evb.pdb_paths) == ("reactant.pdb", "product.pdb")
    assert evb.residue_names_by_state["reactant"] == frozenset({"HOH"})
    assert evb.residue_names_by_state["product"] == frozenset({"HOH"})
    assert evb.missing_residues == {}
    assert "HOH" in evb.force_field_residue_names_list
    assert {(ref[2], ref[3]) for ref in evb.get_qm_atoms()} == {
        (1, "O"),
        (1, "H1"),
        (1, "H2"),
        (2, "O"),
        (2, "H1"),
        (2, "H2"),
    }

    assert evb.state_atom_references("reactant") == evb._state_atom_references("reactant")
    assert dict(evb.atom_canonical_labels) == dict(evb._atom_canonical_labels)
    with pytest.raises(TypeError):
        evb.atom_canonical_labels["x"] = "y"

    scaffold = evb.build_evb_system(initial_state="reactant")
    assert scaffold.getNumParticles() == 6
    assert len(evb.evb_initial_positions) == 6

    evb.add_vdw_forces()
    evb.add_bond_forces()
    evb.add_angle_forces()
    evb.add_torsion_forces()

    force_names = set(evb.get_evb_forces())
    # The "nonbonded_shared_qm" force only exists when mm/qm cutoffs differ;
    # with unified cutoffs (the default since Stage 6a) the MM and QM lanes
    # collapse into a single "nonbonded_shared" force.
    assert {"nonbonded_shared", "bond_shared", "angle_shared", "torsion_shared"} <= force_names

    integrator = openmm.VerletIntegrator(0.001)
    simulation = app.Simulation(
        evb.states["reactant"].topology,
        scaffold,
        integrator,
        openmm.Platform.getPlatformByName("Reference"),
    )
    simulation.context.setPositions(evb.evb_initial_positions)

    breakdown = evb.get_energy_breakdown(simulation.context)
    grand_total_kj_mol = breakdown["grand_total"].value_in_unit(unit.kilojoule_per_mole)
    shared_total_kj_mol = breakdown["shared_total"].value_in_unit(unit.kilojoule_per_mole)
    context_total_kj_mol = simulation.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
        unit.kilojoule_per_mole
    )

    assert pytest.approx(context_total_kj_mol, rel=1e-12, abs=1e-12) == grand_total_kj_mol
    assert pytest.approx(shared_total_kj_mol, rel=1e-12, abs=1e-12) == grand_total_kj_mol
