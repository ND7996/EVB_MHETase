"""Tests for the adiabatic force-group classification helper.

These cover the static partition contract used by direct adiabatic
ground-state dynamics: the three returned masks (universal / state-1 /
state-2) must be pairwise disjoint, must together cover every force group
the scaffold has registered, and per-mask energies must sum to the total
potential energy at random configurations.
"""

from __future__ import annotations

from pathlib import Path

import openmm
import pytest
from openmm import app, unit

from evbopenmm import EVBSystem
from evbopenmm.forces import adiabatic_force_group_masks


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


def _atom_mapping() -> dict[tuple[str, str, int, str], tuple[str, str, int, str]]:
    mapping: dict[tuple[str, str, int, str], tuple[str, str, int, str]] = {}
    for residue_id in (1, 2):
        for atom_name in ("O", "H1", "H2"):
            mapping[("reactant", "A", residue_id, atom_name)] = (
                "product",
                "A",
                residue_id,
                atom_name,
            )
    return mapping


def _build_two_state_evb(tmp_path: Path) -> EVBSystem:
    reactant = tmp_path / "reactant.pdb"
    product = tmp_path / "product.pdb"
    reactant.write_text(WATER_DIMER_REACTANT_PDB, encoding="utf-8")
    product.write_text(WATER_DIMER_PRODUCT_PDB, encoding="utf-8")

    evb = EVBSystem(
        reactant=reactant,
        product=product,
        atom_mapping=_atom_mapping(),
        auto_build_forces=False,
    )
    evb.build_evb_system(initial_state="reactant")
    evb.add_vdw_forces()
    evb.add_bond_forces()
    evb.add_angle_forces()
    evb.add_torsion_forces()
    return evb


def _expected_full_mask(evb: EVBSystem) -> int:
    mask = 0
    for group_id in evb._force_group_definitions:
        mask |= 1 << int(group_id)
    return mask


def test_masks_are_pairwise_disjoint(tmp_path: Path) -> None:
    evb = _build_two_state_evb(tmp_path)
    u_mask, s1_mask, s2_mask = evb._adiabatic_force_group_masks()

    assert u_mask & s1_mask == 0
    assert u_mask & s2_mask == 0
    assert s1_mask & s2_mask == 0


def test_masks_cover_all_registered_groups(tmp_path: Path) -> None:
    evb = _build_two_state_evb(tmp_path)
    u_mask, s1_mask, s2_mask = evb._adiabatic_force_group_masks()

    union = u_mask | s1_mask | s2_mask
    assert union == _expected_full_mask(evb)


def test_state_specific_masks_match_state_names(tmp_path: Path) -> None:
    evb = _build_two_state_evb(tmp_path)
    state1_name, state2_name = evb.state_names
    _, s1_mask, s2_mask = evb._adiabatic_force_group_masks()

    expected_s1 = 0
    expected_s2 = 0
    expected_u = 0
    for group_id, (state, _term) in evb._force_group_definitions.items():
        bit = 1 << int(group_id)
        if state is None:
            expected_u |= bit
        elif state == state1_name:
            expected_s1 |= bit
        elif state == state2_name:
            expected_s2 |= bit
        else:
            pytest.fail(
                f"unexpected state {state!r} in force-group definition (group={group_id})"
            )

    assert s1_mask == expected_s1
    assert s2_mask == expected_s2


def test_group_energies_sum_to_total_potential(tmp_path: Path) -> None:
    evb = _build_two_state_evb(tmp_path)
    u_mask, s1_mask, s2_mask = evb._adiabatic_force_group_masks()

    topology = evb._modellers[evb._evb_system_source_state].topology
    integrator = openmm.VerletIntegrator(1.0 * unit.femtosecond)
    simulation = app.Simulation(topology, evb._evb_system_scaffold, integrator)
    simulation.context.setPositions(evb.evb_initial_positions)
    # With both indicator lambdas at 1 the scaffold evaluates the bare
    # state-specific terms — the regime adiabatic mode operates in. Use the
    # canonical helper which silently skips lambda parameters that the
    # scaffold did not register (e.g. when both states share bonded terms).
    full_indicator = {state: 1.0 for state in evb.state_names}
    evb._apply_context_lambdas(simulation.context, full_indicator)

    def _energy_kj(mask: int) -> float:
        if mask == 0:
            return 0.0
        snapshot = simulation.context.getState(getEnergy=True, groups=mask)
        return float(snapshot.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))

    e_total = _energy_kj(_expected_full_mask(evb))
    e_u = _energy_kj(u_mask)
    e_s1 = _energy_kj(s1_mask)
    e_s2 = _energy_kj(s2_mask)

    assert e_u + e_s1 + e_s2 == pytest.approx(e_total, abs=1e-6, rel=1e-9)


def test_helper_rejects_non_two_state_systems() -> None:
    # Direct call against the underlying helper — keeps the contract
    # explicit even before any N≥3 wiring exists in EVBSystem.
    with pytest.raises(ValueError, match="two-state"):
        adiabatic_force_group_masks(
            state_names=("only",),
            force_group_definitions={0: (None, "shared")},
        )
    with pytest.raises(ValueError, match="two-state"):
        adiabatic_force_group_masks(
            state_names=("a", "b", "c"),
            force_group_definitions={0: (None, "shared")},
        )


def test_helper_rejects_unknown_state_label() -> None:
    with pytest.raises(ValueError, match="Unexpected state"):
        adiabatic_force_group_masks(
            state_names=("reactant", "product"),
            force_group_definitions={
                0: (None, "shared"),
                1: ("reactant", "vdw"),
                2: ("product", "vdw"),
                3: ("intruder", "bond"),
            },
        )
