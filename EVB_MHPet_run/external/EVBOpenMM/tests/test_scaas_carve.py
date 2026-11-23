"""Tests for EVBSystem.carve_scaas_sphere_states (subtractive SCAAS carve, instance/rebuild form,
mirroring solvate_scaas_sphere_states) + neutralize_outside_sphere.

Fixture: the known-good FF-based ``pure_solvent`` two-state EVBSystem, grown with solvate_states
(0.7 M NaCl) into a template-complete water + Na+/Cl- droplet so the carve's force-field REBUILD
actually runs. This exercises the risky path end-to-end: subtractive delete + ion->water replacement,
identical across states, mapping-bijection preservation, force rebuild, finite energy, charge parity.
The reactive-core QM / reactive-forces reapplication (set_qm_atoms + build_reactive_forces after the
rebuild) is integration-tested on the Kex2 project -- a reactive OPLS fixture is impractical to stand
up in-library, but the non-reactive rebuild path here is the same machinery.
"""
from __future__ import annotations

import importlib.util
import math
import sys
from argparse import Namespace
from pathlib import Path

import openmm
import pytest
from openmm import unit

from evbopenmm import EVBSystem

_ION = {"NA", "CL", "SOD", "CLA", "K"}


def _load_common():
    p = Path(__file__).resolve().parents[1] / "tools" / "scaas" / "validation" / "_common.py"
    spec = importlib.util.spec_from_file_location("scaas_common_for_carve", p)
    m = importlib.util.module_from_spec(spec)
    sys.modules["scaas_common_for_carve"] = m
    spec.loader.exec_module(m)
    return m


def _build_evb(ionic_molar=0.7, padding_nm=1.0):
    common = _load_common()
    args = Namespace(
        system_kind="pure_solvent", water_seed_a=None, water_seed_b=None,
        state_a_name="state_a", state_b_name="state_b", reference_state=None,
        atom_mapping=[], ligand_charge=[], ligand_sdf=[], parameterization_output=None,
        atom_mapping_file=None, prepared_state_system_xml=(),
    )
    evb = common.build_evb_system(args, common.resolve_state_inputs(args))
    evb.solvate_states(padding=padding_nm * unit.nanometer,
                       ionic_strength=ionic_molar * unit.molar, neutralize=True)
    return evb


def _pos(evb):
    return evb.evb_initial_positions                       # list of Vec3 (floats, nm)


def _center(evb):
    p = _pos(evb)
    return openmm.Vec3(*[sum(p[i][k] for i in range(3)) / 3 for k in range(3)]) * unit.nanometer


def _ref_energy_kj(evb):
    integ = openmm.VerletIntegrator(1.0 * unit.femtosecond)
    ctx = openmm.Context(evb.evb_scaffold, integ, openmm.Platform.getPlatformByName("Reference"))
    ctx.setPositions(evb.evb_initial_positions)
    e = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    del ctx, integ
    return e


def _n_res(evb, names):
    top = evb.states[evb.state_names[0]].topology
    return sum(1 for r in top.residues() if (r.name or "").strip().upper() in names)


def _atom_counts(evb):
    return {s: evb.states[s].topology.getNumAtoms() for s in evb.state_names}


def _ion_dists_nm(evb, center):
    top = evb.states[evb.state_names[0]].topology
    p = _pos(evb)
    c = center.value_in_unit(unit.nanometer)
    out = []
    for r in top.residues():
        if (r.name or "").strip().upper() in _ION:
            a = next(r.atoms())
            out.append(math.sqrt(sum((p[a.index][k] - c[k]) ** 2 for k in range(3))))
    return sorted(out)


def _assert_bijection(evb):
    ref = evb.state_names[0]
    ref_refs = {(ref, a.residue.chain.id, int(a.residue.id), a.name)
                for a in evb.states[ref].topology.atoms()}
    for s in evb.state_names[1:]:
        for a in evb.states[s].topology.atoms():
            key = (s, a.residue.chain.id, int(a.residue.id), a.name)
            assert evb._atom_mapping.get(key) in ref_refs, key


def _charges(system):
    nb = next(f for f in system.getForces() if isinstance(f, openmm.NonbondedForce))
    return [nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
            for i in range(nb.getNumParticles())]


# --------------------------------------------------------------------------------------------------


def test_carve_rebuild_ion_replacement_bijection_and_finite_energy():
    evb = _build_evb()
    center = _center(evb)
    dists = _ion_dists_nm(evb, center)
    n_ion_total = len(dists)
    assert n_ion_total > 0
    radius_a = 8.0
    n_inside = sum(1 for d in dists if d <= radius_a / 10.0)

    summary = evb.carve_scaas_sphere_states(solvent_radius_angstrom=radius_a, center=center)

    assert summary["n_water_dropped"] > 0                         # outer water removed
    assert _n_res(evb, {"HOH"}) > 0                               # inner water kept
    assert summary["n_ions_replaced_with_water"] == n_inside      # inside ions -> water at position
    assert summary["n_ions_removed"] == n_ion_total               # every ion gone from the droplet
    assert _n_res(evb, _ION) == 0                                 # no spectator ions remain
    assert len(set(_atom_counts(evb).values())) == 1             # equal atom count across states
    _assert_bijection(evb)                                        # mapping bijection intact
    assert math.isfinite(_ref_energy_kj(evb))                    # rebuilt scaffold finite
    systems = evb._get_state_systems()
    tot = [sum(_charges(systems[s])) for s in evb.state_names]
    assert max(tot) - min(tot) < 1e-6                            # charge parity through the rebuild


def test_carve_radius_sweep_keeps_more_water_at_larger_radius():
    kept = []
    for r_a in (5.0, 9.0, 14.0):
        evb = _build_evb()
        evb.carve_scaas_sphere_states(solvent_radius_angstrom=r_a, center=_center(evb))
        assert len(set(_atom_counts(evb).values())) == 1
        assert math.isfinite(_ref_energy_kj(evb))
        kept.append(_n_res(evb, {"HOH"}))
    assert kept[0] <= kept[1] <= kept[2]


def test_carve_structural_resnames_are_retained_not_replaced():
    """Resnames listed structural are kept even inside R (not water-replaced)."""
    evb = _build_evb()
    center = _center(evb)
    n_ion_before = _n_res(evb, _ION)
    summary = evb.carve_scaas_sphere_states(
        solvent_radius_angstrom=14.0, center=center,
        structural_resnames=("NA", "CL"), ion_resnames=("NA", "CL"),
    )
    assert summary["n_ions_replaced_with_water"] == 0
    assert summary["n_ions_removed"] == 0
    assert _n_res(evb, _ION) == n_ion_before                     # all ions retained
    assert math.isfinite(_ref_energy_kj(evb))


def test_build_water_block_has_tip3p_geometry():
    evb = _build_evb()
    top, pos = evb._build_water_block([openmm.Vec3(1.0, 2.0, 3.0)], "tip3p")
    assert [a.name for a in top.atoms()] == ["O", "H1", "H2"]
    assert list(top.residues())[0].name == "HOH"
    p = [pos[i].value_in_unit(unit.nanometer) for i in range(3)]
    for h in (1, 2):
        d = math.sqrt(sum((p[0][k] - p[h][k]) ** 2 for k in range(3)))
        assert abs(d - 0.09572) < 1e-4


def test_neutralize_outside_sphere_is_opt_in():
    evb = _build_evb()
    center = _center(evb)
    systems = evb._get_state_systems()
    before = {s: _charges(systems[s]) for s in evb.state_names}
    rep = evb.neutralize_outside_sphere(solvent_radius_angstrom=5.0, center=center, apply=False)
    assert rep["applied"] is False
    for s in evb.state_names:
        assert before[s] == _charges(systems[s])                 # apply=False mutated nothing
    rep2 = evb.neutralize_outside_sphere(solvent_radius_angstrom=5.0, center=center, apply=True)
    assert rep2["applied"] is True
    tot = [sum(_charges(systems[s])) for s in evb.state_names]
    assert max(tot) - min(tot) < 1e-6                            # parity preserved


def test_carve_rejects_bad_radius():
    evb = _build_evb()
    with pytest.raises(ValueError):
        evb.carve_scaas_sphere_states(solvent_radius_angstrom=0.0)


def _state_nb(evb, state_name):
    for f in evb._get_state_systems()[state_name].getForces():
        if isinstance(f, openmm.NonbondedForce):
            return f
    raise AssertionError(f"no NonbondedForce in state '{state_name}'")


def _build_ion_solute_evb(tmp_path):
    """Minimal solute-FIRST EVB: a single Na+ 'solute' (non-water resname at index 0) so
    solvate_states appends water AFTER it -- the contiguous-first layout that the carve's
    preserve_solute_parameters (positional first-N snapshot) requires. (pure_solvent has no
    persistent solute -- after ion removal n_solute=0 -- so it cannot exercise preservation.)"""
    from openmm.app import Topology, PDBFile, element as _elem

    def _na(path):
        t = Topology(); ch = t.addChain(); r = t.addResidue("NA", ch); t.addAtom("NA", _elem.sodium, r)
        with open(path, "w") as fh:
            PDBFile.writeFile(t, unit.Quantity([openmm.Vec3(0.0, 0.0, 0.0)], unit.nanometer), fh)
        return str(path)

    ra = _na(tmp_path / "na_reactant.pdb"); pr = _na(tmp_path / "na_product.pdb")
    a = next(PDBFile(ra).topology.atoms())
    key = (a.residue.chain.id, int(a.residue.id), a.name)
    evb = EVBSystem(reactant=ra, product=pr,
                    atom_mapping={("reactant", *key): ("product", *key)}, auto_build_forces=False)
    evb.build_evb_system(initial_state="reactant")
    for add in (evb.add_vdw_forces, evb.add_bond_forces, evb.add_angle_forces, evb.add_torsion_forces):
        add()
    return evb


def test_carve_preserves_solute_nb_override(tmp_path):
    """The carve rebuilds each state System from the force field; a caller-applied SOLUTE
    NonbondedForce charge override must SURVIVE (preserve_solute_parameters default), exactly as
    for solvate_states. This is the library-level guarantee behind the Kex2 reactive charge-patch
    (the vb2 oxyanion -1.2225) surviving the carve rebuild -- previously only verified by the
    project integration, now self-contained."""
    evb = _build_ion_solute_evb(tmp_path)
    evb.solvate_states(padding=0.8 * unit.nanometer, neutralize=False)      # water AFTER the Na solute
    override_q = -0.777
    for s in evb.state_names:
        nb = _state_nb(evb, s); _, sig, eps = nb.getParticleParameters(0)
        nb.setParticleParameters(0, override_q * unit.elementary_charge, sig, eps)

    p = evb.evb_initial_positions
    center = openmm.Vec3(p[0][0], p[0][1], p[0][2]) * unit.nanometer
    summary = evb.carve_scaas_sphere_states(
        solvent_radius_angstrom=5.0, center=center, structural_resnames=("NA", "SOD"))
    assert summary["n_water_dropped"] > 0                                  # a real FF rebuild happened
    assert summary["n_ions_replaced_with_water"] == 0                      # Na is structural -> kept
    for s in evb.state_names:
        q = _state_nb(evb, s).getParticleParameters(0)[0].value_in_unit(unit.elementary_charge)
        assert q == pytest.approx(override_q, abs=1e-9), (s, q)            # override survived the rebuild


def test_carve_preserve_off_drops_solute_override(tmp_path):
    """Opt-out mirror: preserve_solute_parameters=False lets the FF rebuild discard the override."""
    evb = _build_ion_solute_evb(tmp_path)
    evb.solvate_states(padding=0.8 * unit.nanometer, neutralize=False)
    base = _state_nb(evb, evb.state_names[0]).getParticleParameters(0)[0].value_in_unit(unit.elementary_charge)
    override_q = base - 0.4
    for s in evb.state_names:
        nb = _state_nb(evb, s); _, sig, eps = nb.getParticleParameters(0)
        nb.setParticleParameters(0, override_q * unit.elementary_charge, sig, eps)
    p = evb.evb_initial_positions
    center = openmm.Vec3(p[0][0], p[0][1], p[0][2]) * unit.nanometer
    evb.carve_scaas_sphere_states(solvent_radius_angstrom=5.0, center=center,
                                  structural_resnames=("NA", "SOD"), preserve_solute_parameters=False)
    q = _state_nb(evb, evb.state_names[0]).getParticleParameters(0)[0].value_in_unit(unit.elementary_charge)
    assert q == pytest.approx(base, abs=1e-9)                              # reverted to the FF value
    assert abs(q - override_q) > 1e-6
