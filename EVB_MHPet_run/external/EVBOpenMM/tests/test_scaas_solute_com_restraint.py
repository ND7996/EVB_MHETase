"""SCAAS solute COM restraint: keep the reacting solute near the sphere centre.

The SCAAS boundary restrains only solvent, so without this the solute drifts
toward the droplet edge and becomes under-solvated (a per-window scatter source).
``enable_scaas(solute_com_restraint_kcal_mol_a2>0)`` adds a flat-bottom harmonic
restraint of the solute centre of mass to the sphere centre.
"""
from __future__ import annotations

import json
from pathlib import Path

import openmm
import pytest
from openmm import unit

from evbopenmm import EVBSystem
from evbopenmm.prep import PreparedBundle

from _backend_markers import requires_scaas_cpp_backend
from _sn2_morse import SN2_MORSE_PARAMETERS

_FIXTURE_DIR = Path(__file__).resolve().parent / "fixtures" / "sn2" / "aqueous"


def _load_aqueous_evb():
    bundle = PreparedBundle.from_parameter_bundle_json(
        _FIXTURE_DIR / "parameter_bundle.json", base_dir=_FIXTURE_DIR
    )
    evb = EVBSystem.from_prepared_bundle(bundle, reactive_morse_parameters=SN2_MORSE_PARAMETERS)
    metadata = json.loads((_FIXTURE_DIR / "scaas_metadata.json").read_text(encoding="utf-8"))
    return evb, metadata


def _centroid_force(evb) -> openmm.CustomCentroidBondForce | None:
    forces = [f for f in evb._evb_system_scaffold.getForces()
              if isinstance(f, openmm.CustomCentroidBondForce)]
    return forces[0] if forces else None


@requires_scaas_cpp_backend
def test_com_restraint_off_by_default() -> None:
    evb, metadata = _load_aqueous_evb()
    center = openmm.Vec3(*metadata["sphere_center_nm"]) * unit.nanometer
    evb.enable_scaas(solvent_radius_angstrom=float(metadata["sphere_radius_angstrom"]),
                     center=center, backend="cpp")
    assert _centroid_force(evb) is None
    assert not any("scaas_solute_com" == term
                   for _gid, (_s, term) in evb._force_group_definitions.items())


@requires_scaas_cpp_backend
def test_com_restraint_registers_force_and_group() -> None:
    evb, metadata = _load_aqueous_evb()
    center = openmm.Vec3(*metadata["sphere_center_nm"]) * unit.nanometer
    evb.enable_scaas(solvent_radius_angstrom=float(metadata["sphere_radius_angstrom"]),
                     center=center, backend="cpp",
                     solute_com_restraint_kcal_mol_a2=2.0,
                     solute_com_restraint_radius_angstrom=8.0)
    force = _centroid_force(evb)
    assert force is not None
    assert force.getNumGroups() == 1 and force.getNumBonds() == 1
    assert not force.usesPeriodicBoundaryConditions()
    # default group = all non-solvent atoms (the SN2 solute); must be non-empty
    group_atoms, _weights = force.getGroupParameters(0)
    assert len(group_atoms) > 0
    assert any(term == "scaas_solute_com"
               for _gid, (_s, term) in evb._force_group_definitions.items())


@requires_scaas_cpp_backend
def test_com_restraint_flat_bottom_energy() -> None:
    evb, metadata = _load_aqueous_evb()
    center = openmm.Vec3(*metadata["sphere_center_nm"]) * unit.nanometer
    k = 2.0
    r0 = 8.0
    evb.enable_scaas(solvent_radius_angstrom=float(metadata["sphere_radius_angstrom"]),
                     center=center, backend="cpp",
                     solute_com_restraint_kcal_mol_a2=k,
                     solute_com_restraint_radius_angstrom=r0)
    force = _centroid_force(evb)
    # isolate the restraint in its own System to read its energy vs COM position
    probe = openmm.System()
    n = evb._evb_system_scaffold.getNumParticles()
    for _ in range(n):
        probe.addParticle(1.0)
    probe.addForce(openmm.XmlSerializer.deserialize(openmm.XmlSerializer.serialize(force)))
    ctx = openmm.Context(probe, openmm.VerletIntegrator(1.0 * unit.femtosecond),
                         openmm.Platform.getPlatformByName("Reference"))
    group_atoms, _ = force.getGroupParameters(0)
    c = [v.value_in_unit(unit.nanometer) for v in
         (openmm.Vec3(*metadata["sphere_center_nm"]) * unit.nanometer)]

    def energy_with_solute_at(offset_nm):
        pos = [openmm.Vec3(0, 0, 0)] * n
        for i in group_atoms:
            pos[i] = openmm.Vec3(c[0], c[1], c[2] + offset_nm)
        ctx.setPositions(pos * unit.nanometer)
        return ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
            unit.kilojoule_per_mole)

    e_center = energy_with_solute_at(0.0)
    e_inside = energy_with_solute_at(r0 * 0.05)   # < r0 nm -> flat bottom
    e_outside = energy_with_solute_at(r0 * 0.1 + 0.4)  # r0(nm)+0.4 -> 0.4 nm past bottom
    assert e_center == pytest.approx(0.0, abs=1e-6)
    assert e_inside == pytest.approx(0.0, abs=1e-6)
    k_kj = k * 4.184 / (0.1 ** 2)
    assert e_outside == pytest.approx(0.5 * k_kj * 0.4 ** 2, rel=1e-4)


@requires_scaas_cpp_backend
def test_com_restraint_validates_negative_k() -> None:
    evb, metadata = _load_aqueous_evb()
    center = openmm.Vec3(*metadata["sphere_center_nm"]) * unit.nanometer
    with pytest.raises(ValueError, match="must be >= 0"):
        evb.enable_scaas(solvent_radius_angstrom=float(metadata["sphere_radius_angstrom"]),
                         center=center, backend="cpp",
                         solute_com_restraint_kcal_mol_a2=-1.0)
