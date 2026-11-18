"""Tests for evbopenmm.parameterizer.opls (ffld_server OPLS-AA/M ingestion)."""
import math

import openmm
import pytest
from openmm import app, unit

from evbopenmm.parameterizer import (
    apply_opls_ligand,
    ligand_start_from_topology,
    parse_ffld,
)

KJ = 4.184

# A minimal but format-faithful ffld_server output: a 4-atom CT chain
# (C1-C2-C3-C4), 3 bonds, 2 angles, 1 proper torsion, no improper.
FFLD_TEXT = """FFLD_VERSION 4.1.0
================================================================================
  ATOMTYPES and PARAMETERS for molecule:
testmol
================================================================================

 Total charge of the system = 0.0000

OPLSAA FORCE FIELD TYPE ASSIGNED
-------------------------------------------------------------------------------
 atom   type  vdw  symbol    charge   sigma    epsilon  quality   comment
-------------------------------------------------------------------------------
 C1       800  CT   CT      -0.1000   3.5000   0.0660 high   test C1
 C2       800  CT   CT       0.1000   3.4000   0.1000 high   test C2
 C3       800  CT   CT      -0.2000   3.3000   0.0800 high   test C3
 C4       800  CT   CT       0.2000   3.2000   0.0500 high   test C4

 Stretch            k            r0    quality  bt  comment
 C1      C2      300.00000    1.50000   high   0 => 0   CT-CT
 C2      C3      310.00000    1.52000   high   0 => 0   CT-CT
 C3      C4      320.00000    1.54000   high   0 => 0   CT-CT

 Bending                      k       theta0   quality  at  comment
 C1      C2      C3       60.00000  110.00000   high   0   CT-CT-CT
 C2      C3      C4       62.00000  112.00000   high   0   CT-CT-CT

 proper Torsion                     V1      V2      V3      V4  quality tt comment
 C1      C2      C3      C4        1.000  -0.500   0.200   0.000   high 0  CT-CT-CT-CT
"""


@pytest.fixture()
def ffld(tmp_path):
    p = tmp_path / "testmol_ffld.txt"
    p.write_text(FFLD_TEXT)
    return parse_ffld(p)


def _minimal_ligand_system(charges):
    """4-atom CT-chain System with placeholder LJ/bonded to be overwritten."""
    system = openmm.System()
    for _ in range(4):
        system.addParticle(12.0 * unit.amu)
    nb = openmm.NonbondedForce()
    for c in charges:
        nb.addParticle(c * unit.elementary_charge, 0.30 * unit.nanometer,
                       0.20 * unit.kilojoule_per_mole)
    # 1-2 / 1-3 exclusions (zeroed exceptions) + one real 1-4 exception (0,3)
    for i, j in [(0, 1), (1, 2), (2, 3), (0, 2), (1, 3)]:
        nb.addException(i, j, 0.0 * unit.elementary_charge ** 2,
                        0.30 * unit.nanometer, 0.0 * unit.kilojoule_per_mole)
    nb.addException(0, 3, 0.05 * unit.elementary_charge ** 2,
                    0.33 * unit.nanometer, 0.10 * unit.kilojoule_per_mole)
    system.addForce(nb)
    bonds = openmm.HarmonicBondForce()
    for i, j in [(0, 1), (1, 2), (2, 3)]:
        bonds.addBond(i, j, 0.16 * unit.nanometer,
                      1000.0 * unit.kilojoule_per_mole / unit.nanometer ** 2)
    system.addForce(bonds)
    angles = openmm.HarmonicAngleForce()
    for i, j, k in [(0, 1, 2), (1, 2, 3)]:
        angles.addAngle(i, j, k, 2.0 * unit.radian,
                        100.0 * unit.kilojoule_per_mole / unit.radian ** 2)
    system.addForce(angles)
    torsions = openmm.PeriodicTorsionForce()
    torsions.addTorsion(0, 1, 2, 3, 1, 0.0 * unit.radian, 1.0 * unit.kilojoule_per_mole)
    system.addForce(torsions)
    return system, nb, bonds, angles, torsions


def test_parse_ffld_atoms_and_bonded(ffld):
    assert ffld.molecule == "testmol"
    assert ffld.total_charge == pytest.approx(0.0)
    assert [a.name for a in ffld.atoms] == ["C1", "C2", "C3", "C4"]
    assert [a.charge for a in ffld.atoms] == pytest.approx([-0.1, 0.1, -0.2, 0.2])
    assert ffld.atoms[0].sigma == pytest.approx(3.5)
    assert ffld.atoms[0].epsilon == pytest.approx(0.066)
    assert ffld.atoms[0].opls_type == 800
    assert len(ffld.stretch) == 3
    assert len(ffld.bending) == 2
    assert len(ffld.proper) == 1
    assert len(ffld.improper) == 0
    # ffld/SDF atom order underpins the contiguous-block assumption
    assert ffld.index_of() == {"C1": 0, "C2": 1, "C3": 2, "C4": 3}


def test_parse_ffld_missing_vdw_raises(tmp_path):
    p = tmp_path / "bad.txt"
    p.write_text("FFLD_VERSION 4.1.0\n Total charge of the system = 0.0\n")
    with pytest.raises(ValueError, match="OPLSAA FORCE FIELD TYPE ASSIGNED"):
        parse_ffld(p)


def test_apply_opls_ligand_lj_and_bonded(ffld):
    system, nb, *_ = _minimal_ligand_system([-0.1, 0.1, -0.2, 0.2])
    report = apply_opls_ligand(system, ffld, 0, set_charges=False)

    assert report.n_atoms == 4
    assert report.bonds_replaced == 3 and not report.bonds_missing
    assert report.angles_replaced == 2 and not report.angles_missing
    assert report.propers == 3  # V1,V2,V3 nonzero, V4 = 0 dropped
    assert report.impropers == 0
    assert report.n_14 == 1 and report.n_exclusions == 5

    # NonbondedForce lives in the same object; re-read patched per-atom LJ
    q0, s0, e0 = nb.getParticleParameters(0)
    assert s0.value_in_unit(unit.nanometer) == pytest.approx(0.35)
    assert e0.value_in_unit(unit.kilojoule_per_mole) == pytest.approx(0.066 * KJ)
    assert q0.value_in_unit(unit.elementary_charge) == pytest.approx(-0.1)  # kept

    # bonded terms replaced with converted OPLS values (1/2 convention -> x2)
    hb = [f for f in system.getForces() if isinstance(f, openmm.HarmonicBondForce)][0]
    bi, bj, r0, k = hb.getBondParameters(0)
    assert (bi, bj) == (0, 1)
    assert r0.value_in_unit(unit.nanometer) == pytest.approx(0.15)
    assert k.value_in_unit(unit.kilojoule_per_mole / unit.nanometer ** 2) == pytest.approx(300.0 * 836.8)

    ha = [f for f in system.getForces() if isinstance(f, openmm.HarmonicAngleForce)][0]
    ai, aj, ak, th, ka = ha.getAngleParameters(0)
    assert th.value_in_unit(unit.radian) == pytest.approx(110.0 * math.pi / 180.0)
    assert ka.value_in_unit(unit.kilojoule_per_mole / unit.radian ** 2) == pytest.approx(60.0 * 8.368)

    # ligand torsion replaced by 3 OPLS Fourier terms with correct phases
    pt = [f for f in system.getForces() if isinstance(f, openmm.PeriodicTorsionForce)][0]
    assert pt.getNumTorsions() == 3
    terms = {pt.getTorsionParameters(t)[4]: pt.getTorsionParameters(t) for t in range(3)}
    assert terms[1][5].value_in_unit(unit.radian) == pytest.approx(0.0)          # n=1 phase 0
    assert terms[1][6].value_in_unit(unit.kilojoule_per_mole) == pytest.approx(1.0 / 2 * KJ)
    assert terms[2][5].value_in_unit(unit.radian) == pytest.approx(math.pi)      # n=2 phase pi
    assert terms[2][6].value_in_unit(unit.kilojoule_per_mole) == pytest.approx(-0.5 / 2 * KJ)


def test_apply_opls_ligand_14_geometric_mixing(ffld):
    system, nb, *_ = _minimal_ligand_system([-0.1, 0.1, -0.2, 0.2])
    apply_opls_ligand(system, ffld, 0, set_charges=True)
    # find the (0,3) 1-4 exception
    got = None
    for ei in range(nb.getNumExceptions()):
        i, j, cp, s14, e14 = nb.getExceptionParameters(ei)
        if {i, j} == {0, 3}:
            got = (cp.value_in_unit(unit.elementary_charge ** 2),
                   s14.value_in_unit(unit.nanometer),
                   e14.value_in_unit(unit.kilojoule_per_mole))
    assert got is not None
    cp, s14, e14 = got
    assert cp == pytest.approx(0.5 * (-0.1) * 0.2)               # 0.5 qi qj
    assert s14 == pytest.approx(math.sqrt(0.35 * 0.32))          # sqrt(si sj)
    assert e14 == pytest.approx(0.5 * math.sqrt(0.066 * KJ * 0.05 * KJ))  # 0.5 sqrt(ei ej)


def test_set_charges_flag(ffld):
    keep, _n, *_ = _minimal_ligand_system([0.0, 0.0, 0.0, 0.0])
    apply_opls_ligand(keep, ffld, 0, set_charges=False)
    nbk = [f for f in keep.getForces() if isinstance(f, openmm.NonbondedForce)][0]
    assert nbk.getParticleParameters(0)[0].value_in_unit(unit.elementary_charge) == pytest.approx(0.0)

    overwrite, _n2, *_ = _minimal_ligand_system([0.0, 0.0, 0.0, 0.0])
    apply_opls_ligand(overwrite, ffld, 0, set_charges=True)
    nbo = [f for f in overwrite.getForces() if isinstance(f, openmm.NonbondedForce)][0]
    assert nbo.getParticleParameters(0)[0].value_in_unit(unit.elementary_charge) == pytest.approx(-0.1)


def test_apply_validation_errors(ffld):
    system, *_ = _minimal_ligand_system([-0.1, 0.1, -0.2, 0.2])
    with pytest.raises(ValueError, match="must be >= 0"):
        apply_opls_ligand(system, ffld, -1)
    with pytest.raises(ValueError, match="exceeds System size"):
        apply_opls_ligand(system, ffld, 2)   # 2 + 4 > 4 particles


def test_ligand_start_from_topology():
    top = app.Topology()
    chain = top.addChain()
    r0 = top.addResidue("AAA", chain)
    top.addAtom("X", app.element.carbon, r0)
    sub = top.addResidue("SUB", chain)
    for nm in ("C1", "C2", "C3"):
        top.addAtom(nm, app.element.carbon, sub)
    assert ligand_start_from_topology(top, "SUB") == 1
    with pytest.raises(ValueError, match="not found"):
        ligand_start_from_topology(top, "ZZZ")
