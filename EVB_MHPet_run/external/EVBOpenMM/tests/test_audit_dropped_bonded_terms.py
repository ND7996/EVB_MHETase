"""Guard: audit_dropped_bonded_terms finds bonded terms the force field silently dropped.

OpenMM's bonded generators skip atom-class combinations with no matching parameter
*without raising*, so createSystem succeeds and the term simply does not exist. This
bites whenever a reactive state retypes an atom (sp2 carbonyl -> sp3 tetrahedral, say)
and thereby orphans parameters that existed in the other diabat.

The audit must also NOT produce false positives, which is the harder half: under
constraints=HBonds an X-H bond is removed from the HarmonicBondForce and becomes a
constraint, and under HAngles / rigidWater an angle becomes a 1-3 constraint.
"""
import warnings

import openmm
import pytest
from openmm import app, unit

from evbopenmm.forces import DroppedTermReport, audit_dropped_bonded_terms


@pytest.fixture(scope="module")
def ff():
    return app.ForceField("amber14-all.xml", "amber14/tip3p.xml")


def _peptide_topology(ff, sequence=("ACE", "ALA", "NME")):
    """ACE-ALA-NME built straight from the force field's own templates (no coordinates)."""
    top = app.Topology()
    chain = top.addChain("A")
    residues = []
    for name in sequence:
        template = ff._templates[name]
        residue = top.addResidue(name, chain)
        atoms = []
        for a in template.atoms:
            element = a.element or app.element.get_by_symbol(a.name[0])
            atoms.append(top.addAtom(a.name, element, residue))
        for i, j in template.bonds:
            top.addBond(atoms[i], atoms[j])
        residues.append(atoms)
    for left, right in zip(residues, residues[1:]):
        c = left[[a.name for a in left].index("C")]
        n = right[[a.name for a in right].index("N")]
        top.addBond(c, n)
    return top, residues


def test_clean_system_reports_nothing(ff):
    top, _ = _peptide_topology(ff)
    system = ff.createSystem(top, constraints=None)
    report = audit_dropped_bonded_terms(system, top)
    assert report.ok
    assert report.checked_bonds == top.getNumBonds()
    assert report.checked_angles > 0
    assert "No dropped bonded terms" in report.describe(top)


def test_hbonds_constraints_are_not_false_positives(ff):
    """constraints=HBonds moves X-H bonds out of HarmonicBondForce into constraints.

    Counting only force entries would flag every hydrogen bond as dropped.
    """
    top, _ = _peptide_topology(ff)
    system = ff.createSystem(top, constraints=app.HBonds)
    harmonic = next(f for f in system.getForces()
                    if isinstance(f, openmm.HarmonicBondForce))
    # Precondition: the force really is missing those bonds.
    assert harmonic.getNumBonds() < top.getNumBonds()
    assert system.getNumConstraints() > 0

    report = audit_dropped_bonded_terms(system, top)
    assert report.ok, report.describe(top)


def test_hangles_constraints_are_not_false_positives(ff):
    """HAngles turns angles into 1-3 constraints between the outer atoms."""
    top, _ = _peptide_topology(ff)
    system = ff.createSystem(top, constraints=app.HAngles)
    report = audit_dropped_bonded_terms(system, top)
    assert report.ok, report.describe(top)


def test_detects_a_dropped_bond(ff):
    """Remove one bond term from the built System: the audit must find it."""
    top, _ = _peptide_topology(ff)
    system = ff.createSystem(top, constraints=None)
    harmonic = next(f for f in system.getForces()
                    if isinstance(f, openmm.HarmonicBondForce))

    # Neutralise the last bond by pointing it at a self-pair (OpenMM has no removeBond).
    last = harmonic.getNumBonds() - 1
    i, j, length, k = harmonic.getBondParameters(last)
    harmonic.setBondParameters(last, i, i, length, 0.0 * k.unit)

    report = audit_dropped_bonded_terms(system, top, warn=False)
    assert not report.ok
    assert (min(i, j), max(i, j)) in report.dropped_bonds
    described = report.describe(top)
    assert "bond(s) with no force term" in described
    assert "ALA" in described or "ACE" in described or "NME" in described


def test_detects_a_dropped_angle(ff):
    top, _ = _peptide_topology(ff)
    system = ff.createSystem(top, constraints=None)
    angles = next(f for f in system.getForces()
                  if isinstance(f, openmm.HarmonicAngleForce))
    last = angles.getNumAngles() - 1
    i, j, k, theta, kk = angles.getAngleParameters(last)
    angles.setAngleParameters(last, i, i, i, theta, 0.0 * kk.unit)

    report = audit_dropped_bonded_terms(system, top, warn=False)
    assert not report.ok
    assert (min(i, k), j, max(i, k)) in report.dropped_angles
    assert "angle(s) with no force term" in report.describe(top)


def test_warns_by_default(ff):
    top, _ = _peptide_topology(ff)
    system = ff.createSystem(top, constraints=None)
    harmonic = next(f for f in system.getForces()
                    if isinstance(f, openmm.HarmonicBondForce))
    i, j, length, k = harmonic.getBondParameters(0)
    harmonic.setBondParameters(0, i, i, length, 0.0 * k.unit)

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        audit_dropped_bonded_terms(system, top)
    assert any("silently dropped bonded terms" in str(w.message) for w in caught)


def test_raise_on_error(ff):
    top, _ = _peptide_topology(ff)
    system = ff.createSystem(top, constraints=None)
    harmonic = next(f for f in system.getForces()
                    if isinstance(f, openmm.HarmonicBondForce))
    i, j, length, k = harmonic.getBondParameters(0)
    harmonic.setBondParameters(0, i, i, length, 0.0 * k.unit)

    with pytest.raises(RuntimeError, match="silently dropped bonded terms"):
        audit_dropped_bonded_terms(system, top, raise_on_error=True)


def test_check_angles_can_be_disabled(ff):
    top, _ = _peptide_topology(ff)
    system = ff.createSystem(top, constraints=None)
    angles = next(f for f in system.getForces()
                  if isinstance(f, openmm.HarmonicAngleForce))
    i, j, k, theta, kk = angles.getAngleParameters(0)
    angles.setAngleParameters(0, i, i, i, theta, 0.0 * kk.unit)

    report = audit_dropped_bonded_terms(system, top, check_angles=False, warn=False)
    assert report.ok
    assert report.checked_angles == 0


def test_ignore_residue_names_skips_solvent(ff):
    """Terms wholly inside an ignored residue are not audited."""
    top, _ = _peptide_topology(ff)
    system = ff.createSystem(top, constraints=None)
    harmonic = next(f for f in system.getForces()
                    if isinstance(f, openmm.HarmonicBondForce))
    # Break a bond that lives entirely inside ALA.
    ala = [r for r in top.residues() if r.name == "ALA"][0]
    ala_indices = {a.index for a in ala.atoms()}
    target = None
    for b in range(harmonic.getNumBonds()):
        i, j, length, k = harmonic.getBondParameters(b)
        if i in ala_indices and j in ala_indices:
            harmonic.setBondParameters(b, i, i, length, 0.0 * k.unit)
            target = (min(i, j), max(i, j))
            break
    assert target is not None

    flagged = audit_dropped_bonded_terms(system, top, warn=False)
    assert target in flagged.dropped_bonds

    skipped = audit_dropped_bonded_terms(system, top, ignore_residue_names={"ALA"},
                                         warn=False)
    assert target not in skipped.dropped_bonds


def test_report_is_frozen_dataclass():
    report = DroppedTermReport(dropped_bonds=(), dropped_angles=(),
                              checked_bonds=0, checked_angles=0)
    assert report.ok
    with pytest.raises(Exception):
        report.checked_bonds = 5  # type: ignore[misc]


def test_custom_bond_force_does_not_pollute_connectivity(ff):
    """bond_graph_from_system must ignore CustomBondForce.

    A Q6 soft-pair is a two-body CustomBondForce acting on a reactive pair precisely in
    the state where that pair is NOT bonded. Counting it as connectivity would resurrect
    a broken bond and invent 1-3 neighbours from it.
    """
    from evbopenmm.forces import bond_graph_from_system

    top, _ = _peptide_topology(ff)
    system = ff.createSystem(top, constraints=None)
    before = bond_graph_from_system(system)

    atoms = list(top.atoms())
    far = (atoms[0].index, atoms[-1].index)  # not bonded
    soft_pair = openmm.CustomBondForce("0.0")
    soft_pair.addBond(far[0], far[1], [])
    system.addForce(soft_pair)

    after = bond_graph_from_system(system)
    assert after == before
    assert (min(*far), max(*far)) not in after


def test_check_bonds_false_avoids_a_tautological_count(ff):
    """A System-derived graph cannot fail a bond check, so do not imply one ran."""
    from evbopenmm.forces import bond_graph_from_system

    top, _ = _peptide_topology(ff)
    system = ff.createSystem(top, constraints=None)
    graph = bond_graph_from_system(system)

    tautological = audit_dropped_bonded_terms(system, top, bonds=graph, warn=False)
    assert tautological.dropped_bonds == ()
    assert tautological.checked_bonds > 0  # counted, but the check could not fail

    honest = audit_dropped_bonded_terms(system, top, bonds=graph, check_bonds=False,
                                        warn=False)
    assert honest.dropped_bonds == ()
    assert honest.checked_bonds == 0
    assert "0 bonds" in honest.describe(top)


def test_reports_label_residues_consistently(ff):
    """Both reports must name the same residue the same way."""
    from evbopenmm.forces import audit_missing_exclusions

    top, _ = _peptide_topology(ff)
    system = ff.createSystem(top, constraints=None)
    harmonic = next(f for f in system.getForces()
                    if isinstance(f, openmm.HarmonicBondForce))
    i, j, length, k = harmonic.getBondParameters(0)
    harmonic.setBondParameters(0, i, i, length, 0.0 * k.unit)
    atoms = list(top.atoms())
    top.addBond(atoms[0], atoms[-1])

    dropped = audit_dropped_bonded_terms(system, top, warn=False).describe(top)
    missing = audit_missing_exclusions(system, top, warn=False).describe(top)

    label = f"{atoms[0].residue.name}{atoms[0].residue.id}:{atoms[0].name}"
    assert label in dropped
    assert label in missing


def _fake_scaffold(ff, top):
    """A System carrying lambda_* globals, as an EVB scaffold does."""
    system = ff.createSystem(top, constraints=None)
    force = openmm.CustomBondForce("lambda_vb1*0.0")
    force.addGlobalParameter("lambda_vb1", 1.0)
    system.addForce(force)
    return system


def test_scaffold_misuse_is_flagged(ff):
    """Auditing an EVB scaffold returns a clean bill of health for the wrong object.

    On a scaffold the bonded terms are split between shared and per-state forces and
    exclusions are spread across several nonbonded forces, so the audit can come back
    ok=True while a diabat is broken. Warn rather than quietly reassure.
    """
    from evbopenmm.forces import audit_missing_exclusions, bond_graph_from_system

    top, _ = _peptide_topology(ff)
    scaffold = _fake_scaffold(ff, top)

    for call in (
        lambda: bond_graph_from_system(scaffold),
        lambda: audit_dropped_bonded_terms(scaffold, top),
        lambda: audit_missing_exclusions(scaffold, top),
    ):
        with pytest.warns(UserWarning, match="looks like an EVB scaffold"):
            call()


def test_per_state_system_is_not_flagged_as_a_scaffold(ff):
    """The guard must not fire on an ordinary per-state System."""
    from evbopenmm.forces import audit_missing_exclusions, bond_graph_from_system

    top, _ = _peptide_topology(ff)
    system = ff.createSystem(top, constraints=None)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        bond_graph_from_system(system)
        audit_dropped_bonded_terms(system, top)
        audit_missing_exclusions(system, top)
    assert not [w for w in caught if "EVB scaffold" in str(w.message)]
