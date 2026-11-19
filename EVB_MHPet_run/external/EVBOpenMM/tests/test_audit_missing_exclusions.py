"""Guard: audit_missing_exclusions finds 1-2 / 1-3 pairs left out of the exclusion list.

A correct force field excludes every 1-2 and 1-3 pair from nonbonded interactions. When
a diabatic state is assembled by editing a prmtop's bond list, the exclusion list is
easy to leave stale: the new bond exists, but the 1-3 neighbours it creates still
interact at full Coulomb. In a product diabat with large formal charges that is enough
to drive the reacting fragments apart -- while the energy gap, and so the free energy,
still looks finite.

1-4 pairs are *scaled*, not excluded, so they must not be flagged.
"""
import warnings

import openmm
import pytest
from openmm import app, unit

from evbopenmm.forces import MissingExclusionReport, audit_missing_exclusions


@pytest.fixture(scope="module")
def ff():
    return app.ForceField("amber14-all.xml")


def _peptide(ff, sequence=("ACE", "ALA", "NME")):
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
        top.addBond(left[[a.name for a in left].index("C")],
                    right[[a.name for a in right].index("N")])
    return top


def test_clean_system_has_no_missing_exclusions(ff):
    top = _peptide(ff)
    system = ff.createSystem(top, constraints=None)
    report = audit_missing_exclusions(system, top)
    assert report.ok, report.describe(top)
    assert report.checked_one_two == top.getNumBonds()
    assert report.checked_one_three > 0
    assert "No missing exclusions" in report.describe(top)


def test_scaled_one_four_is_not_flagged(ff):
    """1-4 pairs carry scaled (non-zero) exceptions; they are not exclusions and the
    audit must not demand that they be."""
    top = _peptide(ff)
    system = ff.createSystem(top, constraints=None)
    nb = next(f for f in system.getForces() if isinstance(f, openmm.NonbondedForce))
    scaled = 0
    for e in range(nb.getNumExceptions()):
        _i, _j, q, _sig, eps = nb.getExceptionParameters(e)
        if abs(q.value_in_unit(unit.elementary_charge ** 2)) > 1e-12 or \
           abs(eps.value_in_unit(unit.kilojoule_per_mole)) > 1e-12:
            scaled += 1
    assert scaled > 0, "expected some scaled 1-4 exceptions in a peptide"
    assert audit_missing_exclusions(system, top, warn=False).ok


def test_detects_a_stale_exclusion_list(ff):
    """Add a bond to the topology *after* the System was built, exactly as editing a
    prmtop bond list does. The new 1-2 pair and its 1-3 neighbours become unexcluded."""
    top = _peptide(ff)
    system = ff.createSystem(top, constraints=None)

    atoms = list(top.atoms())
    ace_c = next(a for a in atoms if a.residue.name == "ACE" and a.name == "C")
    nme_n = next(a for a in atoms if a.residue.name == "NME" and a.name == "N")
    top.addBond(ace_c, nme_n)  # a bond the System knows nothing about

    report = audit_missing_exclusions(system, top, warn=False)
    assert not report.ok
    pair = (min(ace_c.index, nme_n.index), max(ace_c.index, nme_n.index))
    assert pair in report.missing_one_two
    # and it creates new 1-3 neighbours that are likewise unexcluded
    assert report.missing_one_three

    described = report.describe(top)
    assert "1-2 pair(s) with no exclusion" in described
    assert "ACE" in described and "NME" in described


def test_warns_by_default(ff):
    top = _peptide(ff)
    system = ff.createSystem(top, constraints=None)
    atoms = list(top.atoms())
    top.addBond(atoms[0], atoms[-1])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        audit_missing_exclusions(system, top)
    assert any("exclusions are inconsistent" in str(w.message) for w in caught)


def test_raise_on_error(ff):
    top = _peptide(ff)
    system = ff.createSystem(top, constraints=None)
    atoms = list(top.atoms())
    top.addBond(atoms[0], atoms[-1])
    with pytest.raises(RuntimeError, match="exclusions are inconsistent"):
        audit_missing_exclusions(system, top, raise_on_error=True)


def test_ignore_residue_names(ff):
    """Pairs lying wholly inside an ignored residue are skipped.

    The added bond is CB-O, chosen so every 1-3 pair it creates also stays inside ALA
    (bonding ALA's backbone N would reach into the preceding residue, and those
    cross-residue pairs are correctly still reported).
    """
    top = _peptide(ff)
    system = ff.createSystem(top, constraints=None)
    ala = [r for r in top.residues() if r.name == "ALA"][0]
    by_name = {a.name: a for a in ala.atoms()}
    top.addBond(by_name["CB"], by_name["O"])

    assert not audit_missing_exclusions(system, top, warn=False).ok
    skipped = audit_missing_exclusions(system, top, ignore_residue_names={"ALA"},
                                       warn=False)
    assert skipped.ok, skipped.describe(top)


def test_report_is_frozen():
    report = MissingExclusionReport(missing_one_two=(), missing_one_three=(),
                                    checked_one_two=0, checked_one_three=0)
    assert report.ok
    with pytest.raises(Exception):
        report.checked_one_two = 3  # type: ignore[misc]


def test_system_bond_graph_is_authoritative_for_a_reactive_state(ff):
    """A Topology from a PDB carries standard template bonds, not a diabat's real ones.

    Regression for a wrong-by-construction audit: for a state that BREAKS a bond and
    FORMS another, auditing against the PDB topology flags the broken bond as a defect
    and cannot see the formed one at all -- exactly inverting the answer. The System's
    own bonded terms are the reference.
    """
    from evbopenmm.forces import bond_graph_from_system

    top = _peptide(ff)
    system = ff.createSystem(top, constraints=None)

    atoms = {(a.residue.name, a.name): a for a in top.atoms()}
    ca = atoms[("ALA", "CA")]
    o = atoms[("ALA", "O")]
    cb = atoms[("ALA", "CB")]

    # Emulate a diabat: break CA-CB in the System, and form CB-O there instead.
    harmonic = next(f for f in system.getForces()
                    if isinstance(f, openmm.HarmonicBondForce))
    for b in range(harmonic.getNumBonds()):
        i, j, length, k = harmonic.getBondParameters(b)
        if {i, j} == {ca.index, cb.index}:
            harmonic.setBondParameters(b, i, i, length, 0.0 * k.unit)  # broken
            break
    harmonic.addBond(cb.index, o.index, 0.14 * unit.nanometer,
                     100000.0 * unit.kilojoule_per_mole / unit.nanometer ** 2)

    state_bonds = bond_graph_from_system(system)
    assert (min(cb.index, o.index), max(cb.index, o.index)) in state_bonds
    assert (min(ca.index, cb.index), max(ca.index, cb.index)) not in state_bonds

    # Against the PDB topology the formed bond is invisible, so nothing is reported.
    blind = audit_missing_exclusions(system, top, warn=False)
    assert blind.ok

    # Against the System's own graph the formed bond's new 1-3 neighbours show up.
    seeing = audit_missing_exclusions(system, top, bonds=state_bonds, warn=False)
    assert not seeing.ok
    assert seeing.missing_one_three
