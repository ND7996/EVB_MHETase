"""Regression guard for the shipped OPLS-AA/M force field (data/opls_aam/) + helpers.

Codifies the six silent converter bugs that were found and fixed while porting OPLS-AA/M into
OpenMM (see the EVBOpenMM OPLS support).  Every one passed ``createSystem`` yet was wrong; each
assertion below fails if the corresponding fix regresses:

  1. bonded terms present            (converter dropped BOND/ANGLE/DIHEDRAL sections)
  2. self LJ physical, not sigma=1   (Script left placeholder LJ)
  3. 1-4 LJ physical, not sigma=1    (1-4 exceptions built from placeholder LJ)
  4. impropers applied               (periodic impropers mis-written; matcher applies none)
  5. integer total charge            (per-type charges must sum to integer for a neutral peptide)
  6. periodic PME build succeeds     (CustomNonbondedForce can't take the PME method verbatim)
"""
import xml.etree.ElementTree as ET

import openmm
import openmm.unit as u
import pytest
from openmm.app import ForceField, Topology, element, NoCutoff, PME
from openmm.vec3 import Vec3

from evbopenmm import EVBSystem
from evbopenmm.forces import add_opls_impropers

FF_FILES = list(EVBSystem.resolve_force_field_files("opls-aam"))
_ELEM = {"C": element.carbon, "N": element.nitrogen, "O": element.oxygen,
         "S": element.sulfur, "H": element.hydrogen}


def _template(name):
    for xml_path in FF_FILES:
        for res in ET.parse(xml_path).getroot().iter("Residue"):
            if res.get("name") == name:
                atoms = [a.get("name") for a in res.findall("Atom")]
                bonds = []
                for b in res.findall("Bond"):
                    if b.get("from") is not None:
                        bonds.append((atoms[int(b.get("from"))], atoms[int(b.get("to"))]))
                    else:
                        bonds.append((b.get("atomName1"), b.get("atomName2")))
                return atoms, bonds
    raise KeyError(name)


def _build_peptide(sequence=("ACE", "PHE", "NME")):
    """ACE-PHE-NME: covers backbone amides/carbonyls + an aromatic ring (impropers)."""
    top = Topology()
    chain = top.addChain()
    prev = None
    for rn in sequence:
        atoms, bonds = _template(rn)
        res = top.addResidue(rn, chain)
        amap = {an: top.addAtom(an, _ELEM[an[0]], res) for an in atoms}
        for a, b in bonds:
            top.addBond(amap[a], amap[b])
        if prev is not None:
            top.addBond(prev["C"], amap["N"])
        prev = amap
    return top


@pytest.fixture(scope="module")
def opls_peptide():
    ff = ForceField(*FF_FILES)
    top = _build_peptide()
    sysm = ff.createSystem(top, nonbondedMethod=NoCutoff)
    return ff, top, sysm


def _force(sysm, cls):
    return next(f for f in sysm.getForces() if isinstance(f, cls))


def test_1_bonded_terms_present(opls_peptide):
    _, _, sysm = opls_peptide
    assert _force(sysm, openmm.HarmonicBondForce).getNumBonds() > 0
    assert _force(sysm, openmm.HarmonicAngleForce).getNumAngles() > 0
    assert _force(sysm, openmm.PeriodicTorsionForce).getNumTorsions() > 0


def test_2_self_lj_physical(opls_peptide):
    _, top, sysm = opls_peptide
    cnb = _force(sysm, openmm.CustomNonbondedForce)
    sig = [cnb.getParticleParameters(i)[0] for i in range(cnb.getNumParticles())]
    assert max(sig) < 0.5, "self sigma looks like the 1.0 nm placeholder"
    # ACE methyl carbon is C135 alkane -> sigma 0.35 nm, epsilon 0.2761 kJ/mol
    atoms = list(top.atoms())
    ch3 = next(i for i, a in enumerate(atoms) if a.residue.name == "ACE" and a.name == "CH3")
    s, e = cnb.getParticleParameters(ch3)
    assert s == pytest.approx(0.35, abs=1e-3) and e == pytest.approx(0.2761, abs=1e-3)


def test_3_one_four_lj_physical(opls_peptide):
    _, _, sysm = opls_peptide
    nb = _force(sysm, openmm.NonbondedForce)
    found_14 = False
    for i in range(nb.getNumExceptions()):
        _, _, q, sig, eps = nb.getExceptionParameters(i)
        if eps.value_in_unit(u.kilojoule_per_mole) > 1e-9:   # a 1-4 with LJ
            found_14 = True
            assert sig.value_in_unit(u.nanometer) < 0.5, "1-4 sigma is the 1.0 nm placeholder"
    assert found_14, "no 1-4 LJ exceptions at all"


def test_4_impropers_applied(opls_peptide):
    ff, top, sysm = opls_peptide
    before = _force(sysm, openmm.PeriodicTorsionForce).getNumTorsions()
    n = add_opls_impropers(sysm, top, ff, FF_FILES)
    assert n > 0, "no impropers enumerated (aromatic PHE ring must have them)"
    assert _force(sysm, openmm.PeriodicTorsionForce).getNumTorsions() == before + n


def test_5_integer_total_charge(opls_peptide):
    _, _, sysm = opls_peptide
    nb = _force(sysm, openmm.NonbondedForce)
    q = sum(nb.getParticleParameters(i)[0].value_in_unit(u.elementary_charge)
            for i in range(nb.getNumParticles()))
    assert q == pytest.approx(round(q), abs=1e-3), f"non-integer total charge {q}"


def test_5b_terminal_templates_integer_charge():
    """Every N-/C-terminal residue template must carry an integer net charge. The capped
    ACE-PHE-NME peptide in the other tests never exercises a free terminus, so this parses
    each terminal template directly. Guards the NTER-* fix: the imported OPLS-AA/M NTER patch
    had its N-terminal Calpha reassignment (C293, +0.250) commented out, leaving every N-terminus
    at +0.89 (a -0.11 deficit) -> non-integer protein charge for any protein with a free
    N-terminus (e.g. the BsCM trimer, 3 chains -> -0.33)."""
    charge = {}
    for xml_path in FF_FILES:
        nbf = ET.parse(xml_path).getroot().find("NonbondedForce")
        if nbf is not None:
            for a in nbf.findall("Atom"):
                if a.get("charge") is not None:
                    charge[a.get("type") or a.get("class")] = float(a.get("charge"))
    offenders = []
    for xml_path in FF_FILES:
        for res in ET.parse(xml_path).getroot().iter("Residue"):
            name = res.get("name")
            if not (name.startswith("NTER-") or name.startswith("CTER-")
                    or name in ("GLYP-GLY", "GLYC-GLY", "PROP-PRO", "PROC-PRO")):
                continue
            net = sum(charge.get(a.get("type"), 0.0) for a in res.findall("Atom"))
            if abs(net - round(net)) > 1e-4:
                offenders.append((name, round(net, 4)))
    assert not offenders, f"terminal templates with non-integer net charge: {offenders}"


def test_5c_free_n_terminus_builds_integer():
    """A peptide with a real charged N-terminus (NTER-ALA...NME) must createSystem and carry an
    integer total charge (+1). Exercises the C293 N-terminal Calpha end-to-end (bonded terms +
    charge), which the capped peptide can't."""
    ff = ForceField(*FF_FILES)
    top = _build_peptide(("NTER-ALA", "ALA", "NME"))
    sysm = ff.createSystem(top, nonbondedMethod=NoCutoff)
    nb = _force(sysm, openmm.NonbondedForce)
    q = sum(nb.getParticleParameters(i)[0].value_in_unit(u.elementary_charge)
            for i in range(nb.getNumParticles()))
    assert q == pytest.approx(1.0, abs=1e-3), f"free N-terminus total charge {q} != +1"


def test_6_periodic_pme_builds():
    ff = ForceField(*FF_FILES)
    top = _build_peptide()
    top.setPeriodicBoxVectors([[4, 0, 0], [0, 4, 0], [0, 0, 4]] * u.nanometer)
    sysm = ff.createSystem(top, nonbondedMethod=PME, nonbondedCutoff=1.0 * u.nanometer)
    cnb = _force(sysm, openmm.CustomNonbondedForce)
    # LJ CustomNonbondedForce must be CutoffPeriodic (not the raw PME enum)
    assert cnb.getNonbondedMethod() == openmm.CustomNonbondedForce.CutoffPeriodic
    pos = [Vec3(0.1 * i, 0, 0) for i in range(top.getNumAtoms())] * u.nanometer
    ctx = openmm.Context(sysm, openmm.VerletIntegrator(1 * u.femtosecond),
                         openmm.Platform.getPlatformByName("Reference"))
    ctx.setPositions(pos)
    e = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)
    assert e == e, "energy is NaN"   # finite


def test_geometric_combining_auto_selected():
    # the "opls-aam" preset must imply geometric LJ combining
    assert EVBSystem.spec_is_opls("opls-aam")
    from evbopenmm.forces import lj_sigma_combining_expr
    assert lj_sigma_combining_expr("geometric") == "sqrt(sigma1*sigma2)"


def test_spec_is_opls_detects_resolved_paths():
    # auto-geometric must survive a spec given as resolved file paths (explicit paths / a bundle
    # that stored the resolved files rather than the preset name), not only the preset name.
    paths = EVBSystem.resolve_force_field_files("opls-aam")
    assert EVBSystem.spec_is_opls(paths)                       # resolved paths
    assert EVBSystem.spec_is_opls(list(paths) + ["reactive.xml"])
    assert not EVBSystem.spec_is_opls(("amber14-all.xml", "amber14/tip3p.xml"))


def test_prebuilt_unflattened_opls_is_rejected(tmp_path):
    """An unflattened prebuilt OPLS system (LJ in the geometric CustomNonbondedForce, NB LJ zeroed)
    must be rejected with a clear error -- EVBSystem reads LJ from the NonbondedForce, so it would
    otherwise silently give zero van der Waals."""
    from openmm.app import PDBFile
    pdb = _write_opls_peptide_pdb(str(tmp_path / "pep.pdb"))
    loaded = PDBFile(pdb)
    ff = ForceField(*FF_FILES)
    sysm = ff.createSystem(loaded.topology, nonbondedMethod=NoCutoff)   # NOT flattened
    mapping = {("reactant", a.residue.chain.id, int(a.residue.id), a.name):
               ("product", a.residue.chain.id, int(a.residue.id), a.name)
               for a in loaded.topology.atoms()}
    with pytest.raises(ValueError, match="unflattened OPLS"):
        EVBSystem(reactant=pdb, product=pdb, force_field="opls-aam", atom_mapping=mapping,
                  auto_build_forces=False,
                  prebuilt_state_systems={"reactant": sysm, "product": sysm})


def _parse_par_bonds_angles():
    """Parse BOND/ANGLE tables directly from the CHARMM par file (independent of the XML)."""
    import os
    par = os.path.join(os.path.dirname(FF_FILES[0]), "regenerate", "par_opls_aam.inp")
    bond, angle, sec = {}, {}, None
    for ln in open(par):
        ln = ln.split("!")[0].strip()
        if not ln:
            continue
        if ln in ("BOND", "BONDS"):
            sec = "B"; continue
        if ln in ("ANGLE", "ANGLES"):
            sec = "A"; continue
        if ln in ("DIHEDRAL", "DIHEDRALS", "IMPROPER", "NONBONDED"):
            sec = None; continue
        f = ln.split()
        try:
            if sec == "B" and len(f) == 4:
                bond[frozenset((f[0], f[1]))] = (float(f[2]), float(f[3]))
            elif sec == "A" and len(f) >= 5:
                angle[(f[0], f[1], f[2])] = (float(f[3]), float(f[4]))
        except ValueError:
            pass
    return bond, angle


def test_opls_evb_scaffold_uses_geometric_and_preserves_impropers(tmp_path):
    """The deepest OPLS-EVB correctness check: after the full build, (a) the scaffold's vdW
    CustomNonbondedForce uses GEOMETRIC sigma combining (not the flattened state system's LB), and
    (b) the scaffold reproduces the state systems per-component (impropers preserved) -- so the
    actual reactive simulation is OPLS-correct."""
    from openmm.app import PDBFile
    pdb = _write_opls_peptide_pdb(str(tmp_path / "pep.pdb"), minimize_iters=80)  # non-minimum geom
    loaded = PDBFile(pdb)
    mapping = {("reactant", a.residue.chain.id, int(a.residue.id), a.name):
               ("product", a.residue.chain.id, int(a.residue.id), a.name)
               for a in loaded.topology.atoms()}
    evb = EVBSystem(reactant=pdb, product=pdb, force_field="opls-aam",
                    atom_mapping=mapping, auto_build_forces=False)
    evb.build_evb_system(initial_state="reactant")
    evb.add_vdw_forces()
    cnbs = [f for f in evb.evb_scaffold.getForces() if isinstance(f, openmm.CustomNonbondedForce)]
    exprs = [f.getEnergyFunction().replace(" ", "") for f in cnbs]
    assert any("sqrt(sigma1*sigma2)" in e for e in exprs), "scaffold vdW is not geometric"
    assert not any("0.5*(sigma1+sigma2)" in e for e in exprs), "scaffold vdW uses Lorentz-Berthelot"
    assert evb.check_forcefield_consistency(raise_on_mismatch=False, print_summary=False)["consistent"]


def test_bonded_energy_matches_par_file_independently(tmp_path):
    """Gold-standard energy gate: recompute the bond + angle energy directly from the CHARMM par
    file (k, r0/theta0 by atom class) and confirm it equals OpenMM's HarmonicBond/AngleForce energy.
    Independent of the XML conversion -> catches wrong parameters, the CHARMM 2x convention, unit
    conversions, atom-pair assignment and summation errors."""
    import math
    import numpy as np
    from openmm.app import Simulation
    from openmm import LangevinIntegrator, Platform
    bond, angle = _parse_par_bonds_angles()
    ff = ForceField(*FF_FILES)
    top = _build_peptide(("ACE", "ALA", "NME"))
    sysm = ff.createSystem(top, nonbondedMethod=NoCutoff)
    for f in sysm.getForces():
        if isinstance(f, openmm.HarmonicBondForce):
            f.setForceGroup(1)
        elif isinstance(f, openmm.HarmonicAngleForce):
            f.setForceGroup(2)
    n = top.getNumAtoms()
    k = math.ceil(n ** (1 / 3))
    pos = [Vec3(0.5 * (i % k), 0.5 * ((i // k) % k), 0.5 * (i // k // k)) for i in range(n)] * u.nanometer
    sim = Simulation(top, sysm, LangevinIntegrator(300 * u.kelvin, 1 / u.picosecond, 1 * u.femtosecond),
                     Platform.getPlatformByName("Reference"))
    sim.context.setPositions(pos)
    sim.minimizeEnergy(maxIterations=3000)
    X = np.array(sim.context.getState(getPositions=True).getPositions().value_in_unit(u.nanometer))
    from openmm.app import ForceField as _FF
    data = _FF._SystemData(top)
    ff._matchAllResiduesToTemplates(data, top, {}, False)
    t2c = {t.get("name"): t.get("class") for xf in FF_FILES
           for t in (ET.parse(xf).getroot().find("AtomTypes") or [])}
    atoms = list(top.atoms())
    cls = [t2c[data.atomType[a]] for a in atoms]
    hb = _force(sysm, openmm.HarmonicBondForce)
    eb = 0.0
    for i in range(hb.getNumBonds()):
        a, b, _, _ = hb.getBondParameters(i)
        kk, r0 = bond[frozenset((cls[a], cls[b]))]
        eb += 0.5 * (2 * kk * 418.4) * (float(np.linalg.norm(X[a] - X[b])) - r0 * 0.1) ** 2
    eb_omm = sim.context.getState(getEnergy=True, groups={1}).getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)
    ha = _force(sysm, openmm.HarmonicAngleForce)
    ea = 0.0
    for i in range(ha.getNumAngles()):
        a, b, c, _, _ = ha.getAngleParameters(i)
        kk, th0 = angle.get((cls[a], cls[b], cls[c])) or angle[(cls[c], cls[b], cls[a])]
        v1, v2 = X[a] - X[b], X[c] - X[b]
        ang = math.acos(max(-1, min(1, float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))))))
        ea += 0.5 * (2 * kk * 4.184) * (ang - math.radians(th0)) ** 2
    ea_omm = sim.context.getState(getEnergy=True, groups={2}).getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)
    assert eb == pytest.approx(eb_omm, abs=1e-3), f"bond energy: par {eb} vs OpenMM {eb_omm}"
    assert ea == pytest.approx(ea_omm, abs=1e-2), f"angle energy: par {ea} vs OpenMM {ea_omm}"


def _write_opls_peptide_pdb(path, minimize_iters=2000):
    """Build ACE-ALA-NME, minimize under OPLS to a valid geometry, write a PDB. Returns it.
    A small minimize_iters leaves a non-minimum geometry (nonzero bonded + torsion energy)."""
    import math
    from openmm.app import Simulation, PDBFile
    from openmm import LangevinIntegrator, Platform
    ff = ForceField(*FF_FILES)
    top = _build_peptide(("ACE", "ALA", "NME"))
    sysm = ff.createSystem(top, nonbondedMethod=NoCutoff)
    n = top.getNumAtoms()
    k = math.ceil(n ** (1 / 3))
    pos = [Vec3(0.5 * (i % k), 0.5 * ((i // k) % k), 0.5 * (i // k // k)) for i in range(n)] * u.nanometer
    sim = Simulation(top, sysm, LangevinIntegrator(300 * u.kelvin, 1 / u.picosecond, 1 * u.femtosecond),
                     Platform.getPlatformByName("Reference"))
    sim.context.setPositions(pos)
    sim.minimizeEnergy(maxIterations=minimize_iters)
    pos = sim.context.getState(getPositions=True).getPositions()
    with open(path, "w") as fh:
        PDBFile.writeFile(top, pos, fh, keepIds=True)
    return path


def test_opls_preset_is_first_class_through_evbsystem(tmp_path):
    """force_field='opls-aam' via EVBSystem (no prebuilt systems) must auto-apply impropers +
    flatten + geometric combining -- i.e. behave like 'amber14' with no manual OPLS steps."""
    from openmm.app import PDBFile
    pdb = _write_opls_peptide_pdb(str(tmp_path / "pep.pdb"))
    loaded = PDBFile(pdb)
    mapping = {("reactant", a.residue.chain.id, int(a.residue.id), a.name):
               ("product", a.residue.chain.id, int(a.residue.id), a.name)
               for a in loaded.topology.atoms()}
    evb = EVBSystem(reactant=pdb, product=pdb, force_field="opls-aam",
                    atom_mapping=mapping, auto_build_forces=False)
    assert evb._lj_combining == "geometric", "opls-aam must auto-select geometric combining"
    sysm = next(iter(evb.build_state_systems().values()))
    # impropers applied
    bset = {frozenset((b[0].index, b[1].index)) for b in loaded.topology.bonds()}
    ptf = _force(sysm, openmm.PeriodicTorsionForce)
    imp = sum(1 for i in range(ptf.getNumTorsions())
              for q in [list(ptf.getTorsionParameters(i)[:4])]
              if any(all(frozenset((c, o)) in bset for o in q if o != c)
                     and sum(1 for o in q if o != c) == 3 for c in q))
    assert imp > 0, "EVBSystem OPLS path did not apply impropers"
    # LJ flattened into the NonbondedForce; geometric CustomNonbondedForce removed
    nb = _force(sysm, openmm.NonbondedForce)
    epsmax = max(nb.getParticleParameters(i)[2].value_in_unit(u.kilojoule_per_mole)
                 for i in range(nb.getNumParticles()))
    assert epsmax > 0.1, "LJ not flattened into the NonbondedForce"
    assert not any(isinstance(f, openmm.CustomNonbondedForce)
                   and "sqrt(sigma1*sigma2)" in f.getEnergyFunction() for f in sysm.getForces())


# --- protonated glutamate under a PDB-round-trippable name -------------------------------------
# `GLUP` cannot survive a PDB round-trip: a four-character residue name has no entry in OpenMM's
# residues.xml (so the residue is read with NO bonds) and the library's on-disk name restore reads
# a three-character field, silently rewriting it to `GLU`. Proton-transfer EVB to a glutamate
# (TIM: Glu165 accepts the substrate C-H proton) therefore needs the template under `GLH`, the
# name OpenMM already knows as an alternate of GLU and the one protonation_variant_name() emits.

def test_glh_is_the_same_template_as_glup():
    assert _template("GLH") == _template("GLUP"), \
        "GLH must be the identical protonated-glutamate template, not a divergent copy"


def test_glh_peptide_builds_and_is_neutral():
    """ACE-GLH-NME must createSystem (the template matches) and be neutral: protonating the
    carboxylate is exactly what removes the -1."""
    ff = ForceField(*FF_FILES)
    top = _build_peptide(("ACE", "GLH", "NME"))
    sysm = ff.createSystem(top, nonbondedMethod=NoCutoff)
    nb = _force(sysm, openmm.NonbondedForce)
    charges = [nb.getParticleParameters(i)[0].value_in_unit(u.elementary_charge)
               for i in range(sysm.getNumParticles())]
    assert abs(sum(charges)) < 1e-6, f"ACE-GLH-NME is not neutral: {sum(charges):+.6f}"


def test_glh_side_chain_carries_the_protonated_acid_charges():
    """The GLH side chain must be the OPLS protonated-acid charge set. These values are also,
    atom for atom, the product-state (PS) glutamate charges of Oanca 2023 SI Table S2, which is
    why per-state EVB proton transfer to a glutamate needs no charge override at all."""
    ff = ForceField(*FF_FILES)
    top = _build_peptide(("ACE", "GLH", "NME"))
    sysm = ff.createSystem(top, nonbondedMethod=NoCutoff)
    nb = _force(sysm, openmm.NonbondedForce)
    by_name = {a.name: nb.getParticleParameters(a.index)[0].value_in_unit(u.elementary_charge)
               for a in top.atoms() if a.residue.name == "GLH"}
    expected = {"CG": -0.12, "HG1": 0.06, "HG2": 0.06,
                "CD": 0.52, "OE1": -0.44, "OE2": -0.53, "HE2": 0.45}
    for name, value in expected.items():
        assert abs(by_name[name] - value) < 1e-6, \
            f"GLH {name} = {by_name[name]:+.4f}, expected {value:+.4f}"
    assert abs(sum(expected.values())) < 1e-9, "protonated side chain must be neutral"
