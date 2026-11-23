"""Composition regression tests for OPLS-AA/M + a novel (SMIRNOFF-templated) ligand.

Guards the four fixes that let ``force_field="opls-aam"`` build a system containing a ligand
that has no OPLS XML template (e.g. a reactive substrate):

  1. parameterizer.openff reconciles the SMIRNOFF ligand's 1-4 Coulomb scale to the OPLS host
     (0.5), so OpenMM stops rejecting the two NonbondedForce tags at createSystem.
  2. forces.opls.add_opls_impropers ignores impropers on non-OPLS (ligand) centres, so the
     SMIRNOFF ligand's own impropers (an sp2 centre) don't trip the double-count guard.
  3. EVBSystem applies ``ligand_ffld_files`` after createSystem, overwriting the ligand's
     LJ + bonded with OPLS-AA/M (charges untouched -- an orthogonal axis).
  4. A SMIRNOFF ligand under OPLS *without* an ffld is rejected (it would be a silent FF mix),
     and an ffld whose atom count/order disagrees with the topology is caught.

The ligand is formaldehyde (H2C=O): its sp2 carbon carries an improper, so fix (2) is exercised.
"""
import textwrap

import pytest

from evbopenmm.parameterizer.opls import ligand_start_from_topology


def _openff_available() -> bool:
    try:
        import openff.toolkit  # noqa: F401
        import openmmforcefields  # noqa: F401
        import rdkit  # noqa: F401
    except ImportError:
        return False
    return True


pytestmark = pytest.mark.skipif(
    not _openff_available(),
    reason="openff-toolkit / rdkit / openmmforcefields not installed",
)

# Synthetic all-atom OPLS ffld for formaldehyde, atom order matching RDKit AddHs("C=O")
# (C, O, H, H). DISTINCTIVE LJ so OPLS is unmistakable vs SMIRNOFF: C 3.9/0.09, O 3.1/0.20,
# H 2.6/0.02 (none equal the SMIRNOFF values). Includes the sp2-carbon improper.
_FORMALDEHYDE_FFLD = textwrap.dedent("""\
    FFLD_VERSION 4.1.0
    ================================================================================
      ATOMTYPES and PARAMETERS for molecule:
    formaldehyde
    ================================================================================

     Total charge of the system = 0.0000

    OPLSAA FORCE FIELD TYPE ASSIGNED
    -------------------------------------------------------------------------------
     atom   type  vdw  symbol    charge   sigma    epsilon  quality   comment
    -------------------------------------------------------------------------------
     C1       800  C    C        0.4500   3.9000   0.0900 high   carbonyl C
     O1       801  O    O       -0.4500   3.1000   0.2000 high   carbonyl O
     H1       802  HC   HC       0.0000   2.6000   0.0200 high   aldehyde H
     H2       802  HC   HC       0.0000   2.6000   0.0200 high   aldehyde H

     Stretch            k            r0    quality  bt  comment
     C1      O1      570.00000    1.22900   high   0 => 0   C-O
     C1      H1      340.00000    1.09000   high   0 => 0   C-HC
     C1      H2      340.00000    1.09000   high   0 => 0   C-HC

     Bending                      k       theta0   quality  at  comment
     O1      C1      H1       35.00000  120.00000   high   0   O-C-HC
     O1      C1      H2       35.00000  120.00000   high   0   O-C-HC
     H1      C1      H2       35.00000  120.00000   high   0   HC-C-HC

     improper Torsion                     V2  quality tt comment
     O1      H1      C1      H2        10.500   high 0  sp2 C improper
    """)

C_SIGMA_NM, C_EPS_KJ = 0.39, 0.09 * 4.184
O_SIGMA_NM = 0.31
H_SIGMA_NM = 0.26


def _write_inputs(tmp_path, ffld_text=_FORMALDEHYDE_FFLD):
    """Write a formaldehyde SDF + a single-residue (LIG) PDB in a shared atom order."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles("C=O"))
    AllChem.EmbedMolecule(mol, randomSeed=1)
    for atom, name in zip(mol.GetAtoms(), ["C1", "O1", "H1", "H2"]):
        mi = Chem.AtomPDBResidueInfo()
        mi.SetName(f"{name:<4}")
        mi.SetResidueName("LIG")
        mi.SetResidueNumber(1)
        mi.SetChainId("A")
        mi.SetIsHeteroAtom(True)
        atom.SetMonomerInfo(mi)
    sdf = tmp_path / "lig.sdf"
    with Chem.SDWriter(str(sdf)) as w:
        w.write(mol)
    pdb = tmp_path / "lig.pdb"
    Chem.MolToPDBFile(mol, str(pdb))
    ffld = tmp_path / "lig_ffld.txt"
    ffld.write_text(ffld_text)
    return str(pdb), str(sdf), str(ffld)


def _build(tmp_path, with_ffld=True, ffld_text=_FORMALDEHYDE_FFLD):
    from openmm.app import PDBFile

    from evbopenmm import EVBSystem

    pdb, sdf, ffld = _write_inputs(tmp_path, ffld_text)
    loaded = PDBFile(pdb)
    mapping = {("reactant", a.residue.chain.id, int(a.residue.id), a.name):
               ("product", a.residue.chain.id, int(a.residue.id), a.name)
               for a in loaded.topology.atoms()}
    kwargs = dict(
        reactant=pdb, product=pdb, force_field="opls-aam", atom_mapping=mapping,
        ligand_charges={"LIG": 0.0},
        ligand_sdf_files={"LIG": {"reactant": sdf, "product": sdf}},
        auto_build_forces=False,
    )
    if with_ffld:
        kwargs["ligand_ffld_files"] = {"LIG": ffld}
    evb = EVBSystem(**kwargs)
    return evb, evb.build_state_systems()


def _ligand_lj(evb, system, state):
    import openmm
    from openmm import unit

    top = evb._modellers[state].topology
    start = ligand_start_from_topology(top, "LIG")
    nb = next(f for f in system.getForces() if isinstance(f, openmm.NonbondedForce))
    return [tuple(v.value_in_unit(u) for v, u in
                  zip(nb.getParticleParameters(i)[1:], (unit.nanometer, unit.kilojoule_per_mole)))
            for i in range(start, start + 4)]


def test_opls_build_with_ligand_ffld_yields_opls_ligand(tmp_path):
    """opls-aam + ligand_ffld_files builds (1-4 merge + sp2-improper guard OK) and the ligand LJ
    is OPLS in BOTH states (fixes 1, 2, 3)."""
    evb, systems = _build(tmp_path, with_ffld=True)
    assert set(systems) == {"reactant", "product"}
    for state in ("reactant", "product"):
        (c_s, c_e), (o_s, _), (h1_s, _), (h2_s, _) = _ligand_lj(evb, systems[state], state)
        assert c_s == pytest.approx(C_SIGMA_NM, abs=1e-3), f"{state} carbon sigma not OPLS"
        assert c_e == pytest.approx(C_EPS_KJ, abs=1e-2), f"{state} carbon eps not OPLS"
        assert o_s == pytest.approx(O_SIGMA_NM, abs=1e-3), f"{state} oxygen sigma not OPLS"
        assert h1_s == pytest.approx(H_SIGMA_NM, abs=1e-3)
        assert h2_s == pytest.approx(H_SIGMA_NM, abs=1e-3)


def test_opls_recognizes_charmm_histidine(tmp_path):
    """opls-aam templates histidine under the CHARMM/OPLS names HSD/HSE/HSP, but OpenMM
    presents every protonation variant in a loaded topology as "HIS". The missing-residue
    detector must recognize "HIS" as force-field-parameterized (not a custom OpenFF ligand
    needing an ffld) whenever the CHARMM histidine family is present -- otherwise every
    protein histidine trips the ffld-required guard under force_field='opls-aam'."""
    evb, _ = _build(tmp_path, with_ffld=True)
    assert {"HSD", "HSE", "HSP"} & set(evb._force_field_residue_names), \
        "opls-aam should carry CHARMM histidine templates"
    assert "HIS" in evb._normalized_force_field_residues, \
        "a topology residue named HIS must be recognized when HSD/HSE/HSP are present"


def test_opls_recognizes_plain_ion_names(tmp_path):
    """OpenMM's addSolvent names neutralizing counterions by the plain/Amber convention
    (NA, CL); opls-aam templates them as SOD/CLA. The missing-residue detector must recognize
    the plain names when the ion templates are present, or every counterion added during
    periodic/droplet solvation trips the ffld-required guard under force_field='opls-aam'.
    createSystem still graph-matches the single ion atom to SOD/CLA."""
    evb, _ = _build(tmp_path, with_ffld=True)
    assert {"SOD", "CLA"} & set(evb._force_field_residue_names), "opls-aam should carry SOD/CLA"
    assert {"NA", "CL"} <= evb._normalized_force_field_residues, \
        "plain ion names NA/CL must be recognized when SOD/CLA are present"


def test_opls_ligand_without_ffld_raises(tmp_path):
    """A SMIRNOFF-templated ligand under opls-aam WITHOUT an ffld is a silent force-field mix
    and must be rejected (fix 4)."""
    with pytest.raises(ValueError, match="needs an OPLS ffld|silent FF mix"):
        _build(tmp_path, with_ffld=False)


def test_ffld_atom_count_mismatch_raises(tmp_path):
    """A ffld whose atom count differs from the residue is rejected before mis-mapping."""
    truncated = _FORMALDEHYDE_FFLD.replace(
        " H2       802  HC   HC       0.0000   2.6000   0.0200 high   aldehyde H\n", "")
    with pytest.raises(ValueError, match="atom counts must match|has .* atoms"):
        _build(tmp_path, ffld_text=truncated)


def test_ffld_wrong_atom_order_raises(tmp_path):
    """A ffld whose atom order does not match the topology is caught by the bond-connectivity
    guard (swapping C and O makes the C-H bonds land on the degree-1 O)."""
    lines = _FORMALDEHYDE_FFLD.splitlines(keepends=True)
    ci = next(i for i, ln in enumerate(lines) if ln.strip().startswith("C1"))
    oi = next(i for i, ln in enumerate(lines) if ln.strip().startswith("O1"))
    lines[ci], lines[oi] = lines[oi], lines[ci]  # swap C1 and O1 atom rows
    with pytest.raises(ValueError, match="atom order does not match"):
        _build(tmp_path, ffld_text="".join(lines))


# --- per-state ligand species (cross-residue proton transfer) -----------------------------------
# When the proton moves between residues, the substrate is a DIFFERENT molecule in each diabat
# (TIM: keto `13P` in the reactant, enediolate `13E` in the product), so each ffld applies to the
# one state that contains its species. A state omitted from the per-state mapping means "absent
# here" -- but only if it really is absent, or the residue would keep SMIRNOFF parameters while
# everything around it is OPLS.

def _topology_with(residue_names):
    from openmm.app import Topology, element

    top = Topology()
    chain = top.addChain("A")
    for i, name in enumerate(residue_names, start=1):
        res = top.addResidue(name, chain, str(i))
        top.addAtom("C1", element.carbon, res)
    return top


def _bare_system_with_ffld(spec):
    from evbopenmm import EVBSystem

    obj = EVBSystem.__new__(EVBSystem)
    obj._ligand_ffld_files = dict(spec)
    return obj


def test_state_scoped_ffld_skips_states_without_that_species(tmp_path):
    """A state not listed in the per-state mapping is skipped when its topology really lacks the
    residue -- the cross-residue proton-transfer case."""
    evb = _bare_system_with_ffld({"13P": {"reactant": str(tmp_path / "never_read.ffld")}})
    evb._apply_opls_ligand_overrides(None, _topology_with(["13E", "GLH"]), "product")


def test_state_scoped_ffld_raises_when_the_species_is_actually_present(tmp_path):
    """The skip must not become a silent 'ligand left on SMIRNOFF' hole: if the omitted state DOES
    contain the residue, that is a missing ffld and must fail loudly."""
    evb = _bare_system_with_ffld({"13P": {"reactant": str(tmp_path / "never_read.ffld")}})
    with pytest.raises(ValueError, match="DOES contain"):
        evb._apply_opls_ligand_overrides(None, _topology_with(["13P", "GLH"]), "product")
