"""read_pdb_state must preserve on-disk protonation-variant residue names against
OpenMM's normalization -- the per-state protonation IS the reactive change in
proton-transfer EVB (e.g. KSI: ASH<->ASP donor, HIE<->HIP acceptor)."""
from __future__ import annotations

from evbopenmm.input_reader.system_reader import read_pdb_state

# Minimal two-chain structure using alternate protonation names that OpenMM would
# otherwise normalize (ASH->ASP, HIE->HIS).
_PROTONATED_PDB = """\
ATOM      1  N   ASH A   1       0.000   0.000   0.000  1.00  0.00           N
ATOM      2  N   HIE B   1       3.000   0.000   0.000  1.00  0.00           N
TER
END
"""

# A standard residue name that should pass through unchanged.
_STANDARD_PDB = """\
ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N
TER
END
"""


def test_read_pdb_state_preserves_protonation_variants(tmp_path):
    p = tmp_path / "diabat.pdb"
    p.write_text(_PROTONATED_PDB, encoding="utf-8")
    state = read_pdb_state(str(p))
    names = [r.name for r in state.topology.residues()]
    assert names == ["ASH", "HIE"], f"protonation names not preserved: {names}"


def test_read_pdb_state_leaves_standard_names_unchanged(tmp_path):
    p = tmp_path / "std.pdb"
    p.write_text(_STANDARD_PDB, encoding="utf-8")
    state = read_pdb_state(str(p))
    assert [r.name for r in state.topology.residues()] == ["ALA"]


def test_two_diabats_can_differ_only_in_protonation(tmp_path):
    """The reactant (ASH/HIE) and product (ASP/HIP) diabats round-trip to their
    on-disk names, so the force field can assign distinct per-state templates."""
    react = tmp_path / "reactant.pdb"
    prod = tmp_path / "product.pdb"
    react.write_text(_PROTONATED_PDB, encoding="utf-8")
    prod.write_text(_PROTONATED_PDB.replace("ASH", "ASP").replace("HIE", "HIP"), encoding="utf-8")
    rnames = [r.name for r in read_pdb_state(str(react)).topology.residues()]
    pnames = [r.name for r in read_pdb_state(str(prod)).topology.residues()]
    assert rnames == ["ASH", "HIE"]
    assert pnames == ["ASP", "HIP"]


# A four-character residue name (e.g. the OPLS preset's own `GLUP`) does not fit the PDB resName
# field. Read back, it loses its last character AND all of its standard bonds -- a protonated
# glutamate silently becomes an ordinary GLU, colliding with every other glutamate in the chain.
_FOUR_CHAR_PDB = """\
ATOM      1  N   GLUPA 165       0.000   0.000   0.000  1.00  0.00           N
TER
END
"""


def test_four_character_residue_name_is_rejected(tmp_path):
    import pytest

    p = tmp_path / "fourchar.pdb"
    p.write_text(_FOUR_CHAR_PDB, encoding="utf-8")
    with pytest.raises(ValueError, match="four-character residue name"):
        read_pdb_state(str(p))


def test_three_character_protonated_glutamate_is_accepted(tmp_path):
    """`GLH` is the name to use instead: three characters, an OpenMM alternate of GLU (so the
    standard GLU bonds -- OE2-HE2 included -- are applied), and restored on disk afterwards."""
    p = tmp_path / "glh.pdb"
    p.write_text(
        "ATOM      1  OE2 GLH A 165       0.000   0.000   0.000  1.00  0.00           O\n"
        "ATOM      2  HE2 GLH A 165       0.000   0.000   0.990  1.00  0.00           H\n"
        "TER\nEND\n", encoding="utf-8")
    state = read_pdb_state(str(p))
    assert [r.name for r in state.topology.residues()] == ["GLH"]
    bonds = {tuple(sorted((b[0].name, b[1].name))) for b in state.topology.bonds()}
    assert ("HE2", "OE2") in bonds, "the acid O-H bond must come from the standard GLU bond set"
