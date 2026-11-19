"""Unit tests for evbopenmm.analysis.vmd.write_vmd_session (pure string generation)."""
import pytest

from evbopenmm.analysis import write_vmd_session


def _write(tmp_path, **kw):
    out = tmp_path / "session.tcl"
    text = write_vmd_session(
        out,
        tmp_path / "run_top.pdb",
        tmp_path / "run.dcd",
        reactive_atom_indices={"OG": 10, "HG": 11, "NE2": 42, "C": 77},
        forming_breaking_pairs=[(10, 77), (10, 11), (11, 42)],
        **kw,
    )
    assert out.read_text() == text
    return text


def test_basic_load_and_relative_paths(tmp_path):
    t = _write(tmp_path)
    # loads topology + dcd by basename (portable session)
    assert "mol new run_top.pdb type pdb waitfor all" in t
    assert "mol addfile run.dcd type dcd waitfor all" in t
    assert "mol delrep 0 top" in t
    # reactive atoms selected by index (numbering-proof), union of highlight + pairs
    assert "index 10 11 42 77" in t


def test_absolute_paths(tmp_path):
    t = _write(tmp_path, relative_paths=False)
    assert str(tmp_path / "run_top.pdb") in t
    assert str(tmp_path / "run.dcd") in t


def test_dynamic_bonds_toggle(tmp_path):
    on = _write(tmp_path, dynamic_bonds=True, dynamic_bond_cutoff_a=2.4)
    assert "DynamicBonds 2.40" in on
    off = _write(tmp_path, dynamic_bonds=False)
    assert "DynamicBonds" not in off


def test_color_by_reaction_toggle(tmp_path):
    on = _write(tmp_path, color_by_reaction=True, reaction_pair=(10, 77))
    assert "measure bond [list $_rp_i $_rp_j] frame $f" in on
    assert "set _rp_i 10" in on and "set _rp_j 77" in on
    assert "mol modcolor" in on and "top User" in on
    off = _write(tmp_path, color_by_reaction=False)
    assert "measure bond" not in off


def test_color_defaults_to_first_pair(tmp_path):
    t = _write(tmp_path)  # reaction_pair not given -> first forming/breaking pair (10, 77)
    assert "set _rp_i 10" in t and "set _rp_j 77" in t


def test_water_shell_toggle_and_selupdate(tmp_path):
    on = _write(tmp_path, water_shell=True, water_within_a=5.0)
    assert "within 5.0 of index" in on
    assert "mol selupdate" in on  # shell follows the reactive core across frames
    off = _write(tmp_path, water_shell=False)
    assert "within" not in off


def test_ions_and_protein_toggles(tmp_path):
    t = _write(tmp_path, show_ions=True, protein_cartoon=True)
    assert "resname CA" in t and "NewCartoon" in t
    t2 = _write(tmp_path, show_ions=False, protein_cartoon=False)
    assert "NewCartoon" not in t2


def test_sphere_requires_center_and_radius(tmp_path):
    with pytest.raises(ValueError):
        _write(tmp_path, show_sphere=True)  # missing center/radius
    t = _write(tmp_path, show_sphere=True, sphere_center_nm=(1.0, 2.0, 3.0), sphere_radius_a=18.0)
    # nm -> A conversion on the centre, radius passed through
    assert "draw sphere {10.000 20.000 30.000} radius 18.00" in t


def test_negative_index_rejected(tmp_path):
    out = tmp_path / "s.tcl"
    with pytest.raises(ValueError):
        write_vmd_session(out, "t.pdb", "t.dcd", reactive_atom_indices=[-1, 2])


def test_bad_cutoff_rejected(tmp_path):
    out = tmp_path / "s.tcl"
    with pytest.raises(ValueError):
        write_vmd_session(out, "t.pdb", "t.dcd", reactive_atom_indices=[1, 2],
                          dynamic_bond_cutoff_a=0.0)


def test_no_reactive_atoms_still_valid(tmp_path):
    # a bare trajectory with no reactive info: no core reps, but a loadable session
    out = tmp_path / "s.tcl"
    t = write_vmd_session(out, "t.pdb", "t.dcd")
    assert "mol new" in t and "mol addfile" in t
    assert "DynamicBonds" not in t and "measure bond" not in t


def test_all_waters_rep_on_by_default(tmp_path):
    """A SCAAS droplet session must show the WHOLE droplet by default -- that is what reveals the
    sphere holding together (or evaporating) and whether the radius covers the reacting complex."""
    tcl = write_vmd_session(tmp_path / "s.tcl", "t.pdb", "t.dcd",
                            reactive_atom_indices=[1, 2], forming_breaking_pairs=[(1, 2)])
    assert "mol selection {water}" in tcl, "the all-waters rep must be present by default"


def test_all_waters_and_shell_are_independent_reps(tmp_path):
    """Both water views coexist so either can be toggled off; the session prints both rep ids."""
    tcl = write_vmd_session(tmp_path / "s.tcl", "t.pdb", "t.dcd",
                            reactive_atom_indices=[1, 2], forming_breaking_pairs=[(1, 2)],
                            all_waters=True, water_shell=True)
    assert "mol selection {water}" in tcl
    assert "within 6.0 of index" in tcl
    assert "whole droplet" in tcl and "core hydration" in tcl


def test_all_waters_can_be_switched_off(tmp_path):
    tcl = write_vmd_session(tmp_path / "s.tcl", "t.pdb", "t.dcd",
                            reactive_atom_indices=[1, 2], forming_breaking_pairs=[(1, 2)],
                            all_waters=False, water_shell=True)
    assert "mol selection {water}\n" not in tcl
    assert "within 6.0 of index" in tcl
    assert "whole droplet" not in tcl and "core hydration" in tcl


def test_both_water_reps_off(tmp_path):
    tcl = write_vmd_session(tmp_path / "s.tcl", "t.pdb", "t.dcd",
                            reactive_atom_indices=[1, 2], forming_breaking_pairs=[(1, 2)],
                            all_waters=False, water_shell=False)
    assert "mol selection {water}" not in tcl
    assert "within 6.0 of index" not in tcl
    assert "whole droplet" not in tcl and "core hydration" not in tcl
