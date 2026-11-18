"""Guard: force_field accepts extra XML files, not just the 'amber14' preset.

A reactive state whose topology no standard residue template covers -- a covalent
adduct, a forming bond between two residues -- needs custom templates. Before this,
force_field was a str hard-wired to one preset, so the only route was subclassing
EVBSystem to override the private _load_force_field. Layering an XML on the preset is
the supported way now.
"""
import textwrap

import pytest
from openmm import app

from evbopenmm import EVBSystem


AMBER14 = ("amber14-all.xml", "amber14/tip3p.xml")


def test_preset_expands_to_the_amber14_files():
    assert EVBSystem.resolve_force_field_files("amber14") == AMBER14


def test_preset_is_case_insensitive():
    assert EVBSystem.resolve_force_field_files("AMBER14") == AMBER14


def test_single_file_passes_through():
    assert EVBSystem.resolve_force_field_files("custom.xml") == ("custom.xml",)


def test_sequence_layers_extra_files_after_the_preset():
    """Order matters: OpenMM lets later files override earlier ones."""
    assert EVBSystem.resolve_force_field_files(("amber14", "custom.xml")) == \
        AMBER14 + ("custom.xml",)


def test_pathlib_entries_are_accepted():
    from pathlib import Path
    assert EVBSystem.resolve_force_field_files([Path("a.xml")]) == ("a.xml",)


def test_empty_spec_is_rejected():
    obj = EVBSystem.__new__(EVBSystem)
    with pytest.raises(ValueError, match="No force-field files"):
        obj._load_force_field(())


def test_unloadable_spec_reports_the_files():
    obj = EVBSystem.__new__(EVBSystem)
    with pytest.raises(ValueError, match="Could not load force field"):
        obj._load_force_field("definitely-not-a-force-field.xml")


def test_built_force_field_instance_is_rejected():
    """A shared app.ForceField cannot satisfy the library's invariants.

    Each state gets a freshly-loaded ForceField, so a shared instance would leak one
    state's template generators into the others; and it cannot be serialized into a
    prepared bundle, which stores the spec as JSON.
    """
    obj = EVBSystem.__new__(EVBSystem)
    ff = app.ForceField(*AMBER14)
    with pytest.raises(TypeError, match="not a built app.ForceField"):
        obj._load_force_field(ff)


def test_spec_stays_json_serializable():
    """force_field_name is written into the prepared bundle, so every accepted spec
    must survive json.dumps."""
    import json
    for spec in ("amber14", "custom.xml", ("amber14", "custom.xml")):
        resolved = EVBSystem.resolve_force_field_files(spec)
        json.dumps({"name": list(resolved)})


def test_custom_residue_template_is_actually_usable(tmp_path):
    """End to end: an extra XML defining a new residue template is loaded and matched.

    The template is a lone monatomic 'ion' so the test needs no bonded parameters.
    """
    xml = tmp_path / "extra.xml"
    xml.write_text(textwrap.dedent("""\
        <ForceField>
         <AtomTypes>
          <Type name="test-XX" class="XX" element="Na" mass="22.98977"/>
         </AtomTypes>
         <Residues>
          <Residue name="XXI">
           <Atom name="XX" type="test-XX" charge="0.0"/>
          </Residue>
         </Residues>
         <NonbondedForce coulomb14scale="0.8333333333333334" lj14scale="0.5">
          <Atom type="test-XX" charge="0.0" sigma="0.3" epsilon="0.1"/>
         </NonbondedForce>
        </ForceField>
        """))

    obj = EVBSystem.__new__(EVBSystem)
    ff = obj._load_force_field(("amber14", str(xml)))

    # both the preset and the custom template are present
    assert "ALA" in ff._templates
    assert "XXI" in ff._templates

    top = app.Topology()
    chain = top.addChain("A")
    residue = top.addResidue("XXI", chain)
    top.addAtom("XX", app.element.sodium, residue)
    # A lone sodium also matches amber14's NA ion template, so name the template
    # explicitly -- the same disambiguation a custom reactive-state template needs.
    system = ff.createSystem(top, residueTemplates={residue: "XXI"})
    assert system.getNumParticles() == 1
