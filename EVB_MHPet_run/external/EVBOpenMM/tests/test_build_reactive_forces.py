"""Guard: build_reactive_forces runs the canonical EVB force-build order in one call.

The correct order is fixed and two of its steps sit outside auto_build_forces, so both
are easy to omit -- constraint promotion (step 0) and the state-dependent exclusion
patch (step 7). Omitting either is silent and expensive, so the sequence is worth having
as a single entry point.

These tests drive a bare instance with stubs: the ordering contract is what matters,
not the force maths, which each add_* method tests on its own.
"""
import pytest

from evbopenmm.system import EVBSystem


class _Recorder(EVBSystem):
    """Bare EVBSystem recording the order in which build steps fire."""

    def __init__(self, *, reactive=True, morse=None, softpair=None):
        self.calls: list[str] = []
        self._reactive = reactive
        self._constructor_reactive_morse_parameters = morse
        self._constructor_softpair_parameters = softpair
        self.seen_morse = None
        self.seen_softpair = None
        self.seen_vdw_kwargs = None

    def get_forming_breaking_bond_pairs(self):
        return {("a", "b"): object()} if self._reactive else {}

    def add_vdw_forces(self, **kwargs):
        self.seen_vdw_kwargs = kwargs
        self.calls.append("vdw")

    def add_bond_forces(self):
        self.calls.append("bond")

    def add_angle_forces(self):
        self.calls.append("angle")

    def add_torsion_forces(self):
        self.calls.append("torsion")

    def replace_reactive_bonds_with_morse(self, morse):
        self.seen_morse = morse
        self.calls.append("morse")

    def add_reactive_softpair_vdw_forces(self, *, soft_pair_parameters_by_atom_type=None):
        self.seen_softpair = soft_pair_parameters_by_atom_type
        self.calls.append("softpair")

    def add_state_dependent_onethree_exclusion_patches(self):
        self.calls.append("exclusions")


CANONICAL = ["vdw", "bond", "angle", "torsion", "morse", "softpair", "exclusions"]


def test_canonical_order():
    evb = _Recorder(morse=object())
    evb.build_reactive_forces()
    assert evb.calls == CANONICAL


def test_exclusion_patch_is_last():
    """It must run after the nonbonded and bonded stacks exist."""
    evb = _Recorder(morse=object())
    evb.build_reactive_forces()
    assert evb.calls[-1] == "exclusions"
    assert evb.calls.index("exclusions") > evb.calls.index("vdw")


def test_reactive_steps_skipped_without_reactive_pairs():
    evb = _Recorder(reactive=False)
    evb.build_reactive_forces()
    assert evb.calls == ["vdw", "bond", "angle", "torsion", "exclusions"]


def test_missing_morse_raises_when_reactive():
    evb = _Recorder(reactive=True, morse=None)
    with pytest.raises(ValueError, match="no Morse parameters"):
        evb.build_reactive_forces()


def test_constructor_defaults_are_used():
    morse, softpair = object(), {"C": (91.0, 2.5)}
    evb = _Recorder(morse=morse, softpair=softpair)
    evb.build_reactive_forces()
    assert evb.seen_morse is morse
    assert evb.seen_softpair is softpair


def test_explicit_arguments_override_constructor_defaults():
    ctor_morse, call_morse = object(), object()
    evb = _Recorder(morse=ctor_morse, softpair={"C": (91.0, 2.5)})
    evb.build_reactive_forces(reactive_morse_parameters=call_morse,
                              soft_pair_parameters_by_atom_type={"O": (85.0, 2.5)})
    assert evb.seen_morse is call_morse
    assert evb.seen_softpair == {"O": (85.0, 2.5)}


def test_exclusion_patch_can_be_disabled():
    evb = _Recorder(morse=object())
    evb.build_reactive_forces(state_dependent_exclusion_patches=False)
    assert "exclusions" not in evb.calls


def test_vdw_kwargs_are_forwarded():
    evb = _Recorder(morse=object())
    evb.build_reactive_forces(mm_cutoff_distance=2.0, qm_cutoff_distance=3.0)
    assert evb.seen_vdw_kwargs == {"mm_cutoff_distance": 2.0, "qm_cutoff_distance": 3.0}
