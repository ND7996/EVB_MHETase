"""The reactive-atom cutoff must default to Q's 'no truncation' and refuse to truncate silently.

Measured 2026-08-13: E(vb2) - E(vb1) swings 50-100 kcal/mol, NON-monotonically, with the reactive-core
cutoff, because the diabats differ precisely in the core charges so the truncation does not cancel in
the gap. A reference run with a cutoff larger than its droplet and an enzyme run with one smaller than
its own droplet are not comparable, and alpha silently absorbs the difference -- which is exactly what
happened across this project's enzyme-vs-reference comparisons.
"""
from __future__ import annotations

import inspect

import pytest

from evbopenmm import EVBSystem


def test_reactive_cutoff_defaults_to_q_no_truncation():
    """Q's 'qatom' cutoff default is 99 A; ours must match so reactive atoms never truncate."""
    sig = inspect.signature(EVBSystem.add_vdw_forces)
    assert sig.parameters["qm_cutoff_distance"].default == 9.9, (
        "the reactive-atom cutoff must default to 9.9 nm (Q's 99 A no-cutoff-on-reacting-fragments)"
    )


def test_guard_raises_when_the_reactive_cutoff_truncates_the_system():
    """A cutoff smaller than the system's extent from the reactive region must fail loudly."""
    import numpy as np
    from openmm import unit

    evb = EVBSystem.__new__(EVBSystem)          # guard is pure geometry; no build needed
    evb._boundary_mode = "sphere"
    # two atoms 3.5 nm apart; atom 0 is reactive
    evb._evb_initial_positions = np.array([[0.0, 0.0, 0.0], [3.5, 0.0, 0.0]]) * unit.nanometer
    with pytest.raises(ValueError, match="truncates interactions involving the reactive atoms"):
        evb._assert_qm_cutoff_covers_system(1.0, [0])


def test_guard_passes_when_the_cutoff_covers_the_system():
    import numpy as np
    from openmm import unit

    evb = EVBSystem.__new__(EVBSystem)
    evb._boundary_mode = "sphere"
    evb._evb_initial_positions = np.array([[0.0, 0.0, 0.0], [3.5, 0.0, 0.0]]) * unit.nanometer
    evb._assert_qm_cutoff_covers_system(9.9, [0])      # must not raise


def test_guard_is_skipped_without_reactive_atoms():
    """A non-reactive (plain MM) build has no gap to corrupt, so the guard must not fire."""
    import numpy as np
    from openmm import unit

    evb = EVBSystem.__new__(EVBSystem)
    evb._boundary_mode = "sphere"
    evb._evb_initial_positions = np.array([[0.0, 0.0, 0.0], [3.5, 0.0, 0.0]]) * unit.nanometer
    evb._assert_qm_cutoff_covers_system(1.0, [])       # must not raise


def test_guard_is_skipped_under_periodic_boundaries():
    import numpy as np
    from openmm import unit

    evb = EVBSystem.__new__(EVBSystem)
    evb._boundary_mode = "periodic"
    evb._evb_initial_positions = np.array([[0.0, 0.0, 0.0], [3.5, 0.0, 0.0]]) * unit.nanometer
    evb._assert_qm_cutoff_covers_system(1.0, [0])      # PME handles long range; must not raise
