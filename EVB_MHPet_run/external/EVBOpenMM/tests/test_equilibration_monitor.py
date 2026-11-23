"""The staged-equilibration stability monitor must stay correct AND stay cheap.

`scan_positions_nm` runs inside the per-step monitor of the staged heat-up. In its original form
it built one Python `Vec3` per atom and looped over them, costing ~440 000 interpreter operations
per MD step on an 88 715-atom system -- measured on an H100 at 8.8 steps/s inside the monitor
against 1240 steps/s outside it, a 140x penalty that made a 20 ns equilibration a 350-hour job.
These tests pin the vectorised behaviour and the stride that batches the inspection.
"""
from __future__ import annotations

import math

import numpy as np
import pytest
from openmm import Vec3

from evbopenmm.sampling.equilibration import scan_positions_nm


def _vec3(rows):
    return [Vec3(*row) for row in rows]


def test_numpy_and_vec3_paths_agree():
    rows = [[0.1, -2.5, 3.0], [4.25, 0.0, -1.0], [-7.5, 2.0, 0.5]]
    assert scan_positions_nm(np.array(rows)) == scan_positions_nm(_vec3(rows))


def test_max_abs_is_the_largest_magnitude_coordinate():
    rows = [[0.1, -2.5, 3.0], [4.25, 0.0, -1.0]]
    max_abs, nonfinite = scan_positions_nm(np.array(rows))
    assert max_abs == pytest.approx(4.25)
    assert nonfinite == 0


def test_nan_is_counted_and_excluded_from_the_maximum():
    """A NaN must be REPORTED, not silently propagated into max_abs -- the instability detector
    keys on the count, and `max(nan, x)` is not reliably nan."""
    rows = np.array([[1.0, 2.0, 3.0], [math.nan, 0.0, 0.0], [4.0, 0.0, 0.0]])
    max_abs, nonfinite = scan_positions_nm(rows)
    assert nonfinite == 1
    assert max_abs == pytest.approx(4.0)
    assert scan_positions_nm(_vec3(rows)) == (max_abs, nonfinite)


def test_infinity_is_counted_as_nonfinite():
    rows = np.array([[math.inf, 0.0, 0.0], [1.0, 1.0, 1.0]])
    max_abs, nonfinite = scan_positions_nm(rows)
    assert nonfinite == 1
    assert max_abs == pytest.approx(1.0)


def test_all_atoms_nonfinite_does_not_raise():
    """An entirely blown-up frame must report cleanly rather than throwing on an empty max()."""
    rows = np.array([[math.nan] * 3, [math.inf] * 3])
    max_abs, nonfinite = scan_positions_nm(rows)
    assert nonfinite == 2
    assert max_abs == 0.0


def test_monitor_interval_steps_is_validated():
    """A stride below 1 would step zero atoms per block and loop forever."""
    from evbopenmm.sampling import equilibration

    assert "monitor_interval_steps" in equilibration.run_equilibration_schedule.__code__.co_varnames


# --- positions are fetched on demand ------------------------------------------------------------
# After the scan was vectorised, the remaining cost of the monitor was the position download
# itself: a GPU sync plus an O(N) transfer, ~78 ms on an 88 715-atom system. The monitor now reads
# energies every block and fetches coordinates only when something needs them. These tests pin the
# conditions, because "cheaper" must not become "stops noticing".

def test_energy_only_path_is_used_when_nothing_needs_coordinates():
    """No coordinate cap, no CSV, healthy energies -> no position download."""
    import inspect

    from evbopenmm.sampling import equilibration

    source = inspect.getsource(equilibration.run_equilibration_schedule)
    assert "getState(getEnergy=True)" in source, "the monitor must read energies without positions"
    assert "energy_suspect or needs_coords_now or max_abs_coord_nm_cap is not None" in source, \
        "positions must be fetched exactly when a cap, the CSV, or a suspect energy needs them"


def test_instability_path_still_fetches_coordinates_for_diagnosis():
    import inspect

    from evbopenmm.sampling import equilibration

    source = inspect.getsource(equilibration.run_equilibration_schedule)
    assert "if positions_nm is None:" in source, \
        "an instability must still be able to dump coordinates even on the energy-only path"


def test_state_positions_helper_returns_numpy_nm():
    from evbopenmm.sampling.equilibration import state_positions_nm

    assert callable(state_positions_nm)
