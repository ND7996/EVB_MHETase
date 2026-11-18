"""Robustness of dG-dagger extraction in analyze_evb_ground (barrier_rr replacement).

Regression guard for the fix that makes the analyser pick the HIGHEST (rate-limiting)
transition state when several maxima survive -- instead of returning dg_dagger=None --
and flag flat/monotonic ground profiles explicitly via ``profile_shape``.
"""
import math

from evbopenmm.analysis.profile import analyze_evb_ground

KJ = 4.184
N = 13
GAPS = tuple(float(-120 + 20 * i) for i in range(N))  # -120..120 kcal/mol


def _raw(ground_shape_kcal):
    """Minimal raw_profile whose adiabatic ground curve == ground_shape_kcal.

    State 0 carries the desired shape; state 1 is a huge constant so (with zero
    offset/coupling) the pointwise lowest eigenvalue is exactly state 0.
    """
    assert len(ground_shape_kcal) == N
    state0 = [v * KJ for v in ground_shape_kcal]
    state1 = [1.0e7 for _ in range(N)]
    return {
        "state_names": ("reactant", "product"),
        "reaction_coordinate_states": (0, 1),
        "n_gap_bins": N,
        "min_points_per_bin": 5,
        "state_free_energies_kj_mol": [state0, state1],
        "gap_centers_kcal_mol": GAPS,
        "gap_min_kj_mol": GAPS[0] * KJ,
        "gap_max_kj_mol": GAPS[-1] * KJ,
        "mean_coupling_distance_nm": [None] * N,
    }


def _ground(shape):
    return analyze_evb_ground(
        _raw(shape), diabatic_offsets_kcal_mol=(0.0, 0.0),
        coupling_matrix_kcal_mol=((0.0, 0.0), (0.0, 0.0)),
    )


def test_double_barrier_uses_highest_ts():
    # reactant well (idx1=0), max1 (idx3=12), inner min (idx5=5), max2 (idx7=18, highest),
    # product well (idx9=0). Rate-limiting TS is the higher maximum (18) at gap 0.
    shape = [6, 0, 6, 12, 8, 5, 12, 18, 9, 0, 4, 3, 5]
    g = _ground(shape)
    assert g["profile_shape"] == "double_well"
    assert g["has_barrier"] is True
    assert math.isclose(g["dg_dagger_kcal_mol"], 18.0, abs_tol=1e-6)   # 18 - reactant(0)
    assert g["rate_limiting_transition_state"] is not None
    assert math.isclose(g["rate_limiting_transition_state"]["gap_kcal_mol"], 20.0, abs_tol=1e-6)
    assert len(g["transition_states"]) >= 2
    assert any("rate-limiting" in w for w in g["warnings"])


def test_single_barrier_unchanged():
    shape = [6, 0, 3, 8, 14, 20, 14, 8, 3, 0, 2, 4, 6]  # one clean maximum at idx5=20
    g = _ground(shape)
    assert g["profile_shape"] == "double_well"
    assert math.isclose(g["dg_dagger_kcal_mol"], 20.0, abs_tol=1e-6)
    assert len(g["transition_states"]) == 1
    assert not any("rate-limiting" in w for w in g["warnings"])


def test_monotonic_profile_flagged_flat_not_none_crash():
    shape = [30, 27, 24, 21, 18, 15, 12, 9, 6, 3, 1, 0, -2]  # strictly downhill
    g = _ground(shape)
    assert g["profile_shape"] == "flat_or_monotonic"
    assert g["has_barrier"] is False
    assert g["dg_dagger_kcal_mol"] is None
    assert any("flat/monotonic" in w for w in g["warnings"])
