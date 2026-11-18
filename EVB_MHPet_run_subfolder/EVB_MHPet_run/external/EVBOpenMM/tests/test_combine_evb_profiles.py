"""Tests for combine_evb_profiles -- pooling bidirectional / multi-replica RAW EVB
profiles into one curve. Each run fixes its free energy only up to one additive
constant, so combination aligns each run by a single overlap-fit constant, then pools.
"""
from __future__ import annotations

import random

import pytest

from evbopenmm.constants import KJ_PER_KCAL
from evbopenmm.models import FEPSampleRecord, FEPWindowRecord
from evbopenmm.analysis import (
    analyze_evb_ground,
    build_diabatic_profile,
    combine_evb_profiles,
    analyze_mapping_fep_umbrella_records,
)

_KT_KCAL = 0.593
_STATES = ("reactant", "product")
_ALPHA = (0.0, 4.0)
_COUPLING = ((0.0, 0.8), (0.8, 0.0))


def _build(seed: int):
    rng = random.Random(seed)
    windows = []
    for w_idx, lam in enumerate([i / 12 for i in range(13)]):
        samples = []
        for step in range(160):
            gap = 14.0 * (lam - 0.5) + rng.gauss(0.0, 2.0)
            s1 = rng.gauss(2.0, 0.4)
            s2 = s1 - gap
            samples.append(
                FEPSampleRecord(
                    md_step=step,
                    effective_energy_kj_mol=lam * s1 + (1 - lam) * s2,
                    reaction_coordinate_kj_mol=gap,
                    state_energies_kj_mol=(s1, s2),
                )
            )
        windows.append(FEPWindowRecord(index=w_idx, lambda_values=(lam, 1 - lam), samples=tuple(samples)))
    return tuple(windows)


def _raw(seed: int):
    records = _build(seed)
    base = analyze_mapping_fep_umbrella_records(
        records, state_names=_STATES, kT_kj_mol=_KT_KCAL * KJ_PER_KCAL,
        skip_samples=0, n_gap_bins=30, min_points_per_bin=5, input_energy_unit="kcal/mol",
    )
    return build_diabatic_profile(
        records, state_names=_STATES, base_analysis=base, reaction_coordinate_states=(0, 1),
        skip_samples=0, n_gap_bins=30, min_points_per_bin=5, input_energy_unit="kcal/mol",
    )


_KEYS = ("state_names", "reaction_coordinate_states", "gap_centers_kcal_mol",
         "state_free_energies_kj_mol", "bin_counts", "mean_coupling_distance_nm",
         "min_points_per_bin", "kT_kcal_mol")


def _light(profile, **overrides):
    """A plain-dict copy carrying only the keys combine_evb_profiles reads (the full
    profile holds unpicklable records); apply overrides."""
    d = {k: profile[k] for k in _KEYS if k in profile}
    d["state_free_energies_kj_mol"] = [tuple(curve) for curve in profile["state_free_energies_kj_mol"]]
    d.update(overrides)
    return d

def _shift_kj(profile, k_kj):
    """A copy of profile with every per-state curve shifted by a constant (None stays None)."""
    return _light(profile, state_free_energies_kj_mol=[
        tuple(None if v is None else v + k_kj for v in curve) for curve in profile["state_free_energies_kj_mol"]
    ])


def _mask(profile, keep):
    """A copy keeping only bins where keep(center) is True (others -> None)."""
    cen = list(profile["gap_centers_kcal_mol"])
    return _light(profile, state_free_energies_kj_mol=[
        tuple(v if (v is None or keep(cen[i])) else None for i, v in enumerate(curve))
        for curve in profile["state_free_energies_kj_mol"]
    ])


def _finite_kj(profile):
    return {
        (k, i): v
        for k, curve in enumerate(profile["state_free_energies_kj_mol"])
        for i, v in enumerate(curve)
        if v is not None
    }


def test_identical_inputs_return_the_same_curves():
    p = _raw(1)
    c = combine_evb_profiles([p, p])
    assert c["storage"] == "raw" and c["n_combined"] == 2
    # grid equals p's centers (identical inputs -> no extension); curves equal p's
    assert list(c["gap_centers_kcal_mol"]) == list(p["gap_centers_kcal_mol"])
    for cc, pc in zip(c["state_free_energies_kj_mol"], p["state_free_energies_kj_mol"]):
        for a, b in zip(cc, pc):
            if b is None:
                assert a is None
            else:
                assert a == pytest.approx(b, abs=1e-9)


def test_pure_offset_is_removed_by_alignment():
    p = _raw(2)
    p_shifted = _shift_kj(p, 123.456)  # a whole "run" offset
    c = combine_evb_profiles([p, p_shifted])
    for cc, pc in zip(c["state_free_energies_kj_mol"], p["state_free_energies_kj_mol"]):
        for a, b in zip(cc, pc):
            if b is None:
                assert a is None
            else:
                assert a == pytest.approx(b, abs=1e-6)
    # dG must match analysing p directly (the offset cancels entirely)
    g_p = analyze_evb_ground(p, diabatic_offsets_kcal_mol=_ALPHA, coupling_matrix_kcal_mol=_COUPLING)
    g_c = analyze_evb_ground(c, diabatic_offsets_kcal_mol=_ALPHA, coupling_matrix_kcal_mol=_COUPLING)
    assert g_c["dg_dagger_kcal_mol"] == pytest.approx(g_p["dg_dagger_kcal_mol"], abs=1e-6)
    assert g_c["dg0_kcal_mol"] == pytest.approx(g_p["dg0_kcal_mol"], abs=1e-6)


def test_partial_coverage_forward_reverse_pooling():
    p = _raw(3)
    cen = list(p["gap_centers_kcal_mol"])
    mid = cen[len(cen) // 2]
    span = cen[-1] - cen[0]
    low = _mask(p, lambda x: x <= mid + 0.12 * span)            # "forward" covers low gaps + overlap
    high = _shift_kj(_mask(p, lambda x: x >= mid - 0.12 * span), 77.0)  # "reverse", with a run offset
    c = combine_evb_profiles([low, high])
    fin = _finite_kj(c)
    # spans the union: has finite bins below and above the midpoint
    finite_centers = [list(c["gap_centers_kcal_mol"])[i] for (k, i) in fin if k == 0]
    # union spans BOTH sides of the midpoint (the two half-runs were merged)
    assert min(finite_centers) < mid and max(finite_centers) > mid
    # and a sensible reactant/product/TS is recoverable
    g = analyze_evb_ground(c, diabatic_offsets_kcal_mol=_ALPHA, coupling_matrix_kcal_mol=_COUPLING)
    assert g["dg_dagger_kcal_mol"] is not None and g["dg0_kcal_mol"] is not None
    # combined matches the (aligned) original where the union came from p
    g_p = analyze_evb_ground(p, diabatic_offsets_kcal_mol=_ALPHA, coupling_matrix_kcal_mol=_COUPLING)
    assert g["dg0_kcal_mol"] == pytest.approx(g_p["dg0_kcal_mol"], abs=1.0)


def test_mismatched_state_names_raises():
    p = _raw(4)
    q = _light(p, state_names=("A", "B"))
    with pytest.raises(ValueError, match="state_names"):
        combine_evb_profiles([p, q])


def test_no_overlap_raises_naming_the_profile():
    p = _raw(5)
    cen = list(p["gap_centers_kcal_mol"])
    mid = cen[len(cen) // 2]
    low = _mask(p, lambda x: x < mid - 1e-6)
    high = _mask(p, lambda x: x > mid + 1e-6)   # disjoint from low -> no overlap
    with pytest.raises(ValueError, match="profile 1"):
        combine_evb_profiles([low, high])


def test_count_weighting_pulls_toward_high_count():
    p = _raw(6)
    cen = list(p["gap_centers_kcal_mol"])
    # pick a populated interior bin
    b = next(i for i in range(len(cen)) if p["state_free_energies_kj_mol"][0][i] is not None and 5 < i < 25)
    hi = _light(p, bin_counts=tuple(1000 for _ in cen))
    bump = 30.0
    lo = _light(p, bin_counts=tuple(10 for _ in cen), state_free_energies_kj_mol=[
        tuple((v + bump if (i == b and v is not None) else v) for i, v in enumerate(curve))
        for curve in p["state_free_energies_kj_mol"]
    ])
    c = combine_evb_profiles([hi, lo], weight_by_counts=True)
    v_hi = p["state_free_energies_kj_mol"][0][b]
    v_lo = v_hi + bump
    v_comb = c["state_free_energies_kj_mol"][0][list(c["gap_centers_kcal_mol"]).index(cen[b])]
    assert abs(v_comb - v_hi) < abs(v_comb - v_lo)
    # equal weighting would land near the midpoint instead
    c_eq = combine_evb_profiles([hi, lo], weight_by_counts=False)
    v_eq = c_eq["state_free_energies_kj_mol"][0][list(c_eq["gap_centers_kcal_mol"]).index(cen[b])]
    assert v_eq == pytest.approx((v_hi + v_lo) / 2.0, abs=2.0)
