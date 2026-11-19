"""Regression tests for the raw-storage / analyser split of the EVB profile.

The bug these guard against: the profile builder used to fold the diabatic offset
(alpha) into the stored ``product_free_energy`` curve and the ``gap_center`` axis, so
re-analysing a stored profile at a different alpha double-counted it (the chorismate
"+66 / +75" artifact). After the split, ``build_diabatic_profile`` stores RAW
alpha/H12-independent curves and ``analyze_evb_ground`` is the only place alpha/H12
enter -- so the same raw profile re-analyses correctly at any (alpha, H12).
"""
from __future__ import annotations

import random

from evbopenmm.constants import KJ_PER_KCAL
from evbopenmm.models import FEPSampleRecord, FEPWindowRecord
from evbopenmm.analysis import (
    analyze_evb_ground,
    analyze_evb_profile_records,
    analyze_mapping_fep_umbrella_records,
    build_diabatic_profile,
)

_KT_KCAL = 0.593


def _build_two_state(seed: int) -> tuple[FEPWindowRecord, ...]:
    rng = random.Random(seed)
    windows = []
    for w_idx, lam in enumerate([i / 10 for i in range(11)]):
        samples = []
        for step in range(120):
            gap = 12.0 * (lam - 0.5) + rng.gauss(0.0, 2.0)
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


def _base(records):
    return analyze_mapping_fep_umbrella_records(
        records, state_names=("reactant", "product"), kT_kj_mol=_KT_KCAL * KJ_PER_KCAL,
        skip_samples=0, n_gap_bins=30, min_points_per_bin=5, input_energy_unit="kcal/mol",
    )


def test_raw_storage_is_alpha_independent_and_marked():
    """The stored diabatic curves + gap are RAW: re-running the wrapper at two very
    different alphas yields byte-identical product/gap columns (the bug's regression)."""
    records = _build_two_state(seed=7)
    base = _base(records)
    common = dict(state_names=("reactant", "product"), base_analysis=base,
                  coupling_matrix_kcal_mol=((0.0, 0.8), (0.8, 0.0)),
                  n_gap_bins=30, min_points_per_bin=5, input_energy_unit="kcal/mol")
    a = analyze_evb_profile_records(records, diabatic_offsets_kcal_mol=(0.0, 1.5), **common)
    b = analyze_evb_profile_records(records, diabatic_offsets_kcal_mol=(0.0, 40.0), **common)

    assert a["evb_parameters"]["storage"] == "raw"
    # product diabat + gap axis are alpha-independent (RAW) -> identical across alphas.
    assert a["profile"]["state_free_energies_kcal_mol"]["product"] == \
        b["profile"]["state_free_energies_kcal_mol"]["product"]
    assert a["profile"]["gap_centers_kcal_mol"] == b["profile"]["gap_centers_kcal_mol"]
    # ...but the EVB ground / dG0 DO depend on alpha (analyser applies it).
    assert a["dg0_kcal_mol"] != b["dg0_kcal_mol"]


def test_reanalyse_at_two_alphas_no_double_count():
    """analyze_evb_ground on a stored raw profile is a pure function of (alpha, H12):
    re-analysing at alpha then at alpha' shifts dG0; re-analysing again at alpha
    reproduces the first value exactly (idempotent -> no accumulated offset)."""
    records = _build_two_state(seed=11)
    base = _base(records)
    raw = build_diabatic_profile(records, state_names=("reactant", "product"),
                                 base_analysis=base, n_gap_bins=30, min_points_per_bin=5,
                                 input_energy_unit="kcal/mol")
    assert raw["storage"] == "raw"
    cm = ((0.0, 0.8), (0.8, 0.0))
    g1 = analyze_evb_ground(raw, diabatic_offsets_kcal_mol=(0.0, 1.5), coupling_matrix_kcal_mol=cm)
    g2 = analyze_evb_ground(raw, diabatic_offsets_kcal_mol=(0.0, 3.0), coupling_matrix_kcal_mol=cm)
    g1_again = analyze_evb_ground(raw, diabatic_offsets_kcal_mol=(0.0, 1.5), coupling_matrix_kcal_mol=cm)

    assert g1["dg0_kcal_mol"] != g2["dg0_kcal_mol"]               # alpha matters
    assert g1["dg0_kcal_mol"] == g1_again["dg0_kcal_mol"]          # idempotent, no double-count
    # raising alpha pushes the product diabat up -> dG0 increases (less negative / more positive).
    assert g2["dg0_kcal_mol"] > g1["dg0_kcal_mol"]


def test_wrapper_matches_standalone_analyser():
    """The thin wrapper's dG equals analyze_evb_ground run on the builder output at the
    same (alpha, H12) -- the split is consistent."""
    records = _build_two_state(seed=7)
    base = _base(records)
    raw = build_diabatic_profile(records, state_names=("reactant", "product"),
                                 base_analysis=base, n_gap_bins=30, min_points_per_bin=5,
                                 input_energy_unit="kcal/mol")
    ground = analyze_evb_ground(raw, diabatic_offsets_kcal_mol=(0.0, 1.5),
                                coupling_matrix_kcal_mol=((0.0, 0.8), (0.8, 0.0)))
    wrapper = analyze_evb_profile_records(records, state_names=("reactant", "product"),
                                          base_analysis=base, diabatic_offsets_kcal_mol=(0.0, 1.5),
                                          coupling_matrix_kcal_mol=((0.0, 0.8), (0.8, 0.0)),
                                          n_gap_bins=30, min_points_per_bin=5, input_energy_unit="kcal/mol")
    assert wrapper["dg_dagger_kcal_mol"] == ground["dg_dagger_kcal_mol"]
    assert wrapper["dg0_kcal_mol"] == ground["dg0_kcal_mol"]


def test_n2_matches_old_n1_within_tolerance():
    """The N2 pointwise-on-curves ground replaces the old N1 per-sample ground. On the
    seed=7 synthetic 2-state case (alpha=1.5, Hij=0.8, 30 bins) the OLD per-sample
    implementation gave dG!=8.3025, dG0=1.8809 (captured from git HEAD before the
    refactor). N2 must agree within a small documented tolerance -- measured difference
    was <0.002 kcal/mol; we assert 0.05 to allow for harmless detection rounding."""
    OLD_N1_DG_DAGGER = 8.3025
    OLD_N1_DG0 = 1.8809
    TOL = 0.05  # kcal/mol; measured |delta| < 0.002

    records = _build_two_state(seed=7)
    base = _base(records)
    new = analyze_evb_profile_records(records, state_names=("reactant", "product"),
                                      base_analysis=base, diabatic_offsets_kcal_mol=(0.0, 1.5),
                                      coupling_matrix_kcal_mol=((0.0, 0.8), (0.8, 0.0)),
                                      n_gap_bins=30, min_points_per_bin=5, input_energy_unit="kcal/mol")
    assert abs(new["dg_dagger_kcal_mol"] - OLD_N1_DG_DAGGER) < TOL
    assert abs(new["dg0_kcal_mol"] - OLD_N1_DG0) < TOL


# --------------------------------------------------------------------- curve reference

def _analyze_ref(records, base, reference):
    return analyze_evb_profile_records(
        records, state_names=("reactant", "product"), base_analysis=base,
        diabatic_offsets_kcal_mol=(0.0, 1.5),
        coupling_matrix_kcal_mol=((0.0, 0.8), (0.8, 0.0)),
        n_gap_bins=30, min_points_per_bin=5, reference=reference,
    )


def test_reference_defaults_to_raw_identity_and_drops_min_norm():
    records = _build_two_state(7)
    base = _base(records)
    analysis = _analyze_ref(records, base, "raw")
    profile = analysis["profile"]
    assert analysis["evb_parameters"]["reference"] == "raw"
    # raw default => the referenced block is identical to the raw curves.
    assert profile["state_free_energies_referenced_kcal_mol"] == profile["state_free_energies_kcal_mol"]
    # min_norm is gone entirely.
    assert "state_free_energies_min_normalized_kcal_mol" not in profile


def test_reference_reactant_and_product_zero_the_right_basin():
    records = _build_two_state(7)
    base = _base(records)
    ar = _analyze_ref(records, base, "reactant")
    ap = _analyze_ref(records, base, "product")
    assert ar["thermochemistry"]["reactant"] is not None
    assert ap["thermochemistry"]["product"] is not None
    r_idx = int(ar["thermochemistry"]["reactant"]["index"])
    p_idx = int(ap["thermochemistry"]["product"]["index"])
    ref_ground_r = ar["profile"]["state_free_energies_referenced_kcal_mol"]["evb_ground"]
    ref_ground_p = ap["profile"]["state_free_energies_referenced_kcal_mol"]["evb_ground"]
    assert abs(ref_ground_r[r_idx]) < 1e-9   # reactant minimum sits at 0
    assert abs(ref_ground_p[p_idx]) < 1e-9   # product minimum sits at 0
    # 'substrate' is an alias for 'reactant'.
    assert _analyze_ref(records, base, "substrate")["evb_parameters"]["reference"] == "reactant"


def test_reference_does_not_change_thermochemistry():
    records = _build_two_state(7)
    base = _base(records)
    raw = _analyze_ref(records, base, "raw")
    for reference in ("reactant", "product", "substrate"):
        other = _analyze_ref(records, base, reference)
        assert raw["dg_dagger_kcal_mol"] == other["dg_dagger_kcal_mol"]
        assert raw["dg0_kcal_mol"] == other["dg0_kcal_mol"]


def test_reference_rejects_unknown_value():
    records = _build_two_state(7)
    base = _base(records)
    try:
        _analyze_ref(records, base, "midpoint")
    except ValueError:
        return
    raise AssertionError("expected ValueError for unknown reference 'midpoint'")
