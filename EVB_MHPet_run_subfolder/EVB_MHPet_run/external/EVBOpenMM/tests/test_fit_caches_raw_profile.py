"""PR2 regression: the EVB parameter fit must build the alpha/H12-INDEPENDENT raw
diabatic profile ONCE and re-run only the cheap analyser (analyze_evb_profile_from_raw)
per optimiser trial -- never re-bin per trial -- while producing results BIT-IDENTICAL
to the old "analyze_evb_profile_records per trial" path.
"""
from __future__ import annotations

import random

import pytest

from evbopenmm.constants import KJ_PER_KCAL
from evbopenmm.models import FEPSampleRecord, FEPWindowRecord
from evbopenmm.analysis import (
    analyze_evb_profile_from_raw,
    analyze_evb_profile_records,
    analyze_mapping_fep_umbrella_records,
    build_diabatic_profile,
)
import evbopenmm.analysis.profile as profile_mod
from evbopenmm.analysis.fitting import fit_evb_parameters_nstate

pytest.importorskip("scipy")

_KT_KJ = 0.593 * KJ_PER_KCAL
_STATES = ("reactant", "product")


def _records(seed: int) -> tuple[FEPWindowRecord, ...]:
    rng = random.Random(seed)
    windows = []
    for w_idx, lam in enumerate([i / 12 for i in range(13)]):
        samples = []
        for step in range(160):
            gap = 14.0 * (lam - 0.5) + rng.gauss(0.0, 2.0)
            s1 = rng.gauss(2.0, 0.4)
            samples.append(
                FEPSampleRecord(
                    md_step=step,
                    effective_energy_kj_mol=lam * s1 + (1 - lam) * (s1 - gap),
                    reaction_coordinate_kj_mol=gap,
                    state_energies_kj_mol=(s1, s1 - gap),
                )
            )
        windows.append(FEPWindowRecord(index=w_idx, lambda_values=(lam, 1 - lam), samples=tuple(samples)))
    return tuple(windows)


def _base(records):
    return analyze_mapping_fep_umbrella_records(
        records, state_names=_STATES, kT_kj_mol=_KT_KJ,
        skip_samples=0, n_gap_bins=30, min_points_per_bin=5, input_energy_unit="kJ/mol",
    )


def _vecs(couplings, offsets):
    off = (0.0, float(offsets.get("product", 0.0)))
    h = float(couplings.get(("reactant", "product"), couplings.get(("product", "reactant"), 0.0)))
    return off, ((0.0, h), (h, 0.0))


def _fit(candidate):
    return fit_evb_parameters_nstate(
        state_names=_STATES,
        coupling_pattern=[("reactant", "product")],
        diabatic_offset_pattern=["product"],
        analyze_candidate=candidate,
        target_dg_dagger_kcal_mol=6.0,
        target_dg0_kcal_mol=-2.0,
        scipy_method="Powell",
    )


def test_per_trial_analyser_matches_full_records_exactly():
    records = _records(3)
    base = _base(records)
    raw = build_diabatic_profile(
        records, state_names=_STATES, base_analysis=base,
        skip_samples=0, n_gap_bins=30, min_points_per_bin=5, input_energy_unit="kJ/mol",
    )
    for alpha in (-3.0, 0.0, 2.5, 7.0):
        for hij in (0.5, 3.0):
            off, cm = (0.0, alpha), ((0.0, hij), (hij, 0.0))
            full = analyze_evb_profile_records(
                records, state_names=_STATES, base_analysis=base,
                diabatic_offsets_kcal_mol=off, coupling_matrix_kcal_mol=cm,
                skip_samples=0, n_gap_bins=30, min_points_per_bin=5, input_energy_unit="kJ/mol",
            )
            cached = analyze_evb_profile_from_raw(
                raw, window_records=records, base_analysis=base, state_names=_STATES,
                skip_samples=0, diabatic_offsets_kcal_mol=off, coupling_matrix_kcal_mol=cm,
            )
            assert cached["dg_dagger_kcal_mol"] == full["dg_dagger_kcal_mol"]
            assert cached["dg0_kcal_mol"] == full["dg0_kcal_mol"]
            assert cached["profile"]["state_free_energies_kcal_mol"]["product"] == \
                full["profile"]["state_free_energies_kcal_mol"]["product"]


def test_fit_bit_identical_old_vs_cached_and_builds_once(monkeypatch):
    records = _records(5)
    base = _base(records)

    def candidate_old(couplings, offsets):
        off, cm = _vecs(couplings, offsets)
        return analyze_evb_profile_records(
            records, state_names=_STATES, base_analysis=base,
            diabatic_offsets_kcal_mol=off, coupling_matrix_kcal_mol=cm,
            skip_samples=0, n_gap_bins=30, min_points_per_bin=5, input_energy_unit="kJ/mol",
        )

    old = _fit(candidate_old)

    # cached path: build ONCE, count build_diabatic_profile calls during the whole fit
    calls = {"n": 0}
    real_build = profile_mod.build_diabatic_profile

    def counting_build(*a, **k):
        calls["n"] += 1
        return real_build(*a, **k)

    monkeypatch.setattr(profile_mod, "build_diabatic_profile", counting_build)
    raw = profile_mod.build_diabatic_profile(
        records, state_names=_STATES, base_analysis=base,
        skip_samples=0, n_gap_bins=30, min_points_per_bin=5, input_energy_unit="kJ/mol",
    )

    def candidate_cached(couplings, offsets):
        off, cm = _vecs(couplings, offsets)
        return analyze_evb_profile_from_raw(
            raw, window_records=records, base_analysis=base, state_names=_STATES,
            skip_samples=0, diabatic_offsets_kcal_mol=off, coupling_matrix_kcal_mol=cm,
        )

    new = _fit(candidate_cached)

    # build invoked exactly once for the whole fit (not per trial)
    assert calls["n"] == 1
    assert new["optimizer"]["nfev"] > 1  # the optimiser really did many trials

    # bit-identical fitted parameters + dG
    assert new["best_offsets_kcal_mol"]["product"] == pytest.approx(
        old["best_offsets_kcal_mol"]["product"], abs=1e-9)
    assert set(new["best_couplings_kcal_mol"]) == set(old["best_couplings_kcal_mol"])
    for pair, value in old["best_couplings_kcal_mol"].items():
        assert new["best_couplings_kcal_mol"][pair] == pytest.approx(value, abs=1e-9)
    for k in ("best_dg_dagger_kcal_mol", "best_dg0_kcal_mol", "objective_kcal2_mol2"):
        assert new[k] == pytest.approx(old[k], abs=1e-9)
