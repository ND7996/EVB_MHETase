"""End-to-end wiring tests for the geometric distance-dependent EVB coupling.

The Warshel/Q6 form ``H12(r) = A*exp(-mu*(r - r0))`` is now usable inside the
FEP profile analyzer via ``coupling_form="distance"`` (it reads the per-frame
reactive-pair distance captured on each ``FEPSampleRecord.coupling_distance_nm``).
These tests pin the contract:

- ``mu = 0`` (no decay) reproduces the constant-H12 ground-state profile exactly;
- all-samples-at-``r0`` with ``mu != 0`` also reproduces constant-A (exp(0)=1);
- a genuinely varying distance changes the ground state, matching the closed-form
  ``evb_ground_state_energy_distance_coupling_kj_mol`` sample-by-sample;
- the two-state restriction and the missing-distance guard raise clearly.
"""

from __future__ import annotations

import math
import random

import pytest

from evbopenmm.analysis import (
    analyze_evb_profile_records,
    analyze_mapping_fep_umbrella_records,
    evb_ground_state_energy_distance_coupling_kj_mol,
)
from evbopenmm.models import FEPSampleRecord, FEPWindowRecord

_KT_KCAL_MOL = 0.596


def _kt_kj_mol(kt_kcal: float) -> float:
    return kt_kcal * 4.184


def _two_state_records_with_distance(seed: int = 0, *, constant_distance: float | None = None):
    """2-state windows whose samples carry a per-frame reactive-pair distance.

    When ``constant_distance`` is None the distance is mapped from the gap so it
    varies across the reaction coordinate (TS near r0, wells further out).
    """
    rng = random.Random(seed)
    windows: list[FEPWindowRecord] = []
    lambda_grid = (0.0, 0.25, 0.5, 0.75, 1.0)
    for w_idx, lam in enumerate(lambda_grid):
        samples: list[FEPSampleRecord] = []
        for step in range(60):
            gap_mean = 8.0 * (lam - 0.5)
            gap = gap_mean + rng.gauss(0.0, 2.0)
            state1 = rng.gauss(1.0, 0.2)
            state2 = state1 - gap
            effective = lam * state1 + (1.0 - lam) * state2 + rng.gauss(0.0, 0.05)
            if constant_distance is not None:
                dist = float(constant_distance)
            else:
                # nm: ~0.23 near the symmetric TS (gap≈0), longer in the wells
                dist = 0.23 + 0.02 * abs(gap)
            samples.append(
                FEPSampleRecord(
                    md_step=step,
                    effective_energy_kj_mol=effective,
                    reaction_coordinate_kj_mol=gap,
                    state_energies_kj_mol=(float(state1), float(state2)),
                    coupling_distance_nm=dist,
                )
            )
        windows.append(
            FEPWindowRecord(index=w_idx, lambda_values=(float(lam), float(1.0 - lam)),
                            samples=tuple(samples))
        )
    return tuple(windows)


def _base(records):
    return analyze_mapping_fep_umbrella_records(
        records, state_names=("reactant", "product"), kT_kj_mol=_kt_kj_mol(_KT_KCAL_MOL),
        skip_samples=0, n_gap_bins=30, min_points_per_bin=5, input_energy_unit="kcal/mol",
    )


def _ground_curve(records, base, **profile_kwargs):
    result = analyze_evb_profile_records(
        records, state_names=("reactant", "product"), base_analysis=base,
        diabatic_offsets_kcal_mol=(0.0, 0.0), reaction_coordinate_states=(0, 1),
        skip_samples=0, n_gap_bins=30, min_points_per_bin=5, input_energy_unit="kcal/mol",
        **profile_kwargs,
    )
    return result["profile"]["state_free_energies_kcal_mol"]["evb_ground"]


def _assert_curves_equal(a, b) -> None:
    assert len(a) == len(b)
    for va, vb in zip(a, b):
        if va is None or vb is None:
            assert va is vb or (va is None and vb is None)
            continue
        assert va == pytest.approx(vb, abs=1e-9)


def test_distance_zero_decay_matches_constant_profile() -> None:
    records = _two_state_records_with_distance(seed=7)
    base = _base(records)
    hij = 0.8
    constant = _ground_curve(records, base, coupling_matrix_kcal_mol=((0.0, hij), (hij, 0.0)))
    distance = _ground_curve(
        records, base, coupling_matrix_kcal_mol=((0.0, hij), (hij, 0.0)),
        coupling_form="distance", coupling_decay_per_nm=0.0,
    )
    _assert_curves_equal(constant, distance)


def test_distance_at_reference_matches_constant_amplitude() -> None:
    # Every frame at r0 with non-zero decay => H12 = A*exp(0) = A => constant.
    r0 = 0.23
    records = _two_state_records_with_distance(seed=3, constant_distance=r0)
    base = _base(records)
    hij = 1.1
    constant = _ground_curve(records, base, coupling_matrix_kcal_mol=((0.0, hij), (hij, 0.0)))
    distance = _ground_curve(
        records, base, coupling_matrix_kcal_mol=((0.0, hij), (hij, 0.0)),
        coupling_form="distance", coupling_decay_per_nm=30.0, coupling_reference_distance_nm=r0,
    )
    _assert_curves_equal(constant, distance)


def test_distance_varying_differs_and_matches_closed_form() -> None:
    records = _two_state_records_with_distance(seed=5)
    base = _base(records)
    hij, mu, r0 = 1.2, 25.0, 0.23
    constant = _ground_curve(records, base, coupling_matrix_kcal_mol=((0.0, hij), (hij, 0.0)))
    distance = _ground_curve(
        records, base, coupling_matrix_kcal_mol=((0.0, hij), (hij, 0.0)),
        coupling_form="distance", coupling_decay_per_nm=mu, coupling_reference_distance_nm=r0,
    )
    # A genuinely r-dependent coupling must move the ground-state curve.
    diffs = [abs(c - d) for c, d in zip(constant, distance) if c is not None and d is not None]
    assert any(delta > 1e-6 for delta in diffs)

    # Spot-check one sample against the closed form (energies in kcal -> kJ).
    sample = records[2].samples[0]
    e1_kj = sample.state_energies_kj_mol[0] * 4.184
    e2_kj = sample.state_energies_kj_mol[1] * 4.184
    expected_kj = evb_ground_state_energy_distance_coupling_kj_mol(
        e1_kj, e2_kj, alpha_kj_mol=0.0, coupling_distance_nm=sample.coupling_distance_nm,
        amplitude_kj_mol=hij * 4.184, decay_per_nm=mu, reference_distance_nm=r0,
    )
    hij_r = hij * 4.184 * math.exp(-mu * (sample.coupling_distance_nm - r0))
    shifted = e1_kj - e2_kj
    manual = 0.5 * (e1_kj + e2_kj - math.sqrt(shifted * shifted + 4.0 * hij_r * hij_r))
    assert expected_kj == pytest.approx(manual, abs=1e-9)


def test_distance_form_requires_two_states() -> None:
    records = _two_state_records_with_distance(seed=1)
    base = _base(records)
    with pytest.raises(ValueError, match="two diabatic states"):
        analyze_evb_profile_records(
            records, state_names=("a", "b", "c"), base_analysis=base,
            coupling_form="distance", input_energy_unit="kcal/mol",
        )


def test_distance_form_requires_captured_distance() -> None:
    # Samples without a captured distance must fail clearly under the distance form.
    rng = random.Random(0)
    windows = []
    for w_idx, lam in enumerate((0.0, 0.5, 1.0)):
        samples = []
        for step in range(40):
            gap = 6.0 * (lam - 0.5) + rng.gauss(0.0, 1.5)
            s1 = rng.gauss(1.0, 0.2); s2 = s1 - gap
            samples.append(FEPSampleRecord(
                md_step=step, effective_energy_kj_mol=lam * s1 + (1 - lam) * s2,
                reaction_coordinate_kj_mol=gap, state_energies_kj_mol=(s1, s2),
            ))  # coupling_distance_nm defaults to None
        windows.append(FEPWindowRecord(index=w_idx, lambda_values=(lam, 1 - lam), samples=tuple(samples)))
    base = _base(tuple(windows))
    with pytest.raises(ValueError, match="coupling_distance_nm=None"):
        _ground_curve(tuple(windows), base, coupling_matrix_kcal_mol=((0.0, 0.8), (0.8, 0.0)),
                      coupling_form="distance", coupling_decay_per_nm=10.0)
