"""Synthetic campaign data for the SN2 analysis walkthrough notebook.

NOT a scientifically validated SN2 simulation — a deterministic fake that
produces analysis dicts *shaped* like real output so that the tutorial
notebook can render every plot helper end-to-end without a simulator in
the loop. Replace with real campaign outputs once Phase 0 runs exist.

Each cell of the synthetic campaign takes a target ΔG‡ (barrier height in
kcal/mol); per-replica values fluctuate around it with small Gaussian
noise. State-specific diabatic curves follow simple Marcus-style
parabolas so the "per-state E vs λ" panel has the right qualitative shape.
"""
from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import numpy as np

from evbopenmm.models import FEPSampleRecord, FEPWindowRecord


_N_WINDOWS = 21
_N_SAMPLES_PER_WINDOW = 40
_N_GAP_BINS = 40
_GAP_EXTENT_KCAL_MOL = 200.0
_GAP_EQ_KCAL_MOL = 150.0
_SAMPLE_NOISE_KCAL_MOL = 5.0


def _diabatic_curves(gap_centers: np.ndarray, barrier_kcal_mol: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Simple Marcus-parabola diabatic curves + ground-state adiabatic.

    Reactant state has min at ξ = -GAP_EQ, product at ξ = +GAP_EQ, both
    reaching ``barrier_kcal_mol`` at ξ = 0. Ground is min of the two.
    """
    k = 2.0 * barrier_kcal_mol / (_GAP_EQ_KCAL_MOL ** 2)
    e_reactant = 0.5 * k * (gap_centers + _GAP_EQ_KCAL_MOL) ** 2
    e_product = 0.5 * k * (gap_centers - _GAP_EQ_KCAL_MOL) ** 2
    ground = np.minimum(e_reactant, e_product)
    return e_reactant, e_product, ground


def _synthetic_replica_analysis(
    *, barrier_kcal_mol: float, seed: int
) -> Mapping[str, Any]:
    """Build one replica-shaped analysis dict."""
    rng = np.random.default_rng(seed)

    # Gap binning
    gap_edges = np.linspace(-_GAP_EXTENT_KCAL_MOL, _GAP_EXTENT_KCAL_MOL, _N_GAP_BINS + 1)
    gap_centers = 0.5 * (gap_edges[:-1] + gap_edges[1:])

    e_R, e_P, ground = _diabatic_curves(gap_centers, barrier_kcal_mol)
    # min-normalize each
    e_R_min = e_R - e_R.min()
    e_P_min = e_P - e_P.min()
    ground_min = ground - ground.min()
    # RS-normalize at the reactant basin (ξ = -GAP_EQ)
    rs_idx = int(np.argmin(np.abs(gap_centers + _GAP_EQ_KCAL_MOL)))
    rs_ref = ground[rs_idx]
    e_R_rs = e_R - rs_ref
    e_P_rs = e_P - rs_ref
    ground_rs = ground - rs_ref

    # Bin counts: concentrated near the reactant basin, tailing off near TS.
    gaussian_weight = np.exp(-0.5 * ((gap_centers + _GAP_EQ_KCAL_MOL) / (_GAP_EQ_KCAL_MOL * 0.6)) ** 2)
    bin_counts = (80 * gaussian_weight + rng.integers(0, 10, _N_GAP_BINS)).astype(int)
    bin_counts = tuple(int(c) for c in bin_counts)

    # Lambda ladder: state 0 runs 1.0 → 0.0, state 1 mirrors.
    lambdas_state0 = np.linspace(1.0, 0.0, _N_WINDOWS)

    # Mean gap per window: roughly linear in lambda but curving.
    mean_gaps = _GAP_EQ_KCAL_MOL * (1 - 2 * lambdas_state0 + rng.normal(0, 1.5, _N_WINDOWS))

    # Per-window samples: each is a FEPSampleRecord with 2-state energies
    # that track the window's λ via the diabatic curves.
    windows: list[FEPWindowRecord] = []
    window_summaries: list[dict[str, Any]] = []
    for w, lam0 in enumerate(lambdas_state0):
        lam1 = 1.0 - lam0
        mean_gap_w = mean_gaps[w]
        e_R_w = 0.5 * 2.0 * barrier_kcal_mol / (_GAP_EQ_KCAL_MOL ** 2) * (mean_gap_w + _GAP_EQ_KCAL_MOL) ** 2
        e_P_w = 0.5 * 2.0 * barrier_kcal_mol / (_GAP_EQ_KCAL_MOL ** 2) * (mean_gap_w - _GAP_EQ_KCAL_MOL) ** 2
        samples: list[FEPSampleRecord] = []
        for _ in range(_N_SAMPLES_PER_WINDOW):
            eR = e_R_w + rng.normal(0, _SAMPLE_NOISE_KCAL_MOL)
            eP = e_P_w + rng.normal(0, _SAMPLE_NOISE_KCAL_MOL)
            samples.append(
                FEPSampleRecord(
                    md_step=0,
                    effective_energy_kj_mol=float(lam0 * eR + lam1 * eP),
                    reaction_coordinate_kj_mol=float(eR - eP),
                    state_energies_kj_mol=(float(eR), float(eP)),
                )
            )
        windows.append(
            FEPWindowRecord(
                index=w,
                lambda_values=(float(lam0), float(lam1)),
                samples=tuple(samples),
            )
        )
        window_summaries.append(
            {
                "index": w,
                "lambda_values": {"reactant": float(lam0), "product": float(lam1)},
                "n_samples": _N_SAMPLES_PER_WINDOW,
                "mean_reaction_coordinate_kcal_mol": float(mean_gap_w),
                "cumulative_forward_kcal_mol": 0.0,
                "cumulative_reverse_kcal_mol": 0.0,
                "cumulative_average_kcal_mol": float(w * 0.1),
            }
        )

    # FEP edges: forward and reverse close to equal (small residual)
    fwd = rng.normal(0.5, 0.1, _N_WINDOWS - 1)
    rev = fwd + rng.normal(0, 0.05, _N_WINDOWS - 1)
    # Inject a small spike mid-ladder to illustrate the diagnostic
    mid = (_N_WINDOWS - 1) // 2
    rev[mid] += 0.4

    ts_idx = int(np.argmin(np.abs(gap_centers)))
    # barrier from the RS-normalized ground at TS
    dg_dagger = float(ground_rs[ts_idx]) + rng.normal(0, 0.2)
    product_idx = int(np.argmin(np.abs(gap_centers - _GAP_EQ_KCAL_MOL)))
    dg0 = float(ground_rs[product_idx] - ground_rs[rs_idx]) + rng.normal(0, 0.15)

    return {
        "state_names": ("reactant", "product"),
        "energy_unit": "kcal/mol",
        "kT_kcal_mol": 0.592,
        "skip_samples": 0,
        "windows": tuple(windows),
        "window_summaries": tuple(window_summaries),
        "fep": {
            "forward_edge_dg_kcal_mol": tuple(float(v) for v in fwd),
            "reverse_edge_dg_kcal_mol": tuple(float(v) for v in rev),
        },
        "profile": {
            "gap_edges_kcal_mol": tuple(float(v) for v in gap_edges),
            "gap_centers_kcal_mol": tuple(float(v) for v in gap_centers),
            "bin_counts": bin_counts,
            "state_free_energies_kcal_mol": {
                "reactant": tuple(float(v) for v in e_R),
                "product": tuple(float(v) for v in e_P),
                "evb_ground": tuple(float(v) for v in ground),
            },
            "state_free_energies_min_normalized_kcal_mol": {
                "reactant": tuple(float(v) for v in e_R_min),
                "product": tuple(float(v) for v in e_P_min),
                "evb_ground": tuple(float(v) for v in ground_min),
            },
            "state_free_energies_rs_normalized_kcal_mol": {
                "reactant": tuple(float(v) for v in e_R_rs),
                "product": tuple(float(v) for v in e_P_rs),
                "evb_ground": tuple(float(v) for v in ground_rs),
            },
        },
        "thermochemistry": {
            "reactant": None,
            "product": None,
            "transition_states": (),
            "dg_dagger_kcal_mol": dg_dagger,
            "dg0_kcal_mol": dg0,
            "warnings": (),
        },
    }


def synthetic_cell(
    *,
    barrier_kcal_mol: float,
    n_replicas: int = 10,
    base_seed: int = 0,
    barrier_noise_kcal_mol: float = 0.5,
) -> tuple[Mapping[str, Any], ...]:
    """Build ``n_replicas`` replica analysis dicts for one campaign cell."""
    rng = np.random.default_rng(base_seed)
    out = []
    for rep in range(n_replicas):
        rep_barrier = barrier_kcal_mol + rng.normal(0, barrier_noise_kcal_mol)
        out.append(
            _synthetic_replica_analysis(
                barrier_kcal_mol=rep_barrier,
                seed=base_seed * 1000 + rep,
            )
        )
    return tuple(out)


def build_synthetic_sn2_campaign(n_replicas: int = 10) -> dict:
    """Return a 2×2 synthetic SN2 campaign.

    Cells: (gas | aqueous) × (q6_legacy | openff). Targets mimic the
    canonical SN2 reference values (gas ~ 14 kcal/mol, aqueous ~ 26 kcal/mol).
    """
    return {
        ("gas", "q6_legacy"): synthetic_cell(
            barrier_kcal_mol=14.0, n_replicas=n_replicas, base_seed=1
        ),
        ("gas", "openff"): synthetic_cell(
            barrier_kcal_mol=13.2, n_replicas=n_replicas, base_seed=2
        ),
        ("aqueous", "q6_legacy"): synthetic_cell(
            barrier_kcal_mol=26.4, n_replicas=n_replicas, base_seed=3
        ),
        ("aqueous", "openff"): synthetic_cell(
            barrier_kcal_mol=25.1, n_replicas=n_replicas, base_seed=4
        ),
    }


__all__ = [
    "build_synthetic_sn2_campaign",
    "synthetic_cell",
]
