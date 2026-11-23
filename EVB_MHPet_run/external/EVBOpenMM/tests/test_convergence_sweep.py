"""Regression tests for convergence-sweep tooling."""
from __future__ import annotations

import math

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

from evbopenmm.analysis.convergence_sweep import (  # noqa: E402
    ConvergenceSweepRecord,
    SEMvsReplicateCountRecord,
    plot_convergence_sweep,
    plot_sem_vs_replicate_count,
    run_convergence_sweep,
    sem_vs_replicate_count,
)


@pytest.fixture(autouse=True)
def _close_figs_between_tests():
    yield
    plt.close("all")


# --------------------------------------------------------------------- record

def test_sweep_record_means_stds_sems_from_replica_values():
    record = ConvergenceSweepRecord(
        x_label="t_sample (ps)",
        x_values=(10.0, 100.0),
        observable_label=r"$\Delta G^{\ddagger}$ (kcal/mol)",
        replica_values_per_point=(
            (1.0, 2.0, 3.0),   # mean=2, std(ddof=1)=1, sem=1/√3
            (0.0, 0.0, 0.0),   # mean=0, std=0, sem=0
        ),
    )
    assert record.means == pytest.approx((2.0, 0.0), abs=1e-12)
    assert record.stds == pytest.approx((1.0, 0.0), abs=1e-12)
    assert record.sems[0] == pytest.approx(1.0 / math.sqrt(3.0), rel=1e-12)
    assert record.sems[1] == pytest.approx(0.0, abs=1e-12)
    assert record.n_replicas_per_point == (3, 3)


def test_sweep_record_drops_none_values_from_statistics():
    record = ConvergenceSweepRecord(
        x_label="x",
        x_values=(0.0,),
        observable_label="y",
        replica_values_per_point=((None, 1.0, None, 3.0, 5.0),),
    )
    assert record.means == pytest.approx((3.0,), abs=1e-12)
    assert record.n_replicas_per_point == (3,)


def test_sweep_record_nan_on_single_value_point():
    """Fewer than 2 valid replicas at a point → std/sem are NaN (mean is still defined)."""
    record = ConvergenceSweepRecord(
        x_label="x",
        x_values=(0.0, 1.0),
        observable_label="y",
        replica_values_per_point=(
            (None,),
            (5.0,),
        ),
    )
    assert math.isnan(record.means[0])
    assert record.means[1] == pytest.approx(5.0, abs=1e-12)
    assert math.isnan(record.stds[1])
    assert math.isnan(record.sems[1])


def test_sweep_record_rejects_mismatched_lengths():
    with pytest.raises(ValueError, match="length"):
        ConvergenceSweepRecord(
            x_label="x",
            x_values=(0.0, 1.0),
            observable_label="y",
            replica_values_per_point=((1.0, 2.0),),  # only one point
        )


# --------------------------------------------------------------------- runner

def test_run_convergence_sweep_calls_analyze_fn_per_x_and_builds_record():
    calls: list[float] = []

    def analyze(x: float) -> list[float | None]:
        calls.append(x)
        return [x, x + 1.0, None]  # 2 valid replicas per point

    record = run_convergence_sweep(
        [1.0, 2.0, 5.0],
        analyze,
        x_label="t",
        observable_label="dG",
    )
    assert calls == [1.0, 2.0, 5.0]
    assert record.x_values == (1.0, 2.0, 5.0)
    assert record.means == pytest.approx((1.5, 2.5, 5.5), abs=1e-12)
    assert record.n_replicas_per_point == (2, 2, 2)


# --------------------------------------------------------------------- SEM-vs-N

def test_sem_vs_replicate_count_has_roughly_inverse_sqrt_scaling():
    """SEM(N) should track c/√N for a well-behaved pool. Check the ratio
    SEM(2)/SEM(max) ≈ √(max/2) within a generous tolerance."""
    rng = np.random.default_rng(123)
    pool = rng.normal(loc=10.0, scale=2.0, size=64)
    record = sem_vs_replicate_count(
        pool, n_bootstrap=2000, random_seed=0, observable_label="dG"
    )
    n_last = record.n_values[-1]
    sem_first = record.sem_values[0]
    sem_last = record.sem_values[-1]
    expected_ratio = math.sqrt(n_last / 2.0)
    observed_ratio = sem_first / sem_last
    # Accept within 20% of the √N scaling law.
    assert abs(observed_ratio - expected_ratio) / expected_ratio < 0.2


def test_sem_vs_replicate_count_is_seeded_reproducible():
    pool = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
    a = sem_vs_replicate_count(pool, random_seed=42, n_bootstrap=200)
    b = sem_vs_replicate_count(pool, random_seed=42, n_bootstrap=200)
    assert a.n_values == b.n_values
    assert a.sem_values == b.sem_values


def test_sem_vs_replicate_count_rejects_tiny_pool():
    with pytest.raises(ValueError, match="at least 2 values"):
        sem_vs_replicate_count([5.0])


def test_sem_vs_replicate_count_rejects_out_of_range_n_max():
    pool = [1.0, 2.0, 3.0]
    with pytest.raises(ValueError, match="n_max"):
        sem_vs_replicate_count(pool, n_max=1)
    with pytest.raises(ValueError, match="n_max"):
        sem_vs_replicate_count(pool, n_max=10)


def test_sem_vs_replicate_count_record_validates_parallel_lengths():
    with pytest.raises(ValueError, match="must match"):
        SEMvsReplicateCountRecord(
            n_values=(2, 3),
            sem_values=(0.1,),  # mismatched length
            observable_label="y",
        )


# --------------------------------------------------------------------- plots

def test_plot_convergence_sweep_draws_errorbar_line():
    record = ConvergenceSweepRecord(
        x_label="t",
        x_values=(1.0, 10.0, 100.0),
        observable_label="dG",
        replica_values_per_point=(
            (1.0, 2.0, 3.0),
            (1.5, 2.5, 3.5),
            (2.0, 2.2, 2.1),
        ),
    )
    ax = plot_convergence_sweep(record)
    # An errorbar call drops an ErrorbarContainer into ax.containers. The
    # container's primary line holds the plotted (x, y).
    assert len(ax.containers) == 1
    container = ax.containers[0]
    main_line = container.lines[0]  # Line2D
    x, y = main_line.get_data()
    np.testing.assert_allclose(np.asarray(x, dtype=float), (1.0, 10.0, 100.0))
    np.testing.assert_allclose(np.asarray(y, dtype=float), record.means)


def test_plot_sem_vs_replicate_count_overlays_expected_scaling():
    record = sem_vs_replicate_count(
        [1.0, 2.0, 3.0, 4.0, 5.0, 6.0], random_seed=0, n_bootstrap=100
    )
    ax = plot_sem_vs_replicate_count(record, show_expected_scaling=True)
    labels = {ln.get_label() for ln in ax.lines}
    assert "empirical" in labels
    assert any(label.startswith(r"$c /") or "sqrt" in label for label in labels)


def test_plot_sem_vs_replicate_count_without_scaling_only_draws_empirical():
    record = sem_vs_replicate_count(
        [1.0, 2.0, 3.0, 4.0, 5.0], random_seed=0, n_bootstrap=100
    )
    ax = plot_sem_vs_replicate_count(record, show_expected_scaling=False)
    assert len(ax.lines) == 1
    assert ax.lines[0].get_label() == "empirical"
