from __future__ import annotations

import pytest

from evbopenmm import EVBSystem


def test_two_state_linear_schedule_matches_legacy_two_state_helper() -> None:
    scalar_schedule = EVBSystem._default_two_state_lambda_schedule(
        lambda_start=0.0,
        lambda_end=1.0,
        lambda_step=0.1,
    )
    linear_schedule = EVBSystem._default_linear_lambda_schedule(
        n_states=2,
        lambda_start=0.0,
        lambda_end=1.0,
        lambda_step=0.1,
    )
    assert len(linear_schedule) == len(scalar_schedule)
    for scalar, vector in zip(scalar_schedule, linear_schedule):
        assert vector == (scalar, 1.0 - scalar)


def test_linear_schedule_for_three_states_places_intermediate_weight_at_zero() -> None:
    schedule = EVBSystem._default_linear_lambda_schedule(
        n_states=3,
        lambda_start=0.0,
        lambda_end=1.0,
        lambda_step=0.25,
    )
    assert schedule[0] == (0.0, 0.0, 1.0)
    assert schedule[-1] == (1.0, 0.0, 0.0)
    for vector in schedule:
        assert len(vector) == 3
        assert vector[1] == 0.0
        assert pytest.approx(sum(vector), rel=0.0, abs=1e-12) == 1.0


def test_linear_schedule_rejects_single_state() -> None:
    with pytest.raises(ValueError):
        EVBSystem._default_linear_lambda_schedule(
            n_states=1,
            lambda_start=0.0,
            lambda_end=1.0,
            lambda_step=0.1,
        )


def test_linear_schedule_five_states_all_intermediates_zero() -> None:
    schedule = EVBSystem._default_linear_lambda_schedule(
        n_states=5,
        lambda_start=0.0,
        lambda_end=1.0,
        lambda_step=0.5,
    )
    for vector in schedule:
        assert len(vector) == 5
        assert vector[1] == 0.0
        assert vector[2] == 0.0
        assert vector[3] == 0.0
        assert pytest.approx(sum(vector), rel=0.0, abs=1e-12) == 1.0
