# -*- coding: utf-8 -*-
"""
test_time_offsets_of_observatories.py
=====================================

The check of the reported times, tried on made up numbers for which the
right answer is known. These tests need NumPy alone: the straight line
relations of the check are the same whether the rows come from Tudat or
from a random number generator.

    made up fit       rows = design matrix x six numbers + errors, solved
                      by least squares, so that the residuals stand at
                      right angles to the design matrix, as at the end
                      of a real fit
    made up clock     one group of rows receives  apparent motion x offset

Nothing here is a result of the project.

Author : Stefania Ursica
Year   : 2026
"""

import numpy as np
import pytest

from orbit_fit_with_lineage import time_offsets_of_observatories as clock

HOUR = 3600.0
DAY = 86400.0


def made_up_fit(seed, clock_errors=None, observatories=6, nights=12, per_night=4, shared_error_of_a_night=0.0,
                long_pause_of=None, clock_error_after_the_pause=0.0):
    """
    A least squares problem with the shape of an orbit fit.

    Every observatory observes on some nights, a few times per night.
    Each observation has two rows. The apparent motion changes slowly
    with time.

    Parameters
    ----------
    clock_errors : dict of str to float, optional
        Seconds by which an observatory reports all its times too early.
    long_pause_of : str, optional
        This observatory pauses for 200 days after half of its nights,
        so that it has two periods of observation.
    clock_error_after_the_pause : float
        Seconds by which that observatory reports its times too early
        after the pause only.

    Returns
    -------
    dict with design_matrix, weights, residuals, apparent_motion, times,
    cosine_of_declination, labels, and residuals_without_clock_error:
    the residuals of the same fit if every clock were right.
    """
    generator = np.random.default_rng(seed)
    labels, times, after_the_pause = [], [], []
    for number in range(observatories):
        label = "S%02d" % number
        first_night = generator.uniform(0.0, 400.0)
        for night in range(nights):
            paused = label == long_pause_of and night >= nights // 2
            start = (first_night + 3.0 * night + generator.uniform(0.0, 0.2) + (200.0 if paused else 0.0)) * DAY
            for look in range(per_night):
                labels += [label] * 2
                times += [start + look * 0.5 * HOUR] * 2
                after_the_pause += [paused] * 2
    labels, times, after_the_pause = np.array(labels), np.array(times), np.array(after_the_pause)
    rows = labels.size
    design_matrix = generator.normal(size=(rows, 6)) * np.array([1.0, 1.0, 1.0, 50.0, 50.0, 50.0])
    weights = generator.uniform(0.5, 2.0, size=rows // 2).repeat(2)
    phase = times / (300.0 * DAY)
    apparent_motion = 0.02 * np.where(np.arange(rows) % 2 == 0, np.cos(phase) + 0.3, np.sin(phase))

    errors = generator.normal(scale=0.05, size=rows)
    if shared_error_of_a_night:
        key_of_night = np.round(times / DAY).astype(int) * 100 + np.array([int(label[1:]) for label in labels])
        night_of_each = np.unique(key_of_night, return_inverse=True)[1]
        errors += generator.normal(scale=shared_error_of_a_night, size=night_of_each.max() + 1)[night_of_each]
    observed = errors.copy()
    for label, offset in (clock_errors or {}).items():
        observed[labels == label] += apparent_motion[labels == label] * offset
    observed[after_the_pause] += apparent_motion[after_the_pause] * clock_error_after_the_pause

    def residuals_of(observations):
        root = np.sqrt(weights)
        solution, *_ = np.linalg.lstsq(design_matrix * root[:, None], observations * root, rcond=None)
        return observations - design_matrix @ solution

    return {"design_matrix": design_matrix, "weights": weights, "residuals": residuals_of(observed),
            "apparent_motion": apparent_motion, "times": times, "cosine_of_declination": np.ones(rows // 2),
            "labels": labels, "residuals_without_clock_error": residuals_of(errors)}


def check_of(fit):
    check = clock.check_reported_times(fit["design_matrix"], fit["weights"], fit["residuals"],
                                       fit["apparent_motion"], fit["times"], fit["cosine_of_declination"],
                                       fit["labels"])
    check.labels_of_the_test = fit["labels"]
    return check


def check_of_labels(check, label):
    return check.labels_of_the_test == label


# --------------------------------------------------------------------------
#  nights and periods
# --------------------------------------------------------------------------

def test_a_pause_longer_than_the_gap_starts_a_new_run():
    times = np.array([0.0, 1.0, 2.0, 30.0, 31.0, 100.0]) * HOUR
    assert list(clock.runs_between_gaps(times, 8.0 * HOUR)) == [0, 0, 0, 1, 1, 2]


def test_runs_are_numbered_in_time_even_when_the_input_is_not():
    times = np.array([100.0, 0.0, 31.0, 1.0]) * HOUR
    assert list(clock.runs_between_gaps(times, 8.0 * HOUR)) == [2, 0, 1, 0]


def test_no_observation_gives_no_run():
    assert clock.runs_between_gaps(np.array([]), 8.0 * HOUR).size == 0


# --------------------------------------------------------------------------
#  the slope and its uncertainty
# --------------------------------------------------------------------------

def test_slope_through_zero_finds_an_exact_offset():
    motion = np.array([[0.02, -0.01], [0.03, 0.00], [0.01, 0.02]])
    assert clock.slope_through_zero(12.5 * motion, motion) == pytest.approx(12.5, rel=1e-12)


def test_error_between_runs_agrees_with_the_plain_error_when_every_row_errs_alone():
    generator = np.random.default_rng(7)
    motion = generator.normal(scale=0.02, size=4000)
    residual = 5.0 * motion + generator.normal(scale=0.05, size=4000)
    runs = np.arange(4000) // 8
    plain = 0.05 / np.sqrt(np.sum(motion ** 2))
    assert clock.error_between_runs(residual, motion, runs) == pytest.approx(plain, rel=0.15)


def test_error_between_runs_grows_when_the_rows_of_a_night_share_their_error():
    generator = np.random.default_rng(8)
    motion = np.full(4000, 0.02)
    runs = np.arange(4000) // 8
    shared = generator.normal(scale=0.05, size=500)[runs]
    residual = 5.0 * motion + shared
    plain = np.std(residual - clock.slope_through_zero(residual, motion) * motion) / np.sqrt(np.sum(motion ** 2))
    assert clock.error_between_runs(residual, motion, runs) > 2.0 * plain


def test_one_run_gives_no_error_between_runs():
    assert np.isnan(clock.error_between_runs(np.ones(4), np.ones(4), np.zeros(4, dtype=int)))


# --------------------------------------------------------------------------
#  leaving a group out without a second fit
# --------------------------------------------------------------------------

def test_leaving_a_group_out_equals_a_second_fit_without_it():
    fit = made_up_fit(seed=1)
    root = np.sqrt(fit["weights"])
    weighted_design, weighted_residuals = fit["design_matrix"] * root[:, None], fit["residuals"] * root
    of_group = fit["labels"] == "S03"
    change, covariance = clock.orbit_without_a_group(weighted_design, weighted_residuals, of_group)

    second_fit, *_ = np.linalg.lstsq(weighted_design[~of_group], weighted_residuals[~of_group], rcond=None)
    assert np.allclose(change, second_fit, rtol=1e-9, atol=1e-12)
    remaining = weighted_design[~of_group]
    assert np.allclose(covariance, np.linalg.inv(remaining.T @ remaining), rtol=1e-8)


# --------------------------------------------------------------------------
#  the check as a whole
# --------------------------------------------------------------------------

def test_no_clock_error_means_no_observatory_stands_out():
    check = check_of(made_up_fit(seed=2))
    assert len(check.judged) == 6
    assert check.standing_out == []
    assert max(abs(offset.offset_in_standard_errors) for offset in check.judged) < 4.0


def test_a_clock_error_is_found_in_the_right_observatory_and_with_the_right_size():
    check = check_of(made_up_fit(seed=3, clock_errors={"S04": 15.0}))
    assert [offset.label for offset in check.standing_out] == ["S04"]
    found = check.standing_out[0]
    assert abs(found.offset_seconds - 15.0) < 3.0 * found.standard_error_seconds
    assert found.scatter_after_arcsec < 0.5 * found.scatter_before_arcsec
    assert check.offsets[0].label == "S04"                     # the one farthest from zero comes first


def test_an_observatory_is_judged_against_the_others_and_not_against_itself():
    """
    The offset measured against the orbit of all observatories is pulled
    towards zero, because the observatory has bent that orbit towards its
    own error. Against the orbit of the others the pull is gone.
    """
    fit = made_up_fit(seed=4, clock_errors={"S00": 15.0}, observatories=3)
    of_group = fit["labels"] == "S00"
    against_all = clock.slope_through_zero(fit["residuals"][of_group], fit["apparent_motion"][of_group])
    against_the_others = check_of(fit).standing_out[0].offset_seconds
    assert abs(against_the_others - 15.0) < abs(against_all - 15.0)


def test_a_period_with_the_error_and_a_period_without_it_are_told_apart():
    check = check_of(made_up_fit(seed=5, long_pause_of="S02", clock_error_after_the_pause=20.0))
    assert [offset.label for offset in check.standing_out] == ["S02"]
    periods = check.standing_out[0].periods
    assert len(periods) == 2
    assert not periods[0].stands_out
    assert periods[1].stands_out
    assert abs(periods[1].offset_seconds - 20.0) < 3.0 * periods[1].standard_error_seconds
    assert set(check.period_of_each_row[check_of_labels(check, "S02")]) == {1, 2}


def test_too_few_nights_are_not_judged():
    fit = made_up_fit(seed=6, nights=2)
    check = check_of(fit)
    assert check.judged == []
    assert all(not offset.stands_out for offset in check.offsets)
    assert check.offsets[0].nights == 2


def test_moving_the_times_back_gives_the_fit_without_the_clock_error():
    fit = made_up_fit(seed=9, clock_errors={"S01": 15.0})
    new_residuals, change = clock.fit_with_times_moved(
        fit["design_matrix"], fit["weights"], fit["residuals"], fit["apparent_motion"],
        fit["labels"] == "S01", 15.0)
    assert np.allclose(new_residuals, fit["residuals_without_clock_error"], atol=1e-10)
    assert np.linalg.norm(change) > 0.0
