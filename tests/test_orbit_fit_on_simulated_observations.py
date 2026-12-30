# -*- coding: utf-8 -*-
"""
test_orbit_fit_on_simulated_observations.py
===========================================

The fit, the information budget and the whole run, tried on simulated
observations of a path that is known. Because the truth is known, each
test can say what the right answer is.

These tests need the Tudat library. On a computer without it they are
skipped and the other tests still run. Everything here is a test of the
method: none of the numbers is a result of the project.

Author : Stefania Ursica
Year   : 2026
"""

import os

import numpy as np
import pytest

pytest.importorskip("tudatpy", reason="the Tudat library is not installed")

from orbit_fit_with_lineage import information_budget as budget          # noqa: E402
from orbit_fit_with_lineage import lineage_record as lineage             # noqa: E402
from orbit_fit_with_lineage import orbit_fit_with_tudat as tudat_fit     # noqa: E402
from orbit_fit_with_lineage import whole_run                             # noqa: E402

YEAR = tudat_fit.SECONDS_PER_JULIAN_YEAR
START = 18.0 * YEAR                                                      # the first day of 2018

# name: (altitude m, latitude rad, longitude rad, observation times)
THREE_MADE_UP_OBSERVATORIES = {
    "north": (2000.0, 0.60, 0.20, START + np.linspace(0.0, 2.0 * YEAR, 120)),
    "south": (2400.0, -0.43, -1.23, START + np.linspace(0.3 * YEAR, 1.8 * YEAR, 80)),
    "east": (1000.0, 0.35, 2.40, START + np.linspace(1.0 * YEAR, 1.1 * YEAR, 30)),
}


def fit_of_simulated_observations(error_rad):
    tudat_fit.load_ephemerides()
    bodies = tudat_fit.create_solar_system()
    settings = tudat_fit.FitSettings(iterations=5)
    bodies.create_empty_body(settings.target_name)
    for name, (altitude, latitude, longitude, _) in THREE_MADE_UP_OBSERVATORIES.items():
        tudat_fit.add_observatory(bodies, name, altitude, latitude, longitude)
    times = {name: values[3] for name, values in THREE_MADE_UP_OBSERVATORIES.items()}
    errors = {name: error_rad for name in times}
    collection = tudat_fit.simulate_observations(bodies, settings, times, errors)
    return tudat_fit.fit_orbit(bodies, collection, settings)


@pytest.fixture(scope="module")
def fit_without_errors():
    """Observations without any error: the fit must find the true path again."""
    return fit_of_simulated_observations(error_rad=0.0)


@pytest.fixture(scope="module")
def fit_with_errors():
    """Observations with an error of one microradian (0.2 arcseconds) on every angle."""
    return fit_of_simulated_observations(error_rad=1.0e-6)


def test_the_fit_finds_the_true_path_again(fit_without_errors):
    fit = fit_without_errors
    assert fit.distance_from_reference_km(fit.first_guess) > 1.0e5        # the first guess is far off
    assert fit.distance_from_reference_km(fit.estimated_state) < 1.0      # the estimate is back within 1 km
    assert np.sqrt(np.mean(fit.final_residuals ** 2)) < 1.0e-10           # nothing is left over


def test_rows_come_in_pairs_of_two_angles(fit_without_errors):
    fit = fit_without_errors
    assert fit.design_matrix.shape == (460, 6)
    assert np.array_equal(fit.observation_times[0::2], fit.observation_times[1::2])
    assert fit.observatory_of_each_row[0::2] == fit.observatory_of_each_row[1::2]
    assert {name: fit.observatory_of_each_row.count(name) for name in ("north", "south", "east")} \
        == {"north": 240, "south": 160, "east": 60}


def test_weights_mean_what_the_information_budget_assumes(fit_with_errors):
    """Formal errors computed from design matrix and weights equal those Tudat returned."""
    assert fit_with_errors.weights == pytest.approx(1.0e12)
    assert fit_with_errors.largest_disagreement_with_tudat_covariance() < 1.0e-6


def test_errors_of_the_estimate_match_its_formal_errors(fit_with_errors):
    """With honest weights the estimate lies within a few formal errors of the truth."""
    fit = fit_with_errors
    off_by = np.abs(fit.estimated_state - fit.reference_state)
    assert np.all(off_by < 5.0 * fit.formal_errors)
    assert np.sqrt(np.mean(fit.final_residuals ** 2)) == pytest.approx(1.0e-6, rel=0.15)


REFERENCE_BITS = {"north": 3.55916, "south": 1.71804, "east": 1.05456}


def test_information_budget_of_the_three_observatories(fit_without_errors):
    fit = fit_without_errors
    table = {group.label: group for group in
             budget.information_of_each_group(fit.weighted_design_matrix, fit.observatory_of_each_row)}
    assert sum(group.share_of_leverage for group in table.values()) == pytest.approx(1.0, abs=1.0e-9)
    assert table["north"].bits > table["south"].bits > table["east"].bits > 0.0
    # Regression: the values this test gave when it was written (27 December 2026).
    assert table["north"].bits == pytest.approx(REFERENCE_BITS["north"], rel=2.0e-3)
    assert table["south"].bits == pytest.approx(REFERENCE_BITS["south"], rel=2.0e-3)
    assert table["east"].bits == pytest.approx(REFERENCE_BITS["east"], rel=2.0e-3)



def test_a_more_precise_observatory_gains_information(fit_without_errors):
    """The same geometry, but the observatory "east" ten times more precise than the others."""
    fit = fit_without_errors
    labels = np.array(fit.observatory_of_each_row)
    equal = {group.label: group.bits for group in
             budget.information_of_each_group(fit.design_matrix, labels)}
    weighted = fit.design_matrix * np.where(labels == "east", 10.0, 1.0)[:, np.newaxis]
    unequal = {group.label: group.bits for group in budget.information_of_each_group(weighted, labels)}
    assert unequal["east"] > 5.0 * equal["east"]
    assert unequal["north"] < equal["north"]


def test_whole_run_writes_everything_and_the_record_verifies(tmp_path, capfd):
    folder = str(tmp_path / "method_test")
    assert whole_run.run_on_simulated_observations(folder, years=1.5, iterations=5) == 0

    # The line that Tudat writes by itself appears once, under its label, with its meaning beside it.
    printout = capfd.readouterr().out
    lines_of_tudat = [line for line in printout.splitlines() if "Maximum number of iterations reached" in line]
    assert len(lines_of_tudat) == 1 and "written by Tudat itself" in lines_of_tudat[0]
    assert "all 5 repetitions were used" in printout
    assert "the fit has settled" in printout

    record_file = os.path.join(folder, whole_run.NAME_OF_RECORD)
    record = lineage.LineageRecord.read_xml(record_file)
    assert [product.identifier for product in record.products] == [
        "observations", "model_of_the_motion", "orbit_estimate", "residuals", "information_budget",
        "figure_of_residuals", "figure_of_information_budget", "summary"]
    assert record.ancestors_of("figure_of_information_budget") == [
        "information_budget", "orbit_estimate", "observations", "model_of_the_motion"]
    assert all(state.state == lineage.STATE_UNCHANGED for state in record.verify("."))

    # One changed digit in the observations: the record must notice, down to the figures.
    observation_file = record.product("observations").file
    with open(observation_file, "a") as observations:
        observations.write("0,AAA,right ascension,0.0,1.0\n")
    states = {state.identifier: state.state for state in record.verify(".")}
    assert states["observations"] == lineage.STATE_CHANGED
    assert states["model_of_the_motion"] == lineage.STATE_UNCHANGED
    assert states["orbit_estimate"] == lineage.STATE_OUT_OF_DATE
    assert states["figure_of_information_budget"] == lineage.STATE_OUT_OF_DATE
