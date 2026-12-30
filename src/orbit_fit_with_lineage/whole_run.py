# -*- coding: utf-8 -*-
"""
whole_run.py
============

    FROM OBSERVATIONS TO A RECORDED RESULT
    --------------------------------------
    The steps of one complete run, in the order in which they happen:

        1  observations     fetched from the Minor Planet Center, or
                            simulated for a test of the method
        2  fit              the orbit, with Tudat
        3  tables           the estimate, every residual, the information
                            of every observation and of every observatory
        4  figures          residuals; information budget
        5  lineage record   which file came from which, as XML, checked
                            against the schema and verified once

    Before the fit, the printout says where every observation of the
    span went: into the fit, or left out with the observatory that made
    it. What Tudat writes by itself is shown under a label of its own.

    Tables, figures and reports are kept apart, each in a folder named
    after its subject:

        <results>/data/observations/          <results>/figures/residuals/
        <results>/data/orbit/                 <results>/figures/information_budget/
        <results>/data/residuals/             <results>/reports/
        <results>/data/information_budget/    <results>/lineage_record_of_the_orbit_fit.xml

Author : Stefania Ursica
Year   : 2026
"""

import csv
import datetime
import os

import numpy as np

from . import __version__
from . import figures
from . import information_budget as budget
from . import lineage_record as lineage
from . import orbit_fit_with_tudat as tudat_fit
from .printing import (lines_of_a_compiled_library_collected, say_fact, say_good, say_problem,
                       say_section, say_title, say_watch, say_why)

ARCSECONDS_PER_RADIAN = 180.0 * 3600.0 / np.pi
LIBRARIES_IN_THE_RECORD = ("tudatpy", "numpy", "pandas", "astropy", "astroquery", "matplotlib")
SCHEMA_FILE = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                            "..", "..", "schema", "lineage_record.xsd"))
NAME_OF_RECORD = "lineage_record_of_the_orbit_fit.xml"
LARGEST_ACCEPTED_DISAGREEMENT_WITH_TUDAT = 1.0e-6
FIT_HAS_SETTLED_BELOW_THIS_SHARE = 0.01         # last correction of a number, as a share of its formal error
OBSERVATORIES_IN_THE_SUMMARY = 12


def approximate_date(seconds_since_j2000):
    """
    Calendar date of a time given in seconds since 1 January 2000, 12 h.
    The 69 seconds between the time scale of the ephemerides and
    universal time are ignored: good to about a minute.
    """
    moment = datetime.datetime(2000, 1, 1, 12) + datetime.timedelta(seconds=float(seconds_since_j2000))
    return moment.strftime("%Y-%m-%d %H:%M")


def residuals_on_the_sky(fit):
    """
    The residuals of every row after every repetition, in radians on the
    sky. A step in right ascension is shorter near the poles, so the
    rows of right ascension are multiplied by the cosine of the
    declination. Shape (rows, repetitions), like fit.residual_history.
    """
    if fit.observation_times.size % 2 or not np.array_equal(fit.observation_times[0::2],
                                                           fit.observation_times[1::2]):
        raise ValueError("the rows of the observation collection do not come in pairs of "
                         "right ascension and declination")
    on_sky = fit.residual_history.copy()
    on_sky[0::2, :] *= np.cos(fit.observed_angles[1::2])[:, np.newaxis]
    return on_sky


def show_lines_of_tudat(lines):
    """Show under one label what Tudat wrote by itself, line by line."""
    for line in lines:
        say_fact("written by Tudat itself", line)


def fit_and_report(bodies, collection, settings):
    """
    Run the fit, show under a label what Tudat itself wrote, and say in
    words whether the repetitions were enough.

    Tudat ends a fit after the number of repetitions it was given and
    then writes "Maximum number of iterations reached". Read alone, that
    line sounds like a failure. Whether the repetitions were enough
    shows in the last correction: each repetition moves the six numbers
    of the orbit, and when the last move is a small share of their
    formal errors, a further repetition would change nothing that the
    observations can tell.

    Returns
    -------
    OrbitFit
    """
    with lines_of_a_compiled_library_collected() as said_by_tudat:
        fit = tudat_fit.fit_orbit(bodies, collection, settings)
    show_lines_of_tudat(said_by_tudat)
    if any("Maximum number of iterations" in line for line in said_by_tudat):
        say_fact("what that line means", "all %d repetitions were used, which is how this fit is set to end"
                 % settings.iterations)
    scatter = np.sqrt(np.mean(residuals_on_the_sky(fit) ** 2, axis=0)) * ARCSECONDS_PER_RADIAN
    say_fact("scatter before each correction", ", ".join("%.4g" % value for value in scatter) + " arcseconds")
    if fit.parameter_history.shape[1] >= 2:
        last_correction = np.abs(fit.parameter_history[:, -1] - fit.parameter_history[:, -2])
        share = float(np.max(last_correction / fit.formal_errors))
        say_fact("last correction", "at most %.2g percent of the formal error of each of the six numbers"
                 % (100.0 * share))
        if share < FIT_HAS_SETTLED_BELOW_THIS_SHARE:
            say_good("the last correction was far smaller than the formal errors: the fit has settled")
        else:
            say_watch("the last correction was not small beside the formal errors: more repetitions are needed "
                      "(ITERATIONS, at the top of the run script)")
    return fit


def account_for_every_observation(counts_of_observatories_left_out, in_the_span, in_the_fit):
    """
    Say where every observation of the span went, and return the same
    account as lines for the summary.

    Parameters
    ----------
    counts_of_observatories_left_out : list of tuple (code, name, number), or None
        The observatories whose observations Tudat leaves out, with the
        number of their observations in the span. None when they could
        not be counted.
    in_the_span, in_the_fit : int
        Observations fetched for the span of time, and observations that
        entered the fit.

    Returns
    -------
    list of str
    """
    lines = ["observations in the span         %d" % in_the_span,
             "observations in the fit          %d (two angles each)" % in_the_fit]
    left_out = in_the_span - in_the_fit
    if left_out == 0:
        say_fact("left out of the fit", "none")
        return lines + ["left out of the fit              none"]

    say_fact("left out of the fit", "%d" % left_out)
    say_why("Tudat leaves out every observatory without a fixed place on the Earth in the list of the Minor "
            "Planet Center:")
    say_why("spacecraft and observers who move. Using them would need the path of each.")
    lines += ["left out of the fit              %d, from observatories without a fixed place on the Earth" % left_out,
              "                                 (spacecraft and observers who move):"]
    counted = 0
    for code, name, number in counts_of_observatories_left_out or []:
        say_fact("    observatory " + code, "%d observations   %s" % (number, name))
        lines.append("                                 %-5s %6d   %s" % (code, number, name))
        counted += number
    if counts_of_observatories_left_out is None:
        lines.append("                                 (they could not be counted per observatory in this run)")
    elif counted != left_out:
        say_watch("%d of them belong to none of these observatories and were not passed on by Tudat"
                  % (left_out - counted))
        lines.append("                                 %d of them belong to none of these observatories"
                     % (left_out - counted))
    return lines


def tables_of_the_fit(fit, names_of_observatories):
    """
    Everything that is written or drawn, computed once.

    An angular observation occupies two rows in Tudat, right ascension
    first and declination second. This function brings the two together
    again, so that one entry stands for one observation.

    Returns
    -------
    dict with the keys
        "observations"   dict of arrays, one value per observation
        "observatories"  list of dict, one per observatory, most informative first
        "scatter"        root mean square of the residuals on the sky at each
                         repetition, in arcseconds
    """
    on_sky = residuals_on_the_sky(fit)
    times = fit.observation_times
    observatories = np.array(fit.observatory_of_each_row)
    to_sky = np.cos(fit.observed_angles[1::2])       # a step in right ascension is shorter near the poles
    scatter = np.sqrt(np.mean(on_sky ** 2, axis=0)) * ARCSECONDS_PER_RADIAN

    orthonormal = budget.orthonormal_factor(fit.weighted_design_matrix)
    leverage = budget.leverage_of_each_row(orthonormal)
    first, second = orthonormal[0::2], orthonormal[1::2]
    shared = np.einsum("ij,ij->i", first, second)
    remaining = (1.0 - leverage[0::2]) * (1.0 - leverage[1::2]) - shared ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        bits_of_observation = np.where(remaining > 0.0, -0.5 * np.log2(remaining), np.inf)

    with np.errstate(divide="ignore"):
        expected_error = 1.0 / np.sqrt(fit.weights)          # infinite for an observation given no weight
    per_observation = {
        "date": [approximate_date(moment) for moment in times[0::2]],
        "year": 2000.0 + times[0::2] / tudat_fit.SECONDS_PER_JULIAN_YEAR,
        "observatory": observatories[0::2],
        "residual_right_ascension_arcsec": on_sky[0::2, -1] * ARCSECONDS_PER_RADIAN,
        "residual_declination_arcsec": on_sky[1::2, -1] * ARCSECONDS_PER_RADIAN,
        "expected_error_right_ascension_arcsec": expected_error[0::2] * to_sky * ARCSECONDS_PER_RADIAN,
        "expected_error_declination_arcsec": expected_error[1::2] * ARCSECONDS_PER_RADIAN,
        "leverage": leverage[0::2] + leverage[1::2],
        "bits": bits_of_observation,
    }

    per_observatory = []
    for group in budget.information_of_each_group(fit.weighted_design_matrix, observatories):
        of_group = per_observation["observatory"] == group.label
        squares = (per_observation["residual_right_ascension_arcsec"][of_group] ** 2
                   + per_observation["residual_declination_arcsec"][of_group] ** 2)
        per_observatory.append({
            "code": group.label,
            "name": names_of_observatories.get(group.label, ""),
            "observations": group.number_of_rows // 2,
            "bits": group.bits,
            "bits_per_observation": group.bits / (group.number_of_rows // 2),
            "share_of_leverage_percent": 100.0 * group.share_of_leverage,
            "scatter_of_residuals_arcsec": float(np.sqrt(np.mean(squares) / 2.0)),
        })
    return {"observations": per_observation, "observatories": per_observatory, "scatter": scatter}


def _write_csv(file_name, header, rows):
    os.makedirs(os.path.dirname(file_name), exist_ok=True)
    with open(file_name, "w", newline="") as table:
        writer = csv.writer(table)
        writer.writerow(header)
        writer.writerows(rows)
    say_fact("table written", file_name)
    return file_name


def write_products(fit, settings, names_of_observatories, results_folder, description,
                   observation_products, parameters_of_observations, account_of_observations=None):
    """
    Write tables, figures, the summary and the lineage record of one fit.

    Parameters
    ----------
    fit : OrbitFit
    settings : FitSettings
    names_of_observatories : dict of str to str
    results_folder : str
        Folder below the top folder of the project.
    description : str
        One line for the figures: target, span of time, source.
    observation_products : list of tuple (identifier, kind, description, file name)
        Files with the observations, already written, for the record.
    parameters_of_observations : dict
        How the observations were obtained, for the record.
    account_of_observations : list of str, optional
        Lines for the summary that say where every observation of the
        span went, from account_for_every_observation.

    Returns
    -------
    record : LineageRecord
    record_file : str
    """
    tables = tables_of_the_fit(fit, names_of_observatories)
    per_observation, per_observatory = tables["observations"], tables["observatories"]
    data, figure_folder = os.path.join(results_folder, "data"), os.path.join(results_folder, "figures")

    # ---- a check of conventions before anything is written -----------------
    say_section("Check: the weights mean what this project assumes")
    disagreement = fit.largest_disagreement_with_tudat_covariance()
    say_why("The formal errors computed here from design matrix and weights must equal those of Tudat.")
    say_fact("largest relative difference", "%.2e (accepted up to %.0e)"
             % (disagreement, LARGEST_ACCEPTED_DISAGREEMENT_WITH_TUDAT))
    if disagreement > LARGEST_ACCEPTED_DISAGREEMENT_WITH_TUDAT:
        say_problem("The two disagree, so the information budget would rest on a wrong convention.")
        raise ArithmeticError("covariance of this project and of Tudat disagree by %.3e" % disagreement)
    say_good("both agree, the information budget rests on the same weights as the fit")

    # ---- tables --------------------------------------------------------------
    say_section("Step 3 of 5: tables")
    units = ("m", "m", "m", "m/s", "m/s", "m/s")
    orbit_file = _write_csv(
        os.path.join(data, "orbit", "estimated_state_and_its_uncertainty.csv"),
        ["parameter", "unit", "state_of_the_spice_ephemeris", "first_guess", "estimate",
         "formal_error", "estimate_minus_ephemeris"]
        + ["value_after_repetition_%d" % number for number in range(1, fit.parameter_history.shape[1])],
        [[name, unit, repr(float(fit.reference_state[index])), repr(float(fit.first_guess[index])),
          repr(float(fit.estimated_state[index])), repr(float(fit.formal_errors[index])),
          repr(float(fit.estimated_state[index] - fit.reference_state[index]))]
         + [repr(float(value)) for value in fit.parameter_history[index, 1:]]
         for index, (name, unit) in enumerate(zip(tudat_fit.NAMES_OF_PARAMETERS, units))])

    residual_file = _write_csv(
        os.path.join(data, "residuals", "residual_and_information_of_every_observation.csv"),
        ["date_approximate_utc", "year", "observatory_code",
         "residual_right_ascension_on_the_sky_arcsec", "residual_declination_arcsec",
         "expected_error_right_ascension_on_the_sky_arcsec", "expected_error_declination_arcsec",
         "leverage_of_both_angles", "information_bits"],
        [[per_observation["date"][index], "%.6f" % per_observation["year"][index],
          per_observation["observatory"][index],
          "%.5f" % per_observation["residual_right_ascension_arcsec"][index],
          "%.5f" % per_observation["residual_declination_arcsec"][index],
          "%.5f" % per_observation["expected_error_right_ascension_arcsec"][index],
          "%.5f" % per_observation["expected_error_declination_arcsec"][index],
          "%.8f" % per_observation["leverage"][index], "%.8f" % per_observation["bits"][index]]
         for index in range(len(per_observation["date"]))])

    budget_file = _write_csv(
        os.path.join(data, "information_budget", "information_budget_per_observatory.csv"),
        ["observatory_code", "observatory_name", "observations_in_the_fit", "information_bits",
         "information_bits_per_observation", "share_of_leverage_percent",
         "scatter_of_residuals_arcsec"],
        [[row["code"], row["name"], row["observations"], "%.6f" % row["bits"],
          "%.8f" % row["bits_per_observation"], "%.4f" % row["share_of_leverage_percent"],
          "%.5f" % row["scatter_of_residuals_arcsec"]] for row in per_observatory])

    # ---- figures -------------------------------------------------------------
    say_section("Step 4 of 5: figures")
    residual_figure, _ = figures.draw_residuals(
        os.path.join(figure_folder, "residuals"), description, tables["scatter"],
        per_observation["year"], per_observation["residual_right_ascension_arcsec"],
        per_observation["residual_declination_arcsec"])
    budget_figure, _ = figures.draw_information_budget(
        os.path.join(figure_folder, "information_budget"), description, per_observatory)

    # ---- summary -------------------------------------------------------------
    say_section("Summary")
    number_of_observations = len(per_observation["date"])
    position_error_km = float(np.linalg.norm(fit.formal_errors[0:3]) / 1000.0)
    lines = [
        "Orbit fit with data lineage: summary of one run",
        "===============================================",
        "",
        description,
        "",
    ] + (account_of_observations
         or ["observations in the fit          %d (two angles each)" % number_of_observations]) + [
        "observatories in the fit         %d" % len(per_observatory),
        "first and last observation       %s and %s (universal time, in the fit)"
        % (per_observation["date"][int(np.argmin(per_observation["year"]))],
           per_observation["date"][int(np.argmax(per_observation["year"]))]),
        "state estimated at               %s (start of the computed path)" % approximate_date(fit.epoch_of_state),
        "repetitions of the fit           %d" % fit.residual_history.shape[1],
        "",
        "scatter of the residuals on the sky at each repetition, the first value for the first guess (arcseconds):",
        "    " + "   ".join("%.4g" % value for value in tables["scatter"]),
        "",
        "first guess, distance from the SPICE ephemeris     %.1f km" % fit.distance_from_reference_km(fit.first_guess),
        "estimate, distance from the SPICE ephemeris        %.2f km" % fit.distance_from_reference_km(fit.estimated_state),
        "formal error of the position (all three axes)      %.2f km" % position_error_km,
        "formal error of the velocity (all three axes)      %.4f mm/s"
        % float(np.linalg.norm(fit.formal_errors[3:6]) * 1000.0),
        "check of the weights against the covariance of Tudat: largest relative difference %.2e" % disagreement,
        "",
        "the most informative observatories (bits: how many times the volume of the uncertainty",
        "of the orbit would double without the observatory; shares of leverage add up to 100 percent):",
        "",
        "    code   observations        bits   bits per observation   share of leverage   name",
    ]
    for row in per_observatory[:OBSERVATORIES_IN_THE_SUMMARY]:
        lines.append("    %-5s  %12d  %10.3f  %21.5f  %16.2f %%   %s"
                     % (row["code"], row["observations"], row["bits"], row["bits_per_observation"],
                        row["share_of_leverage_percent"], row["name"]))
    ten_percent = max(1, len(per_observatory) // 10)
    lines += ["",
              "the most informative tenth of the observatories (%d of %d) holds %.1f percent of the"
              % (ten_percent, len(per_observatory),
                 sum(row["share_of_leverage_percent"] for row in per_observatory[:ten_percent])),
              "leverage with %.1f percent of the observations"
              % (100.0 * sum(row["observations"] for row in per_observatory[:ten_percent])
                 / number_of_observations)]
    summary_file = os.path.join(results_folder, "reports", "summary_of_the_orbit_fit.txt")
    os.makedirs(os.path.dirname(summary_file), exist_ok=True)
    with open(summary_file, "w") as summary:
        summary.write("\n".join(lines) + "\n")
    for line in lines[3:]:
        print("      " + line)
    say_fact("summary written", summary_file)

    # ---- lineage record ------------------------------------------------------
    say_section("Step 5 of 5: lineage record")
    say_why("Every file above, with its fingerprint and with what it was derived from.")
    record = lineage.LineageRecord(
        title=description,
        software=dict(lineage.versions_of_software(LIBRARIES_IN_THE_RECORD),
                      orbit_fit_with_lineage=__version__))
    identifiers_of_observations = []
    for identifier, kind, text, file_name in observation_products:
        record.add_file_product(identifier, kind, text, file_name,
                                parameters=parameters_of_observations if not identifiers_of_observations else None)
        identifiers_of_observations.append(identifier)
    record.add_settings_product(
        "model_of_the_motion", "settings",
        "Forces, integrator and first guess of the fit, as passed to Tudat.", settings.as_parameters())
    record.add_file_product(
        "orbit_estimate", "orbit estimate",
        "Position and velocity of the asteroid at the start of the computed path, with formal errors.",
        orbit_file, derived_from=identifiers_of_observations + ["model_of_the_motion"],
        parameters={"observations": number_of_observations,
                    "scatter_of_residuals_arcsec": "%.4f" % tables["scatter"][-1]})
    record.add_file_product(
        "residuals", "table of residuals",
        "Observed minus computed position, leverage and information of every observation.",
        residual_file, derived_from=["orbit_estimate"] + identifiers_of_observations)
    record.add_file_product(
        "information_budget", "information budget",
        "Bits of information and share of leverage of every observatory.",
        budget_file, derived_from=["orbit_estimate"] + identifiers_of_observations)
    record.add_file_product("figure_of_residuals", "figure", "Convergence of the fit and final residuals.",
                            residual_figure, derived_from=["residuals"])
    record.add_file_product("figure_of_information_budget", "figure",
                            "The most informative observatories; information against number of observations.",
                            budget_figure, derived_from=["information_budget"])
    record.add_file_product("summary", "report", "The main numbers of the run in words.", summary_file,
                            derived_from=["orbit_estimate", "information_budget"])
    record_file = os.path.join(results_folder, NAME_OF_RECORD)
    record.write_xml(record_file)
    say_fact("record written", record_file)
    say_fact("products in the record", "%d" % len(record.products))
    report_schema_check(record_file)
    return record, record_file


def report_schema_check(record_file):
    """Check the record against the schema and say what came of it. Returns True, False or None."""
    if not os.path.exists(SCHEMA_FILE):
        say_watch("the schema file was not found beside the source code, so the form was not checked")
        return None
    verdict, message = lineage.check_against_schema(record_file, SCHEMA_FILE)
    if verdict is True:
        say_good("the record has the form that schema/lineage_record.xsd states")
    elif verdict is False:
        say_problem("the record breaks a rule of the schema: " + message)
    else:
        say_watch(message)
    return verdict


def verify_record(record_file):
    """
    Read a lineage record and compare every product with the files on
    disk. Prints one line per product. Returns True when everything is
    as recorded and the record has the form of the schema.
    """
    say_title("Verification of " + record_file)
    record = lineage.LineageRecord.read_xml(record_file)
    say_fact("title", record.title)
    say_fact("created", record.created)
    say_fact("software", ", ".join("%s %s" % pair for pair in record.software.items()))
    say_section("Form of the record")
    schema_is_fine = report_schema_check(record_file) is not False
    say_section("Every product against the files on disk")
    everything_as_recorded = True
    for state in record.verify("."):
        text = "%-32s %s" % (state.identifier, state.reason)
        if state.state == lineage.STATE_UNCHANGED:
            say_good(text)
        else:
            everything_as_recorded = False
            say_problem("%s: %s" % (state.state, text))
    say_section("Verdict")
    if everything_as_recorded and schema_is_fine:
        say_good("every product is as recorded, so every result still follows from its inputs")
    else:
        say_problem("at least one product is no longer as recorded; the lines above say which")
    return everything_as_recorded and schema_is_fine


# --------------------------------------------------------------------------
#  Run 1: real observations of the Minor Planet Center
# --------------------------------------------------------------------------

def run_on_real_observations(target_number, first_day, last_day, iterations, results_folder,
                             target_name=""):
    """
    The whole run on the reported positions of one asteroid. The name of
    the asteroid, when given, stands beside its number in titles.
    Returns 0 on success.
    """
    from . import observations_from_mpc as mpc          # needs the internet, so it is loaded only here

    span = "%s to %s" % (first_day.strftime("%-d %B %Y"), last_day.strftime("%-d %B %Y"))
    description = ("Asteroid (%d)%s, positions reported to the Minor Planet Center, %s"
                   % (target_number, " " + target_name if target_name else "", span))
    say_title("Orbit fit with data lineage: " + description)

    say_section("Step 1 of 5: observations from the Minor Planet Center")
    say_why("All reported positions of the asteroid are fetched, and those inside the span of time are kept.")
    said_by_tudat = []
    try:
        with lines_of_a_compiled_library_collected() as said_by_tudat:
            batch, moment_of_download = mpc.download_observations(target_number, first_day, last_day)
            table = batch.table
    except Exception as reason:                         # no internet, no answer, or no such asteroid
        show_lines_of_tudat(said_by_tudat)
        say_problem("The observations could not be fetched from the Minor Planet Center.")
        say_fact("what the attempt reported", "%s: %s" % (type(reason).__name__, reason))
        say_why("The run needs the internet. With a connection, the same command can simply be given again.")
        return 1
    show_lines_of_tudat(said_by_tudat)
    say_fact("observations in the span", "%d" % len(table))
    if len(table) == 0:
        say_problem("The Minor Planet Center holds no observation of asteroid (%d) between these two days."
                    % target_number)
        return 1
    observation_folder = os.path.join(results_folder, "data", "observations")
    os.makedirs(observation_folder, exist_ok=True)
    observation_file = os.path.join(
        observation_folder, "positions_of_asteroid_%d_reported_to_the_minor_planet_center.csv" % target_number)
    table.to_csv(observation_file, index=False)
    say_fact("table written", observation_file)
    observation_products = [("observations", "observation table",
                             "Every position of the asteroid reported to the Minor Planet Center "
                             "inside the span of time, as returned by the interface of Tudat.",
                             observation_file)]
    try:
        observatory_file = os.path.join(observation_folder, "observatories_that_reported_these_positions.csv")
        batch.observatories_table(only_in_batch=True).to_csv(observatory_file, index=False)
        say_fact("table written", observatory_file)
        observation_products.append(("observatories", "table of observatories",
                                     "Code, name and number of observations of every observatory in the batch.",
                                     observatory_file))
    except Exception as reason:                         # a convenience table: a failure here does not stop the run
        say_watch("the table of observatories could not be written: %s" % reason)

    say_section("Step 2 of 5: the fit, with Tudat")
    say_why("Sun, planets and Moon pull on the asteroid. The starting position and velocity are corrected "
            "%d times." % iterations)
    tudat_fit.load_ephemerides()
    bodies = tudat_fit.create_solar_system()
    with lines_of_a_compiled_library_collected() as said_by_tudat:
        collection = mpc.as_observation_collection(batch, bodies)
    show_lines_of_tudat(said_by_tudat)
    settings = tudat_fit.FitSettings(target_name=str(batch.MPC_objects[0]),
                                     spice_identifier=str(2000000 + int(target_number)),
                                     iterations=iterations)
    fit = fit_and_report(bodies, collection, settings)
    in_the_fit = fit.design_matrix.shape[0] // 2
    say_fact("observations in the fit", "%d (two angles each, %d rows)" % (in_the_fit, fit.design_matrix.shape[0]))
    try:
        left_out = mpc.observations_without_a_place_on_earth(batch)
    except Exception as reason:                         # the account is a service: a failure here does not stop the run
        left_out = None
        say_watch("the observations left out could not be counted per observatory: %s" % reason)
    account = account_for_every_observation(left_out, len(table), in_the_fit)
    say_fact("first guess off by", "%.1f km from the SPICE ephemeris"
             % fit.distance_from_reference_km(fit.first_guess))
    say_fact("estimate off by", "%.2f km from the SPICE ephemeris"
             % fit.distance_from_reference_km(fit.estimated_state))

    parameters = {"source": "Minor Planet Center, through tudatpy.data.mpc.BatchMPC",
                  "target_number": target_number,
                  "first_day": first_day.strftime("%Y-%m-%d"), "last_day": last_day.strftime("%Y-%m-%d"),
                  "moment_of_download_utc": moment_of_download,
                  "observations_in_the_span": len(table)}
    parameters.update(mpc.PREPARATION_OF_OBSERVATIONS)
    record, record_file = write_products(fit, settings, mpc.names_of_observatories(batch), results_folder,
                                         description, observation_products, parameters,
                                         account_of_observations=account)
    return 0 if verify_record(record_file) else 1


# --------------------------------------------------------------------------
#  Run 2: a test of the method on simulated observations
# --------------------------------------------------------------------------

# name, altitude (m), latitude (deg), longitude (deg), observations,
# start and end of its series (fraction of the span), error of one angle (arcseconds)
MADE_UP_OBSERVATORIES = (
    ("AAA", 2100.0, 28.8, -17.9, 400, 0.00, 1.00, 0.50),
    ("BBB", 2400.0, -24.6, -70.4, 250, 0.05, 0.95, 0.30),
    ("CCC", 4200.0, 19.8, -155.5, 40, 0.40, 0.45, 0.05),
    ("DDD", 100.0, 52.4, 13.1, 600, 0.10, 0.90, 1.00),
    ("EEE", 1100.0, -31.3, 149.1, 120, 0.50, 1.00, 0.40),
    ("FFF", 2800.0, 31.7, -110.9, 15, 0.00, 0.02, 0.10),
    ("GGG", 600.0, 43.9, 5.7, 180, 0.20, 0.60, 0.80),
    ("HHH", 1700.0, -32.4, 20.8, 60, 0.70, 0.75, 0.20),
)
NAMES_OF_MADE_UP_OBSERVATORIES = {
    "AAA": "made up: long series, middling", "BBB": "made up: long series, good",
    "CCC": "made up: short series, very precise", "DDD": "made up: many observations, coarse",
    "EEE": "made up: second half only", "FFF": "made up: a few early ones, precise",
    "GGG": "made up: middle years", "HHH": "made up: one short campaign",
}


def run_on_simulated_observations(results_folder, years=2.5, iterations=5, error_scale=1.0):
    """
    A test of the method: eight made up observatories observe an asteroid
    whose true path is known, then the whole run is applied. Because the
    truth is known, the printout can say how far the estimate is from it.
    Nothing written by this run is a result of the project. Returns 0 on success.
    """
    description = "METHOD TEST with simulated observations of a known path, eight made up observatories"
    say_title("Orbit fit with data lineage: " + description)

    say_section("Step 1 of 5: simulated observations")
    say_why("The asteroid starts on the SPICE ephemeris of (433) Eros and moves by the model of the fit.")
    tudat_fit.load_ephemerides()
    bodies = tudat_fit.create_solar_system()
    settings = tudat_fit.FitSettings(iterations=iterations)
    bodies.create_empty_body(settings.target_name)
    start = 18.0 * tudat_fit.SECONDS_PER_JULIAN_YEAR
    span = years * tudat_fit.SECONDS_PER_JULIAN_YEAR
    times, errors = {}, {}
    for name, altitude, latitude, longitude, count, begin, end, error_arcsec in MADE_UP_OBSERVATORIES:
        tudat_fit.add_observatory(bodies, name, altitude, np.radians(latitude), np.radians(longitude))
        times[name] = start + span * np.linspace(begin, end, count)
        errors[name] = error_scale * error_arcsec / ARCSECONDS_PER_RADIAN
    collection = tudat_fit.simulate_observations(bodies, settings, times, errors)
    say_fact("observations simulated", "%d from %d observatories"
             % (len(collection.concatenated_times) // 2, len(times)))

    observation_folder = os.path.join(results_folder, "data", "observations")
    observation_file = _write_csv(
        os.path.join(observation_folder, "simulated_positions_for_the_method_test.csv"),
        ["seconds_since_j2000", "observatory", "angle", "simulated_value_rad", "weight_per_rad_squared"],
        [[repr(float(moment)), observatory, "right ascension" if index % 2 == 0 else "declination",
          repr(float(value)), repr(float(weight))]
         for index, (moment, observatory, value, weight) in enumerate(zip(
             collection.concatenated_times, tudat_fit.observatory_of_each_row(collection),
             collection.concatenated_observations, collection.concatenated_weights))])

    say_section("Step 2 of 5: the fit, with Tudat")
    fit = fit_and_report(bodies, collection, settings)
    say_fact("first guess off by", "%.1f km from the true path" % fit.distance_from_reference_km(fit.first_guess))
    say_fact("estimate off by", "%.3f km from the true path" % fit.distance_from_reference_km(fit.estimated_state))
    say_fact("formal error of the position", "%.3f km" % (np.linalg.norm(fit.formal_errors[0:3]) / 1000.0))

    parameters = {"source": "simulated with Tudat for a test of the method",
                  "observatories": ", ".join(times), "years": years, "error_scale": error_scale}
    record, record_file = write_products(
        fit, settings, NAMES_OF_MADE_UP_OBSERVATORIES, results_folder, description,
        [("observations", "simulated observation table",
          "Simulated angles of a known path, for a test of the method only.", observation_file)],
        parameters)
    return 0 if verify_record(record_file) else 1
