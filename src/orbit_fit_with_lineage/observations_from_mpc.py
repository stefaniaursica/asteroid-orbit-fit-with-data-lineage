# -*- coding: utf-8 -*-
"""
observations_from_mpc.py
========================

    THE OBSERVATIONS, AS THE WORLD'S TELESCOPES REPORTED THEM
    ---------------------------------------------------------
    The Minor Planet Center (MPC, https://www.minorplanetcenter.net) of
    the International Astronomical Union collects every reported position
    of every asteroid, from every observatory. This file fetches the
    positions of one asteroid through the interface that Tudat provides
    for that purpose, keeps the ones inside a span of time, and turns
    them into the form the fit needs.

    Each observatory is known to the MPC by a code of three characters,
    such as 568 for Mauna Kea. That code is the label under which the
    information budget later groups the observations.

    Tudat prepares the observations in two ways before the fit, both
    switched on here and noted in the lineage record:

        weights        every observation receives the error that its
                       observatory, its year and its star catalogue make
                       plausible, after Veres et al. 2017 (Icarus 296)
        debiasing      known regional errors of older star catalogues are
                       removed, after Eggl et al. 2020 (Icarus 339)

    Tudat places every observatory on the Earth from the list of the MPC.
    An observatory for which that list gives no longitude has no fixed
    place on the Earth: a spacecraft, or an observer who moves. Its
    observations are left out, as in the Tudat example, because using
    them would need the path of that spacecraft or observer. This file
    counts them per observatory, so that the printout can say where
    every observation of the span went.

Author : Stefania Ursica
Year   : 2026
"""

import datetime
import warnings

import pandas
from tudatpy.data.mpc import BatchMPC

PREPARATION_OF_OBSERVATIONS = {
    "weights": "Veres et al. 2017, as applied by Tudat (apply_weights_VFCC17 = True)",
    "debiasing_of_star_catalogues": "Eggl et al. 2020, as applied by Tudat (apply_star_catalog_debias = True)",
    "observations_without_a_place_on_earth": "left out (included_satellites = None)",
}


def download_observations(target_number, first_day, last_day):
    """
    Fetch all reported positions of one asteroid and keep those inside
    the span of time.

    Parameters
    ----------
    target_number : int
        Number of the asteroid at the Minor Planet Center, 433 for Eros.
    first_day, last_day : datetime.datetime

    Returns
    -------
    batch : tudatpy BatchMPC
        Its property "table" is a pandas table with one row per observation.
    moment_of_download : str
        Universal time at which the Minor Planet Center was asked.
    """
    moment_of_download = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    batch = BatchMPC()
    batch.get_observations([target_number])
    batch.filter(epoch_start=first_day, epoch_end=last_day)
    return batch, moment_of_download


def names_of_observatories(batch):
    """
    Names of the observatories of the batch, by their MPC code. An empty
    dictionary when the table of the MPC has an unexpected form; the
    codes alone are then used as labels.
    """
    try:
        table = batch.observatories_table(only_in_batch=True, exclude_space_telescopes=True)
        columns = {str(column).lower(): column for column in table.columns}
        code_column = columns.get("code", columns.get("observatory"))
        name_column = columns.get("name")
        if code_column is None or name_column is None:
            return {}
        return {str(code).strip(): str(name).strip()
                for code, name in zip(table[code_column], table[name_column])}
    except Exception:                                   # the labels are a convenience: a failure here does not stop the run
        return {}


def observations_without_a_place_on_earth(batch):
    """
    The observations of the batch that Tudat leaves out of the fit,
    counted per observatory.

    Returns
    -------
    list of tuple (code, name, number of observations)
        One entry per observatory of the batch for which the list of the
        MPC gives no place on the Earth, the largest number first. An
        empty list when the batch holds no such observatory.
    """
    codes = [str(code) for code in batch.space_telescopes]
    if not codes:
        return []
    numbers = batch.table["observatory"].astype(str).value_counts()
    names = {}
    try:
        table = batch.observatories_table(only_in_batch=True, only_space_telescopes=True)
        names = {str(code).strip(): str(name).strip() for code, name in zip(table["Code"], table["Name"])}
    except Exception:                                   # the names are a convenience: a failure here does not stop the run
        pass
    rows = [(code, names.get(code, ""), int(numbers.get(code, 0))) for code in codes]
    return sorted(rows, key=lambda row: (-row[2], row[0]))


def as_observation_collection(batch, bodies):
    """
    Turn the batch into the observation collection of Tudat. Tudat adds
    the asteroid and every observatory of the batch to "bodies" on the way.

    While it reads its table of star catalogue corrections, Tudat 1.1
    triggers a remark of pandas about the speed of that table
    (PerformanceWarning). The remark concerns neither the observations
    nor the result and is kept off the printout.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=pandas.errors.PerformanceWarning)
        return batch.to_tudat(bodies=bodies, included_satellites=None,
                              apply_weights_VFCC17=True, apply_star_catalog_debias=True)
