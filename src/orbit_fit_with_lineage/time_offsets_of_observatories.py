# -*- coding: utf-8 -*-
"""
time_offsets_of_observatories.py
================================

    DOES EVERY OBSERVATORY REPORT THE RIGHT TIME?
    ---------------------------------------------
    An observation is a position on the sky and a time. The asteroid
    moves, so a wrong time looks like a wrong position: the telescope
    measured where the asteroid stood, and the fit asks where it stood
    at the reported time. The difference points along the apparent
    motion and grows with its speed:

        residual  =  apparent motion  x  (true time - reported time)

    If the clock of an observatory, or its way of stamping an exposure,
    is the cause, one number fits both angles of all its observations:
    the time offset in seconds. An error of position from another cause
    does not follow the motion while the asteroid speeds up, slows down
    and turns on the sky.

    The idea is the one behind the timing campaigns of the International
    Asteroid Warning Network (Farnocchia et al. 2022), which observe a
    fast asteroid on purpose. Here it is applied to the observations
    that the fit already holds. Seismology knows the same test: a
    seismometer whose clock is wrong reports every arrival early or late
    by one constant, whatever the earthquake.

How each observatory is judged
------------------------------
    1.  Its observations are compared with the orbit that all OTHER
        observatories fix. An observatory with many observations pulls
        the fitted orbit towards its own error; the comparison with the
        orbit of the others is free of that pull. No second fit is
        needed: at the end of a least squares fit, leaving out a group
        of rows changes the six numbers by an amount that follows from
        the design matrix alone (function orbit_without_a_group).
    2.  The offset is the slope of a straight line through zero:
        residual against apparent motion, both angles together.
    3.  Its uncertainty has two parts. Observations of one night share
        their errors (same stars, same air, same exposure settings), so
        the first part comes from leaving out one night at a time and
        watching how far the offset moves (a jackknife over nights). The
        second part is what the uncertainty of the orbit of the others
        could add. Both are added in quadrature.
    4.  An observatory stands out when its offset is at least
        STANDS_OUT_ABOVE_THIS_MANY_STANDARD_ERRORS of these errors.
    5.  A clock can be wrong for a while and right afterwards. The
        observations of an observatory are therefore also split into
        periods, wherever it paused for longer than
        DAYS_WITHOUT_OBSERVATION_THAT_END_A_PERIOD, and every period is
        judged in the same way. An observatory also stands out when one
        of its periods does.

All angles in this file are on the sky: the rows of right ascension are
already multiplied by the cosine of the declination.

Author : Stefania Ursica
Year   : 2026
"""

from dataclasses import dataclass, field

import numpy as np

HOURS_WITHOUT_OBSERVATION_THAT_END_A_NIGHT = 8.0
DAYS_WITHOUT_OBSERVATION_THAT_END_A_PERIOD = 120.0
FEWEST_NIGHTS_FOR_A_JUDGEMENT = 3
STANDS_OUT_ABOVE_THIS_MANY_STANDARD_ERRORS = 5.0     # the level at which physics speaks of a discovery
SECONDS_PER_HOUR = 3600.0
SECONDS_PER_DAY = 86400.0
ARCSECONDS_PER_RADIAN = 180.0 * 3600.0 / np.pi


@dataclass
class TimeOffset:
    """
    The time offset of one group of observations.

    Attributes
    ----------
    label : str
        Code of the observatory, or a description of a period.
    observations, nights : int
    offset_seconds : float
        True time minus reported time. Positive: the asteroid was
        observed later than the reported time says.
    error_between_nights_seconds : float
        From leaving out one night at a time. Not a number when the
        group has fewer than two nights.
    error_from_the_orbit_seconds : float
        What the uncertainty of the orbit of the other observatories
        could add.
    error_if_independent_seconds : float
        The uncertainty the same observations would give if every one
        of them erred on its own. Shown for comparison only.
    scatter_before_arcsec, scatter_after_arcsec : float
        Root mean square of the residuals of the group, on the sky, as
        reported and with its times moved by the offset.
    typical_motion_arcsec_per_minute : float
        Median speed of the asteroid on the sky during the observations
        of the group.
    first_time_seconds, last_time_seconds : float
        First and last observation of the group, in seconds since J2000.
    movement_of_the_estimate_m : float
        For an observatory: how far the fitted starting position moves
        when the observatory is left out of the fit, in metres. Not a
        number for a period.
    periods : list of TimeOffset
        For an observatory: one entry per period of observation, each
        with an offset of its own. Empty for a period.
    """
    label: str
    observations: int
    nights: int
    offset_seconds: float
    error_between_nights_seconds: float
    error_from_the_orbit_seconds: float
    error_if_independent_seconds: float
    scatter_before_arcsec: float
    scatter_after_arcsec: float
    typical_motion_arcsec_per_minute: float
    first_time_seconds: float
    last_time_seconds: float
    movement_of_the_estimate_m: float = float("nan")
    periods: list = field(default_factory=list)

    @property
    def standard_error_seconds(self):
        """Both parts of the uncertainty, added in quadrature."""
        return float(np.hypot(self.error_between_nights_seconds, self.error_from_the_orbit_seconds))

    @property
    def offset_in_standard_errors(self):
        error = self.standard_error_seconds
        return float(self.offset_seconds / error) if np.isfinite(error) and error > 0.0 else float("nan")

    @property
    def can_be_judged(self):
        return self.nights >= FEWEST_NIGHTS_FOR_A_JUDGEMENT and np.isfinite(self.standard_error_seconds)

    @property
    def stands_out(self):
        """These observations, taken together, lie far from zero."""
        return bool(self.can_be_judged
                    and abs(self.offset_in_standard_errors) >= STANDS_OUT_ABOVE_THIS_MANY_STANDARD_ERRORS)

    @property
    def stands_out_somewhere(self):
        """The observatory stands out as a whole, or in one of its periods."""
        return self.stands_out or any(period.stands_out for period in self.periods)

    @property
    def farthest_from_zero_in_standard_errors(self):
        """The largest distance from zero among the whole and the periods that can be judged."""
        candidates = [abs(unit.offset_in_standard_errors) for unit in [self] + list(self.periods)
                      if unit.can_be_judged]
        return max(candidates) if candidates else float("nan")


def runs_between_gaps(times_seconds, longest_gap_seconds):
    """
    Number every observation by the run it belongs to: a new run starts
    after every pause longer than longest_gap_seconds. With a gap of
    some hours the runs are nights, with a gap of months they are
    periods of observation.

    Returns
    -------
    numpy.ndarray of int, same length as times_seconds
        0 for the earliest run, 1 for the next, in the order of the input.
    """
    times = np.asarray(times_seconds, dtype=float)
    if times.size == 0:
        return np.zeros(0, dtype=int)
    order = np.argsort(times, kind="stable")
    starts_new_run = np.concatenate([[False], np.diff(times[order]) > longest_gap_seconds])
    run_of_sorted = np.cumsum(starts_new_run)
    run_of_each = np.empty(times.size, dtype=int)
    run_of_each[order] = run_of_sorted
    return run_of_each


def slope_through_zero(residual, motion):
    """
    The time offset that fits best: the slope of the straight line
    through zero of residual against motion, by least squares.
    """
    return float(np.sum(residual * motion) / np.sum(motion * motion))


def error_between_runs(residual, motion, run_of_each_row):
    """
    Uncertainty of the slope from leaving out one run at a time.

    With K runs, the slope is computed K times, each time without one
    run. The spread of these K values, scaled by (K - 1) / K as the
    jackknife prescribes, estimates the standard error even when the
    rows of a run share their errors. Not a number for fewer than two
    runs.
    """
    runs = np.unique(run_of_each_row)
    if runs.size < 2:
        return float("nan")
    without_one = np.array([slope_through_zero(residual[run_of_each_row != run], motion[run_of_each_row != run])
                            for run in runs])
    return float(np.sqrt((runs.size - 1.0) / runs.size * np.sum((without_one - without_one.mean()) ** 2)))


def orbit_without_a_group(weighted_design_matrix, weighted_residuals, rows_of_group):
    """
    What leaving a group of rows out of the fit does, without a second fit.

    At the end of a least squares fit the weighted residuals r stand at
    right angles to every column of the weighted design matrix H. If the
    rows g are taken away, the best six numbers move by

        change  =  - inverse( H'H - Hg'Hg )  Hg' rg

    and a computed angle of any row moves by that row of the design
    matrix times the change. The fit has settled, so these straight line
    relations hold to far better than the errors of the observations.

    Parameters
    ----------
    weighted_design_matrix : numpy.ndarray, shape (rows, 6)
    weighted_residuals : numpy.ndarray, shape (rows,)
        Observed minus computed, divided by the expected error of the row.
    rows_of_group : numpy.ndarray of int or of bool

    Returns
    -------
    change : numpy.ndarray, shape (6,)
        How far the six numbers move when the group is left out.
    covariance_without : numpy.ndarray, shape (6, 6)
        Covariance of the six numbers from the remaining rows.
    """
    scale = np.linalg.norm(weighted_design_matrix, axis=0)           # the columns differ by many powers of ten
    scaled = weighted_design_matrix / scale
    of_group = scaled[rows_of_group]
    normal_without = scaled.T @ scaled - of_group.T @ of_group
    covariance_scaled = np.linalg.inv(normal_without)
    change_scaled = -covariance_scaled @ (of_group.T @ weighted_residuals[rows_of_group])
    return change_scaled / scale, covariance_scaled / np.outer(scale, scale)


def _one_offset(label, residual, motion, times, design_on_sky, covariance_of_orbit):
    """The offset of one set of observations. residual and motion: shape (observations, 2), on the sky."""
    offset = slope_through_zero(residual, motion)
    nights = runs_between_gaps(times, HOURS_WITHOUT_OBSERVATION_THAT_END_A_NIGHT * SECONDS_PER_HOUR)
    night_of_each_row = np.repeat(nights, 2)
    flat_residual, flat_motion = residual.reshape(-1), motion.reshape(-1)
    left_over = flat_residual - offset * flat_motion
    sum_of_squares_of_motion = float(np.sum(flat_motion ** 2))
    lever = flat_motion / sum_of_squares_of_motion                  # the offset is lever' residual
    from_the_orbit = float(np.sqrt(max(0.0, lever @ design_on_sky @ covariance_of_orbit @ design_on_sky.T @ lever)))
    return TimeOffset(
        label=label,
        observations=int(residual.shape[0]),
        nights=int(np.unique(nights).size),
        offset_seconds=offset,
        error_between_nights_seconds=error_between_runs(flat_residual, flat_motion, night_of_each_row),
        error_from_the_orbit_seconds=from_the_orbit,
        error_if_independent_seconds=float(np.sqrt(np.sum(left_over ** 2) / max(1, left_over.size - 1)
                                                   / sum_of_squares_of_motion)),
        scatter_before_arcsec=float(np.sqrt(np.mean(flat_residual ** 2)) * ARCSECONDS_PER_RADIAN),
        scatter_after_arcsec=float(np.sqrt(np.mean(left_over ** 2)) * ARCSECONDS_PER_RADIAN),
        typical_motion_arcsec_per_minute=float(np.median(np.hypot(motion[:, 0], motion[:, 1]))
                                               * ARCSECONDS_PER_RADIAN * 60.0),
        first_time_seconds=float(np.min(times)),
        last_time_seconds=float(np.max(times)))


@dataclass
class CheckOfReportedTimes:
    """
    Everything the check produced.

    Attributes
    ----------
    offsets : list of TimeOffset
        One per observatory, the one that lies most standard errors from
        zero first, as a whole or in one of its periods; observatories
        that cannot be judged last.
    residuals_against_the_others : numpy.ndarray, shape (rows,)
        Residual of every row against the orbit that all observatories
        except its own fix, in radians, in the convention of Tudat
        (right ascension before the cosine of the declination).
    period_of_each_row : numpy.ndarray of int, shape (rows,)
        Number of the period of observation of every row within its own
        observatory, 1 for the earliest.
    """
    offsets: list
    residuals_against_the_others: np.ndarray
    period_of_each_row: np.ndarray

    @property
    def judged(self):
        return [offset for offset in self.offsets if offset.can_be_judged]

    @property
    def standing_out(self):
        return [offset for offset in self.offsets if offset.stands_out_somewhere]


def check_reported_times(design_matrix, weights, residuals, apparent_motion, times,
                         cosine_of_declination, observatory_of_each_row):
    """
    The time offset of every observatory, each judged against the orbit
    that the others fix.

    Parameters
    ----------
    design_matrix : numpy.ndarray, shape (rows, 6)
        Without weights, as Tudat returns it.
    weights : numpy.ndarray, shape (rows,)
    residuals : numpy.ndarray, shape (rows,)
        Observed minus computed at the end of the fit, in radians, as
        Tudat returns them (right ascension before the cosine).
    apparent_motion : numpy.ndarray, shape (rows,)
        Radians per second, in the same convention.
    times : numpy.ndarray, shape (rows,)
        Seconds since J2000.
    cosine_of_declination : numpy.ndarray, shape (rows / 2,)
        One value per observation.
    observatory_of_each_row : sequence of str

    Returns
    -------
    CheckOfReportedTimes
    """
    labels = np.asarray(observatory_of_each_row)
    to_sky = np.ones(labels.size)
    to_sky[0::2] = cosine_of_declination                             # rows of right ascension
    root_of_weights = np.sqrt(weights)
    weighted_design = design_matrix * root_of_weights[:, np.newaxis]
    weighted_residuals = residuals * root_of_weights
    design_on_sky = design_matrix * to_sky[:, np.newaxis]
    motion_on_sky = apparent_motion * to_sky

    offsets = []
    against_the_others = np.array(residuals, dtype=float)
    period_of_each_row = np.ones(labels.size, dtype=int)
    for label in sorted(set(labels)):
        rows = np.flatnonzero(labels == label)
        change, covariance_without = orbit_without_a_group(weighted_design, weighted_residuals, rows)
        against_the_others[rows] = residuals[rows] - design_matrix[rows] @ change
        residual = (against_the_others[rows] * to_sky[rows]).reshape(-1, 2)
        motion = motion_on_sky[rows].reshape(-1, 2)
        moments = times[rows][0::2]
        period_of_each = runs_between_gaps(moments, DAYS_WITHOUT_OBSERVATION_THAT_END_A_PERIOD * SECONDS_PER_DAY)
        period_of_each_row[rows] = np.repeat(period_of_each, 2) + 1
        offset = _one_offset(str(label), residual, motion, moments, design_on_sky[rows], covariance_without)
        offset.movement_of_the_estimate_m = float(np.linalg.norm(change[0:3]))
        for period in np.unique(period_of_each):
            chosen = period_of_each == period
            offset.periods.append(_one_offset(
                "%s, period %d" % (label, period + 1), residual[chosen], motion[chosen], moments[chosen],
                design_on_sky[rows][np.repeat(chosen, 2)], covariance_without))
        offsets.append(offset)

    def rank(offset):
        if not offset.can_be_judged:
            return (1, 0.0, offset.label)
        return (0, -offset.farthest_from_zero_in_standard_errors, offset.label)
    return CheckOfReportedTimes(offsets=sorted(offsets, key=rank),
                                residuals_against_the_others=against_the_others,
                                period_of_each_row=period_of_each_row)


def fit_with_times_moved(design_matrix, weights, residuals, apparent_motion, rows_to_move, offset_seconds):
    """
    What the fit would give if the reported times of some rows were moved
    by offset_seconds, again without a second fit.

    Moving a reported time by the offset changes the computed angle of
    that row by apparent motion times offset. The six numbers then settle
    anew by one least squares step.

    Parameters
    ----------
    design_matrix, weights, residuals, apparent_motion : numpy.ndarray
        As in time_offset_of_each_observatory.
    rows_to_move : numpy.ndarray of int or of bool
    offset_seconds : float

    Returns
    -------
    new_residuals : numpy.ndarray, shape (rows,)
        Radians, in the convention of the input.
    change : numpy.ndarray, shape (6,)
        How far the six numbers move.
    """
    moved = np.array(residuals, dtype=float)
    moved[rows_to_move] -= apparent_motion[rows_to_move] * offset_seconds
    root_of_weights = np.sqrt(weights)
    weighted_design = design_matrix * root_of_weights[:, np.newaxis]
    scale = np.linalg.norm(weighted_design, axis=0)
    change_scaled, *_ = np.linalg.lstsq(weighted_design / scale, moved * root_of_weights, rcond=None)
    change = change_scaled / scale
    return moved - design_matrix @ change, change
