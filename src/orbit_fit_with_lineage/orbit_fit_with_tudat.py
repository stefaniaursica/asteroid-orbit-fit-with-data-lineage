# -*- coding: utf-8 -*-
"""
orbit_fit_with_tudat.py
=======================

    FROM ANGLES ON THE SKY TO AN ORBIT
    ----------------------------------
    A telescope measures where an asteroid stands among the stars at one
    moment: two angles, right ascension and declination. Thousands of
    such measurements from many observatories over several years fix the
    path of the asteroid. The fit asks: which position and velocity at
    one starting moment, carried forward by the laws of motion, pass
    closest to all measured angles?

    The numerical work is done by Tudat, the astrodynamics library of
    Delft University of Technology (https://docs.tudat.space). The set-up
    of the fit follows its published example "Estimation with MPC":
    https://docs.tudat.space/en/latest/examples/estimation/estimation_with_mpc.html
    The same bodies, the same forces, the same integrator and the same
    perturbed first guess are used here, so that the result can be
    compared with the example. What this project adds lies around the
    fit: the record of its lineage and the information budget.

The model of the motion
-----------------------
    The asteroid feels the gravity of the Sun, the eight planets and the
    Moon, each taken as a point mass, and the correction of general
    relativity for the Sun (Schwarzschild term). Its path is integrated
    with a Runge-Kutta-Fehlberg 7(8) scheme at a fixed step. The planets
    move as the SPICE ephemerides of NASA say.

The fit
-------
    Weighted least squares, repeated a fixed number of times: carry the
    current guess forward, compare with every observation, and correct
    the six starting numbers by the amount that reduces the differences
    most. Tudat also returns the design matrix: for every measured angle,
    how much it would change per unit change of each starting number.
    The information budget is computed from that matrix.

The apparent motion
-------------------
    After the fit, the computed angle of every observation is taken once
    more, one minute before and one minute after the reported time. The
    difference tells how fast the asteroid moved on the sky as seen from
    that observatory at that moment. The check of the reported times
    (time_offsets_of_observatories.py) rests on this motion.

Author : Stefania Ursica
Year   : 2026
"""

from dataclasses import dataclass

import numpy as np

from .data_files_of_tudat import stop_in_plain_words_when_data_files_of_tudat_are_missing

# This look stands before the imports of Tudat on purpose: without its tables Tudat ends the
# whole Python process at import, with exit code 134 and no Python error (data_files_of_tudat.py).
stop_in_plain_words_when_data_files_of_tudat_are_missing()

from tudatpy import estimation  # noqa: E402
from tudatpy.astro import element_conversion  # noqa: E402
from tudatpy.dynamics import environment_setup, parameters_setup, propagation_setup  # noqa: E402
from tudatpy.estimation import (estimation_analysis, observable_models_setup, observations,  # noqa: E402
                                observations_setup)
from tudatpy.interface import spice  # noqa: E402

FRAME_ORIGIN = "SSB"                 # the centre of mass of the solar system
FRAME_ORIENTATION = "J2000"          # axes fixed among the stars
ATTRACTING_BODIES = ("Sun", "Mercury", "Venus", "Earth", "Moon", "Mars",
                     "Jupiter", "Saturn", "Uranus", "Neptune")
NAMES_OF_PARAMETERS = ("x", "y", "z", "vx", "vy", "vz")
SECONDS_PER_DAY = 86400.0
SECONDS_PER_JULIAN_YEAR = 365.25 * SECONDS_PER_DAY
SECONDS_AROUND_AN_OBSERVATION_FOR_ITS_MOTION = 60.0    # the computed angle is taken this long before and after


@dataclass
class FitSettings:
    """
    Everything that decides how the fit is made.

    Attributes
    ----------
    target_name : str
        Name of the asteroid inside Tudat. For observations of the Minor
        Planet Center this is its number as text, "433" for Eros.
    spice_identifier : str
        Number of the asteroid in the SPICE ephemeris file, "2000433" for
        Eros. Used twice: for the first guess, and afterwards to see how
        far the fitted starting position lies from the ephemeris.
    integration_step_seconds : float
        Fixed step of the integrator.
    time_buffer_seconds : float
        The path is computed from this long before the first observation
        to this long after the last one.
    iterations : int
        How many times the least squares correction is repeated.
    position_offset_of_first_guess_m, velocity_offset_of_first_guess_m_per_s : float
        The first guess is the ephemeris state, moved by up to these
        amounts along each axis, so that the fit has real work to do.
    seed_of_first_guess : int
        Seed of the random numbers that move the first guess.
    """
    target_name: str = "433"
    spice_identifier: str = "2000433"
    integration_step_seconds: float = 20.0 * 3600.0
    time_buffer_seconds: float = 31.0 * SECONDS_PER_DAY
    iterations: int = 6
    position_offset_of_first_guess_m: float = 1.0e9
    velocity_offset_of_first_guess_m_per_s: float = 100.0
    seed_of_first_guess: int = 1

    def as_parameters(self):
        """The settings as a dictionary of texts, for the lineage record."""
        return {
            "target_name": self.target_name,
            "spice_identifier": self.spice_identifier,
            "frame_origin": FRAME_ORIGIN,
            "frame_orientation": FRAME_ORIENTATION,
            "attracting_bodies": ", ".join(ATTRACTING_BODIES),
            "forces": "point mass gravity of every attracting body; Schwarzschild correction for the Sun",
            "integrator": "Runge-Kutta-Fehlberg 7(8), fixed step, eighth order result",
            "integration_step_seconds": repr(self.integration_step_seconds),
            "time_buffer_seconds": repr(self.time_buffer_seconds),
            "iterations": str(self.iterations),
            "position_offset_of_first_guess_m": repr(self.position_offset_of_first_guess_m),
            "velocity_offset_of_first_guess_m_per_s": repr(self.velocity_offset_of_first_guess_m_per_s),
            "seed_of_first_guess": str(self.seed_of_first_guess),
        }


@dataclass
class OrbitFit:
    """
    Everything the fit produced.

    Attributes
    ----------
    epoch_of_state : float
        Moment the six estimated numbers refer to, in seconds since J2000.
    reference_state, first_guess, estimated_state : numpy.ndarray, shape (6,)
        State of the SPICE ephemeris, the perturbed first guess, and the
        result of the fit: x, y, z in metres and vx, vy, vz in metres per
        second, relative to FRAME_ORIGIN.
    parameter_history : numpy.ndarray, shape (6, iterations + 1)
        The six numbers after each repetition.
    residual_history : numpy.ndarray, shape (rows, iterations)
        Observed minus computed angle of every row at each repetition, in
        radians. The first column belongs to the first guess; each later
        one to the numbers that the corrections before it produced. An observation has two rows: right ascension first,
        declination second.
    observation_times : numpy.ndarray, shape (rows,)
        Time of every row in seconds since J2000.
    observed_angles : numpy.ndarray, shape (rows,)
        The measured angles themselves, in radians, in the same order.
    observatory_of_each_row : list of str
        The observatory that made the measurement of every row.
    design_matrix : numpy.ndarray, shape (rows, 6)
        Change of every measured angle per unit change of each of the six
        starting numbers, without weights (radians per metre, radians per
        metre per second).
    weights : numpy.ndarray, shape (rows,)
        Weight of every row: one divided by the square of the expected
        error of that measurement, in 1 / radian squared.
    covariance, correlations : numpy.ndarray, shape (6, 6)
    formal_errors : numpy.ndarray, shape (6,)
        As returned by Tudat for the weights the observations carried.
    apparent_motion : numpy.ndarray, shape (rows,)
        How fast the computed angle of every row changes with time, as
        seen from the observatory of that row, in radians per second.
        For a row of right ascension this is the change of the right
        ascension itself, before the cosine of the declination.
    """
    epoch_of_state: float
    reference_state: np.ndarray
    first_guess: np.ndarray
    estimated_state: np.ndarray
    parameter_history: np.ndarray
    residual_history: np.ndarray
    observation_times: np.ndarray
    observed_angles: np.ndarray
    observatory_of_each_row: list
    design_matrix: np.ndarray
    weights: np.ndarray
    covariance: np.ndarray
    correlations: np.ndarray
    formal_errors: np.ndarray
    apparent_motion: np.ndarray

    @property
    def final_residuals(self):
        return self.residual_history[:, -1]

    @property
    def weighted_design_matrix(self):
        """Every row of the design matrix divided by the expected error of its measurement."""
        return self.design_matrix * np.sqrt(self.weights)[:, np.newaxis]

    def largest_disagreement_with_tudat_covariance(self):
        """
        A check of the conventions. The covariance of a weighted least
        squares fit is the inverse of H' H, with H the weighted design
        matrix. Computed here from the design matrix and the weights, its
        formal errors must equal those Tudat returned. The value returned
        is the largest relative difference among the six.
        """
        scale = np.linalg.norm(self.weighted_design_matrix, axis=0)
        scaled = self.weighted_design_matrix / scale
        errors_here = np.sqrt(np.diag(np.linalg.inv(scaled.T @ scaled))) / scale
        return float(np.max(np.abs(errors_here / self.formal_errors - 1.0)))

    def distance_from_reference_km(self, state):
        """Distance between the position part of a state and the SPICE ephemeris, in km."""
        return float(np.linalg.norm(np.asarray(state)[0:3] - self.reference_state[0:3]) / 1000.0)


def load_ephemerides():
    """Load the standard SPICE files of Tudat: planets, Moon, and 300 large asteroids."""
    spice.load_standard_kernels()


def create_solar_system():
    """
    The Sun, the planets and the Moon, with their default properties in
    Tudat, moving as the SPICE ephemerides say.
    """
    body_settings = environment_setup.get_default_body_settings(
        list(ATTRACTING_BODIES), FRAME_ORIGIN, FRAME_ORIENTATION)
    return environment_setup.create_system_of_bodies(body_settings)


def add_observatory(bodies, name, altitude_m, latitude_rad, longitude_rad):
    """Place an observatory on the Earth. Used for simulated observations only."""
    earth = bodies.get("Earth") if hasattr(bodies, "get") else bodies.get_body("Earth")
    environment_setup.add_ground_station(
        earth, name, [altitude_m, latitude_rad, longitude_rad],
        element_conversion.geodetic_position_type)


def link_between(observatory_name, target_name):
    """The light path of an angular observation: from the asteroid to one observatory."""
    links = observable_models_setup.links
    return links.LinkDefinition({
        links.receiver: links.body_reference_point_link_end_id("Earth", observatory_name),
        links.transmitter: links.body_origin_link_end_id(target_name)})


def _acceleration_models(bodies, target_name):
    acceleration = propagation_setup.acceleration
    on_the_target = {name: [acceleration.point_mass_gravity()] for name in ATTRACTING_BODIES}
    on_the_target["Sun"].append(acceleration.relativistic_correction(use_schwarzschild=True))
    return propagation_setup.create_acceleration_models(
        bodies, {target_name: on_the_target}, [target_name], [FRAME_ORIGIN])


def _propagator(bodies, settings, initial_state, epoch_start, epoch_end):
    integrator = propagation_setup.integrator.runge_kutta_fixed_step(
        settings.integration_step_seconds,
        propagation_setup.integrator.CoefficientSets.rkf_78,
        propagation_setup.integrator.OrderToIntegrate.higher)
    return propagation_setup.propagator.translational(
        central_bodies=[FRAME_ORIGIN],
        acceleration_models=_acceleration_models(bodies, settings.target_name),
        bodies_to_integrate=[settings.target_name],
        initial_states=initial_state,
        initial_time=epoch_start,
        integrator_settings=integrator,
        termination_settings=propagation_setup.propagator.time_termination(epoch_end))


def _estimator(bodies, settings, observation_settings, initial_state, epoch_start, epoch_end):
    propagator = _propagator(bodies, settings, initial_state, epoch_start, epoch_end)
    parameters = parameters_setup.create_parameter_set(
        parameters_setup.initial_states(propagator, bodies), bodies, propagator)
    return estimation_analysis.Estimator(
        bodies=bodies, estimated_parameters=parameters,
        observation_settings=observation_settings, propagator_settings=propagator,
        integrate_on_creation=True)


def reference_state_from_spice(settings, epoch):
    """State of the asteroid in the SPICE ephemeris at one moment, relative to FRAME_ORIGIN."""
    return np.array(spice.get_body_cartesian_state_at_epoch(
        settings.spice_identifier, FRAME_ORIGIN, FRAME_ORIENTATION, "NONE", epoch))


def state_of_the_sun(epoch):
    """Position and velocity of the centre of the Sun relative to FRAME_ORIGIN, from the SPICE files of Tudat."""
    return np.array(spice.get_body_cartesian_state_at_epoch("Sun", FRAME_ORIGIN, FRAME_ORIENTATION, "NONE", epoch))


def perturbed_first_guess(settings, reference_state):
    """The ephemeris state moved by a random amount along every axis, as in the Tudat example."""
    generator = np.random.default_rng(seed=settings.seed_of_first_guess)
    guess = np.array(reference_state, dtype=float)
    guess[0:3] += (2.0 * generator.random(3) - 1.0) * settings.position_offset_of_first_guess_m
    guess[3:6] += (2.0 * generator.random(3) - 1.0) * settings.velocity_offset_of_first_guess_m_per_s
    return guess


def observatory_of_each_row(observation_collection):
    """
    Name of the observatory behind every row of the collection, in the
    order in which Tudat keeps the rows.
    """
    receiver = observable_models_setup.links.receiver
    name_of_link = {}
    for link_identifier, link_ends in observation_collection.link_definition_ids.items():
        name_of_link[int(link_identifier)] = link_ends[receiver].reference_point
    return [name_of_link[int(link_identifier)]
            for link_identifier in observation_collection.concatenated_link_definition_ids]


def apparent_motion_of_each_row(bodies, estimator, observation_collection):
    """
    How fast every computed angle changes with time, in radians per second.

    For every observatory, the model of Tudat computes the two angles a
    short time before and the same time after each of its observations
    (SECONDS_AROUND_AN_OBSERVATION_FOR_ITS_MOTION), with the orbit that
    the fit has just found, the rotation of the Earth and the travel
    time of the light. The difference of the two, divided by the time
    between them, is the apparent motion at that observation.

    Parameters
    ----------
    estimator : tudatpy Estimator
        After perform_estimation, so that the asteroid moves on the
        fitted orbit.
    observation_collection : tudatpy ObservationCollection
        The observations of the fit. Its rows come in pairs: right
        ascension first, declination second, both at the same time.

    Returns
    -------
    numpy.ndarray, shape (rows,)
        In the order of the rows of the collection.
    """
    angular_position = observable_models_setup.model_settings.angular_position_type
    simulation = observations_setup.observations_simulation_settings
    step = SECONDS_AROUND_AN_OBSERVATION_FOR_ITS_MOTION
    times = np.array(observation_collection.concatenated_times, dtype=float)
    link_of_each_row = np.array([int(identifier)
                                 for identifier in observation_collection.concatenated_link_definition_ids])
    motion = np.full(times.shape, np.nan)

    for link_identifier, link_ends in observation_collection.link_definition_ids.items():
        rows = np.flatnonzero(link_of_each_row == int(link_identifier))
        moments = times[rows[0::2]]
        if rows.size % 2 or not np.array_equal(moments, times[rows[1::2]]):
            raise ValueError("the rows of one observatory do not come in pairs of right ascension and declination")
        wanted = np.unique(np.concatenate([moments - step, moments + step]))
        settings_of_link = simulation.tabulated_simulation_settings(
            angular_position, observable_models_setup.links.LinkDefinition(link_ends), list(wanted))
        computed = observations_setup.observations_wrapper.simulate_observations(
            [settings_of_link], estimator.observation_simulators, bodies)
        times_computed = np.array(computed.concatenated_times, dtype=float)
        angles_computed = np.array(computed.concatenated_observations, dtype=float)
        if times_computed.size != 2 * wanted.size or not np.allclose(times_computed[0::2], wanted,
                                                                     rtol=0.0, atol=1.0e-3):
            raise ValueError("Tudat returned the computed angles at other times than the ones asked for")
        right_ascension, declination = angles_computed[0::2], angles_computed[1::2]
        before = np.searchsorted(wanted, moments - step)
        after = np.searchsorted(wanted, moments + step)
        change_of_right_ascension = right_ascension[after] - right_ascension[before]
        change_of_right_ascension = (change_of_right_ascension + np.pi) % (2.0 * np.pi) - np.pi   # across the seam at 180 degrees
        motion[rows[0::2]] = change_of_right_ascension / (2.0 * step)
        motion[rows[1::2]] = (declination[after] - declination[before]) / (2.0 * step)
    return motion


def fit_orbit(bodies, observation_collection, settings):
    """
    Fit the starting position and velocity of the asteroid to a
    collection of angular observations.

    Parameters
    ----------
    bodies : tudatpy SystemOfBodies
        From create_solar_system, with the asteroid already added as a
        body of the name settings.target_name and with every observatory
        of the collection placed on the Earth.
    observation_collection : tudatpy ObservationCollection
    settings : FitSettings

    Returns
    -------
    OrbitFit
    """
    angular_position = observable_models_setup.model_settings.angular_position_type
    observation_settings = [
        observable_models_setup.model_settings.angular_position(link, bias_settings=None)
        for link in observation_collection.get_link_definitions_for_observables(
            observable_type=angular_position)]

    times = np.array(observation_collection.concatenated_times, dtype=float)
    epoch_start = float(times.min()) - settings.time_buffer_seconds
    epoch_end = float(times.max()) + settings.time_buffer_seconds

    reference_state = reference_state_from_spice(settings, epoch_start)
    first_guess = perturbed_first_guess(settings, reference_state)
    estimator = _estimator(bodies, settings, observation_settings, first_guess, epoch_start, epoch_end)

    fit_input = estimation_analysis.EstimationInput(
        observations_and_times=observation_collection,
        convergence_checker=estimation.estimation_analysis.estimation_convergence_checker(
            maximum_iterations=settings.iterations))
    fit_input.define_estimation_settings(reintegrate_variational_equations=True,
                                         print_output_to_terminal=False)
    fit_output = estimator.perform_estimation(fit_input)
    apparent_motion = apparent_motion_of_each_row(bodies, estimator, observation_collection)

    return OrbitFit(
        epoch_of_state=epoch_start,
        reference_state=reference_state,
        first_guess=first_guess,
        estimated_state=np.array(fit_output.parameter_history[:, -1]),
        parameter_history=np.array(fit_output.parameter_history),
        residual_history=np.array(fit_output.residual_history),
        observation_times=times,
        observed_angles=np.array(observation_collection.concatenated_observations, dtype=float),
        observatory_of_each_row=observatory_of_each_row(observation_collection),
        design_matrix=np.array(fit_output.design_matrix),
        weights=np.array(observation_collection.concatenated_weights, dtype=float),
        covariance=np.array(fit_output.covariance),
        correlations=np.array(fit_output.correlations),
        formal_errors=np.array(fit_output.formal_errors),
        apparent_motion=apparent_motion)


def _with_reported_times(collection, seconds_reported_too_early):
    """
    The same simulated angles, each labelled with the time its
    observatory reports: the time of observation minus the clock error
    of that observatory.
    """
    angular_position = observable_models_setup.model_settings.angular_position_type
    receiver = observable_models_setup.links.receiver
    times = np.array(collection.concatenated_times, dtype=float)
    angles = np.array(collection.concatenated_observations, dtype=float)
    link_of_each_row = np.array([int(identifier) for identifier in collection.concatenated_link_definition_ids])
    sets = []
    for link_identifier, link_ends in collection.link_definition_ids.items():
        rows = np.flatnonzero(link_of_each_row == int(link_identifier))
        clock_error = seconds_reported_too_early[link_ends[receiver].reference_point]
        sets.append(observations.create_single_observation_set(
            angular_position, link_ends, angles[rows].reshape(-1, 2), times[rows[0::2]] - clock_error, receiver))
    return observations.ObservationCollection(sets)


def simulate_observations(bodies, settings, observation_times, error_rad, seconds_reported_too_early=None):
    """
    Make a collection of simulated angular observations of the asteroid,
    as seen from observatories placed on the Earth with add_observatory.
    The asteroid starts on the SPICE ephemeris and moves by the model of
    this file. For tests of the method only: no result of the project
    comes from simulated observations.

    Parameters
    ----------
    observation_times : dict of str to sequence of float
        For every observatory, the times of its observations in seconds
        since J2000.
    error_rad : dict of str to float
        For every observatory, the standard deviation of the Gaussian
        error added to each of its angles, in radians. Zero adds none.
        Each observation receives the weight 1 / error squared; with an
        error of zero the weight is 1.
    seconds_reported_too_early : dict of str to float, optional
        A made up clock error, for the test of the check of reported
        times. An observatory named here observes at the given times
        plus this many seconds, and reports the given times. Left out,
        every observatory reports the time at which it observed.

    Returns
    -------
    tudatpy ObservationCollection
    """
    angular_position = observable_models_setup.model_settings.angular_position_type
    names = list(observation_times)
    links = {name: link_between(name, settings.target_name) for name in names}
    observation_settings = [observable_models_setup.model_settings.angular_position(link)
                            for link in links.values()]

    clock_errors = {name: float((seconds_reported_too_early or {}).get(name, 0.0)) for name in names}
    observation_times = {name: np.asarray(observation_times[name], dtype=float) + clock_errors[name]
                         for name in names}                     # the moments at which the telescopes look
    all_times = np.concatenate([np.asarray(observation_times[name], dtype=float) for name in names])
    epoch_start = float(all_times.min()) - settings.time_buffer_seconds
    epoch_end = float(all_times.max()) + settings.time_buffer_seconds
    true_state = reference_state_from_spice(settings, epoch_start)
    truth = _estimator(bodies, settings, observation_settings, true_state, epoch_start, epoch_end)

    simulation = observations_setup.observations_simulation_settings
    simulation_settings = []
    for name in names:
        of_this_observatory = simulation.tabulated_simulation_settings(
            angular_position, links[name], list(np.asarray(observation_times[name], dtype=float)))
        if error_rad[name] > 0.0:
            observations_setup.random_noise.add_gaussian_noise_to_observable(
                [of_this_observatory], error_rad[name], angular_position)
        simulation_settings.append(of_this_observatory)
    collection = observations_setup.observations_wrapper.simulate_observations(
        simulation_settings, truth.observation_simulators, bodies)
    if any(clock_errors.values()):
        collection = _with_reported_times(collection, clock_errors)

    weight_of = {name: 1.0 / error_rad[name] ** 2 if error_rad[name] > 0.0 else 1.0 for name in names}
    collection.set_tabulated_weights(
        np.array([weight_of[name] for name in observatory_of_each_row(collection)]))
    return collection
