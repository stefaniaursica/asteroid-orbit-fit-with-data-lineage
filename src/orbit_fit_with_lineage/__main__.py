# -*- coding: utf-8 -*-
"""
The command line of the project.

    python -m orbit_fit_with_lineage fit            the real run: asteroid (433) Eros,
                                                    positions of the Minor Planet Center
    python -m orbit_fit_with_lineage method-test    the same steps on simulated observations
                                                    of a known path (needs no internet)
    python -m orbit_fit_with_lineage verify         compare a lineage record with the files on disk
                                                    (default: the published record in results/)

Author : Stefania Ursica
Year   : 2026
"""

import argparse
import datetime
import os
import sys


# The folder results/ of the repository is written by GitHub's computer
# alone (workflow "fit orbit from real observations"). A run anywhere
# else writes into a folder of its own, which is not part of the repository.
RESULTS_OF_RUNS_ON_THIS_COMPUTER = "results_of_runs_on_this_computer"
NAMES_FOR_TITLES = {433: "Eros"}


def _day(text):
    return datetime.datetime.strptime(text, "%Y-%m-%d")


def main():
    reader = argparse.ArgumentParser(
        prog="python -m orbit_fit_with_lineage",
        description="Orbit of an asteroid fitted to public observations with Tudat, "
                    "with an XML record of data lineage and an information budget.")
    commands = reader.add_subparsers(dest="command", required=True)

    real = commands.add_parser("fit", help="the real run on positions of the Minor Planet Center")
    real.add_argument("--target", type=int, default=433, help="number of the asteroid (default 433, Eros)")
    real.add_argument("--target-name", default=None, metavar="NAME",
                      help="name of the asteroid for titles (default: Eros for 433, none otherwise)")
    real.add_argument("--first-day", type=_day, default=_day("2018-01-01"), metavar="YYYY-MM-DD")
    real.add_argument("--last-day", type=_day, default=_day("2023-07-01"), metavar="YYYY-MM-DD")
    real.add_argument("--iterations", type=int, default=6)
    real.add_argument("--results-folder", default=RESULTS_OF_RUNS_ON_THIS_COMPUTER,
                      help="where tables, figures, summary and record go (default: %(default)s)")

    test = commands.add_parser("method-test", help="the same steps on simulated observations")
    test.add_argument("--results-folder", default="method_test_with_simulated_observations")
    test.add_argument("--wrong-clock", default=None, metavar="NAME=SECONDS",
                      help="give one made up observatory a clock error, for example EEE=20: it then reports "
                           "every time 20 seconds too early, and the check of reported times must find it")

    check = commands.add_parser("verify", help="compare a lineage record with the files on disk")
    check.add_argument("--record", default=os.path.join("results", "lineage_record_of_the_orbit_fit.xml"))

    asked = reader.parse_args()
    from . import whole_run                                  # loads Tudat, which takes a moment
    if asked.command == "fit":
        name = asked.target_name if asked.target_name is not None else NAMES_FOR_TITLES.get(asked.target, "")
        return whole_run.run_on_real_observations(asked.target, asked.first_day, asked.last_day,
                                                  asked.iterations, asked.results_folder, target_name=name)
    if asked.command == "method-test":
        wrong_clock = None
        if asked.wrong_clock:
            name, _, seconds = asked.wrong_clock.partition("=")
            wrong_clock = (name.strip(), float(seconds))
        return whole_run.run_on_simulated_observations(asked.results_folder, wrong_clock=wrong_clock)
    return 0 if whole_run.verify_record(asked.record) else 1


if __name__ == "__main__":
    sys.exit(main())
