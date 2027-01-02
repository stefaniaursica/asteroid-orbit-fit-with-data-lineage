#!/usr/bin/env bash
#
# fit_orbit_from_real_observations.sh
#
#   THE REAL RUN, IN ONE COMMAND
#   ----------------------------
#   Run from the top folder of the project, after the set up script:
#
#       bash scripts/fit_orbit_from_real_observations.sh
#
#   It fetches every position of the asteroid (433) Eros that observatories
#   reported to the Minor Planet Center between 1 January 2018 and
#   1 July 2023, fits the orbit with Tudat, computes the information budget,
#   tests the reported times of every observatory against the motion of the
#   asteroid, draws the three figures, writes the lineage record and
#   verifies it.
#   The computer needs the internet for the observations.
#
#   Where the products go
#   ---------------------
#   On this computer:   results_of_runs_on_this_computer/   (left out of git)
#   On GitHub:          results/                            (part of the repository)
#
#   The folder results/ is written by GitHub's computer alone, through the
#   workflow "fit orbit from real observations", which runs this same
#   script. A run at home therefore cannot overwrite the published numbers.
#   Inside either folder:
#
#     data/         tables: observations, orbit, residuals, information budget,
#                   reported times
#     figures/      the three figures, PNG and PDF
#     reports/      the summary in words
#     lineage_record_of_the_orbit_fit.xml
#
#   Other asteroids and other spans of time:
#
#       TARGET=1 TARGET_NAME=Ceres FIRST_DAY=2015-01-01 LAST_DAY=2020-01-01 bash scripts/fit_orbit_from_real_observations.sh
#
#   Author : Stefania Ursica
#   Year   : 2026

set -u
set -o pipefail

# ---- Everything a person may want to change stands here --------------------
TARGET="${TARGET:-433}"                  # number of the asteroid at the Minor Planet Center
TARGET_NAME="${TARGET_NAME:-}"           # its name for titles; empty: Eros for 433, no name otherwise
FIRST_DAY="${FIRST_DAY:-2018-01-01}"
LAST_DAY="${LAST_DAY:-2023-07-01}"
ITERATIONS="${ITERATIONS:-6}"            # how often the starting position and velocity are corrected
RESULTS_FOLDER="${RESULTS_FOLDER:-results_of_runs_on_this_computer}"
# -----------------------------------------------------------------------------

FOLDER_OF_THIS_SCRIPT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_FOLDER="$(cd "$FOLDER_OF_THIS_SCRIPT/.." && pwd)"
cd "$PROJECT_FOLDER" || exit 1
# shellcheck source=scripts/printing_helpers.sh
source "$FOLDER_OF_THIS_SCRIPT/printing_helpers.sh"

# The Python with Tudat: the environment inside the project folder, or, where
# that does not exist (on GitHub's computer), a Python already in use that has Tudat.
if [ -x "$PYTHON_WITH_TUDAT" ]; then
    PYTHON_FOR_THE_RUN="$PYTHON_WITH_TUDAT"
    export PATH="$PROJECT_FOLDER/$ENVIRONMENT_FOLDER/bin:$PATH"
elif python -c "import tudatpy" > /dev/null 2>&1; then
    PYTHON_FOR_THE_RUN="python"
else
    say_stopped "No Python with Tudat was found. First: bash scripts/set_up_and_test_everything.sh"
    exit 1
fi

# The summary of an earlier run must not be taken for the summary of this one.
rm -f "$RESULTS_FOLDER/reports/summary_of_the_orbit_fit.txt" "$RESULTS_FOLDER/lineage_record_of_the_orbit_fit.xml"

name_option=()
[ -n "$TARGET_NAME" ] && name_option=(--target-name "$TARGET_NAME")
PYTHONPATH=src "$PYTHON_FOR_THE_RUN" -m orbit_fit_with_lineage fit \
    --target "$TARGET" ${name_option[@]+"${name_option[@]}"} --first-day "$FIRST_DAY" --last-day "$LAST_DAY" \
    --iterations "$ITERATIONS" --results-folder "$RESULTS_FOLDER"
status=$?

say_title "Result"
if [ "$status" -eq 0 ]; then
    printf '      %sThe orbit is fitted and every product is in the lineage record.%s\n' "$LOOK_GOOD" "$LOOK_END"
    say_fact "summary" "$RESULTS_FOLDER/reports/summary_of_the_orbit_fit.txt"
    say_fact "figures" "$RESULTS_FOLDER/figures/"
    say_fact "lineage record" "$RESULTS_FOLDER/lineage_record_of_the_orbit_fit.xml"
else
    say_stopped "The run did not finish. The lines above say where it stopped."
fi
exit "$status"
