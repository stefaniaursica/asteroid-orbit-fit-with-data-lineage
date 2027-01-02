#!/usr/bin/env bash
#
# set_up_and_test_everything.sh
#
#   ONE COMMAND FROM AN EMPTY COMPUTER TO A TESTED PROJECT
#   ------------------------------------------------------
#   Run from the top folder of the project:
#
#       bash scripts/set_up_and_test_everything.sh
#
#   The four steps:
#
#     1  find conda, mamba or micromamba (a Codespace has conda)
#     2  make the Python environment with Tudat inside the project folder,
#        in python_environment_with_tudat/ (several minutes, done once),
#        and fetch the tables that Tudat reads where they are missing
#     3  run the tests: information budget, lineage record, the check of
#        reported times, and the fit on simulated observations of a known path
#     4  run the method test: the whole chain on simulated observations,
#        ending with a lineage record that is verified; then the same once
#        more with the clock of one made up observatory set 20 seconds
#        wrong, which the check of reported times must find
#
#   What it changes: it downloads Tudat and its companions into the folder
#   python_environment_with_tudat/ of this project (about 2 GB) and writes
#   the two method tests into method_test_with_simulated_observations/ and
#   method_test_with_one_clock_made_wrong/. These folders are left out of
#   git. Outside the project folder one place is written, and by Tudat's
#   own installation: its tables in ~/.tudat/resource (2.1 GB), the one
#   place where Tudat looks for them.
#
#   Author : Stefania Ursica
#   Year   : 2026

set -u
set -o pipefail

FOLDER_OF_THIS_SCRIPT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_FOLDER="$(cd "$FOLDER_OF_THIS_SCRIPT/.." && pwd)"
LOG_FOLDER="logs_of_set_up_and_test"
NUMBER_OF_STEPS=4

cd "$PROJECT_FOLDER" || exit 1
# shellcheck source=scripts/printing_helpers.sh
source "$FOLDER_OF_THIS_SCRIPT/printing_helpers.sh"
mkdir -p "$LOG_FOLDER"

stop_with_log() {
    say_stopped "$1"
    say_fact "full printout of this step" "$2"
    printf '\n      The last lines of that printout:\n'
    tail -n 15 "$2" | sed 's/^/        | /'
    exit 1
}

say_title "Orbit fit with data lineage: set up and test everything"
say_fact "project folder" "$PROJECT_FOLDER"

# ---- 1 ---------------------------------------------------------------------
say_step 1 $NUMBER_OF_STEPS "a tool that installs Python environments"
say_why "Tudat is distributed as a conda package; conda, mamba and micromamba can all install it."
installer=""
for candidate in micromamba mamba conda "${CONDA:-/nonexistent}/bin/conda" /opt/conda/bin/conda; do
    if command -v "$candidate" > /dev/null 2>&1; then
        installer="$candidate"
        break
    fi
done
if [ -z "$installer" ] && [ ! -x "$PYTHON_WITH_TUDAT" ]; then
    say_stopped "Neither conda, mamba nor micromamba was found on this computer."
    say_why "A GitHub Codespace has conda. Elsewhere, Miniforge provides it: https://conda-forge.org/download/"
    exit 1
fi
say_done "found: ${installer:-not needed, the environment exists already}"

# ---- 2 ---------------------------------------------------------------------
say_step 2 $NUMBER_OF_STEPS "the Python environment with Tudat"
if [ -x "$PYTHON_WITH_TUDAT" ]; then
    say_done "it exists already in $ENVIRONMENT_FOLDER/"
else
    say_why "Downloading and installing Tudat and its companions. This takes several minutes."
    case "$installer" in
        *micromamba) "$installer" create --yes --prefix "./$ENVIRONMENT_FOLDER" --file environment.yml \
                         > "$LOG_FOLDER/2_make_environment.txt" 2>&1 ;;
        *)           "$installer" env create --prefix "./$ENVIRONMENT_FOLDER" --file environment.yml \
                         > "$LOG_FOLDER/2_make_environment.txt" 2>&1 ;;
    esac || stop_with_log "The environment could not be made." "$LOG_FOLDER/2_make_environment.txt"
    say_done "made in $ENVIRONMENT_FOLDER/"
fi
export PATH="$PROJECT_FOLDER/$ENVIRONMENT_FOLDER/bin:$PATH"       # so that xmllint of the environment is found
# The tables that Tudat reads live in the home folder, outside the environment. An
# environment that outlived its home folder (a Codespace whose container was rebuilt)
# has lost them, and Tudat would end Python with exit code 134 at its first import.
bash "$FOLDER_OF_THIS_SCRIPT/fetch_data_files_of_tudat_when_missing.sh" "$PROJECT_FOLDER/$ENVIRONMENT_FOLDER" \
    || { say_stopped "The data files of Tudat are missing and could not be fetched. The lines above say why."; exit 1; }
say_fact "Python" "$("$PYTHON_WITH_TUDAT" --version 2>&1)"
say_fact "Tudat" "tudatpy $("$PYTHON_WITH_TUDAT" -c 'import tudatpy; print(tudatpy.__version__)' 2>&1 | tail -n 1)"

# ---- 3 ---------------------------------------------------------------------
say_step 3 $NUMBER_OF_STEPS "the tests"
say_why "They cover the arithmetic of the information budget, the rules of the lineage record, the check of reported times,"
say_why "the fit on a known path and the printout."
"$PYTHON_WITH_TUDAT" -m pytest > "$LOG_FOLDER/3_tests.txt" 2>&1 \
    || stop_with_log "At least one test failed." "$LOG_FOLDER/3_tests.txt"
say_done "$(grep -E "passed|failed" "$LOG_FOLDER/3_tests.txt" | tail -n 1 | sed 's/=//g; s/^ *//; s/ *$//')"

# ---- 4 ---------------------------------------------------------------------
say_step 4 $NUMBER_OF_STEPS "the method test: the whole chain on simulated observations"
say_why "Eight made up observatories observe a known path; the chain must find the path and record its own lineage."
PYTHONPATH=src "$PYTHON_WITH_TUDAT" -m orbit_fit_with_lineage method-test > "$LOG_FOLDER/4_method_test.txt" 2>&1 \
    || stop_with_log "The method test failed." "$LOG_FOLDER/4_method_test.txt"
grep -E "^ +estimate off by|^ +formal error of the position  |^ +last correction|^ +largest relative difference|products in the record" \
    "$LOG_FOLDER/4_method_test.txt" | sed 's/^ */      /'
printf '      %-36s %s\n' "check of reported times" "$(grep -E "no observatory stands out" "$LOG_FOLDER/4_method_test.txt" | head -n 1 | sed 's/^ *good *//')"
say_done "$(grep -E "every product is as recorded" "$LOG_FOLDER/4_method_test.txt" | sed 's/^ *good *//')"

say_why "The same once more, with the clock of the made up observatory EEE set wrong: it reports every time 20 seconds too early."
PYTHONPATH=src "$PYTHON_WITH_TUDAT" -m orbit_fit_with_lineage method-test --wrong-clock EEE=20 \
    --results-folder method_test_with_one_clock_made_wrong > "$LOG_FOLDER/4_method_test_with_one_clock_made_wrong.txt" 2>&1 \
    || stop_with_log "The check of reported times did not find the clock that was made wrong." "$LOG_FOLDER/4_method_test_with_one_clock_made_wrong.txt"
grep -E "^ +estimate off by|^ +made wrong by|^ +found by the check" \
    "$LOG_FOLDER/4_method_test_with_one_clock_made_wrong.txt" | sed 's/^ */      /'
say_done "$(grep -E "the check names" "$LOG_FOLDER/4_method_test_with_one_clock_made_wrong.txt" | sed 's/^ *good *//')"

say_title "Result"
printf '      %sThe environment exists, every test passed, the method test verified its own record,%s\n' "$LOOK_GOOD" "$LOOK_END"
printf '      %sand the check of reported times found the clock that was made wrong.%s\n' "$LOOK_GOOD" "$LOOK_END"
say_fact "printouts of the method tests" "$LOG_FOLDER/4_method_test.txt"
say_fact "" "$LOG_FOLDER/4_method_test_with_one_clock_made_wrong.txt"
say_fact "next" "bash scripts/fit_orbit_from_real_observations.sh"
exit 0
