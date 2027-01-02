#!/usr/bin/env bash
#
# fetch_data_files_of_tudat_when_missing.sh
#
#   THE TABLES THAT TUDAT READS, AND WHAT HAPPENS WITHOUT THEM
#   ----------------------------------------------------------
#   Run from the top folder of the project:
#
#       bash scripts/fetch_data_files_of_tudat_when_missing.sh
#
#   Tudat reads tables from one folder in the home folder of whoever runs
#   it, ~/.tudat/resource: the positions of the planets (SPICE kernels),
#   the orientation of the Earth, the corrections of star catalogues and
#   more, 2.1 GB on disk. They are no part of the Python environment. The
#   conda package tudat-resources fetches them in a small script that
#   conda runs once, as the last act of an installation.
#
#   An environment that arrives by another road comes without that act:
#   one that GitHub stored after an earlier run and restores within
#   seconds, one copied from another computer, one in a Codespace whose
#   container was rebuilt. The environment is complete, the tables are
#   absent, and the first import of a Tudat module ends the whole Python
#   process with exit code 134 and a single line about a file that could
#   not be opened. Python raises no error, and no test reports anything.
#
#   This script looks for the tables. Where they are missing, it runs the
#   fetching script that the package tudat-resources itself placed in the
#   environment, so that the tables match the installed library, and then
#   looks again.
#
#   What it changes: with the tables present, nothing. With the tables
#   missing, it downloads 1.5 GB from the releases of
#   tudat-team/tudat-resources on GitHub and unpacks them into
#   ~/.tudat/resource, the one place where Tudat looks for them.
#
#   An environment other than the one this project makes for itself can
#   be named as the first argument:
#
#       bash scripts/fetch_data_files_of_tudat_when_missing.sh /path/to/environment
#
#   Author : Stefania Ursica
#   Year   : 2027

set -u
set -o pipefail

FOLDER_OF_THIS_SCRIPT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_FOLDER="$(cd "$FOLDER_OF_THIS_SCRIPT/.." && pwd)"
cd "$PROJECT_FOLDER" || exit 1
# shellcheck source=scripts/printing_helpers.sh
source "$FOLDER_OF_THIS_SCRIPT/printing_helpers.sh"

# ---- The one place where Tudat looks, and the first file it opens ----------
FOLDER_OF_TUDAT_DATA_FILES="$HOME/.tudat/resource"
FIRST_FILE_THAT_TUDAT_OPENS="$FOLDER_OF_TUDAT_DATA_FILES/quadrature/gaussianNodes.txt"
NAME_OF_THE_FETCHING_SCRIPT_OF_TUDAT="bin/.tudat-resources-post-link.sh"
# -----------------------------------------------------------------------------

if [ -f "$FIRST_FILE_THAT_TUDAT_OPENS" ]; then
    say_fact "data files of Tudat" "present in $FOLDER_OF_TUDAT_DATA_FILES"
    exit 0
fi

say_watch "The data files of Tudat are missing: $FOLDER_OF_TUDAT_DATA_FILES holds no quadrature/gaussianNodes.txt."
say_why "The Python environment exists, the tables it reads do not."

# Which environment: the one named as first argument, else the one inside the
# project folder, else the one that is active, else that of the Python in use.
environment="${1:-}"
if [ -z "$environment" ] && [ -x "$PYTHON_WITH_TUDAT" ]; then
    environment="$PROJECT_FOLDER/$ENVIRONMENT_FOLDER"
fi
[ -z "$environment" ] && environment="${CONDA_PREFIX:-}"
[ -z "$environment" ] && environment="$(python -c 'import sys; print(sys.prefix)' 2> /dev/null)"

fetching_script="$environment/$NAME_OF_THE_FETCHING_SCRIPT_OF_TUDAT"
if [ ! -f "$fetching_script" ]; then
    say_stopped "The fetching script of the package tudat-resources was not found."
    say_fact "looked for" "$fetching_script"
    say_why "It comes with the conda package tudat-resources, which tudatpy installs. Was the environment made from environment.yml?"
    exit 1
fi
say_fact "fetching script of the package" "$fetching_script"
say_why "Fetching them now: 1.5 GB from the releases of tudat-team/tudat-resources, one to a few minutes."

printout="$(mktemp "${TMPDIR:-/tmp}/printout_of_the_fetch_of_tudat_data_files.XXXXXX")"
started="$(date +%s)"
bash "$fetching_script" > "$printout" 2>&1
status=$?
seconds=$(( $(date +%s) - started ))

if [ "$status" -ne 0 ] || [ ! -f "$FIRST_FILE_THAT_TUDAT_OPENS" ]; then
    say_stopped "The data files of Tudat could not be fetched (exit status $status after $seconds seconds)."
    say_fact "full printout of the fetch" "$printout"
    printf '\n      The last lines of that printout:\n'
    tail -n 8 "$printout" | cut -c 1-160 | sed 's/^/        | /'
    exit 1
fi

rm -f "$printout"
say_done "data files of Tudat fetched in $seconds seconds: $(du -sh "$FOLDER_OF_TUDAT_DATA_FILES" 2> /dev/null | cut -f 1) in $FOLDER_OF_TUDAT_DATA_FILES"
exit 0
