# printing_helpers.sh
#
#   Shared by the two scripts of this folder. It is read with "source" and
#   not run by itself. Small functions that print titles, steps, facts and verdicts
#   in one consistent look. Colours are left out when the output is not a
#   terminal or when the environment variable NO_COLOR is set.
#
#   Author : Stefania Ursica
#   Year   : 2026

if [ -t 1 ] && [ -z "${NO_COLOR:-}" ]; then
    LOOK_TITLE=$'\033[1;36m'; LOOK_STEP=$'\033[1m'; LOOK_SOFT=$'\033[2m'
    LOOK_GOOD=$'\033[1;32m'; LOOK_BAD=$'\033[1;31m'; LOOK_WATCH=$'\033[1;33m'; LOOK_END=$'\033[0m'
else
    LOOK_TITLE=""; LOOK_STEP=""; LOOK_SOFT=""; LOOK_GOOD=""; LOOK_BAD=""; LOOK_WATCH=""; LOOK_END=""
fi

say_title()   { printf '\n%s%s%s\n' "$LOOK_TITLE" "$1" "$LOOK_END"; }
say_step()    { printf '\n%s  Step %s of %s: %s%s\n' "$LOOK_STEP" "$1" "$2" "$3" "$LOOK_END"; }
say_why()     { printf '      %s%s%s\n' "$LOOK_SOFT" "$1" "$LOOK_END"; }
say_fact()    { printf '      %-34s %s\n' "$1" "$2"; }
say_done()    { printf '      %sdone%s       %s\n' "$LOOK_GOOD" "$LOOK_END" "$1"; }
say_watch()   { printf '      %snote%s       %s\n' "$LOOK_WATCH" "$LOOK_END" "$1"; }
say_stopped() { printf '\n      %sSTOPPED%s    %s\n' "$LOOK_BAD" "$LOOK_END" "$1"; }

# The Python environment with Tudat, inside the project folder.
ENVIRONMENT_FOLDER="python_environment_with_tudat"
PYTHON_WITH_TUDAT="$ENVIRONMENT_FOLDER/bin/python"
