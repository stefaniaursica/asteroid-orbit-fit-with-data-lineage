# -*- coding: utf-8 -*-
"""
data_files_of_tudat.py
======================

    A LOOK BEFORE THE FIRST IMPORT OF TUDAT
    ---------------------------------------
    Tudat reads tables from one folder in the home folder of whoever runs
    it, ~/.tudat/resource: the positions of the planets, the orientation
    of the Earth, the corrections of star catalogues and more, 2.1 GB on
    disk. The conda package tudat-resources fetches them once, in the
    last act of an installation. They are no part of the Python
    environment.

    An environment that is restored from a store or copied from another
    computer arrives complete and still cannot work. What follows is
    harsh: the first import of a Tudat module ends the whole
    Python process with exit code 134. The compiled library throws a C++
    error that nothing catches. Python raises no exception, no test
    reports a failure, and the only trace is one line naming a file that
    could not be opened.

    The function of this module looks for the first file that Tudat
    opens. The two modules that import Tudat call it before their
    imports, so that missing tables become an ordinary Python error, in
    plain words, with the command that fetches them.

    The path is the one Tudat builds for itself on Linux and macOS, the
    home folder followed by .tudat/resource (its header
    tudat/resource/resource.h).

Author : Stefania Ursica
Year   : 2027
"""

import importlib.util
import os

FIRST_FILE_THAT_TUDAT_OPENS = os.path.join("quadrature", "gaussianNodes.txt")
COMMAND_THAT_FETCHES_THE_DATA_FILES = "bash scripts/fetch_data_files_of_tudat_when_missing.sh"


class DataFilesOfTudatAreMissing(ImportError):
    """Tudat is installed, and the tables it reads are not on this computer."""


def folder_of_tudat_data_files():
    """The folder in which Tudat looks for its tables: <home folder>/.tudat/resource."""
    return os.path.join(os.path.expanduser("~"), ".tudat", "resource")


def data_files_of_tudat_are_present():
    """True when the first file that Tudat opens exists."""
    return os.path.isfile(os.path.join(folder_of_tudat_data_files(), FIRST_FILE_THAT_TUDAT_OPENS))


def stop_in_plain_words_when_data_files_of_tudat_are_missing():
    """
    Raise DataFilesOfTudatAreMissing when Tudat is installed and its tables
    are absent. Return without a word in every other case.

    A computer without Tudat is left to the ordinary ModuleNotFoundError of
    the import that follows, which already says what is missing.
    """
    if importlib.util.find_spec("tudatpy") is None or data_files_of_tudat_are_present():
        return
    folder = folder_of_tudat_data_files()
    raise DataFilesOfTudatAreMissing(
        "\n\n"
        "    Tudat is installed, and the tables it reads are missing.\n\n"
        "    looked for     %s\n"
        "    what they are  positions of the planets, orientation of the Earth, corrections of\n"
        "                   star catalogues and more, 2.1 GB, fetched once when Tudat is installed\n"
        "    likely reason  this Python environment was restored from a store or copied, so the\n"
        "                   fetching act of the installation did not run on this computer\n"
        "    to fetch them  %s\n\n"
        "    Without this check the import of Tudat would have ended Python here with exit\n"
        "    code 134 and no Python error.\n"
        % (os.path.join(folder, FIRST_FILE_THAT_TUDAT_OPENS), COMMAND_THAT_FETCHES_THE_DATA_FILES))
