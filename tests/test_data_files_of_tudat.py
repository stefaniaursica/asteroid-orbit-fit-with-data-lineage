# -*- coding: utf-8 -*-
"""
test_data_files_of_tudat.py
===========================

Tudat reads its tables from <home folder>/.tudat/resource. Where that
folder is missing, the import of a Tudat module ends the whole Python
process with exit code 134, without a Python error. These tests hold the
look that turns this into an ordinary error in plain words:

    a home folder without the tables    the look raises, names the missing
                                        file and the command that fetches it
    a home folder with the tables       the look stays silent
    a computer without Tudat            the look stays silent and leaves the
                                        matter to the ordinary import error
    a fresh Python, empty home folder   importing the module that fits the
                                        orbit ends with exit status 1 and
                                        the plain words, where it would
                                        otherwise abort with 134

The last test starts a second Python, since a process that aborts cannot
report on itself. The home folders are temporary and empty; the tables
of this computer are left as they are.

Author : Stefania Ursica
Year   : 2027
"""

import importlib.util
import os
import subprocess
import sys

import pytest

from orbit_fit_with_lineage import data_files_of_tudat as tables

TUDAT_IS_INSTALLED = importlib.util.find_spec("tudatpy") is not None
FOLDER_OF_THE_SOURCE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src")


def make_home_folder_with_the_tables(home):
    """Put the one file that the look asks for into a made up home folder."""
    file_name = os.path.join(str(home), ".tudat", "resource", tables.FIRST_FILE_THAT_TUDAT_OPENS)
    os.makedirs(os.path.dirname(file_name))
    with open(file_name, "w") as file:
        file.write("made up for a test\n")


# --------------------------------------------------------------------------
#  The look itself
# --------------------------------------------------------------------------

def test_the_folder_is_the_one_tudat_builds_for_itself(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path))
    assert tables.folder_of_tudat_data_files() == os.path.join(str(tmp_path), ".tudat", "resource")


@pytest.mark.skipif(not TUDAT_IS_INSTALLED, reason="the Tudat library is not installed")
def test_missing_tables_are_named_in_plain_words(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path))                  # an empty home folder
    assert not tables.data_files_of_tudat_are_present()
    with pytest.raises(tables.DataFilesOfTudatAreMissing) as raised:
        tables.stop_in_plain_words_when_data_files_of_tudat_are_missing()
    words = str(raised.value)
    assert os.path.join(str(tmp_path), ".tudat", "resource", "quadrature", "gaussianNodes.txt") in words
    assert tables.COMMAND_THAT_FETCHES_THE_DATA_FILES in words
    assert "exit\n    code 134" in words or "exit code 134" in words


def test_present_tables_pass_without_a_word(tmp_path, monkeypatch):
    make_home_folder_with_the_tables(tmp_path)
    monkeypatch.setenv("HOME", str(tmp_path))
    assert tables.data_files_of_tudat_are_present()
    assert tables.stop_in_plain_words_when_data_files_of_tudat_are_missing() is None


def test_a_computer_without_tudat_is_left_to_the_ordinary_import_error(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path))                  # no tables either
    monkeypatch.setattr(importlib.util, "find_spec", lambda name: None)
    assert tables.stop_in_plain_words_when_data_files_of_tudat_are_missing() is None


def test_the_missing_tables_are_an_import_error():
    # so that "import" statements and pytest treat it like any module that cannot be loaded
    assert issubclass(tables.DataFilesOfTudatAreMissing, ImportError)


# --------------------------------------------------------------------------
#  A fresh Python with an empty home folder
# --------------------------------------------------------------------------

@pytest.mark.skipif(not TUDAT_IS_INSTALLED, reason="the Tudat library is not installed")
@pytest.mark.parametrize("module", ["orbit_fit_with_tudat", "observations_from_mpc"])
def test_a_fresh_python_without_the_tables_ends_with_an_error_and_not_with_an_abort(tmp_path, module):
    surroundings = dict(os.environ)
    surroundings["HOME"] = str(tmp_path)
    surroundings["PYTHONPATH"] = FOLDER_OF_THE_SOURCE
    second_python = subprocess.run(
        [sys.executable, "-c", "import orbit_fit_with_lineage.%s" % module],
        env=surroundings, capture_output=True, text=True, timeout=300)

    aborted = second_python.returncode in (134, -6)            # 134 through a shell, -6 seen directly
    assert not aborted, ("Python was ended by the compiled library:\n" + second_python.stderr[-800:])
    assert second_python.returncode == 1, second_python.stderr[-800:]
    assert "DataFilesOfTudatAreMissing" in second_python.stderr
    assert "Tudat is installed, and the tables it reads are missing." in second_python.stderr
    assert tables.COMMAND_THAT_FETCHES_THE_DATA_FILES in second_python.stderr
