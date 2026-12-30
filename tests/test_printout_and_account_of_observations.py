# -*- coding: utf-8 -*-
"""
test_printout_and_account_of_observations.py
============================================

Two small services of the printout, tried on cases with a known answer:

    the collector   Tudat writes a few lines of its own straight to the
                    terminal. The collector must catch them, and must give
                    the terminal back afterwards, also after an error.
    the account     Every observation of the span either enters the fit or
                    is left out with the observatory that made it. The
                    account must name them, and must say so when the
                    numbers do not add up.

The observatories and numbers below are made up for these tests.

Author : Stefania Ursica
Year   : 2026
"""

import os

import pytest

from orbit_fit_with_lineage import printing


# --------------------------------------------------------------------------
#  The collector of lines written past Python
# --------------------------------------------------------------------------

def test_lines_written_past_python_are_collected(capfd):
    with printing.lines_of_a_compiled_library_collected() as lines:
        os.write(1, b"first line of the library\n\n   second line, indented   \n")     # as a compiled library writes
    os.write(1, b"written after the block\n")
    assert lines == ["first line of the library", "   second line, indented"]
    shown = capfd.readouterr().out
    assert "written after the block" in shown
    assert "first line of the library" not in shown


def test_the_terminal_is_given_back_after_an_error(capfd):
    with pytest.raises(RuntimeError):
        with printing.lines_of_a_compiled_library_collected() as lines:
            os.write(1, b"written before the error\n")
            raise RuntimeError("an error inside the block")
    os.write(1, b"written after the error\n")
    assert lines == ["written before the error"]
    assert "written after the error" in capfd.readouterr().out


def test_a_block_that_writes_nothing_gives_an_empty_list():
    with printing.lines_of_a_compiled_library_collected() as lines:
        pass
    assert lines == []


# --------------------------------------------------------------------------
#  The account of the observations
# --------------------------------------------------------------------------

whole_run = pytest.importorskip("orbit_fit_with_lineage.whole_run", reason="the Tudat library is not installed")


def test_account_names_every_observatory_left_out():
    lines = whole_run.account_for_every_observation([("258", "Gaia", 30), ("C51", "WISE", 12)], 100, 58)
    text = "\n".join(lines)
    assert "observations in the span         100" in text
    assert "observations in the fit          58 (two angles each)" in text
    assert "left out of the fit              42" in text
    assert "258       30   Gaia" in text
    assert "C51       12   WISE" in text
    assert "belong to none" not in text


def test_account_says_when_the_numbers_do_not_add_up():
    lines = whole_run.account_for_every_observation([("258", "Gaia", 30)], 100, 58)
    assert any("12 of them belong to none of these observatories" in line for line in lines)


def test_account_with_nothing_left_out():
    lines = whole_run.account_for_every_observation([], 40, 40)
    assert lines[-1] == "left out of the fit              none"


def test_account_when_the_observatories_could_not_be_counted():
    lines = whole_run.account_for_every_observation(None, 100, 58)
    assert any("could not be counted per observatory" in line for line in lines)


# --------------------------------------------------------------------------
#  Counting the observatories without a place on the Earth
# --------------------------------------------------------------------------

class BatchOfMadeUpObservations:
    """Stands in for the batch of Tudat: the three things the count reads from it."""

    space_telescopes = ["C51", "258"]

    def __init__(self, names_can_be_read=True):
        pandas = pytest.importorskip("pandas")
        self.table = pandas.DataFrame({"observatory": ["258"] * 5 + ["C51"] * 2 + ["703"] * 4})
        self._pandas, self._names_can_be_read = pandas, names_can_be_read

    def observatories_table(self, only_in_batch=True, only_space_telescopes=False):
        if not self._names_can_be_read:
            raise KeyError("the table of the observatories has another form")
        return self._pandas.DataFrame({"Code": ["258", "C51"], "Name": ["Gaia ", "WISE"], "count": [5, 2]})


def test_observatories_without_a_place_on_earth_are_counted_largest_first():
    mpc = pytest.importorskip("orbit_fit_with_lineage.observations_from_mpc")
    assert mpc.observations_without_a_place_on_earth(BatchOfMadeUpObservations()) == [
        ("258", "Gaia", 5), ("C51", "WISE", 2)]


def test_the_count_does_not_depend_on_the_names():
    mpc = pytest.importorskip("orbit_fit_with_lineage.observations_from_mpc")
    assert mpc.observations_without_a_place_on_earth(BatchOfMadeUpObservations(names_can_be_read=False)) == [
        ("258", "", 5), ("C51", "", 2)]
