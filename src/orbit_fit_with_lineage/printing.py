# -*- coding: utf-8 -*-
"""
printing.py
===========

    ONE LOOK FOR EVERY PRINTOUT
    ---------------------------
    Titles, sections, facts and verdicts are printed through the few
    functions of this file, so that every step of the project explains
    itself in the same way. Colours are left out when the output goes
    into a file or when the environment variable NO_COLOR is set.

    Tudat is written in C++ and writes a few lines of its own straight
    to the terminal, past Python. The last function of this file
    collects such lines, so that the caller can show them under a label
    and say what they mean.

Author : Stefania Ursica
Year   : 2026
"""

import contextlib
import ctypes
import os
import sys
import tempfile

WIDTH_OF_LABELS = 36


def _colour_enabled():
    return sys.stdout.isatty() and "NO_COLOR" not in os.environ


def _style(code, text):
    return "\033[" + code + "m" + text + "\033[0m" if _colour_enabled() else text


def say_title(text):
    print()
    print(_style("1;36", text))


def say_section(text):
    print()
    print("  " + _style("1", text))


def say_why(text):
    print("      " + _style("2", text))


def say_fact(label, text):
    print("      " + _style("2", str(label).ljust(WIDTH_OF_LABELS)) + " " + str(text))


def say_good(text):
    print("      " + _style("1;32", "good        ") + text)


def say_watch(text):
    print("      " + _style("1;33", "note        ") + text)


def say_problem(text):
    print("      " + _style("1;31", "PROBLEM     ") + text)


def _flush_everything():
    """Empty the buffers of Python and of the C library, so that no line arrives late."""
    sys.stdout.flush()
    try:
        ctypes.CDLL(None).fflush(None)
    except (OSError, AttributeError):       # no C library to ask: the lines may then arrive unlabelled
        pass


@contextlib.contextmanager
def lines_of_a_compiled_library_collected():
    """
    Collect what is written to the standard output inside this block.

    Usage
    -----
        with lines_of_a_compiled_library_collected() as lines:
            call_into_the_library()
        for line in lines: ...

    The standard output is pointed at a temporary file for the length of
    the block and pointed back afterwards, whatever happens inside. The
    list is filled when the block ends. Where the system does not allow
    this, the block runs unchanged and the list stays empty.
    """
    lines = []
    _flush_everything()
    try:
        terminal = os.dup(1)
    except OSError:
        yield lines
        return
    with tempfile.TemporaryFile() as collector:
        os.dup2(collector.fileno(), 1)
        try:
            yield lines
        finally:
            _flush_everything()
            os.dup2(terminal, 1)
            os.close(terminal)
            collector.seek(0)
            lines.extend(line.rstrip() for line in collector.read().decode("utf-8", "replace").splitlines()
                         if line.strip())
