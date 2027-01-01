# -*- coding: utf-8 -*-
"""
orbit_fit_with_lineage
======================

An orbit of an asteroid, fitted to public telescope observations with the
Tudat library, together with two things that go beyond the fit itself:

    lineage_record        every result knows which inputs, settings and
                          software it came from, written as XML and checked
                          against a schema
    information_budget    how many bits of information each observatory and
                          each observation contributed to the orbit

Author : Stefania Ursica
Year   : 2026
"""

__version__ = "0.2.0"
