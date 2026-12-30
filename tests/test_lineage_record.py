# -*- coding: utf-8 -*-
"""
test_lineage_record.py
======================

Checks of the data model: building a record, writing and reading its
XML, the rules of the schema, and the verification that notices a
changed file and everything derived from it.

Author : Stefania Ursica
Year   : 2026
"""

import os
import shutil

import pytest

from orbit_fit_with_lineage import lineage_record as lineage

SCHEMA_FILE = os.path.join(os.path.dirname(__file__), "..", "schema", "lineage_record.xsd")
xmllint_is_installed = pytest.mark.skipif(shutil.which("xmllint") is None,
                                          reason="the program xmllint is not installed")


@pytest.fixture
def small_project(tmp_path):
    """A folder with three files and the record of how they depend on each other."""
    (tmp_path / "observations.csv").write_text("epoch,angle\n1,0.5\n2,0.6\n")
    (tmp_path / "orbit.csv").write_text("x,y,z\n1,2,3\n")
    (tmp_path / "figure.txt").write_text("a picture of the residuals\n")

    record = lineage.LineageRecord(title="A small made up project", software={"python": "3.12"})
    record.add_file_product("observations", "observation table", "Two made up observations.",
                            "observations.csv", base_folder=tmp_path, parameters={"target": 433})
    record.add_settings_product("model", "settings", "Which forces act.", {"bodies": "Sun, Jupiter"})
    record.add_file_product("orbit", "orbit estimate", "The fitted state.", "orbit.csv",
                            base_folder=tmp_path, derived_from=["observations", "model"])
    record.add_file_product("figure", "figure", "Residuals of the fit.", "figure.txt",
                            base_folder=tmp_path, derived_from=["orbit"])
    return tmp_path, record


def states_by_name(record, folder):
    return {state.identifier: state.state for state in record.verify(folder)}


def test_fingerprints():
    assert lineage.sha256_of_parameters({}) == \
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"      # checksum of nothing
    assert lineage.sha256_of_parameters({"a": "1"}) != lineage.sha256_of_parameters({"a": "2"})


def test_a_fresh_record_verifies_as_unchanged(small_project):
    folder, record = small_project
    assert set(states_by_name(record, folder).values()) == {lineage.STATE_UNCHANGED}


def test_ancestry_reaches_through_intermediate_products(small_project):
    _, record = small_project
    assert record.ancestors_of("figure") == ["orbit", "observations", "model"]
    assert record.ancestors_of("observations") == []


def test_a_changed_file_marks_everything_derived_from_it(small_project):
    folder, record = small_project
    (folder / "observations.csv").write_text("epoch,angle\n1,0.5\n2,0.7\n")       # one digit differs
    assert states_by_name(record, folder) == {
        "observations": lineage.STATE_CHANGED, "model": lineage.STATE_UNCHANGED,
        "orbit": lineage.STATE_OUT_OF_DATE, "figure": lineage.STATE_OUT_OF_DATE}


def test_a_missing_file_is_reported(small_project):
    folder, record = small_project
    os.remove(folder / "orbit.csv")
    states = states_by_name(record, folder)
    assert states["orbit"] == lineage.STATE_MISSING
    assert states["figure"] == lineage.STATE_OUT_OF_DATE
    assert states["observations"] == lineage.STATE_UNCHANGED


def test_edited_settings_are_noticed(small_project):
    folder, record = small_project
    record.product("model").parameters["bodies"] = "Sun"
    states = states_by_name(record, folder)
    assert states["model"] == lineage.STATE_CHANGED
    assert states["orbit"] == lineage.STATE_OUT_OF_DATE


def test_xml_round_trip_keeps_everything(small_project):
    folder, record = small_project
    record.write_xml(folder / "record.xml")
    read_back = lineage.LineageRecord.read_xml(folder / "record.xml")
    assert read_back == record
    assert set(states_by_name(read_back, folder).values()) == {lineage.STATE_UNCHANGED}


def test_rules_of_the_data_model_are_enforced_when_building():
    record = lineage.LineageRecord(title="rules")
    record.add_settings_product("model", "settings", "Which forces act.", {"bodies": "Sun"})
    with pytest.raises(ValueError, match="already holds"):
        record.add_settings_product("model", "settings", "A second one of the same name.", {})
    with pytest.raises(ValueError, match="not in the record yet"):
        record.add_settings_product("orbit", "orbit estimate", "Child before its parent.", {},
                                    derived_from=["observations"])
    with pytest.raises(KeyError):
        record.product("no_such_product")


@xmllint_is_installed
def test_written_record_has_the_form_of_the_schema(small_project):
    folder, record = small_project
    record.write_xml(folder / "record.xml")
    verdict, message = lineage.check_against_schema(str(folder / "record.xml"), SCHEMA_FILE)
    assert verdict is True, message


@xmllint_is_installed
@pytest.mark.parametrize("damage, expected_complaint", [
    (('<derivedFrom product="orbit" />', '<derivedFrom product="no_such_product" />'), "no_such_product"),
    (('id="model"', 'id="observations"'), "Duplicate key"),
    (('kind="figure"', 'kind=""'), "kind"),
])
def test_schema_refuses_a_record_that_breaks_a_rule(small_project, damage, expected_complaint):
    folder, record = small_project
    record.write_xml(folder / "record.xml")
    text = (folder / "record.xml").read_text()
    assert damage[0] in text
    (folder / "damaged.xml").write_text(text.replace(damage[0], damage[1], 1))
    verdict, message = lineage.check_against_schema(str(folder / "damaged.xml"), SCHEMA_FILE)
    assert verdict is False
    assert expected_complaint in message
