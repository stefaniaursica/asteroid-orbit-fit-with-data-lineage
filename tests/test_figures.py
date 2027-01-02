# -*- coding: utf-8 -*-
"""
test_figures.py
===============

The three figures, drawn from a handful of made up numbers. The tests do
not judge how a figure looks. They check what can be checked by a
program: that both files of a figure are written, that the PNG has the
stated size, that the same numbers give the same PDF byte for byte, that
the residual figure gains its third panel when times were moved, and that
the codes beside the dots of the information budget do not overlap.

Author : Stefania Ursica
Year   : 2026
"""

import hashlib
import os

import numpy as np
import pytest

matplotlib = pytest.importorskip("matplotlib", reason="Matplotlib is not installed")
figures = pytest.importorskip("orbit_fit_with_lineage.figures")

DESCRIPTION = "Made up numbers for a test of the figures"


def made_up_budget(number_of_observatories=9):
    """Observatories with falling information, the first five close together on purpose."""
    rows = []
    for index in range(number_of_observatories):
        rows.append({"code": "M%02d" % index, "name": "made up observatory number %d" % index,
                     "observations": 100 + 3 * index, "bits": 0.8 * 0.93 ** index,
                     "share_of_leverage_percent": 20.0 * 0.93 ** index})
    return rows


def fingerprint(file_name):
    with open(file_name, "rb") as content:
        return hashlib.sha256(content.read()).hexdigest()


def test_residual_figure_is_written_in_the_stated_size(tmp_path):
    generator = np.random.default_rng(1)
    years = 2018.0 + 2.0 * generator.random(200)
    residuals = generator.normal(0.0, 0.3, (2, 200))
    residuals[0, 0], residuals[1, 1] = 40.0, -40.0                    # two values far beyond the frame
    png_file, pdf_file = figures.draw_residuals(str(tmp_path), DESCRIPTION, [900.0, 30.0, 0.31, 0.30],
                                                years, residuals[0], residuals[1])
    assert os.path.getsize(pdf_file) > 0
    width, height = matplotlib.image.imread(png_file).shape[1::-1]
    assert (width, height) == (round(13.0 * figures.RASTER_DOTS_PER_INCH), round(7.3 * figures.RASTER_DOTS_PER_INCH))


def test_residual_figure_gains_a_third_panel_when_times_were_moved(tmp_path):
    generator = np.random.default_rng(2)
    years = 2018.0 + 2.0 * generator.random(200)
    residuals = generator.normal(0.0, 0.3, (2, 200))
    marked = np.zeros(200, dtype=bool)
    marked[:30] = True
    residuals[0, :30] += 1.2                                           # thirty observations with a wrong clock
    moved = residuals.copy()
    moved[0, :30] -= 1.2
    times_moved = {"residual_right_ascension_arcsec": moved[0], "residual_declination_arcsec": moved[1],
                   "marked": marked,
                   "moves": [{"code": "EEE", "span": "3 March to 9 May 2018", "offset_seconds": 20.0,
                              "observations": 30}]}
    files = [figures.draw_residuals(str(tmp_path / name), DESCRIPTION, [900.0, 30.0, 0.31, 0.30], years,
                                    residuals[0], residuals[1], times_moved=times_moved) for name in ("one", "two")]
    assert fingerprint(files[0][1]) == fingerprint(files[1][1])       # the same numbers give the same PDF
    width, height = matplotlib.image.imread(files[0][0]).shape[1::-1]
    assert width == round(13.0 * figures.RASTER_DOTS_PER_INCH)
    assert height > round(7.3 * figures.RASTER_DOTS_PER_INCH)         # taller than the figure of two panels


def test_the_same_numbers_give_the_same_pdf(tmp_path):
    first = figures.draw_information_budget(str(tmp_path / "first"), DESCRIPTION, made_up_budget())[1]
    second = figures.draw_information_budget(str(tmp_path / "second"), DESCRIPTION, made_up_budget())[1]
    assert fingerprint(first) == fingerprint(second)


def test_codes_beside_close_dots_do_not_overlap():
    page = figures.Page(8.0, 6.0, "Test", DESCRIPTION)
    axis = page.axes(1.0, 1.0, 6.0, 4.0)
    across = np.array([100.0, 103.0, 106.0, 109.0, 112.0])
    upwards = np.array([0.80, 0.78, 0.76, 0.74, 0.72])
    axis.scatter(across, upwards)
    axis.set_xscale("log")
    axis.set_yscale("log")
    axis.set_xlim(30.0, 400.0)
    axis.set_ylim(0.2, 2.0)
    figures._label_dots_without_overlap(page, axis, across, upwards, ["M00", "M01", "M02", "M03", "M04"])
    page.figure.canvas.draw()
    renderer = page.figure.canvas.get_renderer()
    boxes = [figures.box_of_the_word(text, renderer) for text in axis.texts]
    assert len(boxes) == 5
    for index, box in enumerate(boxes):
        assert not any(box.overlaps(other) for other in boxes[index + 1:])
    matplotlib.pyplot.close(page.figure)


def made_up_offsets():
    """Offsets of seven observatories, one far from zero, and the dots of that one for panel b."""
    import numpy as np
    generator = np.random.default_rng(3)
    rows = [{"code": "M%02d" % index, "name": "made up observatory number %d" % index,
             "offset_seconds": 0.4 * (index - 3), "standard_error_seconds": 0.8 + 0.9 * index,
             "nights": 4 + 2 * index, "stands_out": False} for index in range(7)]
    rows[1].update(offset_seconds=14.0, standard_error_seconds=1.1, stands_out=True)
    motion = np.column_stack([np.full(40, 2.0), np.linspace(0.6, -1.1, 40)])
    residual = motion * 14.0 / 60.0 + generator.normal(scale=0.05, size=motion.shape)
    filled = np.arange(40) < 30
    residual[~filled] = generator.normal(scale=0.05, size=(10, 2))
    chosen = {"code": "M01", "name": "made up observatory number 1", "motion_arcsec_per_minute": motion,
              "residual_arcsec": residual, "filled": filled, "slope_seconds": 14.0,
              "text_of_filled": "1 March to 1 June 2020", "text_of_open": "5 to 9 May 2021",
              "sentence_about_open_dots": "The open dots are from another period of the\nsame observatory. They need no offset."}
    return rows, chosen


def test_figure_of_time_offsets_is_written_and_repeats_itself(tmp_path):
    rows, chosen = made_up_offsets()
    first = figures.draw_time_offsets(str(tmp_path / "one"), DESCRIPTION, rows, chosen)
    second = figures.draw_time_offsets(str(tmp_path / "two"), DESCRIPTION, rows, chosen)
    for file_name in first:
        assert os.path.getsize(file_name) > 20000
    assert fingerprint(first[1]) == fingerprint(second[1])        # the same numbers give the same PDF
    with open(first[0], "rb") as content:
        head = content.read(24)
    width = int.from_bytes(head[16:20], "big")
    assert width == 13 * figures.RASTER_DOTS_PER_INCH
