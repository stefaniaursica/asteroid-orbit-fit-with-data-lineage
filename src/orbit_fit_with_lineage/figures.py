# -*- coding: utf-8 -*-
"""
figures.py
==========

    THE THREE FIGURES OF THE PROJECT
    --------------------------------
    residuals            how the fit converged, and what is left between
                         the observations and the fitted orbit; a third
                         panel when the times of one observatory were moved
    information budget   how many bits each observatory contributed to
                         the orbit, and how that compares with the
                         number of its observations
    time offsets         the time offset of every observatory that can be
                         judged, and for one of them the residuals against
                         the apparent motion of the asteroid

The page
--------
    Every position is given in inches from the lower left corner of the
    page, so that a change of one distance moves one thing. Under the
    title stand the description of the run and one line of notes that
    says how to read the panels. No text lies on the data: legends and
    notes stand above the panels, and the labels of single dots carry a
    white outline that lifts them off the lines behind them.

Typefaces and colours
---------------------
    Titles are set in Cormorant Garamond SemiBold, labels and all
    numbers in Jost Medium. Both typefaces are bundled with their
    licences in the folder typefaces_for_figures. Colours are from the
    palette of Okabe and Ito, which stays distinct for colour blind
    readers and in grey.

Files written
-------------
    Every figure is saved twice: as PNG at 300 dots per inch, and as PDF
    with the text kept as text and the typefaces inside. The PDF holds
    no date, so the same numbers give the same file, byte for byte.

Author : Stefania Ursica
Year   : 2026
"""

import os
import textwrap

import matplotlib
matplotlib.use("Agg")                       # draw into files, no window needed
import matplotlib.pyplot as plt
import matplotlib.text
import numpy as np
from matplotlib import font_manager
from matplotlib import patheffects
from matplotlib.ticker import FuncFormatter, NullFormatter

from .printing import say_fact

FOLDER_OF_TYPEFACES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "typefaces_for_figures")
TYPEFACE_FILES = ("CormorantGaramond-SemiBold.ttf", "Jost-500-Medium.ttf")

SIZE_TITLE = 28
SIZE_SUBTITLE = 17
SIZE_PANEL_TITLE = 17.5
SIZE_AXIS_LABEL = 13
SIZE_TICK = 12
SIZE_NOTE = 12

COLOUR_RIGHT_ASCENSION = "#0072B2"      # blue
COLOUR_DECLINATION = "#D55E00"          # vermillion
COLOUR_BARS = "#0072B2"
COLOUR_HIGHLIGHT = "#D55E00"
COLOUR_GUIDE = "0.55"
COLOUR_TEXT = "black"

LEFT_EDGE = 0.98                        # left end of title, description and notes, in inches
RIGHT_MARGIN = 0.32
CENTRE_OF_TITLE_BELOW_TOP = 0.52
CENTRE_OF_DESCRIPTION_BELOW_TOP = 0.99
CENTRE_OF_NOTES_BELOW_TOP = 1.38
TOP_OF_PANELS_BELOW_TOP = 2.12
RASTER_DOTS_PER_INCH = 300


def prepare_typefaces():
    """
    Register the bundled typefaces.

    Returns
    -------
    title, labels : matplotlib.font_manager.FontProperties
        Without the bundled files, the DejaVu faces of Matplotlib are used.
    """
    files = [os.path.join(FOLDER_OF_TYPEFACES, name) for name in TYPEFACE_FILES]
    if all(os.path.exists(file_name) for file_name in files):
        for file_name in files:
            font_manager.fontManager.addfont(file_name)
        return tuple(font_manager.FontProperties(fname=file_name) for file_name in files)
    return (font_manager.FontProperties(family="DejaVu Serif", weight="bold"),
            font_manager.FontProperties(family="DejaVu Sans"))


class Page:
    """
    One figure with its title block, measured in inches.

    Parameters
    ----------
    width, height : float
        Size of the page in inches.
    title_text, description : str
        The title, and the line under it that names the run.
    """

    def __init__(self, width, height, title_text, description):
        self.width, self.height = width, height
        self.title, self.labels = prepare_typefaces()
        self.figure = plt.figure(figsize=(width, height), facecolor="white")
        self.write(LEFT_EDGE, height - CENTRE_OF_TITLE_BELOW_TOP, title_text, self.title, SIZE_TITLE)
        self.write(LEFT_EDGE, height - CENTRE_OF_DESCRIPTION_BELOW_TOP, description, self.title, SIZE_SUBTITLE)

    def write(self, left, centre, text, typeface, size, **more):
        """Text at a place given in inches from the lower left corner of the page."""
        settings = dict(fontproperties=typeface, fontsize=size, color=COLOUR_TEXT, ha="left", va="center")
        settings.update(more)
        return self.figure.text(left / self.width, centre / self.height, text, **settings)

    def axes(self, left, bottom, width, height):
        """New axes at a place given in inches, with the look shared by all panels."""
        axis = self.figure.add_axes([left / self.width, bottom / self.height,
                                     width / self.width, height / self.height])
        axis.spines["top"].set_visible(False)
        axis.spines["right"].set_visible(False)
        for spine in axis.spines.values():
            spine.set_linewidth(0.9)
        return axis

    def style_ticks(self, axis):
        """Typeface and size of the tick numbers. Called after the scales are set."""
        axis.tick_params(direction="out", length=4.5, width=0.9, colors=COLOUR_TEXT, which="major")
        axis.tick_params(direction="out", length=2.5, width=0.7, colors=COLOUR_TEXT, which="minor")
        for label in axis.get_xticklabels() + axis.get_yticklabels():
            label.set_fontproperties(self.labels)
            label.set_fontsize(SIZE_TICK)

    def panel_title(self, axis, text):
        axis.set_title(text, fontproperties=self.title, fontsize=SIZE_PANEL_TITLE, loc="left", pad=13)

    def legend_of_dots(self, axis, entries):
        """
        A legend of coloured dots above the right end of a panel, on the
        line of its title. It is shrunk until it keeps clear of the title.

        Parameters
        ----------
        entries : sequence of (text, colour), in reading order
        """
        self.figure.canvas.draw()
        inches_per_dot = self.width / self.figure.bbox.width
        panel = axis.get_position()
        level = panel.y1 * self.height + 0.31
        end_of_title = axis.title.get_window_extent().x1 * inches_per_dot
        size, artists = SIZE_NOTE, []
        while True:
            for artist in artists:
                artist.remove()
            artists, right_end = [], panel.x1 * self.width
            for text, colour in reversed(entries):
                written = self.write(right_end, level, text, self.labels, size, ha="right")
                self.figure.canvas.draw()
                left_of_text = written.get_window_extent().x0 * inches_per_dot
                dot = plt.Line2D([(left_of_text - 0.14) / self.width], [level / self.height], marker="o",
                                 markersize=0.62 * size, color=colour, linewidth=0)
                self.figure.add_artist(dot)
                artists += [written, dot]
                right_end = left_of_text - 0.5
            if right_end > end_of_title + 0.1 or size <= 8.0:
                return
            size -= 0.5

    def notes(self, sentences):
        """One line of notes under the description, shrunk until it ends inside the page."""
        line = self.write(LEFT_EDGE, self.height - CENTRE_OF_NOTES_BELOW_TOP, "    ".join(sentences),
                          self.labels, SIZE_NOTE)
        self.figure.canvas.draw()
        widest_allowed = (self.width - RIGHT_MARGIN) / self.width * self.figure.bbox.width
        while line.get_window_extent().x1 > widest_allowed and line.get_fontsize() > 8.0:
            line.set_fontsize(line.get_fontsize() - 0.25)
            self.figure.canvas.draw()

    def save(self, folder, stem):
        """Write the PNG and the PDF, and return their two file names."""
        os.makedirs(folder, exist_ok=True)
        png_file, pdf_file = os.path.join(folder, stem + ".png"), os.path.join(folder, stem + ".pdf")
        self.figure.savefig(png_file, dpi=RASTER_DOTS_PER_INCH, facecolor="white")
        matplotlib.rcParams["pdf.fonttype"] = 42          # keep the typefaces inside the PDF
        self.figure.savefig(pdf_file, dpi=RASTER_DOTS_PER_INCH, facecolor="white",
                            metadata={"CreationDate": None, "ModDate": None})
        plt.close(self.figure)
        say_fact("figure written", png_file)
        say_fact("figure written", pdf_file)
        return png_file, pdf_file


def plain_numbers_on_a_logarithmic_axis(one_axis):
    """
    Write the ticks of a logarithmic axis as plain numbers (0.01, 1, 100)
    in place of powers of ten, so that they take the typeface of every
    other number on the page.
    """
    one_axis.set_major_formatter(FuncFormatter(
        lambda value, _position: "" if value <= 0.0 else ("%d" % round(value) if value >= 1.0 else "%g" % value)))
    one_axis.set_minor_formatter(NullFormatter())


def draw_residuals(folder, description, scatter_after_each_repetition_arcsec, years,
                   residual_right_ascension_arcsec, residual_declination_arcsec, times_moved=None):
    """
    The scatter of the residuals at every repetition of the fit, and the
    residuals of the last repetition against time. When the check of the
    reported times moved the times of some observations, a third panel
    shows the residuals of the same fit repeated with those times moved,
    and rings mark the observations concerned in both panels.

    Parameters
    ----------
    scatter_after_each_repetition_arcsec : sequence of float
        Root mean square of all residuals at repetition 1, 2, ... The first
        value belongs to the first guess, each later one to the numbers that
        the corrections before it produced.
    years : array, one value per observation
    residual_right_ascension_arcsec, residual_declination_arcsec : arrays
        Observed minus computed, in arcseconds on the sky.
    times_moved : dict or None
        "residual_right_ascension_arcsec", "residual_declination_arcsec"
                    the residuals with the times moved, one value per observation
        "marked"    True for every observation whose time was moved
        "moves"     one dict per period moved: "code", "span", "offset_seconds", "observations"

    Returns
    -------
    png_file, pdf_file : str
    """
    height_of_panels = 7.3 - TOP_OF_PANELS_BELOW_TOP - 0.92
    room_between_b_and_c = 1.34
    with_third_panel = times_moved is not None
    page = Page(13.0, 7.3 + (height_of_panels + room_between_b_and_c if with_third_panel else 0.0),
                "Residuals of the orbit fit", description)
    bottom_of_first_row = page.height - TOP_OF_PANELS_BELOW_TOP - height_of_panels
    axis_convergence = page.axes(LEFT_EDGE + 0.02, bottom_of_first_row, 3.25, height_of_panels)
    left_of_time = LEFT_EDGE + 3.25 + 1.25
    width_of_time = page.width - RIGHT_MARGIN - left_of_time
    axis_time = page.axes(left_of_time, bottom_of_first_row, width_of_time, height_of_panels)

    # ---- panel a: scatter at each repetition ---------------------------------
    repetitions = np.arange(1, len(scatter_after_each_repetition_arcsec) + 1)
    axis_convergence.plot(repetitions, scatter_after_each_repetition_arcsec, color=COLOUR_BARS,
                          linewidth=2.4, marker="o", markersize=8, clip_on=False, zorder=3)
    axis_convergence.set_yscale("log")
    plain_numbers_on_a_logarithmic_axis(axis_convergence.yaxis)
    axis_convergence.set_xticks(repetitions)
    axis_convergence.set_xlim(0.7, len(repetitions) + 0.3)
    page.panel_title(axis_convergence, "a   Scatter at each repetition")
    axis_convergence.set_xlabel("repetition of the least squares step", fontproperties=page.labels,
                                fontsize=SIZE_AXIS_LABEL, labelpad=6)
    axis_convergence.set_ylabel("root mean square of the residuals (arcseconds)",
                                fontproperties=page.labels, fontsize=SIZE_AXIS_LABEL, labelpad=6)
    axis_convergence.text(1.0, 0.98, "at the last repetition:\n%.2f arcseconds"
                          % float(scatter_after_each_repetition_arcsec[-1]),
                          transform=axis_convergence.transAxes, ha="right", va="top",
                          fontproperties=page.labels, fontsize=SIZE_NOTE, color=COLOUR_TEXT, linespacing=1.0)
    page.style_ticks(axis_convergence)

    # ---- panels b and c: what is left after the fit ----------------------------
    right_ascension = np.asarray(residual_right_ascension_arcsec, dtype=float)
    declination = np.asarray(residual_declination_arcsec, dtype=float)
    years = np.asarray(years, dtype=float)
    both = np.concatenate([right_ascension, declination])
    spread = 1.4826 * np.median(np.abs(both - np.median(both)))
    limit = max(6.0 * spread, 1.0e-6)                    # the same frame for b and c, set by the fit as reported
    marked = np.asarray(times_moved["marked"], dtype=bool) if with_third_panel else np.zeros(len(years), bool)

    def draw_what_is_left(axis, in_right_ascension, in_declination, title):
        """One panel of residuals against time; returns how many values lie beyond its frame."""
        axis.axhline(0.0, color=COLOUR_GUIDE, linewidth=0.9, zorder=1)
        for values, colour in ((in_right_ascension, COLOUR_RIGHT_ASCENSION), (in_declination, COLOUR_DECLINATION)):
            inside = np.abs(values) <= limit
            axis.scatter(years[inside], values[inside], s=11, color=colour, alpha=0.6, linewidths=0,
                         rasterized=True, zorder=2)
            ringed = inside & marked
            axis.scatter(years[ringed], values[ringed], s=30, facecolors="none", edgecolors="black",
                         linewidths=0.55, rasterized=True, zorder=3)
            # A value beyond the frame is drawn at the edge of the frame, as a triangle that points outwards.
            for sign, marker in ((1.0, "^"), (-1.0, "v")):
                outside = sign * values > limit
                axis.scatter(years[outside], np.full(int(outside.sum()), sign * 0.972 * limit), s=38,
                             marker=marker, color=colour, linewidths=0, zorder=4)
        axis.set_ylim(-limit, limit)
        page.panel_title(axis, title)
        axis.set_xlabel("year", fontproperties=page.labels, fontsize=SIZE_AXIS_LABEL, labelpad=6)
        axis.set_ylabel("observed minus computed (arcseconds)", fontproperties=page.labels,
                        fontsize=SIZE_AXIS_LABEL, labelpad=6)
        axis.ticklabel_format(axis="x", useOffset=False)
        page.style_ticks(axis)
        return int(np.count_nonzero(np.abs(np.concatenate([in_right_ascension, in_declination])) > limit))

    beyond = draw_what_is_left(axis_time, right_ascension, declination, "b   What is left after the fit")
    # The legend of panel b stands above its right end, on the line of the panel titles.
    page.legend_of_dots(axis_time, (("right ascension, on the sky", COLOUR_RIGHT_ASCENSION),
                                    ("declination", COLOUR_DECLINATION)))

    if with_third_panel:
        moved_right_ascension = np.asarray(times_moved["residual_right_ascension_arcsec"], dtype=float)
        moved_declination = np.asarray(times_moved["residual_declination_arcsec"], dtype=float)
        axis_moved = page.axes(left_of_time, 0.92, width_of_time, height_of_panels)
        axis_moved.set_xlim(axis_time.get_xlim())
        draw_what_is_left(axis_moved, moved_right_ascension, moved_declination,
                          "c   The same fit, with the times of the ringed observations moved")

        def scatter_of(first, second, chosen):
            return float(np.sqrt(np.mean(np.concatenate([first[chosen], second[chosen]]) ** 2)))
        everything = np.ones(len(years), dtype=bool)
        moves = times_moved["moves"]
        if len(moves) == 1:
            paragraphs = ["Rings mark the %d observations that %s reported from %s."
                          % (moves[0]["observations"], moves[0]["code"], moves[0]["span"]),
                          "Panel c repeats panel b after one change. The times of these observations are moved "
                          "by %.1f seconds, and the orbit is fitted again." % moves[0]["offset_seconds"]]
        else:
            paragraphs = ["Rings mark the %d observations whose reported times stand out (%s)."
                          % (int(marked.sum()), ", ".join(sorted({move["code"] for move in moves}))),
                          "Panel c repeats panel b after one change. The times of these observations are moved "
                          "by the offsets that the check found, and the orbit is fitted again."]
        paragraphs.append("Their scatter falls from %.3f to %.3f arcseconds. The scatter of all observations "
                          "goes from %.4f to %.4f."
                          % (scatter_of(right_ascension, declination, marked),
                             scatter_of(moved_right_ascension, moved_declination, marked),
                             scatter_of(right_ascension, declination, everything),
                             scatter_of(moved_right_ascension, moved_declination, everything)))
        # The text stands in the lower left of the page, beside panel c, in lines short enough for its column.
        height_of_line = 0.95 * SIZE_PANEL_TITLE / 72.0
        top = 0.92 + height_of_panels
        for paragraph in paragraphs:
            lines = textwrap.wrap(paragraph, width=30)
            page.write(LEFT_EDGE, top, "\n".join(lines), page.title, SIZE_PANEL_TITLE, va="top", linespacing=0.95)
            top -= height_of_line * len(lines) + 0.34

    sentences = ["Panel b: %d observations, two angles each." % len(years)]
    if beyond:
        sentences.append("Triangles at the edge of the frame: %d %s beyond it. The frame covers six times "
                         "the typical scatter." % (beyond, "value lies" if beyond == 1 else "values lie"))
    page.notes(sentences)
    return page.save(folder, "residuals_of_the_orbit_fit")


def box_of_the_word(annotation, renderer):
    """The rectangle that the letters of an annotation fill on the page, without its joining line."""
    annotation.update_positions(renderer)               # move the letters to their place beside the dot first
    return matplotlib.text.Text.get_window_extent(annotation, renderer)


def _label_dots_without_overlap(page, axis, across, upwards, words):
    """
    Write one word beside each dot, where it meets neither a word
    already written nor another of these dots.

    Eight places close around the dot are tried first. In a tight group
    they may all be taken; then the same eight directions are tried
    further out, twice, and a word that stands away from its dot is
    joined to it by a thin line. A word that finds no free place at all
    takes the first one. The scales and limits of the axes must be final
    before this is called.
    """
    directions = ((9, 7, "left", "bottom"), (9, -7, "left", "top"), (-9, 7, "right", "bottom"),
                  (-9, -7, "right", "top"), (0, 11, "center", "bottom"), (0, -11, "center", "top"),
                  (12, 0, "left", "center"), (-12, 0, "right", "center"))
    places = [(distance * sideways, distance * up, horizontal, vertical, distance > 1.0)
              for distance in (1.0, 2.6, 4.4) for sideways, up, horizontal, vertical in directions]

    def write(index, place):
        sideways, up, horizontal, vertical, away = place
        line = dict(arrowstyle="-", linewidth=0.7, color="0.3", shrinkA=1, shrinkB=5) if away else None
        return axis.annotate(words[index], xy=(across[index], upwards[index]), xytext=(sideways, up),
                             textcoords="offset points", ha=horizontal, va=vertical, arrowprops=line,
                             fontproperties=page.labels, fontsize=SIZE_NOTE, color=COLOUR_TEXT, zorder=4,
                             path_effects=[patheffects.withStroke(linewidth=3.2, foreground="white")])

    page.figure.canvas.draw()
    renderer = page.figure.canvas.get_renderer()
    dots = axis.transData.transform(np.column_stack([across, upwards]))
    reach = 7.0 * page.figure.dpi / 72.0                 # half the width of a dot with some air, in dots of the page
    taken = []
    for index in range(len(words)):
        for place in places:
            written = write(index, place)
            box = box_of_the_word(written, renderer)
            meets_a_word = any(box.overlaps(other) for other in taken)
            meets_a_dot = any(box.x0 - reach < x < box.x1 + reach and box.y0 - reach < y < box.y1 + reach
                              for number, (x, y) in enumerate(dots) if number != index)
            if not meets_a_word and not meets_a_dot:
                break
            written.remove()
        else:
            written = write(index, places[0])
            box = box_of_the_word(written, renderer)
        taken.append(box)


def draw_information_budget(folder, description, rows_of_budget, number_of_bars=12, number_of_labels=5):
    """
    The most informative observatories as bars with their numbers beside
    them, and below them every observatory as one dot, information
    against number of observations, with the meaning of a bit in words.

    Parameters
    ----------
    rows_of_budget : list of dict
        One per observatory, sorted from most to least informative, with
        the keys "code", "name", "observations", "bits" and
        "share_of_leverage_percent".
    number_of_bars : int
        How many observatories panel a shows.
    number_of_labels : int
        How many of the most informative dots of panel b carry their code.

    Returns
    -------
    png_file, pdf_file : str
    """
    finite = [row for row in rows_of_budget if np.isfinite(row["bits"])]
    shown = finite[:number_of_bars]

    # ---- the page: panel a above, panel b and the words below ----------------
    height_of_bars = 0.40 * len(shown) + 0.25
    height_of_dots = 3.7
    bottom_of_dots = 0.95
    bottom_of_bars = bottom_of_dots + height_of_dots + 1.72
    page = Page(13.0, bottom_of_bars + height_of_bars + TOP_OF_PANELS_BELOW_TOP + 0.30,
                "Information about the orbit, by observatory", description)
    left_of_bars, width_of_bars = 5.62, 3.95
    axis_bars = page.axes(left_of_bars, bottom_of_bars, width_of_bars, height_of_bars)
    axis_dots = page.axes(LEFT_EDGE + 0.02, bottom_of_dots, 5.5, height_of_dots)

    # ---- panel a: the most informative observatories -----------------------
    positions = np.arange(len(shown))[::-1]
    axis_bars.barh(positions, [row["bits"] for row in shown], color=COLOUR_BARS, height=0.62)
    names = []
    for row in shown:
        name = row["name"] if row["name"] else "observatory"
        if len(name) > 44:
            name = name[:42].rstrip(" ,") + "..."
        names.append("%s   %s" % (row["code"], name))
    axis_bars.set_yticks(positions)
    axis_bars.set_yticklabels(names)
    axis_bars.set_xlim(0.0, 1.04 * max(row["bits"] for row in shown))
    axis_bars.set_ylim(-0.55, len(shown) - 0.45)
    axis_bars.set_xlabel("information about the orbit (bits)", fontproperties=page.labels,
                         fontsize=SIZE_AXIS_LABEL, labelpad=6)
    page.style_ticks(axis_bars)
    axis_bars.tick_params(axis="y", length=0, pad=9)

    # The numbers of every bar stand in three columns to the right of the bars.
    columns = (("bits", 10.50, lambda row: "%.2f" % row["bits"]),
               ("observations", 11.72, lambda row: "%d" % row["observations"]),
               ("leverage", page.width - RIGHT_MARGIN, lambda row: "%.1f %%" % row["share_of_leverage_percent"]))
    beside = axis_bars.get_yaxis_transform()            # across: fraction of the panel; upwards: bar position
    for heading, right_end_inches, as_text in columns:
        across = (right_end_inches - left_of_bars) / width_of_bars
        axis_bars.text(across, len(shown) - 0.28, heading, transform=beside, ha="right", va="bottom",
                       fontproperties=page.labels, fontsize=SIZE_NOTE, color=COLOUR_TEXT, clip_on=False)
        for position, row in zip(positions, shown):
            axis_bars.text(across, position, as_text(row), transform=beside, ha="right", va="center",
                           fontproperties=page.labels, fontsize=SIZE_NOTE, color=COLOUR_TEXT, clip_on=False)
    page.write(LEFT_EDGE, bottom_of_bars + height_of_bars + 0.31,
               "a   The %d most informative observatories" % len(shown), page.title, SIZE_PANEL_TITLE)

    # ---- panel b: information against number of observations ---------------
    counts = np.array([row["observations"] for row in finite], dtype=float)
    bits = np.array([row["bits"] for row in finite], dtype=float)
    positive = bits > 0.0
    counts, bits = counts[positive], bits[positive]
    codes = [row["code"] for row, keep in zip(finite, positive) if keep]
    lowest_count, highest_count = max(counts.min() / 1.6, 0.6), counts.max() * 1.6
    lowest_bits, highest_bits = bits.min() / 2.5, bits.max() * 2.5
    for bits_per_observation in (1.0, 0.1, 0.01, 0.001):
        line = np.array([lowest_count, highest_count])
        axis_dots.plot(line, bits_per_observation * line, color=COLOUR_GUIDE, linewidth=0.9,
                       linestyle=(0, (4, 3)), zorder=1)
    labelled = min(number_of_labels, len(codes))
    axis_dots.scatter(counts[labelled:], bits[labelled:], s=58, color=COLOUR_BARS, alpha=0.8, linewidths=0,
                      zorder=2)
    axis_dots.scatter(counts[:labelled], bits[:labelled], s=78, color=COLOUR_HIGHLIGHT, linewidths=0, zorder=3)
    axis_dots.set_xscale("log")
    axis_dots.set_yscale("log")
    plain_numbers_on_a_logarithmic_axis(axis_dots.xaxis)
    plain_numbers_on_a_logarithmic_axis(axis_dots.yaxis)
    axis_dots.set_xlim(lowest_count, highest_count)
    axis_dots.set_ylim(lowest_bits, highest_bits)
    _label_dots_without_overlap(page, axis_dots, counts[:labelled], bits[:labelled], codes[:labelled])
    page.panel_title(axis_dots, "b   Information and number of observations")
    axis_dots.set_xlabel("observations of this observatory in the fit", fontproperties=page.labels,
                         fontsize=SIZE_AXIS_LABEL, labelpad=6)
    axis_dots.set_ylabel("information about the orbit (bits)", fontproperties=page.labels,
                         fontsize=SIZE_AXIS_LABEL, labelpad=6)
    page.style_ticks(axis_dots)

    # ---- the meaning of the numbers, in words, beside panel b -------------
    left_of_words = LEFT_EDGE + 0.02 + 5.5 + 0.75
    top_of_words = bottom_of_dots + height_of_dots
    page.write(left_of_words, top_of_words, "One bit: without this observatory, the volume\n"
               "in which the six numbers of the orbit probably\nlie would be twice as large.",
               page.title, SIZE_PANEL_TITLE, va="top", linespacing=0.95)
    page.write(left_of_words, top_of_words - 1.35, "Bits of different observatories do not add up,\n"
               "because observatories overlap in what they\ntell about the orbit.",
               page.title, SIZE_PANEL_TITLE, va="top", linespacing=0.95)
    page.write(left_of_words, top_of_words - 2.70, "Leverage: how strongly the observations of one\n"
               "observatory pull on the six numbers. The shares\nof all observatories add up to 100 percent.",
               page.title, SIZE_PANEL_TITLE, va="top", linespacing=0.95)

    page.notes(["One dot in b: one observatory, %d in all." % len(codes),
                "Dashed lines in b, from upper left to lower right: 1, 0.1, 0.01 and 0.001 bit per observation.",
                "Dots with a code: the %d most informative." % labelled])
    return page.save(folder, "information_budget_per_observatory")


def draw_time_offsets(folder, description, rows_of_offsets, chosen):
    """
    The time offset of every observatory that can be judged, with its
    standard error, and for one observatory the evidence behind its
    offset: residual against apparent motion, both angles together.

    Parameters
    ----------
    rows_of_offsets : list of dict
        One per observatory that can be judged, with the keys "code",
        "name", "offset_seconds", "standard_error_seconds", "nights" and
        "stands_out".
    chosen : dict
        The observatory of panel b, with the keys
        "code", "name"                 its code and name
        "motion_arcsec_per_minute"     numpy.ndarray, shape (observations, 2)
        "residual_arcsec"              numpy.ndarray, shape (observations, 2),
                                       against the orbit of the other observatories
        "filled"                       numpy.ndarray of bool, shape (observations,):
                                       the observations the straight line belongs to
        "slope_seconds"                the time offset of those observations
        "text_of_filled", "text_of_open"   what the filled and the open dots are, in words;
                                       text_of_open is empty when every dot is filled
        "sentence_about_open_dots"     optional: one sentence of at most two lines
                                       on what the open dots show

    Returns
    -------
    png_file, pdf_file : str
    """
    shown = sorted(rows_of_offsets, key=lambda row: row["standard_error_seconds"])

    # ---- the page: panel a above, panel b and the words below ----------------
    height_of_rows = 0.31 * len(shown) + 0.25
    height_of_dots = 3.7
    bottom_of_dots = 0.95
    bottom_of_rows = bottom_of_dots + height_of_dots + 1.72
    page = Page(13.0, bottom_of_rows + height_of_rows + TOP_OF_PANELS_BELOW_TOP + 0.30,
                "Time offsets of the observatories", description)
    left_of_rows, width_of_rows = 5.62, 3.95
    axis_rows = page.axes(left_of_rows, bottom_of_rows, width_of_rows, height_of_rows)
    axis_dots = page.axes(LEFT_EDGE + 0.02, bottom_of_dots, 5.5, height_of_dots)

    # ---- panel a: one row per observatory, the most certain on top ----------
    positions = np.arange(len(shown))[::-1]
    offsets = np.array([row["offset_seconds"] for row in shown], dtype=float)
    errors = np.array([row["standard_error_seconds"] for row in shown], dtype=float)
    colours = [COLOUR_HIGHLIGHT if row["stands_out"] else COLOUR_BARS for row in shown]
    axis_rows.axvline(0.0, color=COLOUR_GUIDE, linewidth=0.9, zorder=1)
    for position, offset, error, colour in zip(positions, offsets, errors, colours):
        axis_rows.plot([offset - error, offset + error], [position, position], color=colour, linewidth=2.6,
                       solid_capstyle="butt", zorder=2)
        axis_rows.plot([offset], [position], marker="o", markersize=7.5, color=colour, markeredgecolor="white",
                       markeredgewidth=0.9, zorder=3)
    names = []
    for row in shown:
        name = row["name"] if row["name"] else "observatory"
        if len(name) > 44:
            name = name[:42].rstrip(" ,") + "..."
        names.append("%s   %s" % (row["code"], name))
    axis_rows.set_yticks(positions)
    axis_rows.set_yticklabels(names)
    for label, colour in zip(axis_rows.get_yticklabels(), colours):
        label.set_color(colour if colour == COLOUR_HIGHLIGHT else COLOUR_TEXT)
    reach = 1.06 * max(np.max(np.abs(offsets - errors)), np.max(np.abs(offsets + errors)))
    axis_rows.set_xlim(-reach, reach)
    axis_rows.set_ylim(-0.6, len(shown) - 0.4)
    axis_rows.set_xlabel("time offset: true time minus reported time (seconds)", fontproperties=page.labels,
                         fontsize=SIZE_AXIS_LABEL, labelpad=6)
    page.style_ticks(axis_rows)
    axis_rows.tick_params(axis="y", length=0, pad=9)
    for label, colour in zip(axis_rows.get_yticklabels(), colours):
        label.set_color(colour if colour == COLOUR_HIGHLIGHT else COLOUR_TEXT)

    columns = (("offset (s)", 10.50, lambda row: "%+.1f" % row["offset_seconds"]),
               ("standard error (s)", 12.02, lambda row: "%.1f" % row["standard_error_seconds"]),
               ("nights", page.width - RIGHT_MARGIN, lambda row: "%d" % row["nights"]))
    beside = axis_rows.get_yaxis_transform()
    for heading, right_end_inches, as_text in columns:
        across = (right_end_inches - left_of_rows) / width_of_rows
        axis_rows.text(across, len(shown) - 0.28, heading, transform=beside, ha="right", va="bottom",
                       fontproperties=page.labels, fontsize=SIZE_NOTE, color=COLOUR_TEXT, clip_on=False)
        for position, row, colour in zip(positions, shown, colours):
            axis_rows.text(across, position, as_text(row), transform=beside, ha="right", va="center",
                           fontproperties=page.labels, fontsize=SIZE_NOTE, clip_on=False,
                           color=colour if colour == COLOUR_HIGHLIGHT else COLOUR_TEXT)
    page.write(LEFT_EDGE, bottom_of_rows + height_of_rows + 0.31,
               "a   Time offset of each of the %d observatories with three nights or more" % len(shown),
               page.title, SIZE_PANEL_TITLE)

    # ---- panel b: residual against apparent motion for one observatory ------
    motion = np.asarray(chosen["motion_arcsec_per_minute"], dtype=float)
    residual = np.asarray(chosen["residual_arcsec"], dtype=float)
    filled = np.asarray(chosen["filled"], dtype=bool)
    for column, colour in ((0, COLOUR_RIGHT_ASCENSION), (1, COLOUR_DECLINATION)):
        axis_dots.scatter(motion[~filled, column], residual[~filled, column], s=34, facecolors="white",
                          edgecolors=colour, linewidths=1.2, zorder=2)
        axis_dots.scatter(motion[filled, column], residual[filled, column], s=34, color=colour, alpha=0.75,
                          linewidths=0, zorder=3)
    widest = 1.12 * np.max(np.abs(motion))
    highest = 1.15 * np.max(np.abs(residual))
    line = np.array([-widest, widest])
    slope = chosen["slope_seconds"] / 60.0                       # arcseconds of residual per arcsecond per minute
    axis_dots.plot(line, slope * line, color=COLOUR_TEXT, linewidth=1.4, zorder=4)
    axis_dots.axhline(0.0, color=COLOUR_GUIDE, linewidth=0.9, zorder=1)
    axis_dots.axvline(0.0, color=COLOUR_GUIDE, linewidth=0.9, zorder=1)
    axis_dots.set_xlim(-widest, widest)
    axis_dots.set_ylim(-highest, highest)
    end_of_line = min(0.80 * widest, 0.80 * highest / abs(slope)) if slope else 0.8 * widest
    axis_dots.annotate("slope: %.1f seconds" % chosen["slope_seconds"],
                       xy=(end_of_line, slope * end_of_line), xytext=(-10, 12 if slope >= 0 else -12),
                       textcoords="offset points", ha="right", va="bottom" if slope >= 0 else "top",
                       fontproperties=page.labels, fontsize=SIZE_NOTE, color=COLOUR_TEXT)
    page.panel_title(axis_dots, "b   %s: residual against apparent motion" % chosen["code"])
    axis_dots.set_xlabel("apparent motion of the asteroid in one angle (arcseconds per minute)",
                         fontproperties=page.labels, fontsize=SIZE_AXIS_LABEL, labelpad=6)
    axis_dots.set_ylabel("residual in that angle (arcseconds)", fontproperties=page.labels,
                         fontsize=SIZE_AXIS_LABEL, labelpad=6)
    page.style_ticks(axis_dots)

    # ---- the legend of panel b and the meaning of the picture, in words ------
    left_of_words = LEFT_EDGE + 0.02 + 5.5 + 0.75
    top_of_words = bottom_of_dots + height_of_dots
    for number, (text, colour) in enumerate((("right ascension, on the sky", COLOUR_RIGHT_ASCENSION),
                                             ("declination", COLOUR_DECLINATION))):
        level = top_of_words - 0.10 - 0.33 * number
        page.figure.add_artist(plt.Line2D([(left_of_words + 0.08) / page.width], [level / page.height],
                                          marker="o", markersize=7.5, color=colour, linewidth=0))
        page.write(left_of_words + 0.30, level, text, page.labels, SIZE_NOTE)
    page.write(left_of_words, top_of_words - 0.98, "One time offset fits both angles: the dots of\n"
               "right ascension and of declination lie along\none straight line through zero.",
               page.title, SIZE_PANEL_TITLE, va="top", linespacing=0.95)
    page.write(left_of_words, top_of_words - 2.20, "The slope of that line is the time offset.\n"
               "A positive slope: the asteroid stood at the\nmeasured place later than reported.",
               page.title, SIZE_PANEL_TITLE, va="top", linespacing=0.95)
    if chosen.get("sentence_about_open_dots"):
        page.write(left_of_words, top_of_words - 3.42, chosen["sentence_about_open_dots"],
                   page.title, SIZE_PANEL_TITLE, va="top", linespacing=0.95)

    sentences = ["Bars in a: one standard error to each side.",
                 "Residuals: against the orbit that all other observatories fix.",
                 "Filled dots in b: %s." % chosen["text_of_filled"]]
    if chosen["text_of_open"]:
        sentences.append("Open dots: %s." % chosen["text_of_open"])
    page.notes(sentences)
    return page.save(folder, "time_offsets_of_the_observatories")
