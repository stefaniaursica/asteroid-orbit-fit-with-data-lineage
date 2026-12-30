# -*- coding: utf-8 -*-
"""
test_information_budget.py
==========================

Checks of the information budget against answers that can be worked out
by hand, and against a slower calculation that removes a group and
computes both covariance determinants directly.

All numbers in this file are made up for the tests: they check the
method and are not reported as results.

Author : Stefania Ursica
Year   : 2026
"""

import numpy as np
import pytest

from orbit_fit_with_lineage import information_budget as budget


def made_up_design_matrix(number_of_rows=400, number_of_parameters=6, seed=7):
    """Rows of very different size, as partial derivatives of real observations are."""
    generator = np.random.default_rng(seed)
    design = generator.normal(size=(number_of_rows, number_of_parameters))
    return design * np.array([1.0e-11, 3.0e-11, 2.0e-12, 4.0e-5, 1.0e-5, 7.0e-6])[:number_of_parameters]


def bits_by_removing_the_group(design, rows_of_group):
    """The definition itself: determinants of the information with and without the group."""
    scale = np.linalg.norm(design, axis=0)
    scaled = design / scale
    with_all = np.linalg.slogdet(scaled.T @ scaled)[1]
    kept = scaled[~rows_of_group]
    without_group = np.linalg.slogdet(kept.T @ kept)[1]
    return 0.5 * (with_all - without_group) / np.log(2.0)


def test_four_equal_measurements_of_one_number():
    """
    Four equally good measurements of a single quantity. Each one has a
    leverage of 1/4, and removing it widens the error by the factor
    sqrt(4/3): -1/2 * log2(1 - 1/4) = 0.2075 bits.
    """
    orthonormal = budget.orthonormal_factor(np.ones((4, 1)))
    leverages = budget.leverage_of_each_row(orthonormal)
    assert leverages == pytest.approx([0.25, 0.25, 0.25, 0.25])
    assert budget.bits_of_each_row(leverages) == pytest.approx([0.2075187496] * 4)
    assert budget.bits_of_group(orthonormal, [0, 1]) == pytest.approx(0.5)     # half of the data: one half bit


def test_leverages_add_up_to_the_number_of_parameters():
    design = made_up_design_matrix()
    leverages = budget.leverage_of_each_row(budget.orthonormal_factor(design))
    assert leverages.sum() == pytest.approx(6.0, abs=1.0e-10)
    assert leverages.min() >= 0.0 and leverages.max() <= 1.0


def test_group_formula_equals_the_definition():
    design = made_up_design_matrix()
    orthonormal = budget.orthonormal_factor(design)
    rows_of_group = np.zeros(design.shape[0], dtype=bool)
    rows_of_group[50:170] = True
    assert budget.bits_of_group(orthonormal, rows_of_group) == pytest.approx(
        bits_by_removing_the_group(design, rows_of_group), rel=1.0e-9)


def test_single_row_is_a_group_of_one():
    design = made_up_design_matrix()
    orthonormal = budget.orthonormal_factor(design)
    single = budget.bits_of_each_row(budget.leverage_of_each_row(orthonormal))
    for row in (0, 17, 399):
        assert budget.bits_of_group(orthonormal, [row]) == pytest.approx(single[row], rel=1.0e-9)


def test_units_of_the_parameters_do_not_matter():
    """Metres or kilometres, seconds or days: the bits must stay the same."""
    design = made_up_design_matrix()
    labels = np.array(["A"] * 100 + ["B"] * 300)
    first = budget.information_of_each_group(design, labels)
    second = budget.information_of_each_group(design * np.array([1.0e3, 1.0, 1.0e-3, 86400.0, 1.0, 7.0]), labels)
    for one, other in zip(first, second):
        assert one.label == other.label
        assert one.bits == pytest.approx(other.bits, rel=1.0e-8)
        assert one.share_of_leverage == pytest.approx(other.share_of_leverage, rel=1.0e-8)


def test_budget_is_sorted_and_shares_add_to_one():
    design = made_up_design_matrix()
    labels = np.array(["small"] * 20 + ["middle"] * 80 + ["large"] * 300)
    table = budget.information_of_each_group(design, labels)
    assert [group.label for group in table] == ["large", "middle", "small"]
    assert [group.number_of_rows for group in table] == [300, 80, 20]
    assert sum(group.share_of_leverage for group in table) == pytest.approx(1.0, abs=1.0e-10)
    assert table[0].bits > table[1].bits > table[2].bits > 0.0


def test_few_precise_rows_outweigh_many_coarse_ones():
    """Sixty precise measurements against twelve hundred that are ten times coarser."""
    generator = np.random.default_rng(3)
    precise = generator.normal(size=(60, 6))
    coarse = generator.normal(size=(1200, 6)) / 10.0
    labels = np.array(["precise"] * 60 + ["coarse"] * 1200)
    table = {group.label: group for group in
             budget.information_of_each_group(np.vstack([precise, coarse]), labels)}
    assert table["precise"].bits > table["coarse"].bits
    assert table["precise"].bits_per_row > 20.0 * table["coarse"].bits_per_row


def test_an_indispensable_group_has_infinite_bits():
    """Without the only rows that feel the second parameter, nothing determines it."""
    design = np.array([[1.0, 0.0], [1.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
    orthonormal = budget.orthonormal_factor(design)
    assert budget.bits_of_group(orthonormal, [3]) == float("inf")
    assert np.isfinite(budget.bits_of_group(orthonormal, [0]))


def test_input_that_cannot_work_is_refused():
    with pytest.raises(ValueError, match="cannot determine"):
        budget.orthonormal_factor(np.ones((3, 6)))
    with pytest.raises(ValueError, match="linearly dependent"):
        budget.orthonormal_factor(np.ones((10, 2)))
    with pytest.raises(ValueError, match="not finite"):
        budget.orthonormal_factor(np.array([[1.0, np.nan], [0.0, 1.0], [1.0, 1.0]]))
    with pytest.raises(ValueError, match="labels"):
        budget.information_of_each_group(made_up_design_matrix(), ["A", "B"])


def test_total_information_against_a_prior():
    """One measurement as precise as the prior halves the variance: one half bit."""
    assert budget.total_information_in_bits(np.array([[1.0]]), [1.0]) == pytest.approx(0.5)
    assert budget.total_information_in_bits(np.array([[1.0]]), [np.sqrt(3.0)]) == pytest.approx(1.0)
