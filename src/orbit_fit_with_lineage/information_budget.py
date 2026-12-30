# -*- coding: utf-8 -*-
"""
information_budget.py
=====================

    HOW MUCH DID EACH OBSERVATION TELL US ABOUT THE ORBIT?
    ------------------------------------------------------
    An orbit fit turns thousands of telescope observations into six
    numbers: the position and the velocity of the asteroid at one moment.
    The fit also says how uncertain these six numbers are, through the
    covariance matrix. This file asks a question the fit itself does not
    answer: which observations made that uncertainty small?

The measure
-----------
    Take the uncertainty of the orbit with all observations, and the
    uncertainty that would remain if one group of observations had not
    been made. The information of the group is

        I = 1/2 * log2( det(covariance without the group)
                        / det(covariance with all observations) )

    in bits. The determinant of a covariance matrix is the squared volume
    of the region in which the six numbers probably lie, so one bit means:
    with this group, that volume is half as large as without it.

    This is the mutual information between the group and the orbit for
    Gaussian errors (Lindley 1956, "On a measure of the information
    provided by an experiment", Annals of Mathematical Statistics 27).
    Designers of experiments know the determinant as the D criterion.

How it is computed
------------------
    Nothing is ever inverted. The weighted design matrix H has one row
    per measured number and one column per parameter of the orbit; row i
    says how that measurement would change if each parameter changed,
    divided by the error of the measurement. With H = Q R, where the
    columns of Q are orthonormal (a QR decomposition):

        leverage of row i      h_i = sum of the squares of row i of Q
        bits of row i          I_i = -1/2 * log2(1 - h_i)
        bits of a group G      I_G = -1/2 * log2 det( 1 - Q_G' Q_G )

    Q_G holds the rows of the group, and Q_G' Q_G is a small square
    matrix with one row and column per parameter, however many
    observations the group has. The leverages of all rows add up to the
    number of parameters, exactly; the code checks this at every call.

    Two properties to keep in mind when reading the numbers. Bits of
    different groups do not add up, because observations overlap in what
    they tell: remove one of two similar telescopes and the other still
    holds most of the knowledge. The shares of leverage do add up to
    100 percent, and they are reported beside the bits.

Author : Stefania Ursica
Year   : 2026
"""

from dataclasses import dataclass

import numpy as np

# How far the sum of all leverages may lie from the number of parameters
# before the calculation is refused. Rounding in double precision stays
# many orders of magnitude below this.
LARGEST_ACCEPTED_ERROR_OF_LEVERAGE_SUM = 1.0e-8


@dataclass
class GroupInformation:
    """
    What one group of rows (for example one observatory) contributed.

    Attributes
    ----------
    label : str
        Name of the group.
    number_of_rows : int
        Measured numbers in the group; an angular observation counts
        twice, once for each of its two angles.
    bits : float
        Information of the group in bits: how many times the volume of
        the uncertainty region would double if the group were removed.
        Infinite when the orbit could not be determined at all without
        the group.
    share_of_leverage : float
        Sum of the leverages of the group divided by the number of
        parameters. Between 0 and 1; the shares of all groups add to 1.
    """
    label: str
    number_of_rows: int
    bits: float
    share_of_leverage: float

    @property
    def bits_per_row(self):
        return self.bits / self.number_of_rows if self.number_of_rows else 0.0


def orthonormal_factor(weighted_design_matrix):
    """
    The factor Q of the decomposition H = Q R.

    Parameters
    ----------
    weighted_design_matrix : array, shape (number of rows, number of parameters)
        Each row already divided by the error of its measurement.

    Returns
    -------
    numpy.ndarray, shape (number of rows, number of parameters)
        Columns are orthonormal: Q' Q is the identity.

    Raises
    ------
    ValueError
        When there are fewer rows than parameters, when a value is not
        finite, or when the observations do not determine every
        parameter (the columns of H are linearly dependent).
    """
    design = np.asarray(weighted_design_matrix, dtype=float)
    if design.ndim != 2:
        raise ValueError("the design matrix must have two dimensions, rows and parameters")
    number_of_rows, number_of_parameters = design.shape
    if number_of_rows < number_of_parameters:
        raise ValueError("%d rows cannot determine %d parameters"
                         % (number_of_rows, number_of_parameters))
    if not np.all(np.isfinite(design)):
        raise ValueError("the design matrix holds values that are not finite")

    # Columns are brought to unit length first. This changes neither Q nor
    # any result below, and it keeps parameters of very different size
    # (metres and metres per second) from spoiling the arithmetic.
    lengths = np.linalg.norm(design, axis=0)
    if np.any(lengths == 0.0):
        raise ValueError("one parameter has no influence on any observation")
    orthonormal, triangular = np.linalg.qr(design / lengths, mode="reduced")

    diagonal = np.abs(np.diag(triangular))
    if diagonal.min() < 1.0e-12 * diagonal.max():
        raise ValueError("the observations do not determine every parameter: "
                         "the columns of the design matrix are linearly dependent")
    return orthonormal


def leverage_of_each_row(orthonormal):
    """
    Leverage of every row: the share of that single measured number in
    the determination of the parameters. Each value lies between 0 and 1,
    and all values together add up to the number of parameters.
    """
    leverages = np.einsum("ij,ij->i", orthonormal, orthonormal)
    number_of_parameters = orthonormal.shape[1]
    error_of_sum = abs(float(leverages.sum()) - number_of_parameters)
    if error_of_sum > LARGEST_ACCEPTED_ERROR_OF_LEVERAGE_SUM:
        raise ArithmeticError("the leverages add up to %.12f, not to the %d parameters"
                              % (leverages.sum(), number_of_parameters))
    return np.clip(leverages, 0.0, 1.0)


def bits_of_each_row(leverages):
    """Information of every single row in bits: -1/2 * log2(1 - leverage)."""
    with np.errstate(divide="ignore"):
        return -0.5 * np.log2(1.0 - np.asarray(leverages, dtype=float))


def bits_of_group(orthonormal, rows_of_group):
    """
    Information of a group of rows, in bits.

    Parameters
    ----------
    orthonormal : array, shape (number of rows, number of parameters)
        Output of orthonormal_factor.
    rows_of_group : array of int or of bool
        Which rows belong to the group.

    Returns
    -------
    float
        -1/2 * log2 det(1 - Q_G' Q_G). Infinite when the remaining rows
        could not determine the parameters by themselves.
    """
    part = orthonormal[rows_of_group]
    number_of_parameters = orthonormal.shape[1]
    remaining = np.eye(number_of_parameters) - part.T @ part
    sign, natural_logarithm = np.linalg.slogdet(remaining)
    if sign <= 0.0 or natural_logarithm < -60.0:
        return float("inf")
    return float(max(0.0, -0.5 * natural_logarithm / np.log(2.0)))


def information_of_each_group(weighted_design_matrix, label_of_each_row):
    """
    The information budget: bits and share of leverage of every group.

    Parameters
    ----------
    weighted_design_matrix : array, shape (number of rows, number of parameters)
    label_of_each_row : sequence of str, one per row
        The group each row belongs to, for example the code of the
        observatory that made the measurement.

    Returns
    -------
    list of GroupInformation
        Sorted from the most informative group to the least.
    """
    labels = np.asarray(label_of_each_row)
    orthonormal = orthonormal_factor(weighted_design_matrix)
    if labels.shape[0] != orthonormal.shape[0]:
        raise ValueError("%d labels were given for %d rows" % (labels.shape[0], orthonormal.shape[0]))
    leverages = leverage_of_each_row(orthonormal)
    number_of_parameters = orthonormal.shape[1]

    budget = []
    for label in sorted(set(labels.tolist())):
        rows = labels == label
        budget.append(GroupInformation(
            label=str(label),
            number_of_rows=int(np.count_nonzero(rows)),
            bits=bits_of_group(orthonormal, rows),
            share_of_leverage=float(leverages[rows].sum() / number_of_parameters)))
    budget.sort(key=lambda group: (-group.bits, group.label))
    return budget


def total_information_in_bits(weighted_design_matrix, prior_standard_deviations):
    """
    Information of all observations together, measured against what was
    known before: independent prior errors of the given size.

    Parameters
    ----------
    weighted_design_matrix : array, shape (number of rows, number of parameters)
    prior_standard_deviations : sequence of float, one per parameter
        How uncertain each parameter was before any observation, in the
        unit of that parameter.

    Returns
    -------
    float
        1/2 * log2 det(1 + S H' H S), with S the diagonal matrix of the
        prior errors. Unlike the bits of a group, this number depends on
        the prior and is meaningful only together with it.
    """
    design = np.asarray(weighted_design_matrix, dtype=float)
    scaled = design * np.asarray(prior_standard_deviations, dtype=float)
    sign, natural_logarithm = np.linalg.slogdet(np.eye(design.shape[1]) + scaled.T @ scaled)
    return float(0.5 * natural_logarithm / np.log(2.0))
