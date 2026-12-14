"""Helpers to build and validate probability distributions.

The causal strength measures in :mod:`causal_strength.measures` work on
*raw sample matrices* (empirical estimators) or *covariance matrices*
(Gaussian closed forms), so they do not consume explicit probability
vectors.  This module supplies the small convenience layer used by the
tests and the README quickstart: turning explicit discrete
distributions into the sample form the estimators expect, plus a plain
validation helper.

Only numpy/scipy are used; the validation tolerance follows the MATLAB
side's assumptions (review §6 edge cases).
"""

from __future__ import annotations

import numpy as np

__all__ = ["validate_distribution"]


def validate_distribution(p, tol=1e-9):
    """Validate a discrete probability vector.

    Raises a ``ValueError`` if the array has negative entries or does
    not sum to 1 within ``tol``.

    Parameters
    ----------
    p : array_like
        Probability vector.
    tol : float, optional
        Absolute tolerance on ``abs(sum(p) - 1)``.  Default ``1e-9``.

    Returns
    -------
    p : ndarray, shape (len(p),)
        The validated vector (converted to float64).

    Raises
    ------
    ValueError
        If any entry is negative or if ``abs(sum(p) - 1) > tol``.

    Notes
    -----
    Convenience helper kept for the README quickstart and tests; it is
    not required by Figure 8/Figure 10 and is not one of the review §7
    ported measures.
    """
    p = np.asarray(p, dtype=float)
    if np.any(p < 0):
        raise ValueError("probability vector contains negative entries")
    if not np.isclose(p.sum(), 1.0, atol=tol):
        raise ValueError(
            "probability vector does not sum to 1 "
            f"(sum = {p.sum():.12g}, tol = {tol:g})"
        )
    return p
