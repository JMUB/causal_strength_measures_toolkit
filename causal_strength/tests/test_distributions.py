"""Unit tests for :mod:`causal_strength.distributions`."""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
import pytest

from causal_strength.distributions import validate_distribution


def test_validate_accepts_valid_probability_vector():
    p = validate_distribution([0.2, 0.3, 0.5])
    assert isinstance(p, np.ndarray)
    assert p.dtype == np.float64
    np.testing.assert_allclose(p, [0.2, 0.3, 0.5])


def test_validate_accepts_degenerate_distribution():
    """A point mass has p_i = 0 entries but is a valid distribution."""
    p = validate_distribution([1.0, 0.0, 0.0])
    np.testing.assert_allclose(p, [1.0, 0.0, 0.0])


def test_validate_rejects_negative_entries():
    with pytest.raises(ValueError):
        validate_distribution([1.2, -0.2])


def test_validate_rejects_wrong_sum():
    with pytest.raises(ValueError):
        validate_distribution([0.2, 0.3])


def test_validate_tolerance_is_respected():
    """A tiny deviation within ``tol`` is accepted."""
    # sums to 1 + 1e-10, below the default tol of 1e-9
    p = validate_distribution([0.5, 0.5 + 1e-10])
    assert np.isclose(p.sum(), 1.0)
