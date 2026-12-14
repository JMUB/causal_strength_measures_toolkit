"""Unit tests for :mod:`causal_strength.measures`.

The tests exercise every public function that the Python port implements
for Figure 8 and Figure 10 of Janzing et al. (2013).  Where a hand
calculation is possible (Gaussian closed forms, the scalar AR(1)
stationary covariance, the noisy-copy growth ``m*log(2)``) the exact
value is asserted; the empirical k-NN estimators are checked against
exact hand calculations where feasible and reproducible bands otherwise,
together with the numerical edge cases from
``docs/01_matlab_code_review.md`` §6.

The scripts/tests import the package from the local ``causal_strength/``
directory (no installation), mirroring the experiment drivers.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
import pytest

from causal_strength.measures import (
    D,
    Dcov,
    arsim,
    compute_strength_in_time_series,
    compute_strength_set_of_arrows,
    cov_time_series,
    euclid_dist,
    euclid_dist_S,
    generate_X_from_noise,
    modify_noise,
    strength_in_time_series,
    strength_set_of_arrows,
)


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def _bivariate_model(a):
    """Return (A, Sigma_X) for X_2 = a*X_1 + E, E ~ N(0, 1)."""
    A = np.array([[0.0, 0.0], [a, 0.0]])
    Id = np.eye(2)
    Sigma_E = np.eye(2)
    Sigma_X = np.linalg.inv(Id - A) @ Sigma_E @ np.linalg.inv(Id - A).T
    return A, Sigma_X


def _noisy_copy(m):
    """Return (B, Sigma_E) for the noisy-copy model with eps = 2**-m."""
    eps = 2.0 ** -m
    B = np.array(
        [[0.0, np.sqrt(1.0 - eps**2)], [np.sqrt(1.0 - eps**2), 0.0]]
    )
    return B, eps**2 * np.eye(2)


# ---------------------------------------------------------------------------
# euclid_dist / euclid_dist_S
# ---------------------------------------------------------------------------
def test_euclid_dist_simple():
    """Distance between (0,0) and (3,4) is 5 by Pythagoras."""
    X = np.array([[0.0, 3.0], [0.0, 4.0]])
    d = euclid_dist(X)
    assert d.shape == (2, 2)
    np.testing.assert_allclose(d, [[0.0, 5.0], [5.0, 0.0]], atol=1e-12)


def test_euclid_dist_symmetric_zero_diagonal():
    rng = np.random.default_rng(0)
    X = rng.normal(size=(3, 20))
    d = euclid_dist(X)
    np.testing.assert_allclose(d, d.T, atol=1e-12)
    np.testing.assert_allclose(np.diag(d), 0.0, atol=1e-12)


def test_euclid_dist_requires_two_columns():
    with pytest.raises(ValueError):
        euclid_dist(np.zeros((2, 1)))


def test_euclid_dist_S_simple():
    """Cross distance from (0,0),(3,4) to the single point (0,0)."""
    X = np.array([[0.0, 3.0], [0.0, 4.0]])
    X_S = np.array([[0.0], [0.0]])
    d_S = euclid_dist_S(X, X_S)
    np.testing.assert_allclose(d_S, [[0.0], [5.0]], atol=1e-12)


def test_euclid_dist_S_dimension_mismatch():
    with pytest.raises(ValueError):
        euclid_dist_S(np.zeros((2, 3)), np.zeros((3, 2)))


# ---------------------------------------------------------------------------
# D (k-NN relative-entropy estimator)
# ---------------------------------------------------------------------------
def test_D_same_distribution_is_near_zero():
    """Two samples from the same law have a small (finite) D."""
    rng = np.random.default_rng(0)
    X = rng.normal(size=(2, 1000))
    Y = rng.normal(size=(2, 1000))
    assert abs(D(X, Y)) < 0.1


def test_D_shifted_distribution_is_positive_and_large():
    """A location shift produces a clearly positive divergence."""
    rng = np.random.default_rng(0)
    X = rng.normal(size=(2, 1000))
    assert D(X, X + 5.0) > 4.0


def test_D_duplicate_columns_do_not_raise():
    """``0 * log(0) = 0`` guard: identical duplicate clouds stay finite."""
    X = np.repeat(np.array([[0.0], [0.0]]), 10, axis=1)
    value = D(X, X)
    assert np.isfinite(value)
    # all log-ratio terms are 0, only log(m_S/(m_A-1)) = log(10/9) remains
    np.testing.assert_allclose(value, np.log(10.0 / 9.0), atol=1e-12)


def test_D_requires_enough_samples():
    with pytest.raises(ValueError):
        D(np.zeros((2, 1)), np.zeros((2, 10)))


def test_D_hand_computed_1d():
    """Hard-coded 1-D case with unequal sample counts (m_A != m_S).

    Regression test for the ``D`` row/column-sort bug: MATLAB
    ``sort(d_S')'`` sorts every row of the cross-distance matrix, so the
    k-th nearest ``X_S`` neighbour is taken *per X column* (D.m:18,32).
    Here m_A = 4 (k = 2) and m_S = 3, so the buggy per-column variant also
    crashes with a shape mismatch instead of returning a value.
    """
    X = np.array([[0.0, 1.0, 2.0, 3.0]])
    X_S = np.array([[0.0, 10.0, 20.0]])
    # r = [2, 1, 1, 2]; s = [10, 9, 8, 7]; dim/m_A = 1/4; log(m_S/(m_A-1)) = 0
    expected = 0.25 * (
        np.log(5.0) + np.log(9.0) + np.log(8.0) + np.log(3.5)
    ) + np.log(1.0)
    assert D(X, X_S) == pytest.approx(expected, rel=1e-12)


def test_D_unequal_sample_counts_is_finite():
    """``D`` must accept clouds of different sizes without raising."""
    rng = np.random.default_rng(0)
    X = rng.normal(size=(2, 500))
    X_S = rng.normal(size=(2, 400))
    assert np.isfinite(D(X, X_S))


def test_D_matches_gaussian_kl():
    """For zero-mean Gaussians, k-NN ``D`` approximates ``Dcov`` of the
    covariances (KL between N(0, Sigma) and N(0, 2 Sigma))."""
    rng = np.random.default_rng(0)
    X = rng.normal(size=(2, 4000))
    X_S = rng.normal(size=(2, 4000)) * np.sqrt(2.0)
    assert D(X, X_S) == pytest.approx(Dcov(np.eye(2), 2.0 * np.eye(2)), abs=0.1)


# ---------------------------------------------------------------------------
# Dcov (Gaussian relative entropy)
# ---------------------------------------------------------------------------
def test_Dcov_equal_covariances_is_zero():
    """D(N(0,Σ)||N(0,Σ)) = 0 hand calculation."""
    assert Dcov(np.eye(2), np.eye(2)) == pytest.approx(0.0, abs=1e-12)
    assert Dcov(np.array([[2.0]]), np.array([[2.0]])) == pytest.approx(
        0.0, abs=1e-12
    )


def test_Dcov_scalar_closed_form():
    """For scalars, D = 0.5*(v/v_S - log(v/v_S) - 1)."""
    v, v_S = 1.0, 4.0
    expected = 0.5 * (v / v_S - np.log(v / v_S) - 1.0)
    assert Dcov(np.array([[v]]), np.array([[v_S]])) == pytest.approx(
        expected, rel=1e-12
    )


def test_Dcov_diverges_as_target_shrinks():
    """As det(Σ_S) -> 0 the relative entropy grows without bound."""
    assert Dcov(np.array([[1.0]]), np.array([[1e-3]])) > 100.0


def test_Dcov_deterministic_channel_is_infinite():
    """A deterministic (zero-variance) target is the theoretical maximum.

    MATLAB's ``inv`` of a singular Σ_S returns ``Inf``, so the divergence
    is ``+inf`` rather than a raised ``LinAlgError`` (review §6).
    """
    assert np.isinf(Dcov(np.array([[1.0]]), np.array([[0.0]])))


# ---------------------------------------------------------------------------
# generate_X_from_noise
# ---------------------------------------------------------------------------
def test_generate_X_no_given_variables():
    """X = (I - A)^{-1} E for the zero-given-variables case."""
    A, _ = _bivariate_model(0.7)
    rng = np.random.default_rng(0)
    E = rng.normal(size=(2, 50))
    X = generate_X_from_noise(A, E)
    np.testing.assert_allclose(X, np.linalg.solve(np.eye(2) - A, E))


def test_generate_X_with_given_variables():
    """X_gen = (I-A_2)^{-1} E + A_1 X_given (review §4.1)."""
    a = 1.5
    A = np.array([[a, 0.0]])          # n_given = 1, n_gen = 1
    rng = np.random.default_rng(1)
    E = rng.normal(size=(1, 30))
    X_given = rng.normal(size=(1, 30))
    X = generate_X_from_noise(A, E, X_given)
    assert X.shape == (2, 30)
    np.testing.assert_allclose(X[0], X_given[0])
    np.testing.assert_allclose(X[1], E[0] + a * X_given[0])



# ---------------------------------------------------------------------------
# modify_noise
# ---------------------------------------------------------------------------
def test_modify_noise_zero_structure_is_identity():
    """With A_S = 0 the noise is returned unchanged."""
    rng = np.random.default_rng(0)
    E = rng.normal(size=(2, 40))
    X = rng.normal(size=(2, 40))
    E_S = modify_noise(E, X, np.zeros((2, 2)), rng=rng)
    np.testing.assert_allclose(E_S, E)


def test_modify_noise_adds_permuted_term():
    """E_S = E + A_S @ X_perm with every row of X independently permuted."""
    rng = np.random.default_rng(0)
    E = np.zeros((1, 6))
    X = np.array([[1.0, 2.0, 3.0, 4.0, 5.0, 6.0]])
    A_S = np.array([[2.0]])
    E_S = modify_noise(E, X, A_S, rng=rng)
    # the added term is a multiple of 2 of a permutation of the X row
    np.testing.assert_allclose(np.sort(E_S[0]), np.sort(2.0 * X[0]))
    assert E_S.shape == E.shape


# ---------------------------------------------------------------------------
# compute_strength_set_of_arrows (Gaussian closed form)
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("a", [1.0, 2.0, 3.0])
def test_compute_strength_set_of_arrows_closed_form(a):
    """X_2 = a X_1 + E gives C = 0.5*log(1 + a^2) (hand calculation)."""
    A, Sigma_X = _bivariate_model(a)
    c = compute_strength_set_of_arrows(Sigma_X, A, [[1, 2]])
    assert c == pytest.approx(0.5 * np.log(1.0 + a**2), rel=1e-10)


def test_compute_strength_set_of_arrows_independent_is_zero():
    """No coupling between the variables gives strength 0."""
    A = np.zeros((2, 2))
    c = compute_strength_set_of_arrows(np.eye(2), A, [[1, 2]])
    assert c == pytest.approx(0.0, abs=1e-12)


# ---------------------------------------------------------------------------
# strength_set_of_arrows (empirical k-NN estimator)
# ---------------------------------------------------------------------------
def test_strength_set_of_arrows_independent_is_small():
    """An uncoupled model yields an estimate near zero."""
    rng = np.random.default_rng(1)
    A = np.zeros((2, 2))
    E = rng.normal(size=(2, 2000))
    X = generate_X_from_noise(A, E)
    c = strength_set_of_arrows(X, A, [[1, 2]], rng=np.random.default_rng(1))
    assert 0.0 <= c < 0.1


def test_strength_set_of_arrows_tracks_closed_form():
    """For a = 1 the estimate lands near 0.5*log(2) ≈ 0.347.

    The faithful (row-sorted) estimator gives ≈ 0.293 here; the band is
    tight enough to reject the old column-sorted ``D`` (≈ 0.480).
    """
    rng = np.random.default_rng(0)
    A, _ = _bivariate_model(1.0)
    E = rng.normal(size=(2, 2000))
    X = generate_X_from_noise(A, E)
    c = strength_set_of_arrows(X, A, [[1, 2]], rng=np.random.default_rng(1))
    assert 0.25 < c < 0.40


def test_strength_set_of_arrows_rejects_target_given_variable():
    A = np.zeros((1, 2))
    with pytest.raises(ValueError):
        strength_set_of_arrows(np.zeros((2, 10)), A, [[1, 1]])



# ---------------------------------------------------------------------------
# cov_time_series
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("b", [0.5, 0.9])
def test_cov_time_series_scalar_ar1_closed_form(b):
    """For a scalar AR(1) the stacked 2-block covariance is hand-computable.

    Var(Y_t) = sigma2/(1-b^2); Cov(Y_t, Y_{t+1}) = b*Var(Y_t).
    """
    S = cov_time_series(np.array([[b]]), np.array([[1.0]]))
    v = 1.0 / (1.0 - b**2)
    expected = np.array([[v, b * v], [b * v, v]])
    np.testing.assert_allclose(S, expected, atol=1e-10)


def test_cov_time_series_noisy_copy_structure():
    """Unit stationary variance with lag-1 cross-cov sqrt(1-eps^2)."""
    eps = 2.0 ** -1
    B, Sigma_E = _noisy_copy(1)
    S = cov_time_series(B, Sigma_E)
    assert S.shape == (4, 4)
    np.testing.assert_allclose(np.diag(S), 1.0, atol=1e-10)
    # cross covariance between X_t and Y_{t+1} (and Y_t, X_{t+1})
    np.testing.assert_allclose(S[0, 3], np.sqrt(1.0 - eps**2), atol=1e-10)
    np.testing.assert_allclose(S[1, 2], np.sqrt(1.0 - eps**2), atol=1e-10)


# ---------------------------------------------------------------------------
# compute_strength_in_time_series (theoretical)
# ---------------------------------------------------------------------------
def test_compute_strength_in_time_series_noisy_copy_growth():
    """Theoretical strength is m*log(2) for eps = 2^{-m} (hand calculation)."""
    for m in (1, 2, 3):
        B, Sigma_E = _noisy_copy(m)
        Sigma_Y = cov_time_series(B, Sigma_E)
        c = compute_strength_in_time_series(Sigma_Y, B, (1, 2))
        assert c == pytest.approx(m * np.log(2.0), rel=1e-9)


def test_compute_strength_in_time_series_independent_is_zero():
    """No AR coupling (B = 0) gives strength 0."""
    B = np.zeros((2, 2))
    Sigma_Y = cov_time_series(B, np.eye(2))
    c = compute_strength_in_time_series(Sigma_Y, B, (1, 2))
    assert c == pytest.approx(0.0, abs=1e-12)


def test_compute_strength_in_time_series_rejects_bad_B():
    with pytest.raises(ValueError):
        compute_strength_in_time_series(np.eye(4), np.ones((2, 3)), (1, 2))


# ---------------------------------------------------------------------------
# strength_in_time_series (empirical)
# ---------------------------------------------------------------------------
def test_strength_in_time_series_positive():
    """The empirical estimate is finite and positive for the noisy copy."""
    B, Sigma_E = _noisy_copy(1)
    Y = arsim(np.zeros(2), B, Sigma_E, 5000, rng=np.random.default_rng(0)).T
    c = strength_in_time_series(Y, B, (1, 2), 10, rng=np.random.default_rng(0))
    assert np.isfinite(c)
    assert c > 0.0


def test_strength_in_time_series_rejects_bad_B():
    B = np.ones((2, 3))
    Y = np.zeros((2, 100))
    with pytest.raises(ValueError):
        strength_in_time_series(Y, B, (1, 2), 10)


# ---------------------------------------------------------------------------
# arsim
# ---------------------------------------------------------------------------
def test_arsim_white_noise_matches_covariance():
    """With B = 0 the states are i.i.d.; their covariance equals Sigma_E."""
    Sigma_E = np.array([[1.0, 0.5], [0.5, 1.0]])
    Y = arsim(np.zeros(2), np.zeros((2, 2)), Sigma_E, 20000,
              rng=np.random.default_rng(3))
    assert Y.shape == (20000, 2)
    np.testing.assert_allclose(np.cov(Y.T), Sigma_E, atol=0.05)


def test_arsim_is_reproducible():
    """The same seed reproduces the same trajectory."""
    Sigma_E = np.array([[1.0, 0.5], [0.5, 1.0]])
    args = (np.zeros(2), np.zeros((2, 2)), Sigma_E, 500)
    Y1 = arsim(*args, rng=np.random.default_rng(7))
    Y2 = arsim(*args, rng=np.random.default_rng(7))
    np.testing.assert_array_equal(Y1, Y2)


def test_arsim_unstable_warns():
    """An explosive AR(1) coefficient triggers the stability warning."""
    with pytest.warns(UserWarning):
        arsim(np.zeros(1), np.array([[1.5]]), np.eye(1), 50)

