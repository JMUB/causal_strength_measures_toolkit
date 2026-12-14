"""Causal strength measures for linear structural equation models.

Ports of the MATLAB implementation accompanying Janzing, Balduzzi,
Grosse-Wentrup and Schölkopf, "Quantifying causal influences", Ann.
Statist. 41(5) (2013) 2324-2358 (arXiv:1203.6502), restricted to the
functions needed to reproduce Figure 8 (Experiment 1) and Figure 10
(Experiment 2) of the paper.

The authoritative description of what is ported -- and what is
deliberately omitted -- lives in ``docs/01_matlab_code_review.md``,
section §7. All functions here follow the MATLAB *code* (which produced
the paper figures), not necessarily the prose formulas of the paper.

Conventions shared with the MATLAB originals:
* Matrices use ``(variables, samples)`` orientation (rows = variables).
* All logarithms are natural (MATLAB ``log``/``reallog``).
* Edges are 1-indexed ``[cause, effect]`` pairs, ``cause <= effect``,
  with targets strictly larger than the number of *given* variables.

Numerical-safety guards from the MATLAB side are replicated (e.g. the
``0 * log(0) = 0`` convention in the nearest-neighbour estimator), see
the inline comments referencing the MATLAB originals.
"""

from __future__ import annotations

import warnings

import numpy as np
from scipy.linalg import solve_triangular
from scipy.spatial.distance import cdist, pdist, squareform

__all__ = [
    "D",
    "Dcov",
    "arsim",
    "compute_strength_in_time_series",
    "compute_strength_set_of_arrows",
    "cov_time_series",
    "euclid_dist",
    "euclid_dist_S",
    "generate_X_from_noise",
    "modify_noise",
    "strength_in_time_series",
    "strength_set_of_arrows",
]


def _resolve_rng(rng):
    """Return ``rng`` or a fresh default generator (no global state).

    Passing ``rng=None`` yields an *unseeded* generator, so results are
    not reproducible; callers that need reproducibility should pass an
    explicit ``numpy.random.Generator``.
    """
    if rng is None:
        return np.random.default_rng()
    return rng


def euclid_dist(X):
    """Pairwise euclidean distance matrix of the columns of ``X``.

    Computes the ``(m, m)`` matrix with the distance between every pair
    of columns of an ``(dim, m)`` sample matrix.  MATLAB original:
    ``euclid_dist.m``; here implemented with
    ``scipy.spatial.distance.pdist``/``squareform`` (review §7.3).

    Parameters
    ----------
    X : ndarray, shape (dim, m)
        Sample matrix (rows = variables, columns = samples).

    Returns
    -------
    d : ndarray, shape (m, m)
        Symmetric matrix with ``d[i, j] = ||X[:, i] - X[:, j]||``.
    """
    X = np.asarray(X, dtype=float)
    if X.shape[1] < 2:
        raise ValueError("euclid_dist requires at least 2 columns.")
    return squareform(pdist(X.T, metric="euclidean"))


def euclid_dist_S(X, X_S):
    """Cross euclidean distances between the columns of ``X`` and ``X_S``.

    Computes the ``(m, k)`` matrix whose entry ``[i, j]`` is the distance
    from column ``i`` of ``X`` to column ``j`` of ``X_S``.  MATLAB
    original: ``euclid_dist_S.m``; here implemented with
    ``scipy.spatial.distance.cdist`` (review §7.3).

    Parameters
    ----------
    X : ndarray, shape (dim, m)
    X_S : ndarray, shape (dim_S, m_S)
        ``dim`` and ``dim_S`` must agree.

    Returns
    -------
    d_S : ndarray, shape (m, m_S)
        Cross-distance matrix.
    """
    X = np.asarray(X, dtype=float)
    X_S = np.asarray(X_S, dtype=float)
    if X.shape[0] != X_S.shape[0]:
        raise ValueError("X and X_S must have equal numbers of rows.")
    return cdist(X.T, X_S.T, metric="euclidean")


def D(X, X_S):
    """Estimate the KL divergence D(P||P_S) between two sample clouds.

    Implements the k-nearest-neighbour estimator of Pérez-Cruz (2009)
    that the paper cites for the empirical experiments; the paper's
    formula is in section "Empirical estimation" and the exact recipe is
    spelled out in the review §4.3:

        D̂(P||P_S) = (dim/m_A) Σ_i log(s_i / r_i) + log(m_S/(m_A - 1))

    where ``m_A``/``m_S`` are the column counts of ``X`` and ``X_S``,
    ``r_i`` is the euclidean distance from the i-th column of ``X`` to
    its k-th nearest *other* column of ``X`` (the (k+1)-th sorted entry,
    since the first entry is the zero self-distance), ``s_i`` the
    distance to the k-th nearest column of ``X_S``, and
    ``k = floor(sqrt(m_A))``.

    MATLAB original: ``D.m``.

    Parameters
    ----------
    X, X_S : ndarray, shape (dim, m_A) / (dim, m_S)
        Sample matrices (rows = variables, columns = samples).

    Returns
    -------
    distance : float
        Estimated relative-entropy distance between the two clouds.

    Notes
    -----
    * Fixes the MATLAB ``size(X)`` bug at ``D.m`` line 8 which read
      ``sample_size_S`` from ``X`` instead of ``X_S`` (review §2d/#2);
      the two coincide in the experiments, so numeric results are
      unchanged.
    * Duplicate columns give ``r = s = 0``; this port treats the ``0/0``
      ratio as ``log(1) = 0`` so the estimator does not raise (the
      ``0 * log(0) = 0`` guard, review §6).  A zero radius with a
      positive cross distance keeps contributing ``+inf``.
    * The k-NN relative-entropy estimate is only *asymptotically* non-
      negative: for two nearly identical clouds it can return small
      negative values (see README, "Reading a negative estimate").
    """
    X = np.asarray(X, dtype=float)
    X_S = np.asarray(X_S, dtype=float)
    dim, m_A = X.shape
    _, m_S = X_S.shape
    if m_A < 2:
        raise ValueError("D requires at least 2 samples in X.")
    k = int(np.sqrt(m_A))  # = fix(sqrt(sample_size)) in D.m; k >= 1
    if m_S < k:
        raise ValueError("X_S has too few samples for the requested k.")

    d = euclid_dist(X)           # within-set distances of X (m_A x m_A)
    d_S = euclid_dist_S(X, X_S)  # cross distances X -> X_S (m_A x m_S)

    # Sort each ROW ascending.  MATLAB `sort(d')'` / `sort(d_S')'` sorts
    # along the second dimension (one row per sample), see D.m:17-18.
    # r[i] is the k-th nearest *other* column of X (index k+1 1-based ->
    # index k 0-based); s[i] is the k-th nearest column of X_S (index k
    # 1-based -> k-1 0-based).  r and s are both length m_A.
    d_sort = np.sort(d, axis=1)       # symmetric, so row == column sort
    d_S_sort = np.sort(d_S, axis=1)   # per X column, sort distances to X_S
    r = d_sort[:, k]          # D.m: d_sort(:,k+1)'
    s = d_S_sort[:, k - 1]    # D.m: d_S_sort(:,k)'

    # Guard 0/0 (duplicate columns): contribution is log(1) = 0, i.e.
    # MATLAB's 0*log(0)=0 convention (review §6 edge cases). r == 0 with
    # s > 0 keeps +inf (genuine divergence).
    with np.errstate(divide="ignore", invalid="ignore"):
        log_ratio = np.log(s / r)
    log_ratio = np.where((r == 0) & (s == 0), 0.0, log_ratio)

    distance = (dim / m_A) * np.sum(log_ratio)
    distance = distance + np.log(m_S / (m_A - 1))  # reallog(m_S/(m_A-1))
    return float(distance)


def Dcov(Sigma, Sigma_S):
    """KL divergence D(N(0,Σ)||N(0,Σ_S)) for zero-mean Gaussians.

    Closure in the paper's section "Causal strength for linear
    structural equations" (formula after Eqs. (26)-(27); review §4.4):

        D = 0.5 * ( tr(Σ_S^{-1}·Σ) - log(det Σ / det Σ_S) - n )

    with ``n`` the dimension of the covariance matrices.

    MATLAB original: ``Dcov.m``.

    Parameters
    ----------
    Sigma, Sigma_S : ndarray, shape (n, n)
        Covariance matrices of the two zero-mean Gaussian distributions.

    Returns
    -------
    distance : float
        Relative entropy between the two Gaussians.  Reproduces the
        MATLAB behaviour of *not* early-stabilising: as ``det(Sigma_S)
        -> 0`` the value diverges to ``+inf`` (review §6, Fig. 10 theme).
    """
    Sigma = np.asarray(Sigma, dtype=float)
    Sigma_S = np.asarray(Sigma_S, dtype=float)
    num_variables = Sigma.shape[0]
    # MatLab: 0.5*(trace(inv(Sigma_S)*Sigma) - reallog(det(Sigma)/
    # det(Sigma_S)) - num_variables)
    # MATLAB inv() of a *singular* Sigma_S returns +Inf entries, so the
    # relative entropy diverges (review §6: never early-stabilise).  Mirror
    # that instead of letting numpy raise LinAlgError.
    det_S = np.linalg.det(Sigma_S)
    if det_S == 0.0 or not np.isfinite(det_S):
        return float("inf")
    try:
        trace_term = np.trace(np.linalg.solve(Sigma_S, Sigma))
    except np.linalg.LinAlgError:
        return float("inf")
    with np.errstate(divide="ignore", invalid="ignore"):
        log_det_term = np.log(np.linalg.det(Sigma) / det_S)
    distance = 0.5 * (trace_term - log_det_term - num_variables)
    return float(distance)


def modify_noise(E, X, A_S, rng=None):
    """Build the modified noise of the structure equations after deletion.

    Independently permutes the columns of each *row* of ``X`` and forms

        E_S = E + A_S · X_perm

    The per-row permutation creates an i.i.d. copy X' of X, which is
    fed into the deleted arrows' entries A_S (paper §"Removing a causal
    arrow in a structural equation"; review §4.3).

    MATLAB original: ``modify_noise.m``.

    Parameters
    ----------
    E : ndarray, shape (n_gen, m)
        Noise of the generated variables.
    X : ndarray, shape (num_variables, m)
        Observed data (every row is permuted separately).
    A_S : ndarray, shape (n_gen, num_variables)
        Structure matrix restricted to the deleted edges.
    rng : numpy.random.Generator, optional
        Reproducible permutation source (no global state).

    Returns
    -------
    E_S : ndarray, shape (n_gen, m)
        Modified noise for the modified structural equations.
    """
    rng = _resolve_rng(rng)
    X = np.asarray(X, dtype=float)
    E = np.asarray(E, dtype=float)
    A_S = np.asarray(A_S, dtype=float)
    num_variables, sample_size = X.shape
    Xp = np.empty_like(X)
    for j in range(num_variables):
        perm = rng.permutation(sample_size)   # randperm
        Xp[j, :] = X[j, perm]
    return E + A_S @ Xp


def generate_X_from_noise(A, E, X_given=None):
    """Solve the linear structural equations X = A·X + E for X.

    With ``A = [A_1, A_2]`` (``A_1``: columns of the given variables,
    ``A_2``: generated block, lower triangular with zero diagonal):

        X     = (I - A)^{-1}·E                  if no given variables
        X_gen = (I - A_2)^{-1}·E + A_1·X_given  otherwise

    The first line is Eq. (24) of the paper (``X = (I-A)^{-1} E``); the
    second is the given-variables case of the appendix (review §4.1).

    MATLAB original: ``generate_X_from_noise.m``.

    Parameters
    ----------
    A : ndarray, shape (n_gen, n)
        Structure matrix (``n = n_given + n_gen``).
    E : ndarray, shape (n_gen, m)
        Noise samples of the generated variables.
    X_given : ndarray, shape (n_given, m), optional
        Observed values of the given variables.  When omitted, ``A``
        must be square (``n_given = 0``).

    Returns
    -------
    X : ndarray, shape (n, m)
    """
    A = np.asarray(A, dtype=float)
    E = np.asarray(E, dtype=float)
    n_gen, n = A.shape
    n_given = n - n_gen
    Id = np.eye(n_gen)
    A_1 = A[:, :n_given]
    A_2 = A[:, n_given:]
    if X_given is not None:
        X_given = np.asarray(X_given, dtype=float)
        # Matlab: inv(Id-A_2)*E + A_1*X_given ; A_2 strictly lower
        # triangular so one solver call is exact and stable.
        X_gen = np.linalg.solve(Id - A_2, E) + A_1 @ X_given
        X = np.vstack([X_given, X_gen])
    else:
        X = np.linalg.solve(Id - A, E)   # inv(Id-A)*E
    return X


def compute_strength_set_of_arrows(Sigma_X, A, edges):
    """Gaussian closed form of the strength of a set of arrows.

    Port of ``compute_strength_set_of_arrows.m`` implementing Eqs.
    (26)-(27) of the paper (review §4.2):

        A_S, A_CS = entries of A on the edges / on the complement
        P = [0_{n_gen, n_given}, I_{n_gen}]
        Sigma_E = (P-A)·Σ_X·(P-A)'            (original noise covariance)
        Sigma_X_D = diag(diag(Σ_X))
        Sigma_E_S = Σ_E + A_S·Σ_X_D·A_S'      (paper Eq. (26), primE)
        A_ext = [0_{n_given,n}; A_CS]
        Σ_E_ext = blkdiag(Σ_X_D[:n_given,:n_given], Σ_E_S)
        Σ_X_S = (I-A_ext)^{-1}·Σ_E_ext·(I-A_ext)^{-1}'
        c = Dcov(Σ_X, Σ_X_S)

    Parameters
    ----------
    Sigma_X : ndarray, shape (n, n)
        Covariance of the joint Gaussian variables.
    A : ndarray, shape (n_gen, n)
        Structure matrix.
    edges : sequence of [cause, effect]
        1-indexed directed edges whose *joint* strength is computed.

    Returns
    -------
    c : float
        Theoretical strength of the edge set.

    Notes
    -----
    * ``(I - A_ext)`` is lower triangular for the DAG-ordered matrices of
      the experiments; the port uses ``scipy.linalg.solve_triangular``
      instead of ``inv`` (review §7.3 -- same values, more stable).
    """
    Sigma_X = np.asarray(Sigma_X, dtype=float)
    A = np.asarray(A, dtype=float)
    n_gen, n = A.shape
    n_given = n - n_gen

    # A_S: copy only the entries corresponding to the requested edges,
    # zero elsewhere; A_CS: complement.
    A_S = np.zeros((n_gen, n))
    for l in range(len(edges)):
        i = edges[l][0]        # 1-indexed source
        j = edges[l][1]        # 1-indexed target (must be > n_given)
        A_S[j - n_given - 1, i - 1] = A[j - n_given - 1, i - 1]
    A_CS = A - A_S

    # noise covariance corresponding to X_gen (review §4.2 step 2)
    Id = np.eye(n_gen)
    P = np.hstack([np.zeros((n_gen, n_given)), Id])
    Sigma_E = (P - A) @ Sigma_X @ (P - A).T

    # variance matrix of the generated variables (independent copies)
    Sigma_X_D = np.diag(np.diag(Sigma_X))
    Sigma_E_S = Sigma_E + A_S @ Sigma_X_D @ A_S.T

    # extended system:
    #   X = (X_given \oplus E_S) + A_ext·X  =>  X = (I-A_ext)^{-1} E_ext
    A_ext = np.vstack([np.zeros((n_given, n)), A_CS])
    Sigma_E_ext = np.block([
        [Sigma_X_D[:n_given, :n_given], np.zeros((n_given, n_gen))],
        [np.zeros((n_gen, n_given)), Sigma_E_S],
    ])

    # Sigma_X_S = inv(I - A_ext) · Sigma_E_ext · inv(I - A_ext)'
    # A_ext is dominated by a strictly-lower-triangular A_CS in the
    # experiments, so I - A_ext is lower triangular.  solve_triangular
    # would silently ignore any upper-triangular entries, so we assert the
    # structure instead of returning wrong numbers for a general A.
    lower = np.eye(n) - A_ext
    if not np.allclose(np.triu(lower, 1), 0.0):
        raise ValueError(
            "compute_strength_set_of_arrows expects I - A_ext to be lower "
            "triangular (topologically ordered structure matrix)."
        )
    Y = solve_triangular(lower, Sigma_E_ext, lower=True)
    # Sigma_X_S is symmetric; (I-L)^{-1} Σ (I-L)^{-T} = L^{-1}Σ L^{-T}
    Sigma_X_S = solve_triangular(lower, Y.T, lower=True).T
    return Dcov(Sigma_X, Sigma_X_S)


def strength_set_of_arrows(X, A, edges, rng=None):
    """Empirical strength of a set of arrows (kNN estimator).

    Splits the samples into ``X_A`` (reference part) and ``X_B``
    (manipulated part), computes the noise ``E = X_gen - A·X``, permutes
    the columns of ``X_B`` via ``modify_noise`` to obtain the modified
    noise ``E_S``, generates the modified distribution ``X_S`` and
    returns

        c = D(X_A, X_S)

    i.e. the kNN estimate of ``C_S(P) = D(P||P_S)`` (paper Eq. (1)/
    Def. "Causal influence of a set of arrows"; review §4.3).

    MATLAB original: ``strength_set_of_arrows.m`` (kept name, matching
    the file and paper wording; the file proclaimed
    ``strength_sets_of_arrows`` -- review §1.2/#1).

    Parameters
    ----------
    X : ndarray, shape (n, sample_size)
        i.i.d. samples of the joint distribution.
    A : ndarray, shape (n_gen, n)
        Structure matrix of the generating model.
    edges : sequence of [cause, effect]
        1-indexed directed edges whose *joint* strength is wanted.
    rng : numpy.random.Generator, optional
        Reproducible permutation source (no global state).

    Returns
    -------
    c : float
        Estimated strength of the edge set.

    Notes
    -----
    * ``X_given`` for the modified model is taken from ``X_B`` (Matlab
      line 115 uses ``X_B(1:n_given,:)``, not the commented ``X_A``).
    * Sample splitting: ``sample_size_A = fix(sample_size/2)``.
    * Because ``D`` is only asymptotically non-negative, ``c`` can be
      slightly negative when the true strength is near zero (weak/absent
      influence); read such values as "no detectable influence", not as a
      negative strength (see README, "Reading a negative estimate").
    """
    rng = _resolve_rng(rng)
    X = np.asarray(X, dtype=float)
    A = np.asarray(A, dtype=float)
    n, sample_size = X.shape
    n_gen, n2 = A.shape
    if n2 != n:
        raise ValueError(
            "number of columns of A differs from the number of rows of X"
        )
    n_given = n - n_gen

    number_edges = len(edges)
    targets = [e[1] for e in edges]
    if any(t <= n_given for t in targets):
        raise ValueError("all target nodes must be larger than n_given")

    # noise of the generated variables under the original equations
    X_gen = X[n_given:, :]
    E = X_gen - A @ X

    # A_S: entries of A corresponding to the edges; A_CS: complement
    A_S = np.zeros((n_gen, n))
    for l in range(number_edges):
        i = edges[l][0]
        j = edges[l][1]
        A_S[j - n_given - 1, i - 1] = A[j - n_given - 1, i - 1]
    A_CS = A - A_S

    # split instances into a reference part X_A and a manipulated part X_B
    sample_size_A = sample_size // 2      # fix(sample_size/2)
    sample_size_B = sample_size - sample_size_A
    X_A = X[:, :sample_size_A]
    X_B = X[:, sample_size_A:]
    E_B = E[:, sample_size_A:]

    E_S = modify_noise(E_B, X_B, A_S, rng=rng)
    # NOTE: Matlab line 115 uses X_B(1:n_given,:) as X_given (not X_A).
    X_S = generate_X_from_noise(A_CS, E_S, X_B[:n_given, :])
    return D(X_A, X_S)


def _ar_stacking_matrix(B):
    """Map AR coefficient matrix B (d x (q·d)) to the stacked-system
    structure matrix A = [B[:, p], zeros(d, d)] (block order reversed).

    Helper shared by ``strength_in_time_series`` and
    ``compute_strength_in_time_series``; mirrors the ``p`` permutation
    loop in both MATLAB functions (review §4.5).
    """
    B = np.asarray(B, dtype=float)
    d, l = B.shape
    if l % d != 0:
        raise ValueError("B columns must be an integer multiple of d.")
    q = l // d
    ident = np.arange(1, q * d + 1).astype(int)  # 1-indexed
    p = np.zeros(q * d, dtype=int)
    for j in range(1, q + 1):
        i = q - j + 1
        p[(j - 1) * d : j * d] = ident[(i - 1) * d : i * d]
    A = np.hstack([B[:, p - 1], np.zeros((d, d))])
    return A


def _time_series_edges(pair, q, d):
    """Return the q edges {(cause+(j-1)d) -> (effect+q·d)} : j = 1..q}."""
    cause, effect = pair
    return [[cause + (j - 1) * d, effect + q * d] for j in range(1, q + 1)]


def compute_strength_in_time_series(Sigma_Y, B, pair):
    """Theoretical strength of one component's influence on another.

    Reduces the time-series problem to the set-of-arrows problem on the
    stacked ``d·(q+1)``-dimensional system (paper §"Time series"; review
    §4.5) and returns ``compute_strength_set_of_arrows(Sigma_Y, A,
    edges)``, where
    * ``A = [B[:, p], zeros(d, d)]`` with ``p`` the reversed lag-block
      permutation, and
    * ``edges = {(cause+(j-1)d) -> (effect+q·d) : j = 1..q}``.

    MATLAB original: ``compute_strength_in_time_series.m``.

    Parameters
    ----------
    Sigma_Y : ndarray, shape (d·(q+1), d·(q+1))
        Covariance of the stacked (q+1)-block variables.
    B : ndarray, shape (d, q·d)
        AR coefficient matrix ``[B_1 ... B_q]``.
    pair : (cause, effect)
        1-indexed components whose influence (cause -> effect) is wanted.

    Returns
    -------
    c : float
        Theoretical strength of the influence.
    """
    Sigma_Y = np.asarray(Sigma_Y, dtype=float)
    B = np.asarray(B, dtype=float)
    d, l = B.shape
    if l % d != 0:
        raise ValueError("B columns must be an integer multiple of d.")
    q = l // d
    A = _ar_stacking_matrix(B)
    edges = _time_series_edges(pair, q, d)
    return compute_strength_set_of_arrows(Sigma_Y, A, edges)


def strength_in_time_series(Y, B, pair, cl, rng=None):
    """Empirical strength of one component's influence on another.

    Stacks blocks of ``q+1`` consecutive time points, spaced ``cl``
    apart, into a ``d·(q+1) x sample_size`` matrix (correlation length
    ``cl``, ``sample_size = floor(T/cl)``), builds the AR structure
    matrix as in ``compute_strength_in_time_series`` and returns
    ``strength_set_of_arrows``.

    MATLAB original: ``strength_in_time_series.m``.

    Block indexing uses ``index = i*(cl-1)+1`` (1-indexed), i.e. blocks
    start at 1, cl, 2cl-1, ... -- NOT the ``est_Cov_time_series``
    indexing ``(i-1)*cl+1`` (review §3/#5); ``est_Cov_time_series`` is not
    ported (dead code).

    Parameters
    ----------
    Y : ndarray, shape (d, T)
        Observations of a d-dimensional AR(q) time series (rows =
        variables).
    B : ndarray, shape (d, q·d)
        AR coefficient matrix ``[B_1 ... B_q]``.  Uses the true ``B``,
        as the MATLAB experiment does (the arfit estimate is discarded
        -- review §4.5).
    pair : (cause, effect)
        1-indexed components whose influence is wanted.
    cl : int
        Upper bound on the correlation length used to build i.i.d.-like
        blocks from the time series.
    rng : numpy.random.Generator, optional
        Reproducible permutation source (no global state).

    Returns
    -------
    c_est : float
        Estimated strength of the influence.
    """
    rng = _resolve_rng(rng)
    Y = np.asarray(Y, dtype=float)
    B = np.asarray(B, dtype=float)
    d, T = Y.shape
    l = B.shape[1]
    if l % d != 0:
        raise ValueError("B columns must be an integer multiple of d.")
    q = l // d

    sample_size = T // cl          # floor(T/cl)
    X = np.empty((d * (q + 1), sample_size))
    for i in range(sample_size):
        # Matlab: index = i*(cl-1)+1 (1-based)  -> cols index..index+q
        col0 = (i + 1) * (cl - 1)
        block = Y[:, col0 : col0 + q + 1]     # d x (q+1)
        # Matlab reshape(Y(:,idx:idx+q), d*(q+1), 1) = column-major flatten
        X[:, i] = block.T.ravel()

    A = _ar_stacking_matrix(B)
    edges = _time_series_edges(pair, q, d)
    return strength_set_of_arrows(X, A, edges, rng=rng)


def cov_time_series(B, Sigma_E):
    """Stationary covariance of the stacked (q+1)-block variables of AR(q).

    Computes the covariance of ``Y^1_t,...,Y^d_t, ..., Y^1_{t+q},...,
    Y^d_{t+q}`` by solving the vectorised Lyapunov-style equation
    ``Σ_X - F·Σ_X·F' = blkdiag(0, Σ_E)`` via ``kron(F,F)`` (paper
    §"Time series"; review §4.6).

    MATLAB original: ``Cov_time_series.m``.

    Parameters
    ----------
    B : ndarray, shape (d, q·d)
        AR coefficient matrix ``[B_1 ... B_q]``.
    Sigma_E : ndarray, shape (d, d)
        Noise covariance of one time step.

    Returns
    -------
    Sigma_X : ndarray, shape (d·(q+1), d·(q+1))

    Notes
    -----
    * The construction mirrors the MATLAB ``Cov_time_series.m`` exactly.
      It is validated (and used by Figure 10) for AR order ``q = 1``; for
      ``q >= 2`` the ``F`` matrix built below does not reproduce the AR
      shift, so the returned covariance is not the true stationary one.
      Both behaviours are inherited from the MATLAB original, which the
      paper only exercises with ``q = 1``.
    """
    B = np.asarray(B, dtype=float)
    Sigma_E = np.asarray(Sigma_E, dtype=float)
    d, l = B.shape
    if l % d != 0:
        raise ValueError("B columns must be an integer multiple of d.")
    q = l // d

    # split B into d x d blocks G(:,:,i)
    G = np.zeros((d, d, q))
    for i in range(1, q + 1):
        G[:, :, i - 1] = B[:, (i - 1) * d : i * d]
    p = [q - 1 - j for j in range(q)]          # 0-based reversed block order
    G_reflect = G[:, :, p]                     # G(:,:,q), ..., G(:,:,1)
    # MATLAB reshape(G,d,d*q) is column-major, i.e. it stacks the d x d
    # slices horizontally as [B_q | B_{q-1} | ... | B_1].  A plain C-order
    # reshape would interleave the blocks differently for d > 1, q > 1.
    B_reflect = np.hstack([G_reflect[:, :, k] for k in range(q)])

    F = np.zeros((l, l))
    for i in range(0, q):                      # Matlab i = 0..q-1
        for j in range(1, q - i + 1):
            F[(j - 1 + i) * d : (j + i) * d, (j - 1) * d : j * d] = (
                G_reflect[:, :, i]
            )

    F_Ad = np.kron(F, F)
    # stationarity guard (review §6): for the noisy-copy system
    # |eig(F)| < 1 so I - kron(F,F) is invertible
    if np.any(np.abs(np.linalg.eigvals(F)) >= 1.0 - 1e-14):
        warnings.warn(
            "AR coefficient matrix F is not contractive; the stacked "
            "covariance may be ill-defined.",
            UserWarning,
        )

    H = np.linalg.inv(np.eye(l * l) - F_Ad)    # inv(eye(l^2) - F_Ad)

    Sigma_E_gesamt = np.kron(Sigma_E, np.eye(q))
    vec_E = Sigma_E_gesamt.reshape(-1, order="F")   # column-major vec
    Sigma_X_given_vec = H @ vec_E
    Sigma_X_given = Sigma_X_given_vec.reshape(l, l, order="F")

    K = np.vstack([np.eye(l), B_reflect])
    additive = np.block([
        [np.zeros((q * d, (q + 1) * d))],
        [np.hstack([np.zeros((d, q * d)), Sigma_E])],
    ])
    Sigma_X = K @ Sigma_X_given @ K.T + additive
    return Sigma_X


def arsim(w, A, C, n, ndisc=1000, rng=None):
    """Simulate a multivariate AR(p) process (Tapio Schneider's routine).

    Simulates ``n`` time steps of

        v(k)' = w' + A1·v(k-1)' + ... + Ap·v(k-p)' + eta(k)'

    where ``A = [A1 ... Ap]`` is the coefficient matrix, ``w`` an
    intercept vector, and the ``eta(k)`` are i.i.d. Gaussian noise
    vectors with mean zero and covariance matrix ``C``.  The p initial
    values equal the process mean, and the first ``ndisc`` steps are
    discarded as spin-up (default ``10^3``).

    MATLAB original: ``arsim.m`` (bundled, by Tapio Schneider); a
    non-interactive port with an explicit ``rng`` for reproducibility
    (review §7.3).  Not a paper equation -- plain data generation.

    Parameters
    ----------
    w : array_like, shape (m,)
        Intercept terms (all zeros in the experiments).
    A : ndarray, shape (m, p·m)
        AR coefficient matrix ``[A1 ... Ap]``.
    C : ndarray, shape (m, m)
        Noise covariance ``Sigma_E`` (one time step).
    n : int
        Number of simulated time steps to return.
    ndisc : int, optional
        Number of initial steps to discard (spin-up).  Default 1000.
    rng : numpy.random.Generator, optional
        Reproducible noise source (no global state).

    Returns
    -------
    v : ndarray, shape (n, m)
        Simulated states, one per row (time-major).
    """
    rng = _resolve_rng(rng)
    w = np.asarray(w, dtype=float).reshape(-1)
    A = np.asarray(A, dtype=float)
    C = np.asarray(C, dtype=float)

    m = C.shape[0]                 # dimension of state vectors
    if A.shape[1] % m != 0:
        raise ValueError("Bad arguments: A columns must be a multiple of m.")
    p = A.shape[1] // m            # order of the process
    if w.shape[0] != m or w.ndim != 1:
        raise ValueError("Dimensions of arguments are mutually incompatible.")
    w = w.reshape(1, -1)           # force row vector

    # stability check on the companion matrix
    if p == 1:
        A1 = A
    else:
        A1 = np.vstack([A, np.hstack([np.eye((p - 1) * m),
                                      np.zeros(((p - 1) * m, m))])])
    if np.any(np.abs(np.linalg.eigvals(A1)) > 1):
        warnings.warn("The specified AR model is unstable.", UserWarning)

    # Cholesky factor of C; Matlab: chol(C) upper triangular
    R = np.linalg.cholesky(C).T

    # ndisc+n independent Gaussian noise vectors with covariance C=R'R
    randvec = rng.normal(size=(ndisc + n, m)) @ R
    randvec = randvec + np.ones((ndisc + n, 1)) @ w

    # transpose for simulation (states as rows)
    AT = A.T

    # initial values equal to the process mean
    if np.any(w):
        B = np.eye(m)
        for j in range(p):
            B = B - A[:, j * m : (j + 1) * m]
        mval = w @ np.linalg.inv(B)          # w / B' in Matlab
        x = np.ones((p, 1)) * mval
    else:
        x = np.zeros((p, m))                 # zero-mean process

    u = np.vstack([x, np.zeros((ndisc + n, m))])

    if p == 1:
        # Matlab loop k=2:n+ndisc+1 working on 1-indexed rows
        for k in range(1, ndisc + n + 1):
            u[k] = u[k - 1] @ AT + randvec[k - 1]
    else:
        for k in range(p, ndisc + n + p):
            acc = np.zeros(m)
            for j in range(1, p + 1):
                acc = acc + u[k - j] @ AT[(j - 1) * m : j * m]
            u[k] = acc + randvec[k - p]

    # return only the last n simulated state vectors
    return u[ndisc + p : ndisc + n + p]
