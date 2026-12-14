"""Experiment 2 -- reproduce Figure 10 of Janzing et al. (2013).

Figure 10 shows estimated (``*``) and computed (``+``) causal strength
``C_{X -> Y_t}`` in the 2-dimensional noisy-copy AR(1) model

    [X_t]   [   0        sqrt(1-eps^2) ] [X_{t-1}]   [E^X_t]
    [Y_t] = [ sqrt(1-eps^2)     0     ] [Y_{t-1}] + [E^Y_t],

where ``eps = 2^{-m}``, ``m = 1..10``, and the noise has variance
``eps^2``.  As ``eps -> 0`` the two time series become deterministic
copies of one another and causal strength diverges (paper §"Time
series").  Left panel: T = 5000; right panel: T = 50,000.

Usage:
    python experiments/experiment2.py

Saves ``experiments/figures/experiment2.png`` at 300 dpi.

References: paper Figure 10 (arXiv:1203.6502), MATLAB driver
``main_time_series_noisy_copy.m``, review §3 and §5.
"""

import os
import sys

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_THIS_DIR)
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from causal_strength.measures import (
    arsim,
    compute_strength_in_time_series,
    cov_time_series,
    strength_in_time_series,
)

# ---------------------------------------------------------------------------
# Parameters (same ranges and resolution as the MATLAB experiment; review §3)
# ---------------------------------------------------------------------------
DIM = 2                # dimension of the AR process (d in the paper)
M_MAX = 10             # m = 1..M_MAX; eps = 2^{-m}
PAIR = (1, 2)          # influence of component 1 at time t-1 on component 2
CL = 10                # correlation length for building i.i.d.-like blocks
NDISC = 1000           # arsim spin-up steps discarded before keeping T
W_OFFSET = np.zeros(DIM)         # intercept (zero-mean process)
T_VALUES = {"left": 5000, "right": 50000}   # time-series lengths per panel
SEED = 84               # fixed seed for reproducible figures (review §7.3)


def run_experiment2(T, rng):
    """Return (c_est, c_th) over m = 1..M_MAX for one time-series length.

    Mirrors the loop in ``main_time_series_noisy_copy.m`` (review §3):
    for each m, build the noisy-copy coefficient matrix B and noise
    covariance, simulate the series, compute the theoretical stacked
    covariance/strength and the empirical block-based estimate.  The
    AR-model fit (arfit) is NOT ported -- all six outputs are unused
    (review §2c).
    """
    c_est = np.empty(M_MAX)
    c_th = np.empty(M_MAX)
    for m in range(1, M_MAX + 1):
        eps = 2.0 ** -m
        B = np.array(
            [
                [0.0, np.sqrt(1.0 - eps**2)],
                [np.sqrt(1.0 - eps**2), 0.0],
            ]
        )
        Sigma_E = eps**2 * np.eye(DIM)
        # arsim returns rows = time steps; transpose to (d, T).
        Y = arsim(W_OFFSET, B, Sigma_E, T, ndisc=NDISC, rng=rng).T

        Sigma_Y = cov_time_series(B, Sigma_E)
        c_th[m - 1] = compute_strength_in_time_series(Sigma_Y, B, PAIR)
        c_est[m - 1] = strength_in_time_series(Y, B, PAIR, CL, rng=rng)
    return c_est, c_th


def main():
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5), sharey=False)
    for ax, (label, T) in zip(axes, T_VALUES.items()):
        rng = np.random.default_rng(SEED)
        c_est, c_th = run_experiment2(T, rng)
        m_grid = np.arange(1, M_MAX + 1)
        ax.plot(m_grid, c_est, "*", label="estimated ($c_{est}$)")
        ax.plot(m_grid, c_th, "+", label="theoretical ($c_{th}$)")
        ax.set_title(f"time-series length T = {T}")
        ax.set_xlabel("$m$  ($\\varepsilon = 2^{-m}$)")
        ax.set_ylabel("$C_{X \\rightarrow Y_{t}}$")
        ax.grid(True, alpha=0.3)
    axes[0].legend()
    fig.suptitle(
        r"Causal strength in the noisy-copy AR(1) model "
        "(Figure 10 of Janzing et al. 2013)"
    )
    fig.tight_layout()

    out_dir = os.path.join(_THIS_DIR, "figures")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, "experiment2.png")
    fig.savefig(out_path, dpi=300)
    print(f"Experiment 2 (Figure 10) saved -> {out_path}")
    for (label, T), ax in zip(T_VALUES.items(), axes):
        rng = np.random.default_rng(SEED)
        c_est, c_th = run_experiment2(T, rng)
        print(f"[{label}, T={T}] c_th[10] = {c_th[-1]:.4f}, "
              f"c_est[10] = {c_est[-1]:.4f}")


if __name__ == "__main__":
    main()
