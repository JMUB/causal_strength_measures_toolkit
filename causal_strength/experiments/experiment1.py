"""Experiment 1 -- reproduce Figure 8 of Janzing et al. (2013).

Figure 8 shows estimated (``*``) and computed (``+``) causal strength
``C_{1 -> 2}`` for the simple two-variable DAG

    X_1 -> X_2 ,   X_2 = a * X_1 + E ,   E ~ N(0, 1),

as the structure coefficient ``a`` runs through 0.1, 0.2, ..., 1.0.
Left panel: total sample size 1000 (500 samples in each half); right
panel: total sample size 2000.

Usage:
    python experiments/experiment1.py

Saves ``experiments/figures/experiment1.png`` at 300 dpi.

References: paper Figure 8 (arXiv:1203.6502), MATLAB driver
``main_comparison_two_variables.m``, review §3 and §5.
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
    compute_strength_set_of_arrows,
    generate_X_from_noise,
    strength_set_of_arrows,
)

# ---------------------------------------------------------------------------
# Parameters (same ranges and resolution as the MATLAB experiment; review §3)
# ---------------------------------------------------------------------------
N_GEN = 2              # number of generated variables (== n here)
N = 2                  # total number of variables n = n_given + n_gen
NOISE_STD = 1.0        # standard deviation of each independent noise term
SIGMA_E = (NOISE_STD**2) * np.eye(N)   # noise covariance
GRID_J = 10            # number of a-values (Matlab loop j = 1..GRID_J)
A_VALUES = np.array([0.1 * j for j in range(1, GRID_J + 1)])
EDGES = [[1, 2]]       # single edge X_1 -> X_2 whose strength is measured
# Total sample sizes per panel; the estimator splits them in half internally
# (paper caption: 1000 amounts to 500 samples in each part).
SAMPLE_SIZES = {"left": 1000, "right": 2000}
SEED = 43               # fixed seed for reproducible figures (review §7.3)


def run_experiment1(sample_size, rng):

    """Return (c_est, c_th) over A_VALUES for one total sample size.

    Mirrors the loop in ``main_comparison_two_variables.m`` (review §3):
    for each a, draw noise, generate samples from the structural
    equations, compute the empirical strength and the Gaussian closed
    form, using the same Sigma_X formula ``inv(I-A) Sigma_E inv(I-A)'``.
    """
    c_est = np.empty(GRID_J)
    c_th = np.empty(GRID_J)
    Id = np.eye(N)
    for j, a in enumerate(A_VALUES):
        A = np.array([[0.0, 0.0], [a, 0.0]])          # X_2 = a X_1 + E_2
        E = rng.normal(0.0, 1.0, size=(N_GEN, sample_size))
        X = generate_X_from_noise(A, E)               # = inv(I-A) E
        Sigma_X = np.linalg.inv(Id - A) @ SIGMA_E @ np.linalg.inv(Id - A).T
        c_est[j] = strength_set_of_arrows(X, A, EDGES, rng=rng)
        c_th[j] = compute_strength_set_of_arrows(Sigma_X, A, EDGES)
    return c_est, c_th


def main():
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5), sharey=True)
    for ax, (label, sample_size) in zip(axes, SAMPLE_SIZES.items()):
        rng = np.random.default_rng(SEED)
        c_est, c_th = run_experiment1(sample_size, rng)
        ax.plot(A_VALUES, c_est, "*", label="estimated ($c_{est}$)")
        ax.plot(A_VALUES, c_th, "+", label="theoretical ($c_{th}$)")
        ax.set_title(f"sample size {sample_size} (={sample_size//2} per part)")
        ax.set_xlabel("$a$")
        ax.set_ylabel("$C_{1\\rightarrow2}$")
        ax.grid(True, alpha=0.3)
    axes[0].legend()
    axes[0].set_ylim(bottom=0.0)
    fig.suptitle(
        r"Causal strength $C_{1\rightarrow2}$ for $X_2 = a\,X_1 + E$ "
        "(Figure 8 of Janzing et al. 2013)"
    )
    fig.tight_layout()

    out_dir = os.path.join(_THIS_DIR, "figures")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, "experiment1.png")
    fig.savefig(out_path, dpi=300)
    print(f"Experiment 1 (Figure 8) saved -> {out_path}")
    for (label, sample_size), ax in zip(SAMPLE_SIZES.items(), axes):
        rng = np.random.default_rng(SEED)
        c_est, c_th = run_experiment1(sample_size, rng)
        print(f"[{label}, n={sample_size}] c_est mean = {c_est.mean():.4f}, "
              f"c_th mean = {c_th.mean():.4f}")
        print(f"  a = 1.0 -> c_est = {c_est[-1]:.4f}, "
              f"c_th = {c_th[-1]:.4f} "
              f"(closed form 0.5 log(1+a^2) = {0.5*np.log(2):.4f})")


if __name__ == "__main__":
    main()
