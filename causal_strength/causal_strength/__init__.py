"""Causal strength measures.

Python port of the MATLAB implementation accompanying Janzing, Balduzzi,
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
* Edges are 1-indexed ``[cause, effect]`` pairs, with targets strictly
  larger than the number of *given* variables (``n_given``).
"""

from .distributions import validate_distribution
from .measures import (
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

__version__ = "0.1.0"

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
    "validate_distribution",
]
