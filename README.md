# Causal Strength Measures

A Python toolkit for information-theoretic causal strength: Gaussian closed
forms, k-NN estimators, and reproducible experiments.

The initial implementation is a Python port of the MATLAB code accompanying
Janzing, Balduzzi, Grosse-Wentrup and Schölkopf, *"Quantifying causal
influences"* (Annals of Statistics, 2013;
[arXiv:1203.6502](https://arxiv.org/abs/1203.6502)), and reproduces
**Figure 8** and **Figure 10** of the paper; the library is being extended
with additional measures.

## Overview

How much does one variable actually *cause* another? Causal strength measures
answer this with an information-theoretic quantity: the amount of information a
joint distribution carries about an intervention that removes a causal arrow,
formalised as a Kullback–Leibler divergence between the original distribution
and the distribution obtained after removing the influence. This repository
provides the Python implementation of those measures for linear structural
equation models — both the **Gaussian closed forms** (exact, given the model's
covariance) and the **sample-based k-nearest-neighbour estimators** — together
with runnable scripts that regenerate the paper's two worked experiments.

The ported measures follow the MATLAB *code* that produced the figures;
wherever the paper prose and the code disagree, the code is the ground truth
(differences are documented in `causal_strength/docs/01_matlab_code_review.md`).

## Installation

The code targets Python 3.10+ and depends only on NumPy, SciPy and Matplotlib
(plus pytest for the test suite). From the `causal_strength/` project directory:

```bash
pip install -r requirements.txt
```

The package is intentionally **not installable**: the scripts and tests import
`causal_strength` directly from the `causal_strength/` directory, so run them
from there.

## Quickstart

Run from the `causal_strength/` project directory. Compute the Gaussian
closed-form causal strength of a single edge
`X1 -> X2` with `X2 = a*X1 + E`, `E ~ N(0, 1)`:

```python
import numpy as np
from causal_strength.measures import compute_strength_set_of_arrows

a = 2.0
A = np.array([[0.0, 0.0], [a, 0.0]])          # X2 = a*X1 + E
Sigma_E = np.eye(2)
Id = np.eye(2)
Sigma_X = np.linalg.inv(Id - A) @ Sigma_E @ np.linalg.inv(Id - A).T

c = compute_strength_set_of_arrows(Sigma_X, A, [[1, 2]])
print(c)                   # 0.8047...  == 0.5*log(1 + a**2)
```

For **sample data** use the empirical estimator `strength_set_of_arrows`, which
takes a `(variables, samples)` matrix and needs a NumPy `Generator` for its
internal permutations:

```python
from causal_strength.measures import generate_X_from_noise, strength_set_of_arrows

rng = np.random.default_rng(0)
E = rng.normal(size=(2, 2000))
X = generate_X_from_noise(A, E)               # X = (I - A)^{-1} E
c_est = strength_set_of_arrows(X, A, [[1, 2]], rng=rng)
print(c_est)               # a noisy estimate of the closed form above
```

### Reading a negative estimate

Strength is a Kullback–Leibler divergence and is therefore theoretically
non-negative, but the **Pérez-Cruz k-NN estimator is only asymptotically
non-negative**. At finite sample size it carries a non-vanishing standard
deviation, so when the true strength is very small the estimate can come out
slightly negative. For example, in Figure 8 at `a = 0.1` or `a = 0.2` the
closed form `0.5*log(1 + a^2)` is only about `0.005`–`0.02`, while a single
2000-sample estimate has a spread of roughly `±0.013`, so `c_est` sometimes
lands a few thousandths below zero. Averaging over many independent datasets
recovers the non-negative closed form; a single such value should be read as
"statistically indistinguishable from zero", not as evidence of a negative
influence. This behaviour is inherent to the k-NN estimator and is present in
the MATLAB original as well.

## Reproducing the Experiments

All commands below are run from the `causal_strength/` project directory.

```bash
# Experiment 1 -- Figure 8 (two-variable DAG, strength vs. a)
python experiments/experiment1.py
# -> experiments/figures/experiment1.png

# Experiment 2 -- Figure 10 (noisy-copy AR(1), strength vs. eps = 2^-m)
python experiments/experiment2.py
# -> experiments/figures/experiment2.png
```

Each script prints a short summary to stdout and saves its figure at 300 dpi; it
does **not** open a window (`matplotlib` uses the `Agg` backend). A fixed random
seed makes the output reproducible.

Note that only the **theoretical** curve is deterministic: it is a closed form
evaluated on the model covariance, so it matches the paper's computed (`+`)
values exactly. The **estimated** (`*`) points, however, depend on the random
generator — both the sampled data and the estimator's internal random
permutations — so a different seed (or a different RNG implementation, such as
MATLAB's) produces different point values, including the occasional
slightly-negative estimate near `a = 0` where the true strength is tiny (see
*Reading a negative estimate* above). **A 1-to-1 reproduction of the paper's
Figure 8 / Figure 10 point values is therefore not possible**: the fixed seed
here only makes *this* Python output self-consistent and repeatable, not
identical to the original MATLAB figures. What the scripts reproduce is the
estimator and the qualitative shape of the curves, not the exact sample
realization.

* **Figure 8** shows the estimated (`*`) and theoretical (`+`) causal strength of
  `X1 -> X2` for `X2 = a*X1 + E` as `a = 0.1, ..., 1.0`, at total sample sizes
  1000 and 2000. The theoretical curve is `0.5*log(1 + a^2)`.
* **Figure 10** shows the estimated and theoretical strength in the noisy-copy
  AR(1) model, where the coefficient is `sqrt(1 - eps^2)` and both series carry
  noise of variance `eps^2`; the theoretical strength grows like `m*log(2)` for
  `eps = 2^-m`, i.e. it diverges as `eps -> 0`. Two time-series lengths are
  compared (T = 5,000 and T = 50,000).

### Generated Figures

*Experiment 1 (Figure 8)* — `causal_strength/experiments/figures/experiment1.png`

![Experiment 1 (Figure 8)](causal_strength/experiments/figures/experiment1.png)

*Experiment 2 (Figure 10)* — `causal_strength/experiments/figures/experiment2.png`

![Experiment 2 (Figure 10)](causal_strength/experiments/figures/experiment2.png)

## Running the Tests

Run from the `causal_strength/` project directory:

```bash
pytest tests/
```

The suite (43 tests) checks the exact hand-calculable cases (Gaussian closed
forms, the scalar AR(1) stationary covariance, the `m*log(2)` growth, a
hand-computed k-NN `D`) and the numerical edge cases from the review
(`0*log(0) = 0`, diverging relative entropy). Note: the first sections of
`causal_strength/docs/01_matlab_code_review.md` are the authoritative description of the
ported scope.

## API Reference

The package exposes the measures through `causal_strength.measures` and a small
validation helper through `causal_strength.distributions`. Edges are 1-indexed
`[cause, effect]` pairs and matrices use `(variables, samples)` orientation.

| Function | Inputs | Returns | Measures / role |
|---|---|---|---|
| `D(X, X_S)` | sample clouds `(dim, m)` | float | k-NN estimate of `D(P‖P_S)` (empirical strength) |
| `Dcov(Sigma, Sigma_S)` | covariances `(n, n)` | float | Gaussian `D(N(0,Σ)‖N(0,Σ_S))` (closed-form strength) |
| `compute_strength_set_of_arrows(Sigma_X, A, edges)` | covariance, structure matrix, edge list | float | theoretical strength of a set of arrows |
| `strength_set_of_arrows(X, A, edges, rng=None)` | samples, structure matrix, edge list | float | empirical strength of a set of arrows |
| `compute_strength_in_time_series(Sigma_Y, B, pair)` | stacked covariance, AR matrix, `(cause, effect)` | float | theoretical time-series strength |
| `strength_in_time_series(Y, B, pair, cl, rng=None)` | series `(d, T)`, AR matrix, pair, correlation length | float | empirical time-series strength |
| `cov_time_series(B, Sigma_E)` | AR matrix, noise covariance | ndarray | stationary covariance of stacked blocks (validated for AR order `q = 1`) |
| `generate_X_from_noise(A, E, X_given=None)` | structure matrix, noise (and given data) | ndarray | solve `X = (I-A)^{-1}E` |
| `modify_noise(E, X, A_S, rng=None)` | noise, data, deleted-edge matrix | ndarray | noise of the arrow-deleted model |
| `arsim(w, A, C, n, ndisc=1000, rng=None)` | intercept, AR matrix, noise covariance, length | ndarray | simulate an AR(p) process |
| `euclid_dist(X)` | samples `(dim, m)` | ndarray `(m, m)` | pairwise distance matrix (k-NN helper) |
| `euclid_dist_S(X, X_S)` | two sample clouds | ndarray `(m, m_S)` | cross-distance matrix (k-NN helper) |
| `validate_distribution(p, tol=1e-9)` | probability vector | ndarray | raise `ValueError` if invalid |

Raw sample matrices are expected in `(variables, samples)` form; empirical
estimators accept an optional `numpy.random.Generator` (`rng=`) so results are
reproducible and no global random state is touched.

## Development Notes: How This Port Was Built

This port was produced in three phases, with one AI coding agent responsible
for each. The phases ran inside **Cline**, the VS Code coding-agent
extension, using the
[DeepSeek-V4-Flash-0731](https://huggingface.co/deepseek-ai/DeepSeek-V4-Flash-0731)
(access: 15.12.26) model, which is hosted on the Chat AI infrastructure of
the Gesellschaft für wissenschaftliche Datenverarbeitung mbH Göttingen
(GWDG), accessed via GWDG Chat AI (https://academiccloud.de). Each agent
worked from an explicit instruction prompt saved in the repository's
`prompts/` directory (at the repository root, alongside the
`causal_strength/` folder), so the workflow is reproducible:

1. **Review agent** (`prompts/01_matlab_code_review.md`) — audited the MATLAB
   sources against the paper, inventoried the live call graph, separated the
   code that matters from the dead code, and fixed the ported scope. Its report
   is the authoritative description of what was ported
   (`causal_strength/docs/01_matlab_code_review.md`).
2. **Implementation agent** (`prompts/02_python_implementation.md`) — translated
   the reviewed subset into the Python package, the two experiment drivers, the
   test suite and this documentation.
3. **Audit agent** (`prompts/03_python_code_review.md`) — reviewed the Python
   port against the MATLAB original and the paper; its findings drove the
   numerical fixes applied afterwards (for example, the axis bug in the k-NN
   estimator `D`, and the RNG-dependence of the estimated (`*`) points
   documented above).

The human author directed each phase, reviewed every agent's output and signed
off on the result; the passing test suite and the regenerated figures in
`causal_strength/experiments/figures/` reflect that accepted state.

## Citation

If you use this code, please cite the original paper:

```bibtex
@article{janzing2013quantifying,
  title   = {Quantifying causal influences},
  author  = {Janzing, Dominik and Balduzzi, David and Grosse-Wentrup, Moritz
             and Sch{\"o}lkopf, Bernhard},
  journal = {The Annals of Statistics},
  volume  = {41},
  number  = {5},
  pages   = {2324--2358},
  year    = {2013},
  doi     = {10.1214/13-AOS1145}
}
```

and please cite this repository:

```bibtex
@software{causalstrength2026,
  author       = {Maldonado},
  title        = {Causal Strength Measures: A Python Toolkit for
                  Information-Theoretic Causal Influence},
  year         = {2026},
  version      = {0.1.0},
  url          = {https://gitlab.informatik.uni-bremen.de/s_xczedc/2026_portafolio_causal_strength_measures_v0},
  note         = {Python port reproducing Figures 8 and 10 of Janzing et al.,
                  Quantifying causal influences, The Annals of Statistics,
                  41(5):2324--2358, 2013}
}
```

