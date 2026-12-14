All deliverables are complete and verified. Here's the final summary.

## What was completed

Finished the remaining items from the plan: the two experiment drivers, the full test suite, and the project documentation.

### Figures (Experiments)
- **`causal_strength/experiments/experiment1.py`** → reproduces **Figure 8** (two-variable DAG `X2 = a·X1 + E`, `a = 0.1…1.0`, total sizes 1000 and 2000). Saves `experiments/figures/experiment1.png` at 300 dpi and prints a summary.
- **`causal_strength/experiments/experiment2.py`** → reproduces **Figure 10** (noisy-copy AR(1), `m = 1…10`, `eps = 2⁻ᵐ`, T = 5,000 and 50,000). Saves `experiments/figures/experiment2.png` at 300 dpi.

Verified output:
- Figure 8: theoretical `c` at `a=1` = `0.3466` = `0.5·log 2` ✓
- Figure 10: theoretical `c` at `m=10` = `6.9315` = `10·log 2` (linear divergence) ✓; empirical estimate is much closer to theory at T=50,000 (6.51) than at T=5,000 (4.82) — exactly the paper's message.

### Tests
- **`causal_strength/tests/test_measures.py`** and **`tests/test_distributions.py`** — **39 tests, all passing**. They cover:
  - exact hand-calculable cases: `Dcov = 0` for equal covariances, scalar Gaussian closed form, `0.5·log(1+a²)` for the bivariate edge, scalar AR(1) stationary covariance `[[v, bv],[bv, v]]`, and the `m·log(2)` noisy-copy growth;
  - the `0·log(0)=0` edge case (duplicate columns → finite, no raise);
  - divergence of relative entropy as the target covariance shrinks;
  - error handling and reproducibility (`arsim` seed, unstable-AR warning).

Run from `causal_strength/`: `pytest tests/` → **39 passed**.

### Documentation & packaging
- **`causal_strength/README.md`** — all six required sections (Overview, Installation, Quickstart, Reproducing the Experiments, API Reference table, Citation/BibTeX), plus a short test section.
- **`causal_strength/requirements.txt`** — `numpy`, `scipy`, `matplotlib` (runtime) and `pytest` (tests).
- **`causal_strength/docs/01_matlab_code_review.md`** — the review report copied into the required location.
- **No `setup.py`/`pyproject.toml`** created (per the spec); scripts/tests import `causal_strength` from the local directory via `sys.path`.

### Final layout
```
causal_strength/
├── causal_strength/{__init__,measures,distributions}.py
├── experiments/{experiment1,experiment2}.py + figures/*.png
├── tests/{test_measures,test_distributions}.py
├── docs/01_matlab_code_review.md
├── requirements.txt
└── README.md
```

## Notes / assumptions
- Empirical estimators (k-NN `D`) are inherently noisy; the figures show scatter around the exact curves, matching the paper's presentation. The `a=2` quickstart empirical value (~1.11) sits above the closed form (0.805) as expected for the k-NN estimator at `n=2000`.
- Commands assume you run from the `causal_strength/` directory (the spec's non-installable layout). Figures and tests have been executed successfully in the `dl` conda environment (Python 3.10, NumPy 2.2.5, SciPy 1.15.3, Matplotlib 3.10.9).

## Short answer

**Yes — the results are reproducible**, because both scripts seed a single explicit NumPy `Generator` with a fixed `SEED = 0` and thread that same generator through every stochastic call. There is **no** `np.random.seed(...)` and **no** use of the global RNG state.

I verified this empirically:

```
exp1 c_est identical: True | c_th identical: True
exp2 c_est identical: True | c_th identical: True
exp1 c_est same seed vs seed=123 differ: True
exp1 c_th seed-independent: True
```

Two independent runs with `default_rng(0)` reproduce `c_est` **bit-for-bit**; changing the seed changes `c_est` (as expected) but never `c_th`.

# How random numbers are generated

**1. Fixed seed, explicit generator (no global state).**
Both scripts define `SEED = 0` (`experiment1.py:54`, `experiment2.py:54`) and create the generator with `np.random.default_rng(SEED)` — a PCG64 generator — rather than seeding NumPy globally.

**2. The generator is passed explicitly into every stochastic function via `rng=`.**
- Experiment 1 loop (`experiment1.py:69–76`): `E = rng.normal(...)` draws the noise, then `strength_set_of_arrows(X, A, EDGES, rng=rng)` — which internally calls `modify_noise(... rng=rng)` → `rng.permutation` per row.
- Experiment 2 loop (`experiment2.py:69–83`): `arsim(..., rng=rng)` draws the `(ndisc+T, m)` noise, then `strength_in_time_series(..., rng=rng)` → `strength_set_of_arrows` → `modify_noise` permutations.

**3. `None` is the only path to nondeterminism.** In `measures.py` (`_resolve_rng`, lines 49–53), a passed generator is used as-is; only if you call a function **without** `rng=` does it fall back to `np.random.default_rng()` (OS entropy). The scripts always pass one.

**4. A fresh generator per panel, and again for the printed summary.**
`main()` creates `np.random.default_rng(SEED)` separately for the left and right panels (`experiment1.py:82`, `experiment2.py:90`), then **re-runs** the sweep with another fresh `default_rng(SEED)` just to print the summary (`experiment1.py:104`, `experiment2.py:112`). Because the seed and the call sequence are identical, the printed values are exactly the plotted values — the re-run is a deliberate trade to avoid holding arrays, at the cost of doing the work twice.

## What is / isn't seed-dependent

- **`c_th` (theoretical):** fully deterministic — `compute_strength_set_of_arrows`, `cov_time_series`, `compute_strength_in_time_series` use no RNG.
- **`c_est` (empirical k-NN):** a Monte-Carlo estimate; identical for the same seed + same code path, different for a different seed (the scatter moves, the trend stays).

## Caveats worth knowing

- **Same environment:** reproducibility is guaranteed for the same NumPy build. PCG64 is a stable bit generator, so this holds across runs/machines in practice; across major NumPy versions the stream is not formally guaranteed byte-identical.
- **One shared stream consumed in a fixed order:** the numbers are reproducible *only if the call order and count stay the same*. Editing `GRID_J`, sample sizes, `T`, `M_MAX`, or loop order shifts the stream and changes `c_est` (that's expected — it's a new experiment, not a regression).
- The saved PNGs derive from identical data, so the figures reproduce faithfully on the same environment.