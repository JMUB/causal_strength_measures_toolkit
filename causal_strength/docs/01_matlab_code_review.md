# Structured Code Review — MATLAB Causal-Strength Experiments

Reviewer's task: produce a structured review that will drive a faithful Python port of the **two target experiments** from `arXiv-1203.6502v2/aos1145.tex`:

- **Experiment 1** — `main_comparison_two_variables.m` (paper **Figure 8**; section ~line 2740: two-variable DAG `X1 -> X2`, `X2 = a*X1 + E`).
- **Experiment 2** — `main_time_series_noisy_copy.m` (paper **Figure 10**; section ~line 2840: noisy-copy divergence in a 2-dimensional AR(1) time series).

`main_random_strengths.m` (Figure 9) is read and classified but is **not** one of the two target experiments.

Sections: 1) inventory, 2) call graph, 3) data flow per experiment, 4) core math, 5) plotting/output, 6) external dependencies, 7) recommended port scope.

---

> **Note on source availability.** The original MATLAB code (`matlab_code/`)
> is not included in this repository. Paths of the form `matlab_code/...`
> below refer to that external source tree and are cited for provenance only.

## 1. File and Function Inventory

All paths are relative to `matlab_code/` (drop the `.svn` entries). `matlab_code/startup.m` only does `addpath` and is not part of the analysis. 21 `.m` files with functions:

### 1.1 Entry points (`experiments_in_the_paper/`)

| File | Function / signature | Figure | Target |
|---|---|---|---|
| `main_comparison_two_variables.m` | `main_comparison_two_variables(sample_size)` | Fig. 8 | **PORT (Experiment 1)** |
| `main_random_strengths.m` | `main_random_strengths(dim)` | Fig. 9 | skip/optional (not a target) |
| `main_time_series_noisy_copy.m` | `main_time_series_noisy_copy(T)` | Fig. 10 | **PORT (Experiment 2)** |

### 1.2 Core causal-strength functions (`strength_of_sets_of_arrows/`)

| File | Function / signature | Purpose |
|---|---|---|
| `compute_strength_set_of_arrows.m` | `c = compute_strength_set_of_arrows(Sigma_X, A, varargin)` | Theoretical strength of a *set of arrows* under Gaussian assumption, computed from covariance matrix. |
| `strength_set_of_arrows.m` | `c = strength_sets_of_arrows(X, A, varargin)` *(see warning below)* | Empirical estimator of strength of a set of arrows from samples (kNN KL + permutation). |
| `modify_noise.m` | `E_S = modify_noise(E, X, A_S)` | Generates modified noise by permuting columns of `X` per row (independent-copy construction). |

> **⚠ Function/filename mismatch:** `strength_set_of_arrows.m` declares `function c=strength_sets_of_arrows(...)` (with *sets*), while the file is named `strength_set_of_arrows` (singular). MATLAB binds calls to the **file name**, so every caller uses `strength_set_of_arrows`. The port should use one consistent name (recommend `strength_set_of_arrows` to match the file and the paper's wording for a single set).

### 1.3 Time-series strength (`strength_of_influence_for_time_series/`)

| File | Function / signature | Purpose |
|---|---|---|
| `compute_strength_in_time_series.m` | `c = compute_strength_in_time_series(Sigma_Y, B, pair)` | Theoretical strength of influence between time-series components (reduces to `compute_strength_set_of_arrows` on the stacked system). |
| `strength_in_time_series.m` | `c_est = strength_in_time_series(Y, B, pair, cl)` | Empirical time-series strength (reduces to `strength_set_of_arrows`). |
| `Cov_time_series.m` | `Sigma_X = Cov_time_series(B, Sigma_E)` | Theoretical covariance of the stacked (q+1)-block variables of the AR process. |
| `est_Cov_time_series.m` | `Sigma_Y = est_Cov_time_series(Y, q, cl)` | Empirical covariance of the stacked variables. **Result is unused** in `main_time_series_noisy_copy` (only displayed). |

### 1.4 Data generation (`generate_data/`)

| File | Function / signature | Purpose |
|---|---|---|
| `arsim.m` | `v = arsim(w, A, C, n, ndisc)` | Simulates a multivariate AR(p) process (Tapio Schneider's routine, bundled). |
| `generate_X_from_noise.m` | `X = generate_X_from_noise(A, E, varargin)` | Solves the linear structural equations `X = A*X + E` (or with given variables) via `inv(Id - A)`. |

### 1.5 Support toolbox (`general_toolbox/`)

| File | Function / signature | Purpose |
|---|---|---|
| `arfit.m` | `[w,A,C,sbc,fpe,th] = arfit(v, pmin, pmax, selector, no_const)` | AR model fit with order selection (Tapio Schneider). **Outputs unused in the time-series experiment.** |
| `arord.m` | `[sbc,fpe,logdp,np] = arord(R, m, mcor, ne, pmin, pmax)` | Order-selection criteria (SBC/FPE) used only by `arfit`. |
| `arqr.m` | `[R, scale] = arqr(v, p, mcor)` | QR decomposition helper, used only by `arfit`. |
| `D.m` | `distance = D(X, X_S)` | kNN estimator of KL divergence (Perez-Cruz 2009), configurable k (overwritten to `fix(sqrt(n))`). |
| `Dcov.m` | `distance = Dcov(Sigma, Sigma_S)` | Closed-form KL divergence between two zero-mean Gaussians. |
| `euclid_dist.m` | `d = euclid_dist(X)` | Pairwise Euclidean distance matrix within one sample set. |
| `euclid_dist_S.m` | `d_S = euclid_dist_S(X, X_S)` | Cross Euclidean distances between two sample sets. |
| `structure_matrix.m` | `A = structure_matrix(X)` | Ridge-regression estimation of the structure matrix (uses `ridge`). **Never called from any entry point — dead code.** |

---

## 2. Call Graph

### 2a. Entry points
- `main_comparison_two_variables(sample_size)`
- `main_time_series_noisy_copy(T)`
- `main_random_strengths(dim)` — not a target experiment.

### 2b. Call graph edges (confirmed by grepping for live call expressions)

```
main_comparison_two_variables
├── generate_X_from_noise(A, E)                         → X            [used]
├── strength_set_of_arrows(X, A, [1,2])                 → c_est        [used]
│   ├── modify_noise(E_B, X_B, A_S)                     → E_S          [used]
│   ├── generate_X_from_noise(A_CS, E_S, X_given)       → X_S          [used]
│   └── D(X_A, X_S)                                     → c            [used]
│       ├── euclid_dist(X_A)                            → d            [used]
│       └── euclid_dist_S(X_A, X_S)                     → d_S          [used]
└── compute_strength_set_of_arrows(Sigma_X, A, [1,2])   → c_th         [used]
    └── Dcov(Sigma_X, Sigma_X_S)                        → c            [used]

main_time_series_noisy_copy
├── arsim(w, B, Sigma_E, T)                             → Y            [used]
├── arfit(Y', 1, qmax)                                  → [w,B_est,C_est,sbc,fbe,th]  [ALL UNUSED]
│   ├── arqr(v, pmax, mcor)                             → R, scale     [internal to arfit]
│   └── arord(R, m, mcor, ne, pmin, pmax)               → sbc, fpe     [internal to arfit]
├── Cov_time_series(B, Sigma_E)                         → Sigma_Y      [used]
├── est_Cov_time_series(Y, q, cl)                       → Sigma_Y_data [DISPLAYED ONLY, UNUSED]
├── compute_strength_in_time_series(Sigma_Y, B, pair)   → c_th         [used]
│   └── compute_strength_set_of_arrows(Sigma_Y, A, edges) → [used]
│       └── Dcov(...)                                                    [used]
└── strength_in_time_series(Y, B, pair, cl)             → c_est        [used]
    └── strength_set_of_arrows(X_unstacked, A, edges)                     [used]
        ├── modify_noise(E_B, X_B, A_S)                                [used]
        ├── generate_X_from_noise(A_CS, E_S, X_given)                  [used]
        └── D(X_A, X_S)                                                [used]

main_random_strengths(dim)                              → Fig. 9 (skip)
├── generate_X_from_noise(A, E)                                         [used]
├── strength_set_of_arrows(X, A, edge)                                  [used]
└── compute_strength_set_of_arrows(Sigma_X, A, edge)                    [used]
```

### 2c. Dead / effectively-dead functions

| Function | Status | Reason |
|---|---|---|
| `structure_matrix.m` | **Dead** | Never called from any entry point. The comment claims the paper says structure is inferred by ridge regression, but the experiments pass the **true** `A` directly. |
| `arfit`, `arord`, `arqr` | **Effectively dead** | Called by `main_time_series_noisy_copy` but **all six outputs are discarded**; the strength computations use the *true* `B`, not `B_est`. Executed at runtime, but zero influence on output. |
| `est_Cov_time_series` | **Effectively dead** | Only `Sigma_Y_data=est_Cov_time_series(...)` is displayed (no semicolon) and never used downstream. |

### 2d. Unused call results (do not affect the two target experiments' numbers)

- `main_time_series_noisy_copy`: `[w,B_est,C_est,sbc,fbe,th]=arfit(Y',1,qmax)` — all 6 outputs unused.
- `Sigma_Y_data = est_Cov_time_series(Y,q,cl)` — assigned, only displayed.
- `D.m` line 8: `[num_variables_S, sample_size_S] = size(X)` — **bug: uses `X` instead of `X_S`**. Harmless here because both have identical dimensions in the experiments, but must be fixed in port.
- `D.m`: `k=5` initialization is immediately overwritten by `k=fix(sqrt(sample_size))` (dead assignment).
- Debug/echo statements (variables printed without semicolon, `fprintf('Aufruf')` etc.) are side-effect display only and can be omitted in the port.

## 3. Data Flow per Experiment

### Experiment 1 — `main_comparison_two_variables` (Figure 8)

1. Hardcoded: `n_gen = n = 2`, noise std `s_E = ones(2,1)`, `Sigma_E = I_2`.
2. Loop `j = 1..10`: `a = 0.1*j`; structure matrix `A = [0,0; a,0]`.
3. Data: `E = normrnd(0, 1, 2, sample_size)`; `X = generate_X_from_noise(A,E)` = `inv(I_2 - A) E`.
4. Theoretical covariance: `Sigma_X = inv(I_2 - A) * Sigma_E * inv(I_2 - A)'`.
5. `c_est(j) = strength_set_of_arrows(X, A, [1,2])` — kNN estimate of `C_{S}(1→2)`.
6. `c_th(j) = compute_strength_set_of_arrows(Sigma_X, A, [1,2])` — Gaussian closed form.
7. Plot `(a, c_est, '*')` and `(a, c_th, '+')`.

> **Parameter note:** the code comment says "left: use sample_size=500, right: use sample_size=2000"; the **paper** caption says "sample size 1000 [=500 in each part], right: 2000". The `sample_size` argument is the **total** sample size (split in half internally by `strength_set_of_arrows`). To reproduce Figure 8 exactly use `sample_size = 1000` (left) and `sample_size = 2000` (right). (Octave/NumPy arrays: rows = variables, cols = samples.)

### Experiment 2 — `main_time_series_noisy_copy` (Figure 10)

1. `dim = 2`; loop `m = 1..10`: `epsilon = 1/2^m`; `pot(m) = m`.
2. AR(1) coefficient matrix `B = [0, sqrt(1-eps^2); sqrt(1-eps^2), 0]`, so `q = size(B,2)/size(B,1) = 1`; offset `w = 0`; noise covariance `Sigma_E = eps^2 * I_2`.
3. Data: `Y = arsim(w, B, Sigma_E, T)'` → `Y` is `2 x T` (rows = variables).
4. *(Dead)* AR-fit block: `[w,B_est,C_est,sbc,fbe,th]=arfit(Y',1,5)`.
5. Theoretical covariance of stacked (q+1)-block: `Sigma_Y = Cov_time_series(B, Sigma_E)` (`4 x 4`).
6. *(Dead/display)* `Sigma_Y_data = est_Cov_time_series(Y, q, cl)` with `cl=10`.
7. `c_th(m) = compute_strength_in_time_series(Sigma_Y, B, [1,2])`.
8. `c_est(m) = strength_in_time_series(Y, B, [1,2], cl)`.
9. Plot `(m, c_est, '*')` and `(m, c_th, '+')`.

> **Semantics of the "noisy copy":** `X_{t+1}` and `Y_{t+1}` are both linear combinations of each other's lag plus independent noise (`Sigma_E = eps^2 I`). As `eps → 0` the pair becomes a deterministic copy of one another, and causal strength diverges — hence "noisy copy" in Figure 10. Port must preserve the *two directed edges* `1→2` and `2→1` per lag-block as built by `compute_strength_in_time_series`.
>
> **⚠ Indexing inconsistency:** `strength_in_time_series` stacks blocks using `index = i*(cl-1)+1` (i.e. starts at 1, then cl, 2cl-1, ...), while `est_Cov_time_series` uses `index = (i-1)*cl+1` (1, cl+1, 2cl+1, ...). Only the former feeds `c_est`, so the port must reproduce **`strength_in_time_series`'s indexing**.

---

## 4. Core Mathematical Logic

### 4.1 Structural-equation solving — `generate_X_from_noise`
- Given variables: `A = [A_1, A_2]`, `A_1` = columns for given nodes, `A_2` for generated nodes.
- With `X_given`: `X_gen = inv(I - A_2)*E + A_1*X_given`; else `X = inv(I - A)*E`.
- Requires `I - A` invertible; always true for A lower-triangular with zero diagonal (all experiments).

### 4.2 Gaussian strength of a set of arrows — `compute_strength_set_of_arrows` (Eq. (26)-(27))
1. Build `A_S`: copy only the entries corresponding to requested edges, zero else; `A_CS = A - A_S`.
2. `Sigma_E = (P - A) Sigma_X (P - A)'`, with `P = [zeros(n_gen, n_given), eye(n_gen)]`.
3. `Sigma_X_D = diag(diag(Sigma_X))` (variance matrix).
4. `Sigma_E_S = Sigma_E + A_S * Sigma_X_D * A_S'` — the noise covariance of the modified system (independent copies in place of removed parents).
5. Extended system: `A_ext = [zeros(n_given, n); A_CS]`, `Sigma_E_ext = blkdiag(Sigma_X_D(1:n_given), Sigma_E_S)`.
6. `Sigma_X_S = inv(I_n - A_ext) * Sigma_E_ext * inv(I_n - A_ext)'`.
7. `c = Dcov(Sigma_X, Sigma_X_S)`.

### 4.3 EMKL estimator — `D(X, X_S)` (Perez-Cruz 2009)
- `m_A = size(X,2)`, `m_S = size(X_S,2)`; `k = fix(sqrt(m_A))`.
- `r` = (k+1)-th smallest within-set distance from each `X` column (first entry is the 0 self-distance; the `+1` skip implements "k-th neighbor among *other* columns of X").
- `s` = k-th smallest cross-set distance from each `X` column to `X_S`.
- `distance = (dim_X/m_A) * sum( reallog(s./r) ) + reallog( m_S/(m_A-1) )`.

### 4.4 Gaussian relative entropy — `Dcov`
`0.5*( trace(inv(Sigma_S)*Sigma) - reallog( det(Sigma)/det(Sigma_S) ) - num_variables )` — exact KL divergence `D(N(0,Σ)||N(0,Σ_S))`.

### 4.5 Time-series reduction — `compute_strength_in_time_series` / `strength_in_time_series`
- Stack the `d`-dim series into `d*(q+1)`-dim blocks (`q` = AR order from `B`).
- Map influence of component `cause` on `effect` (with up to `q` lags) to the strength of the set of arrows `{ (cause+(j-1)d) → (effect+q*d) : j=1..q }`, using block-reversed matrix `A = [B(:,p), zeros(d,d)]` where `p` reverses lag-block order.
- `strength_in_time_series`: (a) build sample blocks of length `q+1` spaced `cl` apart (code uses `index=i*(cl-1)+1`), (b) call `strength_set_of_arrows` on the stacked data with the arrow set, (c) `cl` is the "correlation length" used to approximate independence of blocks.
- **Important for port:** the empirical time-series strength uses the **true `B`** (the estimated `B_est` from `arfit` is discarded). This matches the "estimated vs computed" figure comparison but is a mismatch with the code comment.

### 4.6 Theoretical covariance of the stacked system — `Cov_time_series`
- `K = [eye(d*(q+1)); [zeros(d, q*d), eye(d)]]` (from the Var(1) recurrence) and
  `Sigma_X = K*Sigma_X_given*K' + blkdiag(zeros(q*d), Sigma_E)` iterated until convergence of the (q+1)-block covariance; uses `eig` on the AR coefficient block.

### 4.7 kNN KL correctness caveat (bug to fix in port)
- `D.m` reads `[num_variables_S, sample_size_S] = size(X)` instead of `size(X_S)`. Because `num_variables_S` is only used in a never-triggered dimension check, and `sample_size_S` equals `sample_size` whenever `X` and `X_S` have equal column counts (true in both experiments), the numeric result is unaffected. Port should use `X_S.shape`.


---

## 5. Plotting and Output Code

| Location | Call | Figure | Notes |
|---|---|---|---|
| `main_comparison_two_variables` | `plot(struct_coeff, c_est, '*', struct_coeff, c_th, '+')` | Fig. 8 | No labels/legend; markers `*` (estimated) and `+` (theoretical). |
| `main_time_series_noisy_copy` | `plot(pot, c_est, '*', pot, c_th, '+')` | Fig. 10 | Same style; x-axis `m = 1..10` (`epsilon = 2^{-m}`). |
| `main_random_strengths` | `scatter(C_th_vec, C_est_vec, '*')` | Fig. 9 | Skip (not a target experiment). |

- All plotting is "bare" (no `hold` toggling, no axis labels, no legends, no figure saves).
- Debug echo statements (un-terminated statements and `fprintf('Aufruf')` / inline `[n sample_size]=...` prints) in `strength_set_of_arrows`, `compute_strength_set_of_arrows`, `compute_strength_in_time_series`, `strength_in_time_series`, `D.m` are side-effects only and can be omitted in the port.

## 6. External Dependencies

| Dependency | Used by | MATLAB toolbox | Port equivalent |
|---|---|---|---|
| `normrnd` | `main_comparison_two_variables.m`, `main_random_strengths.m` | Statistics Toolbox | `numpy.random.default_rng().normal` |
| `ridge` | `structure_matrix.m` | Statistics Toolbox | *(skipped — dead code)* |
| `arfit` routines (`arfit`, `arord`, `arqr`) | `main_time_series_noisy_copy.m` | bundled (Tapio Schneider) | *(skipped — outputs unused)* |
| `arsim` | `main_time_series_noisy_copy.m` | bundled (Tapio Schneider) | Port a minimal AR(p) simulator with `ndisc` warm-up (default 1000) |
| `kron`, `inv`, `chol`, `eig`, `cov`, `diag`, `det`, `reallog`, `randperm`, `qr`, `triu`, `reshape`, `eye`, `zeros` | everywhere | Core MATLAB | `numpy`/`scipy.linalg` |
| `cov(X')` | `est_Cov_time_series.m` | Core | `numpy.cov(X, rowvar=True)` (rows as variables) |

- No other third-party or toolbox calls are live on the two target paths.

### Numerical edge cases to preserve/test in the port
- `D`: `reallog(s./r)` — potential `0/0` or `log(0)` → `-Inf` if any nearest-neighbor radius is zero (duplicate points). Guard for degenerate sample columns.
- `Dcov`: `reallog(det(Sigma)/det(Sigma_S))` — both matrices must be positive definite; in Experiment 2, as `eps → 0`, `det(Sigma_S)` → 0 and strength → +∞. Floating point: do NOT early-stabilize; reproduce divergence.
- `compute_strength_set_of_arrows`: uses explicit `inv(I - A_ext)`; use `scipy.linalg.solve` on the triangular system for stability (values equivalent).
- `Cov_time_series`: convergence loop plus `eig` on the AR block; guard the spectral radius of the companion matrix (for `sqrt(1-eps^2)` system it is < 1, so stationary).
- `arsim`: discards first `ndisc` (default 1000) samples (spin-up); preserve to be faithful, but results are stochastic — use a seed for reproducibility.
- `generate_X_from_noise`: the two-variable case is a simple inversion; the time-series path (with `X_given`) uses the closed form.

## 7. Recommended Scope for the Python Port

### 7.1 Functions to port (ordered, with the two experiments first)

| Priority | Function | Module/file suggestion | Notes |
|---|---|---|---|
| 1 | `main_comparison_two_variables` | `experiments/exp1_two_variables.py` | Experiment 1 (Fig. 8). |
| 2 | `main_time_series_noisy_copy` | `experiments/exp2_time_series_noisy_copy.py` | Experiment 2 (Fig. 10). |
| 3 | `strength_set_of_arrows` | `causal_strength/set_of_arrows.py` | Empirical estimator; central. Handle edge list; fix name consistency. |
| 4 | `compute_strength_set_of_arrows` | `causal_strength/set_of_arrows.py` | Theoretical estimator; central. |
| 5 | `modify_noise` | `causal_strength/noise.py` | Permutation copy construction. |
| 6 | `generate_X_from_noise` | `causal_strength/data_generation.py` | Structural-equation solver. |
| 7 | `D` (EMKL) | `causal_strength/kld_estimation.py` | kNN KL; fix `size(X)` bug; use scipy distances. |
| 8 | `Dcov` | `causal_strength/kld_estimation.py` | Gaussian KL. |
| 9 | `euclid_dist`, `euclid_dist_S` | `causal_strength/distances.py` | Replace double loops with `scipy.spatial.distance.pdist`/`cdist`. |
| 10 | `compute_strength_in_time_series` | `causal_strength/time_series.py` | Theoretical time-series strength. |
| 11 | `strength_in_time_series` | `causal_strength/time_series.py` | Empirical time-series strength (block stacking + `cl`). |
| 12 | `Cov_time_series` | `causal_strength/time_series.py` | Theoretical block covariance. |
| 13 | `arsim` | `causal_strength/ar_simulation.py` | AR(p) simulator with warm-up; only used for data generation. |


### 7.2 Functions to skip (do not port)

| Function | Reason |
|---|---|
| `main_random_strengths` + Figure 9 | Not among the two target experiments (optional: could be added later with the shared core functions). |
| `arfit` / `arord` / `arqr` | All outputs unused; `B_est` never used (true `B` is used instead). |
| `est_Cov_time_series` | Computed but unused (only displayed). |
| `structure_matrix` | Never called; ridge-regression "inference" claimed in comments is not part of the executed pipeline. |
| `startup.m` | Only path setup. |

### 7.3 Simplifications (numerically equivalent)

- **Still-port but simplify:**
  - `euclid_dist` / `euclid_dist_S` → `scipy.spatial.distance.pdist`/`cdist`.
  - `inv` everywhere → `scipy.linalg.solve` (or `schur`/`solve_triangular`) — same numbers, more stable.
  - `D.m` `k=5` dead assignment dropped; use `k = int(np.sqrt(sample_size))`.
  - `D.m` dimension bookkeeping fixed to `X_S.shape`.
  - Debug/echo prints dropped.
- **Interface changes suggested:**
  - Replace MATLAB `varargin` edge cell-array with a plain list/array of `[source, target]` pairs; `num_edges` derived via `len`.
  - Replace global/workspace-echo state with explicit returns.
  - Set a fixed RNG seed (e.g., `numpy.random.default_rng(0)`) to make ported figures reproducible.
  - Use meaningful axes labels/legend (`a` for Fig. 8 x-axis; `m` for Fig. 10 x-axis; `+` theoretical, `*` estimated) since the original figures are unlabeled.

### 7.4 Validations for the port (paper-implied checks)

1. **Fig. 8 sanity:** closed form for `X1 → X2`, `X2 = a X1 + E`, `Var(E)=1`, is `C = 0.5 * log(1 + a^2)` (see paper, single-parent example). Linear regression slope of `c_est` vs `c_th` should be ~1; also, `c_est` should equal the kNN KL (`D(X_A, X_S)`) values.
2. **Fig. 10 sanity:** `c_est` and `c_th` should both grow as `m` increases (`eps = 2^{-m}` shrinks), with `c_est` approximately matching `c_th` for the larger `T` (50000) and diverging more for `T=5000`.
3. **Reproducibility:** fixing the RNG seed makes both figure curves reproducible from run to run in the port; the MATLAB originals used unseeded RNG, so exact matplotlib points will differ — the *trend/locale* must match the paper's figures, and the theoretical curves should match exactly (seed-independent).

---

## Appendix — Discrepancies / gotchas to resolve during port

| # | Finding | Resolution for port |
|---|---|---|
| 1 | `strength_set_of_arrows.m` function name ≠ filename (`strength_sets_of_arrows`). | Use a single consistent name (`strength_set_of_arrows`). |
| 2 | `D.m` uses `size(X)` instead of `size(X_S)` at line 8. | Fix to `X_S`; numerically immaterial in both experiments. |
| 3 | `arfit` block in `main_time_series_noisy_copy` — B_est, C_est, sbc, fpe, th all unused. | Drop the whole fit; do **not** substitute estimated coefficients for the true `B` in `strength_in_time_series`/`compute_strength_in_time_series`. |
| 4 | `sample_size` comment in `main_comparison_two_variables` (500/2000) vs paper (1000/2000 in captions). | Use total sample sizes 1000 (left) and 2000 (right) to match the paper. |
| 5 | `strength_in_time_series` block indexing (`i*(cl-1)+1`) differs from `est_Cov_time_series` (`(i-1)*cl+1`). | Port `strength_in_time_series` faithfully; `est_Cov_time_series` is skipped so no conflict remains in scope. |
| 6 | `normrnd(mu,sigma,m,n)` where `mu`/`sigma` are arrays — requires Statistics Toolbox and scalar-or-matching-size semantics. | Port plain `rng.normal(0,1,size=(n_gen, sample_size))` (arrays all ones/zeros in experiments). |
| 7 | `lprint(...)` call in `strength_set_of_arrows.m` (line ~33) is not a real function — would error only when the dimension check branch is taken; never triggered by experiments. | Not ported (dimension checks become assertions). |

