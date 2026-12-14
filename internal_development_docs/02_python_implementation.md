Let me re-read the report carefully before rewriting the prompt.
<function_calls>
<invoke name="fs_readFile">
<parameter name="path">/artefacts/0901eefe/01_matlab_code_review.md</parameter>
</invoke>
</function_calls>

<function_calls>
<invoke name="fs_writeFile">
<parameter name="path">/project/prompts/02_python_implementation.md</parameter>
<parameter name="content"># Prompt: Python Implementation of Causal Strength Measures

## Context

You are porting a Matlab implementation of **causal strength measures** into Python.
The basis for this port is a completed **code review report** (`01_matlab_code_review.md`)
that has already identified:

- which Matlab functions are needed and which are dead code,
- the two target experiments to reproduce (Figure 8 and Figure 10),
- the mathematical core of each causal strength measure,
- the external dependencies and their Python equivalents,
- recommended simplifications.

You also have access to the original Matlab source files and the LaTeX paper.

**Read the review report first and treat it as the authoritative guide.**
Do not re-analyse the Matlab code from scratch; use the review findings directly.

---

## Objectives

1. Implement in Python **only** the functions needed to reproduce Figure 8
   (Experiment 1) and Figure 10 (Experiment 2), as listed in the review report
   section §7 "Recommended Scope for Python Port".
2. Reproduce the plots so they can be visually compared against the paper figures.
3. Produce clean, well-structured code suitable for sharing on GitHub.

---

## Strict Scope Rules

### Functions to port

Port **exactly and only** the functions listed in the review report §7 as needed
for Figure 8 and Figure 10. Do not add any function that is not on that list,
even if it appears in the Matlab codebase.

### Do NOT port

Everything listed in the review report §2c (dead functions) and §2d (unused call
results). In particular:

- Any function that is defined in Matlab but never called on the execution path
  to Figure 8 or Figure 10.
- Any call whose return value is discarded in the Matlab code.
- Matlab figure-formatting helpers that carry no computational meaning —
  re-implement plots with clean Matplotlib defaults.

---

## Repository Structure to Create

```
causal_strength/
│
├── causal_strength/
│   ├── measures.py        # causal strength measures and their utilities
│   └── distributions.py  # helpers to build/validate probability distributions
│
├── experiments/
│   ├── experiment1.py     # reproduces Figure 8
│   └── experiment2.py     # reproduces Figure 10
│
├── tests/
│   ├── test_measures.py
│   └── test_distributions.py
│
├── docs/
│   └── 01_matlab_code_review.md
│
├── requirements.txt
└── README.md
```

No `setup.py`, no `pyproject.toml`. The package does not need to be installable;
scripts import from the local `causal_strength/` directory directly.

---

## Implementation Instructions

### General coding standards

- **Language**: Python 3.10+.
- **Dependencies**: NumPy, SciPy, Matplotlib only. Add these to `requirements.txt`.
- **Style**: PEP 8. Maximum line length 88 characters (Black-compatible).
- **Docstrings**: NumPy docstring style on every public function.
- **No global state**: every function takes its inputs as arguments and returns
  its outputs explicitly.
- **Numerical safety**: replicate every guard found in the Matlab code
  (e.g. `0 * log(0) = 0`, clamping arguments to `log` away from zero).
  Document each guard with an inline comment referencing the Matlab original.

### `measures.py` — detailed requirements

- Implement exactly the functions listed in review §7 for Figure 8 and Figure 10,
  with their signatures derived from how they are called in the Matlab experiment
  drivers.
- Each function must include a docstring stating:
  (a) the formula being computed,
  (b) the equation number in the paper,
  (c) the name of the originating Matlab function.
- If the review flagged a discrepancy between the paper formula and the Matlab
  code, implement what the **Matlab code actually does** (since that produced the
  paper figures), and add a comment:
  `# NOTE: differs from paper eq. X — see review §4`.

### `distributions.py` — detailed requirements

- Implement exactly the distribution helpers listed in review §7.
- Include a `validate_distribution` function that raises `ValueError` if an array
  has negative entries or does not sum to 1 within tolerance `1e-9`.

### `experiment1.py` — Figure 8

- Runnable as `python experiments/experiment1.py`.
- Structure:
  1. Define all parameters as named constants at the top of the script,
     with a comment explaining each. Use the same ranges and resolution as Matlab.
  2. Run the parameter sweep described in the review §3 for Experiment 1.
  3. Compute all required measures at each grid point.
  4. Produce the figure matching Figure 8 in the paper (layout, axis labels,
     axis ranges, colour scale).
  5. Save to `experiments/figures/experiment1.png` at 300 dpi.
  6. Print a short summary to stdout.

### `experiment2.py` — Figure 10

- Runnable as `python experiments/experiment2.py`.
- Same structure as `experiment1.py`.
- Save to `experiments/figures/experiment2.png` at 300 dpi.

---

## Testing Requirements

Write **pytest**-compatible unit tests in `tests/test_measures.py` covering:

- Each measure returns `0` for an independent joint distribution (where applicable).
- Each measure returns its theoretical maximum for a deterministic relationship.
- Numerical edge cases flagged in the review (e.g. `0 * log(0)` does not raise).
- For any hand-calculable case noted in the review, assert the expected value.

---

## Matplotlib Plotting Guidelines

- Use `matplotlib.pyplot` only; no seaborn.
- Match the axis labels, axis ranges, and colour scale of the paper figures as
  closely as possible — this is the primary validation method since no Matlab
  runtime is available.
- Use `plt.tight_layout()` and save at 300 dpi.
- Do not call `plt.show()` in experiment scripts (save only).
- Default colourmap: `viridis`. Add a comment if the paper uses a different one.

---

## README.md Requirements

Write a README with the following sections:

1. **Overview** — one paragraph: what causal strength measures are and what this
   repo provides, in plain language (no heavy math).
2. **Installation** — `pip install -r requirements.txt` instructions.
3. **Quickstart** — a minimal code example showing how to call the measures on a
   user-supplied distribution.
4. **Reproducing the Experiments** — exact commands to run `experiment1.py` and
   `experiment2.py`, and where to find the output figures.
5. **API Reference** — a brief table listing each public function, its inputs,
   its output, and the measure it implements.
6. **Citation** — BibTeX entry for the original paper.

---

## Deliverables Checklist

Before finishing, verify:

- [ ] Only functions listed in review §7 for Figure 8 and Figure 10 are implemented.
- [ ] No function from review §2c (dead code) appears anywhere in the Python code.
- [ ] Every public function has a NumPy-style docstring.
- [ ] `python experiments/experiment1.py` runs without error and saves a figure.
- [ ] `python experiments/experiment2.py` runs without error and saves a figure.
- [ ] `pytest tests/` passes with no failures.
- [ ] `requirements.txt` lists all and only the packages actually imported.
- [ ] README covers all six sections listed above.
- [ ] No `setup.py` or `pyproject.toml` is created.
- [ ] Experiment scripts import from `causal_strength/` using relative/sys.path
      imports, not package installation.
- [ ] No Matlab-style idioms remain (verify log base: Matlab `log` = natural,
      `log2` = base 2 — use the same base as the Matlab code).

---

## Important Reminders

- **Do not invent new mathematical content.** If something is unclear, implement
  what the Matlab code does and leave a `# TODO: verify against paper eq. X` comment.
- **Preserve numerical behaviour.** Match the Matlab results as closely as possible.
- **One function per concern.** Do not merge utility functions into the measure
  functions even if it seems convenient.
- **The review report is your ground truth.** When in doubt, re-read the relevant
  section of the report rather than re-interpreting the Matlab code independently.
</parameter>
</invoke>
</function_calls>

The prompt has been updated and saved to `/project/prompts/02_python_implementation.md`. Here is a summary of what changed and why:

### Changes made

| Issue you raised | What was fixed |
|---|---|
| **Wrong scope table** | Removed the hardcoded table listing `computeCapacity` etc. The prompt now instructs the agent to take the function list **directly from review §7**, restricted to Figure 8 and Figure 10. No function names are assumed. |
| **Not installable** | Removed `setup.py`/`pyproject.toml`. Added an explicit instruction that scripts import from the local `causal_strength/` directory directly (e.g. via `sys.path`). Added a checklist item to enforce this. |

### What was kept

- The repository structure (minus the installable packaging files) — still useful for GitHub organisation.
- The numerical safety, docstring, and plotting guidelines — these are independent of scope and still relevant.
- The deliverables checklist — updated to include the two new constraints as explicit items.