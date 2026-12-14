## Context

You are helping to migrate a Matlab implementation of **causal strength measures** (from a research paper) into Python. The goal is to:

1. Reproduce two specific experiments from the paper using Python.
2. Share the Python implementation on GitHub as a reusable tool.
3. Document the implementation for practitioners who are not deeply interested in the mathematical details.

The Matlab code is known to contain **dead code** (unused functions, calls whose return values are never used, etc.) **additional assumptions and parameters** not mentioned in the paper. Your review must identify what is actually needed and what can be safely ignored during the Python port.

The latex file of the paper is: arXiv-1203.6502v2/aos1145.tex

The functions that conduct the experiments are:
1. matlab_code/experiments_in_the_paper/main_comparison_two_variables.m
    This function invoques: 
    - strengths_of_set_of_arrwos/strength_set_of_arrows.m    
    - strengths_of_set_of_arrwos/compute_strength_set_of_arrows.m

2. matlab_code/experiments_in_the_paper/main_time_series_noisy_copy.m
    This function invoques:
    - strength_of_influence_for_time_series/compute_strength_in_time_series.m
    - strength_of_influence_for_time_series/strength_in_time_series.m
---

## Your Task

Perform a **structured code review** of the provided Matlab code with the following goals in mind:

### 1. Inventory of Files and Functions
- List every `.m` file and every function defined within them.
- For each function, state: its name, its inputs, its outputs, and a one-sentence description of what it computes.

### 2. Call Graph Analysis
- Identify which functions call which other functions.
- Identify **entry points**: the scripts or functions that are the top-level drivers of the experiments.
- Identify **dead functions**: functions that are defined but never called from any entry point.
- Identify **unused call results**: places where a function is called but its return value(s) are never used.

### 3. Data Flow Analysis
For each entry point (experiment driver), trace the data flow:
- What are the inputs (parameters, distributions, datasets)?
- What intermediate computations are performed?
- What are the final outputs (numbers, plots, tables)?
- Which variables are computed but never subsequently used?

### 4. Core Mathematical Logic
- Identify the functions that implement the **causal strength measures** themselves (the mathematical core).
- Describe each measure in plain language (one short paragraph per measure).
- Flag any numerical edge cases or special handling (e.g., division by zero guards, log of zero, clamping).

### 5. Plotting and Output Code
- Separate the code that generates plots/figures from the code that performs computations.
- Note which plots correspond to which figures/experiments in the paper.
- Flag any plot-related code that can be **omitted** in the Python port (e.g., formatting-only calls, unused figure handles).

### 6. External Dependencies
- List any Matlab toolboxes or external `.m` files that are called.
- For each dependency, assess whether a standard Python/NumPy/SciPy equivalent exists.

### 7. Recommended Scope for Python Port
Based on the analysis above, produce a **clean list** of:
- **Functions to port**: only those actually needed to reproduce the two target experiments.
- **Functions to skip**: dead code or redundant helpers.
- **Simplifications**: places where the Matlab code is convoluted but can be written more cleanly in Python.

---

## Review Principles

Apply the following principles throughout the review:

| Principle | Description |
|-----------|-------------|
| **Necessity** | Only flag code that is actually executed on the path to the two target experiments. |
| **Faithfulness** | Do not change the mathematical meaning of any formula—flag it, but preserve it. |
| **Clarity** | Prefer plain language over mathematical notation when explaining what a function does. |
| **Actionability** | Every finding should lead to a concrete recommendation (port / skip / simplify / clarify). |

---

## Output Format

Structure your review as follows:

```
## 1. File and Function Inventory
...

## 2. Call Graph
### 2a. Entry Points
...
### 2b. Call Graph (tree or table)
...
### 2c. Dead Functions
...
### 2d. Unused Call Results
...

## 3. Data Flow per Experiment
### Experiment A: [name]
...
### Experiment B: [name]
...

## 4. Core Mathematical Logic
...

## 5. Plotting and Output Code
...

## 6. External Dependencies
...

## 7. Recommended Scope for Python Port
### Functions to Port
...
### Functions to Skip
...
### Simplifications
...
```

---

## Important Notes for the Reviewer

- **Do not write any Python code yet.** This prompt is for review only.
- If the Matlab code is split across multiple files, treat the full set of files as a single codebase.
- If a function name appears in a comment but not in an actual call, do **not** count it as a live call.
- When in doubt about whether a function is reachable, trace the call chain explicitly.
- Note any discrepancies between what the paper describes and what the code actually computes.
</parameter>
</invoke>
</function_calls>
<invoke name="fs_readFile">
<parameter name="path">/project/prompts/01_matlab_code_review.md</parameter>
</invoke>
</function_calls>

The prompt has been saved to `/project/prompts/01_matlab_code_review.md`. Here is a summary of what it asks the reviewing agent to do and why each section matters:

---

### What the prompt does

| Section | Purpose |
|---|---|
| **1. File & Function Inventory** | Creates a complete map of all `.m` files and functions before any deeper analysis — avoids missing anything. |
| **2. Call Graph Analysis** | The key section for your concern: explicitly hunts for dead functions and unused return values so they don't get ported. |
| **3. Data Flow per Experiment** | Traces only the two target experiments end-to-end, so the Python scope stays minimal and focused. |
| **4. Core Mathematical Logic** | Isolates the actual causal-strength formulas from scaffolding code, and flags numerical edge cases. |
| **5. Plotting Code** | Separates computation from visualization — important because Matlab plot calls are often entangled with real logic. |
| **6. External Dependencies** | Surfaces any Matlab toolbox calls that need a Python/SciPy equivalent. |
| **7. Recommended Scope** | Delivers a concrete, actionable list: *port this, skip that, simplify here* — the direct input to the Python implementation step. |

### Key design choices

- **Review only** — the prompt explicitly forbids writing Python code prematurely.
- **Call-chain tracing** — distinguishes function names in *comments* from actual *calls*.
- **Faithfulness principle** — mathematical formulas are preserved exactly, but structural/scaffolding code is not.

---

**Next steps:** Share the Matlab `.m` files (and optionally the LaTeX paper), paste this prompt along with the code to the reviewing agent, and return here with the review output. We'll then use that review to build the Python implementation plan.