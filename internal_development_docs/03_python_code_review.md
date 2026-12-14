Let me re-read the review report carefully to make the audit prompt as specific as possible.
<function_calls>
<invoke name="fs_readFile">
<parameter name="path">/artefacts/0901eefe/01_matlab_code_review.md</parameter>
</invoke>
</function_calls>

<function_calls>
<invoke name="fs_writeFile">
<parameter name="path">/project/prompts/03_python_audit.md</parameter>
<parameter name="content"># Prompt: Audit of the Python Implementation

## Context

A Python implementation of **causal strength measures** has been completed. It is a
port of a Matlab codebase, guided by a code review report (`01_matlab_code_review.md`).
The implementation is intended to reproduce Figure 8 (Experiment 1) and Figure 10
(Experiment 2) from the paper, and to be shared on GitHub as a reusable tool.

You have access to:
- The Python implementation files.
- The original Matlab source files.
- The review report (`01_matlab_code_review.md`).
- The LaTeX paper.

**The review report is the authoritative guide for what should and should not be in
the implementation.** Use it as your primary reference throughout this audit.

---

## Audit Objectives

1. Verify that the implementation is **complete**: everything needed to reproduce
   Figure 8 and Figure 10 is present.
2. Verify that the implementation is **faithful**: the mathematical logic matches
   what the Matlab code actually computes.
3. Verify that the implementation is **clean**: no dead code was ported, no
   unnecessary dependencies were introduced, and the code follows the agreed
   standards.
4. Identify any **bugs or numerical discrepancies** that would cause the output
   figures to differ from the paper.
5. Produce a **prioritised list of issues** to fix before the code is published.

---

## Audit Sections

### 1. Scope Compliance

Check the implementation against the scope rules in the review report §7:

- [ ] Every function listed in §7 as needed for Figure 8 is present in the Python code.
- [ ] Every function listed in §7 as needed for Figure 10 is present in the Python code.
- [ ] No function listed in §2c (dead functions) appears anywhere in the Python code.
- [ ] No logic corresponding to §2d (unused call results) has been ported.

For each violation found, state:
- The Python file and line number.
- Which review finding it violates (§ reference).
- Recommended action (add / remove / correct).

---

### 2. Mathematical Faithfulness

For each ported function, verify that the Python implementation is mathematically
equivalent to the Matlab original. Use the review report §4 as the reference for
what each function should compute.

Work through the following checklist for every measure and utility function:

| Check | What to verify |
|---|---|
| **Formula** | Does the Python code implement the same formula as the Matlab code? Compare line by line. |
| **Log base** | Does the Python code use the same logarithm base as Matlab (`log` = natural, `log2` = base 2)? |
| **Array orientation** | Are rows/columns of joint distribution arrays interpreted the same way as in Matlab (rows = X values, columns = Y values)? |
| **Marginal computation** | Are marginals computed by summing over the correct axis? |
| **Normalisation** | Are conditional distributions normalised correctly before use? |
| **Zero conventions** | Is `0 * log(0) = 0` handled? Is `p > 0, q = 0` in KL divergence handled correctly? |
| **Edge cases** | Are any edge cases flagged in review §4 handled in the Python code? |

For each discrepancy found, state:
- The Python function and line number.
- The Matlab function and line number.
- The nature of the discrepancy (wrong formula / wrong axis / wrong base / missing guard / other).
- Whether the review §4 flagged this as a known difference between the paper and the Matlab code.
- Recommended fix.

---

### 3. Experiment Drivers

For each experiment script (`experiment1.py` for Figure 8, `experiment2.py` for
Figure 10), verify:

**Parameter setup**
- [ ] All sweep parameters (ranges, resolution, step sizes) match the Matlab
      experiment driver exactly (see review §3).
- [ ] Parameters are defined as named constants at the top of the script,
      not scattered as magic numbers.
- [ ] The distribution construction at each sweep point matches the Matlab logic.

**Computation loop**
- [ ] The loop structure matches the Matlab driver (same nesting, same order).
- [ ] All four measures are computed at every grid point where Matlab computes them.
- [ ] Results are stored in arrays of the correct shape.

**Output figure**
- [ ] The number of subplots matches the paper figure.
- [ ] Axis labels match the paper figure.
- [ ] Axis ranges match the paper figure.
- [ ] The colour scale / line style is consistent with the paper figure.
- [ ] The figure is saved (not only shown interactively).

For each issue found, state the file, line number, and recommended fix.

---

### 4. Numerical Behaviour

Perform the following spot checks by **tracing the code by hand** (do not run it):

**Spot check A — deterministic channel (Figure 8 boundary)**
Construct a joint distribution where Y = X deterministically (identity channel).
Trace through each measure function and verify the output matches the theoretical
value stated in the paper or derivable from the formula.

**Spot check B — independent channel (Figure 8 interior)**
Construct a joint distribution where X and Y are independent.
Trace through each measure function and verify the output is 0 (or the theoretical
minimum) as expected.

**Spot check C — uniform marginal**
Construct a joint distribution with a uniform marginal over X.
Verify that the capacity-based measure correctly reduces to mutual information
under this condition, if that property is stated in the paper.

**Spot check D — zero-probability entries**
Construct a joint distribution with at least one zero entry.
Trace the code to confirm no `log(0)` or division-by-zero exception is raised.

For each spot check, report: PASS / FAIL / CANNOT DETERMINE (with explanation).

---

### 5. Code Quality

Review the code against the standards specified in the implementation prompt:

| Standard | Check |
|---|---|
| **PEP 8** | Are there any obvious style violations (line length, naming, spacing)? |
| **Docstrings** | Does every public function have a NumPy-style docstring? Does it state the formula, the paper equation number, and the originating Matlab function? |
| **No global state** | Are there any module-level variables that are modified during execution? |
| **Single responsibility** | Are utility functions (`shannon_entropy`, `kl_divergence`, etc.) kept separate from the measure functions? |
| **Imports** | Are only NumPy, SciPy, and Matplotlib imported? Is anything imported but unused? |
| **No installable packaging** | Is there a `setup.py` or `pyproject.toml`? (There should not be.) |
| **Import mechanism** | Do experiment scripts import from the local `causal_strength/` directory without requiring installation? |

For each violation, state the file, line number, and recommended fix.

---

### 6. Test Coverage

Review `tests/test_measures.py` and `tests/test_distributions.py`:

- [ ] Is there a test for each measure function?
- [ ] Is the deterministic-channel case tested?
- [ ] Is the independent-channel case tested?
- [ ] Are the numerical edge cases flagged in review §4 tested
      (zero entries, log base, etc.)?
- [ ] Do the tests use hard-coded expected values, or do they only check
      qualitative properties (e.g. `> 0`)? Hard-coded values are preferred
      where derivable.
- [ ] Are the tests actually correct (do the assertions match the expected
      mathematical results)?

List any missing tests and any incorrect assertions.

---

### 7. README and Documentation

- [ ] Does the README have all six required sections (Overview, Installation,
      Quickstart, Reproducing the Experiments, API Reference, Citation)?
- [ ] Is the Overview written in plain language without heavy math?
- [ ] Does the Quickstart example actually work with the implemented API
      (correct function names, correct argument shapes)?
- [ ] Does the API Reference table cover all public functions?
- [ ] Is the Citation section present and correctly formatted as BibTeX?

---

## Output Format

Structure your audit report as follows:

```
## Audit Summary
<A short paragraph: overall assessment, number of issues found by severity.>

## 1. Scope Compliance
<Findings. If fully compliant, state "No issues found.">

## 2. Mathematical Faithfulness
### 2a. [FunctionName]
<Finding, line references, recommended fix.>
...

## 3. Experiment Drivers
### 3a. experiment1.py (Figure 8)
<Findings.>
### 3b. experiment2.py (Figure 10)
<Findings.>

## 4. Numerical Behaviour
### Spot Check A — Deterministic channel
### Spot Check B — Independent channel
### Spot Check C — Uniform marginal
### Spot Check D — Zero-probability entries

## 5. Code Quality
<Findings per standard.>

## 6. Test Coverage
<Missing tests and incorrect assertions.>

## 7. README and Documentation
<Findings.>

## Prioritised Issue List
| Priority | File | Line | Issue | Recommended Fix |
|----------|------|------|-------|-----------------|
| CRITICAL | ...  | ...  | ...   | ...             |
| HIGH     | ...  | ...  | ...   | ...             |
| MEDIUM   | ...  | ...  | ...   | ...             |
| LOW      | ...  | ...  | ...   | ...             |
```

---

## Issue Severity Definitions

| Severity | Meaning |
|---|---|
| **CRITICAL** | Would produce wrong figures or cause a runtime error. |
| **HIGH** | Violates mathematical faithfulness or scope rules from the review report. |
| **MEDIUM** | Violates code quality or documentation standards; does not affect results. |
| **LOW** | Minor style issue or missing non-essential test. |

---

## Important Reminders

- **Do not rewrite the code.** Report issues and recommended fixes only.
- **Do not re-interpret the Matlab code independently.** Use the review report §4
  as the reference for what each function should compute. Only go back to the
  Matlab source if the review report is ambiguous.
- **Trace by hand for the spot checks.** Do not rely on running the code.
- **Be specific.** Every finding must include a file name and line number.
  Vague findings such as "the formula might be wrong" are not acceptable.
</parameter>
</invoke>
</function_calls>

The prompt has been saved to `/project/prompts/03_python_audit.md`. Here is a walkthrough of its structure and the key design decisions:

---

### Structure of the audit

| Section | What it checks | Why it matters |
|---|---|---|
| **1. Scope Compliance** | Nothing added, nothing missing relative to review §7 | Catches both over-porting (dead code) and under-porting (missing functions) |
| **2. Mathematical Faithfulness** | Line-by-line comparison against Matlab for every ported function | The most likely source of wrong figures; structured around the specific risks flagged in review §4 (log base, axis orientation, zero conventions) |
| **3. Experiment Drivers** | Parameters, loop structure, figure layout | Ensures the sweep matches Matlab exactly — wrong ranges or step sizes would produce a visually different figure |
| **4. Numerical Behaviour** | Four hand-traceable spot checks | Validates correctness without needing to run the code; covers the boundary cases (deterministic, independent, uniform, zeros) that the review flagged |
| **5. Code Quality** | PEP 8, docstrings, imports, no installable packaging | Ensures the GitHub-ready standard is met |
| **6. Test Coverage** | Completeness and correctness of tests | Catches tests that pass but assert the wrong value |
| **7. README** | All six required sections, working Quickstart | Ensures the tool is usable by practitioners |

### Key design decisions

- **No rewriting** — the agent reports issues only; fixes are a separate step.
- **Review report as ground truth** — the agent is explicitly told not to re-interpret Matlab independently, only going back to source if the report is ambiguous.
- **Specific findings required** — every issue must include a file and line number; vague findings are explicitly rejected.
- **Severity tiers** — CRITICAL/HIGH/MEDIUM/LOW map directly to what affects the figures vs. what affects code quality, making it easy to triage fixes.