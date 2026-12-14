## Context

A Python implementation of **causal strength measures** has been completed. It is a
port of a Matlab codebase, guided by a code review report (`causal_strength/docs/01_matlab_code_review.md`).
The implementation is intended to reproduce Figure 8 (Experiment 1) and Figure 10
(Experiment 2) from the paper, and to be shared on GitHub as a reusable tool.

You have access to:
- The Python implementation files.
- The original Matlab source files.
- The review report (`causal_strength/docs/01_matlab_code_review.md`).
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

### 3. Code Quality

Review the code against the standards specified in the implementation prompt:

| Standard | Check |
|---|---|
| **PEP 8** | Are there any obvious style violations (line length, naming, spacing)? |
| **Docstrings** | Does every public function have a NumPy-style docstring? Does it state the formula, the paper equation number, and the originating Matlab function? |
| **No global state** | Are there any module-level variables that are modified during execution? |
| **Imports** | Are only NumPy, SciPy, and Matplotlib imported? Is anything imported but unused? |
| **Import mechanism** | Do experiment scripts import from the local `causal_strength/` directory without requiring installation? |

For each violation, state the file, line number, and recommended fix.

---

### 4. Test Coverage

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

## 3. Code Quality
<Findings per standard.>

## 4. Test Coverage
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
- **Be specific.** Every finding must include a file name and line number.
  Vague findings such as "the formula might be wrong" are not acceptable.
