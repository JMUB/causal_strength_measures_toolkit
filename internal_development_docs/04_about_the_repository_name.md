No code changes needed for this — but I checked where the title is used so the suggestions are actionable:

- `README.md:1` → `# Causal Strength Measures` (already generic, good)
- `README.md:3–7` → the tagline that says "port … restricted to Figure 8/10" (this is the part that will age badly)
- `README.md:219` → `@software` BibTeX `title`
- `CITATION.cff` → `title`
- No `pyproject.toml`/`setup.py`, so nothing else encodes the name.

The core issue is that **provenance ("MATLAB port") is being used as identity**. A repo that will grow new measures should be titled by *what it is* (a Python library for causal strength measures) and keep the port as a **provenance statement** in the intro or Development Notes.

## Title options

| # | Title | Tone / best for | Trade-off |
|---|---|---|---|
| 1 | **Causal Strength Measures** | Stable umbrella; matches your folder and GitLab project name | Needs a descriptive subtitle to be informative |
| 2 | **Causal Strength Measures in Python** | Searchable, literal | Slightly generic; "in Python" is redundant on a Python repo |
| 3 | **CausalStrength: A Python Library for Causal Strength Measures** | Software identity (name + descriptor) | "CausalStrength" as a brand needs to be adopted consistently |
| 4 | **Causal Strength: Estimators, Experiments, and Extensions** | Portfolio framing; signals growth | Wordier; less clean as a BibTeX title |
| 5 | **Information-Theoretic Causal Strength** | Emphasises the quantity | "causal strength" is the searchable term — putting "information-theoretic" first buries it |
| 6 | **Causal Influence Measures in Python** | Aligns with the paper's title | Conflicts with Janzing et al.'s "strength" terminology and your package name |

## Recommendation

Keep the H1 short and stable, and move the port to a provenance sentence:

- **H1 (README + repo):** `# Causal Strength Measures`
- **Tagline (README:3):** *"A Python toolkit for information-theoretic causal strength: Gaussian closed forms, k-NN estimators, and reproducible experiments."*
- **Follow-up sentence (provenance):** *"The initial implementation is a Python port of the MATLAB code accompanying Janzing, Balduzzi, Grosse-Wentrup and Schölkopf, 'Quantifying causal influences' (Annals of Statistics, 2013); the library is being extended with additional measures."*
- **BibTeX + CFF title:** `Causal Strength Measures: A Python Toolkit for Information-Theoretic Causal Influence` — or, if you want a proper software name, `CausalStrength: A Python Library for Causal Strength Measures`.

### Two wording fixes that go with this

1. **README:6–7** currently says the port is *"restricted to what is needed to reproduce Figure 8 and Figure 10"* — that becomes false once you add measures. Reword to: *"The initial release reproduces Figures 8 and 10 of the paper."*
2. **`README.md:21–23`** says *"The port follows the MATLAB code …"* — fine as provenance, but scope it: *"The ported measures follow the MATLAB code…"* so it doesn't read as the whole repo's contract.

## Suggested final metadata set

```
README H1        : Causal Strength Measures
Repository title : Causal Strength Measures (Python)
BibTeX/CFF       : Causal Strength Measures: A Python Toolkit for Information-Theoretic Causal Influence
```

If you want a single branded handle instead of the descriptive one, **`CausalStrength`** is the strongest candidate — it matches the import name `causal_strength`, reads well as `CausalStrength: A Python Library for Causal Strength Measures`, and still lets you keep "Causal Strength Measures" as the H1.

Tell me which option you want (or say "apply the recommendation") and I'll update `README.md` lines 1–7 and 219 plus `CITATION.cff`, leaving the provenance sentence and Development Notes intact.