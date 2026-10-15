# The three molecule categories and why they matter (Week 1 deliverable)

> Draft from public information.

## Task and metric (recap)
- Input: LC-MS/MS spectra; output: up to **25 ranked 2D structures (SMILES) per molecule**. Several spectra can belong to one molecule, so prediction is **per molecule**.
- Metric: **MRR@25**. Structures are compared on the connectivity block (InChIKey14) of a tautomer-canonical key — no stereochemistry **[verify exact canonicalisation and RDKit version]**.
- Code competition: the submission notebook runs **without Internet in ≤ 9 h** **[verify]**.

## The categories

| | Category | What is available for it | Main difficulty | How we simulate it locally |
|---|---|---|---|---|
| **c1** | Structure known **and** a public reference spectrum exists | Structure in candidate pool + reference spectra | Ranking among many similar spectra | Keep the molecule's structure *and* its spectra visible in the search pool |
| **c2** | Structure known, **no** public spectrum | Structure in candidate pool only | No reference spectrum to match: need mass/formula constraints + a learned spectrum→structure signal | Keep the structure in the pool, **remove all its spectra** from the reference spectra |
| **c3** | **Truly novel** structure | Nothing specific | The answer is in no database: only analogues / reasoning can reach it | Remove the structure from the candidate pool **and** its spectra |

Public community analyses of the leaderboard suggest it is scored under similar "masks" (everything visible / the structure's own spectra hidden / the structure removed from the pool). We use this as our local validation design regardless.

## Consequences for our plan
1. **Local validation must report MRR@25 separately for c1, c2, c3** — a good overall score can hide a c3 score of ~0.
2. Always split at the **molecule** level (`inchikey14`); never by spectrum or by library.
3. c1 is where spectral similarity (Week 3) pays off first; c2 needs candidate generation (mass/formula, structure databases) and a learned ranker (Weeks 4–5); c3 is a dedicated track (analogue search) in November.
4. The test set uses one instrument type: validate preferably on training libraries measured on the same type (Week 2 audit).
5. The training data are an aggregation of public libraries; the same structure can appear in several of them — de-duplicate structures (not spectra) before building folds.

