# Enveda CASMI 2026 — Molecule ID from Mass Spectra

Team repository for the Kaggle competition
[Enveda CASMI 2026 – Molecule ID From Mass Spectra](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra):
predict the 2D structure of a small molecule from its LC-MS/MS spectra (up to 25 ranked candidates per molecule, scored by **MRR@25**).

**Team:** Pierre (scientific & chemistry lead) · Verlain (ML & data-engineering lead)
**Programme:** 28 Sep → 14 Dec 2026 (final deadline: 14 Dec 2026, 23:59 UTC). First major submission: ~15 Nov.

## Repository layout

```
notebooks/     one notebook per week and owner, named weekNN_<owner>_<topic>.ipynb
docs/          glossary, competition notes, audit write-ups
experiments/   experiment_log.csv  (one row per experiment, updated at every run)
reports/       small human-readable outputs (CSV). Data-derived tables are git-ignored
```

## Getting started

1. Join the competition on Kaggle and accept the rules (both members).
2. **Kaggle:** attach the competition data to a notebook — the data folder is auto-detected.
   **Colab / local:** download the data into `./data/` or set `CASMI_DATA_DIR=/path/to/data`.
3. `pip install -r requirements.txt` (Kaggle/Colab already have most packages; RDKit may need installing).
4. Run the notebooks in order. Outputs are written to `reports/` (override with `CASMI_REPORTS_DIR`).
5. From Week 3: put external structure files (COCONUT, …) in `external/` (or set `CASMI_EXTERNAL_DIR`) **after** checking licences in `docs/external_resources.md`. Slow steps are cached in `reports/cache/` and resumable.

Useful environment variables: `CASMI_DATA_DIR`, `CASMI_REPORTS_DIR`, `CASMI_EXTERNAL_DIR`, `CASMI_TOL_PPM` (from the Week 2 audit), `CASMI_N_JOBS`, `CASMI_TIME_BUDGET_S`, `CASMI_MAX_EXTERNAL` (dev limit), `CASMI_TEST_GROUP_COL`.

> Data are **not** in this repository and must never be committed (the dataset licence is to be confirmed on the Rules page; community sources mention a non-commercial licence).
> Heavy artefacts (models, embeddings) go to private Kaggle Datasets / Drive and are referenced by version in `experiments/experiment_log.csv`.

## Notebooks

| Week | Owner | Notebook | Purpose |
|---|---|---|---|
| 1 | Pierre | `week01_pierre_spectra_inspection.ipynb` | Schema check, train-vs-test statistics, manual inspection of ~15 spectra (with neutral-loss hints), submission format |
| 2 | Pierre | `week02_pierre_chemical_audit.ipynb` | Adduct → neutral-mass rules **validated against training structures (ppm)**, identifier audit (tautomers, duplicates, library overlap), deduplicated structure table, instrument audit |
| 3 | Pierre | `week03_pierre_candidate_pool.ipynb` | One identity convention (standardisation → `key14_std`), candidate pool (train + external databases), coverage per library, mass-window sizes, chemist's plausibility review |
| 4 | Pierre | `week04_pierre_formula_fragments_pool.ipynb` | Isotope-pattern availability, formula enumeration by mass, consensus neutral mass (also on the test set), fragment↔formula consistency signal, cost/benefit of each external source |
| 1–4 | Verlain | *to be added* | Environment, loading/EDA script, preprocessing, molecule-level splits, MRR@25 harness |

Documents: [`docs/glossary_msms.md`](docs/glossary_msms.md) · [`docs/competition_categories.md`](docs/competition_categories.md) · [`docs/external_resources.md`](docs/external_resources.md) (licence register) · [`docs/candidate_pool.md`](docs/candidate_pool.md) · [`docs/formula_and_fragments.md`](docs/formula_and_fragments.md)

## Working conventions

- **Branches:** `main` (protected, PR only) · `dev` (integration) · `pierre` / `verlain` (personal) · `exp/<short-name>` (one per experiment) · `submission` (mirror of the notebook currently submitted).
- **Commits:** `feat:` `fix:` `exp:` `docs:` `chore:` + short message (e.g. `exp: add cosine baseline, MRR@25 local 0.31`). Tags at milestones (`v0.2-baseline`, `v1.0-submission`, `v2.0-final`).
- **Pull requests:** every merge into `dev`/`main` is reviewed by the other member.
- **Notebooks:** commit them **without outputs** (`pip install nbstripout && nbstripout --install`); move stable code into `.py` modules once it is reused.
- **Validation:** always split by **molecule** (`inchikey14`), never by spectrum or library; report MRR@25 and Recall@1/5/10/25 **per category** (c1/c2/c3, see `docs/competition_categories.md`).
- **Decisions:** keep a method only if the local gain is clear and reproducible; log every experiment, including failures.

## Reproducibility notes

- Pin the RDKit version once the scorer's version is confirmed (tautomer canonicalisation is version-sensitive).
- The submission notebook must run **offline in < 9 h**: attach every external file as a Kaggle Dataset.
