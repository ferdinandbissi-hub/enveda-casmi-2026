# Enveda CASMI 2026 — Molecule ID from Mass Spectra

Team repository for [Enveda CASMI 2026 – Molecule ID From Mass Spectra](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra):
predict the 2D structure of a small molecule from its LC-MS/MS spectra (up to 25 ranked candidates per molecule, scored by **MRR@25**).


This branch adds a GitHub-ready **retrieval + ranking** pipeline under `src/casmi/`. It is a strong, honest baseline for categories 1–2 (library and mass-window hits). Category-3 novel structures need a later isomer reranker / de novo model, and the public leaderboard is contaminated by a placeholder test set.

Method notes: [`docs/method.md`](docs/method.md).

## Repository layout

```
src/casmi/     installable package: chemistry, spectra, metrics, index, rank, predict
scripts/       CLI wrappers (build-index, validate, predict)
notebooks/     weekly chemistry notebooks + kaggle_submission.ipynb
docs/          glossary, categories, licences, method
experiments/   experiment_log.csv
tests/         unit tests (no competition data required)
data/          local parquet files — gitignored, never commit
artifacts/     submissions and caches — gitignored
```

## Getting started

```bash
python -m venv .venv
source .venv/bin/activate
pip install -e ".[dev]"
```

Put the competition files in `./data/` (or set `CASMI_DATA_DIR`):

```
data/train.parquet
data/test.parquet
data/sample_submission.csv
```

Useful environment variables: `CASMI_DATA_DIR`, `CASMI_ARTIFACTS_DIR`, `CASMI_REPORTS_DIR`.

## Run

```bash
pytest -q                                                    # unit tests, no data needed

# honest local validation: c1 / c2 / c3 masks (minutes)
python -m casmi validate --max-train-rows 80000 --n-query 80 --cache artifacts/std_cache.parquet

# full submission (needs the ~3 GB train.parquet in RAM)
python -m casmi predict --out artifacts/submission.csv --cache artifacts/std_cache.parquet
```

Equivalent: `python scripts/predict.py`, `casmi-predict`, `casmi-validate` (after `pip install -e .`).
The first run standardises every training structure with RDKit (tautomer canonical, parallel); the cache makes later runs fast.

Kaggle: create a **private dataset named `enveda-casmi-2026-code` whose root contains `src/`** (upload the repo contents, not the parent folder, and never `data/`), open `notebooks/kaggle_submission.ipynb`, attach the competition data and that dataset, turn Internet off, *Save & Run All*, then *Submit*. Runtime limit: 9 h.

## What the model does

1. Clean MS/MS peaks (relative intensity floor, drop ions above precursor + 2 Da, top 128 peaks).
2. Library search at ±10 ppm + same adduct (entropy / cosine / modified cosine).
3. Analog search in a wider mass window with known biochemical shifts.
4. Fill remaining slots with training structures in the consensus-neutral-mass window.
5. Deduplicate on tautomer-canonical InChIKey14 (library and pool share `key14_std`) and emit 25 distinct SMILES.

Do **not** train or calibrate on the public `test.parquet`: it is a training-set placeholder.

## Working conventions

- **Branches:** `main` (protected, PR only) · `Ferdinand` / `Claude` (personal) · `exp/<short-name>` · `submission`.
- **Commits:** `feat:` `fix:` `exp:` `docs:` `chore:`.
- **Validation:** split by molecule (`inchikey14`); report MRR@25 and Recall@1/5/10/25 for c1/c2/c3.
- **Data** stay out of git (CC BY-NC 4.0). Heavy artefacts go to private Kaggle Datasets and are versioned in `experiments/experiment_log.csv`.

## Notebooks (chemistry track)

| Week | Owner | Notebook | Purpose |
|---|---|---|---|
| 1 | Pierre | `week01_pierre_spectra_inspection.ipynb` | Schema, train-vs-test, manual inspection |
| 2 | Pierre | `week02_pierre_chemical_audit.ipynb` | Adduct rules, identifier audit |
| 3 | Pierre | `week03_pierre_candidate_pool.ipynb` | Candidate pool, mass windows |
| 4 | Pierre | `week04_pierre_formula_fragments_pool.ipynb` | Formula / fragment consistency |
| — | Ferdinand | `kaggle_submission.ipynb` | Offline inference notebook |

Documents: [`docs/glossary_msms.md`](docs/glossary_msms.md) · [`docs/competition_categories.md`](docs/competition_categories.md) · [`docs/external_resources.md`](docs/external_resources.md) · [`docs/candidate_pool.md`](docs/candidate_pool.md) · [`docs/formula_and_fragments.md`](docs/formula_and_fragments.md) · [`docs/method.md`](docs/method.md)
