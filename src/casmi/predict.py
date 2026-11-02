from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from casmi.index import LibraryIndex, build_library_index
from casmi.paths import artifacts_dir, data_dir
from casmi.rank import (
    Candidate,
    library_search,
    mass_fill,
    prepare_query_row,
    rank_candidates,
)


def load_test(path: Path | None = None) -> pd.DataFrame:
    path = path or (data_dir() / "test.parquet")
    return pd.read_parquet(path)


def consensus_neutral_mass(queries) -> float:
    vals = [q.neutral_mass for q in queries if np.isfinite(q.neutral_mass)]
    if not vals:
        return float("nan")
    return float(np.median(vals))


def predict_molecule(
    rows: pd.DataFrame,
    library: LibraryIndex,
    structures: pd.DataFrame,
    ppm: float = 10.0,
    k: int = 25,
    exclude_keys: set[str] | None = None,
    exclude_indices: set[int] | None = None,
    exclude_structure: bool = False,
) -> list[Candidate]:
    queries = [prepare_query_row(row) for _, row in rows.iterrows()]
    store = library_search(
        queries, library, ppm=ppm, exclude_keys=exclude_keys, exclude_indices=exclude_indices
    )
    mass_fill(
        store, structures, consensus_neutral_mass(queries), ppm=ppm,
        exclude_keys=exclude_keys if exclude_structure else None,
    )
    return rank_candidates(store, k=k)


_PAD_SMILES = [
    "CCO", "CC(C)O", "CCCO", "CCCCO", "CC(=O)O", "CCC(=O)O", "CCCC(=O)O", "CC(C)=O",
    "CCN", "CCCN", "c1ccccc1", "Cc1ccccc1", "Oc1ccccc1", "Nc1ccccc1", "c1ccncc1",
    "C1CCCCC1", "C1CCOC1", "OCC(O)CO", "NCC(=O)O", "CC(N)C(=O)O", "CCOC(C)=O",
    "CC(C)CO", "CCCCCO", "CCCCC(=O)O", "OC1CCCCC1", "c1ccc2ccccc2c1", "c1ccoc1",
    "c1ccsc1", "CCCCCCO", "CCCCCC(=O)O",
]


def format_smiles_field(cands: list[Candidate], k: int = 25) -> str:
    """Exactly k distinct SMILES; pads with distinct generic molecules only if needed."""
    smiles: list[str] = []
    seen: set[str] = set()
    for c in cands:
        if c.smiles and c.smiles not in seen:
            smiles.append(c.smiles)
            seen.add(c.smiles)
        if len(smiles) >= k:
            break
    for pad in _PAD_SMILES:
        if len(smiles) >= k:
            break
        if pad not in seen:
            smiles.append(pad)
            seen.add(pad)
    return ";".join(smiles[:k])


def predict_test(
    library: LibraryIndex,
    structures: pd.DataFrame,
    test: pd.DataFrame | None = None,
    ppm: float = 10.0,
    k: int = 25,
) -> pd.DataFrame:
    test = test if test is not None else load_test()
    rows = []
    for mol_id, grp in test.groupby("molecule_id", sort=True):
        cands = predict_molecule(grp, library, structures, ppm=ppm, k=k)
        rows.append({"molecule_id": mol_id, "smiles": format_smiles_field(cands, k=k)})
    return pd.DataFrame(rows)


def write_submission(df: pd.DataFrame, path: Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    out = df[["molecule_id", "smiles"]].copy()
    out.to_csv(path, index=False)
    return path


def run_end_to_end(
    train_path: Path | None = None,
    test_path: Path | None = None,
    out_path: Path | None = None,
    max_train_rows: int | None = None,
    ppm: float = 10.0,
    cache_path: Path | None = None,
) -> Path:
    train_path = train_path or (data_dir() / "train.parquet")
    test_path = test_path or (data_dir() / "test.parquet")
    out_path = out_path or (artifacts_dir() / "submission.csv")
    library, structures = build_library_index(train_path, max_rows=max_train_rows, cache_path=cache_path)
    test = pd.read_parquet(test_path)
    sub = predict_test(library, structures, test=test, ppm=ppm)
    return write_submission(sub, out_path)
