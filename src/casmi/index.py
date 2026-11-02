from __future__ import annotations

import os
from dataclasses import dataclass
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from casmi.chemistry import add_neutral_mass, normalise_adduct, standardise
from casmi.spectra import clean_peaks


TRAIN_META_COLS = [
    "ingest_lib",
    "normalized_smiles",
    "inchikey",
    "inchikey14",
    "molecular_formula",
    "ionization_mode",
    "instrument_type",
    "adduct",
    "precursor_mz",
    "collision_energy_ev",
    "num_peaks",
]


@dataclass
class LibraryIndex:
    precursor_mz: np.ndarray
    adduct: np.ndarray
    key14: np.ndarray
    smiles: np.ndarray
    formula: np.ndarray
    mz: list[np.ndarray]
    intensity: list[np.ndarray]
    order: np.ndarray
    sorted_precursor: np.ndarray

    def window(self, mz: float, ppm: float) -> np.ndarray:
        lo = mz * (1.0 - ppm * 1e-6)
        hi = mz * (1.0 + ppm * 1e-6)
        i = int(np.searchsorted(self.sorted_precursor, lo, side="left"))
        j = int(np.searchsorted(self.sorted_precursor, hi, side="right"))
        return self.order[i:j]


def load_train_table(path: Path, columns: list[str] | None = None, max_rows: int | None = None) -> pd.DataFrame:
    if max_rows is None:
        return pd.read_parquet(path, columns=columns)
    pf = pq.ParquetFile(path)
    pieces = []
    n = 0
    for batch in pf.iter_batches(batch_size=50_000, columns=columns):
        pieces.append(batch.to_pandas())
        n += len(pieces[-1])
        if n >= max_rows:
            break
    df = pd.concat(pieces, ignore_index=True)
    return df.iloc[:max_rows].copy()


def _std_worker(smiles):
    rec = standardise(smiles)
    return rec["key14_std"], rec["smiles_std"], rec["exact_mass"]


def standardise_structures(
    struct: pd.DataFrame,
    cache_path: Path | None = None,
    n_jobs: int | None = None,
) -> pd.DataFrame:
    """Add key14_std / smiles_std / exact_mass (theoretical) with the scorer's recipe.

    Results are cached by shipped key so the ~275k-structure pass runs once.
    """
    struct = struct.reset_index(drop=True).copy()
    cached = None
    if cache_path is not None and Path(cache_path).exists():
        cached = pd.read_parquet(cache_path)
        done = set(cached["key14_shipped"])
    else:
        done = set()
    todo = struct[~struct["key14_shipped"].isin(done)]
    new = pd.DataFrame(columns=["key14_shipped", "key14_std", "smiles_std", "exact_mass_std"])
    if len(todo):
        smiles = todo["smiles"].tolist()
        n_jobs = n_jobs or max(1, min(8, (os.cpu_count() or 1)))
        try:
            if n_jobs > 1 and len(smiles) > 2000:
                with Pool(n_jobs) as pool:
                    res = pool.map(_std_worker, smiles, chunksize=500)
            else:
                res = [_std_worker(x) for x in smiles]
        except Exception:
            res = [_std_worker(x) for x in smiles]
        new = pd.DataFrame(res, columns=["key14_std", "smiles_std", "exact_mass_std"])
        new.insert(0, "key14_shipped", todo["key14_shipped"].to_numpy())
    table = pd.concat([cached, new], ignore_index=True) if cached is not None else new
    if cache_path is not None and len(new):
        Path(cache_path).parent.mkdir(parents=True, exist_ok=True)
        table.to_parquet(cache_path, index=False)
    out = struct.merge(table.drop_duplicates("key14_shipped"), on="key14_shipped", how="left")
    # fall back to shipped identity when RDKit standardisation failed
    out["key14_std"] = out["key14_std"].fillna(out["key14_shipped"])
    out["smiles_std"] = out["smiles_std"].fillna(out["smiles"])
    out["mass_obs"] = out["exact_mass"]
    out["exact_mass"] = out["exact_mass_std"].fillna(out["mass_obs"])
    return out.drop(columns=["exact_mass_std"])


def build_library_index(
    train_path: Path,
    max_rows: int | None = None,
    min_rel: float = 0.01,
    max_peaks: int = 96,
    canonicalise: bool = True,
    cache_path: Path | None = None,
    n_jobs: int | None = None,
) -> tuple[LibraryIndex, pd.DataFrame]:
    cols = TRAIN_META_COLS + ["ms2_mzs", "ms2_normalized_intensities"]
    df = load_train_table(train_path, columns=cols, max_rows=max_rows)
    df["adduct_norm"] = df["adduct"].map(normalise_adduct)
    df["M_est"] = add_neutral_mass(df)

    mz_list: list[np.ndarray] = []
    i_list: list[np.ndarray] = []
    for mz, inten, prec in zip(df["ms2_mzs"], df["ms2_normalized_intensities"], df["precursor_mz"]):
        c_mz, c_i = clean_peaks(mz, inten, precursor_mz=prec, min_rel=min_rel, max_peaks=max_peaks)
        mz_list.append(c_mz)
        i_list.append(c_i)

    precursor = df["precursor_mz"].to_numpy(dtype=np.float64)
    order = np.argsort(precursor)
    index = LibraryIndex(
        precursor_mz=precursor,
        adduct=df["adduct_norm"].to_numpy(dtype=object),
        key14=df["inchikey14"].to_numpy(dtype=object),
        smiles=df["normalized_smiles"].to_numpy(dtype=object),
        formula=df["molecular_formula"].to_numpy(dtype=object),
        mz=mz_list,
        intensity=i_list,
        order=order,
        sorted_precursor=precursor[order],
    )

    struct = (
        df.dropna(subset=["normalized_smiles", "inchikey14"])
        .drop_duplicates("inchikey14")
        [["inchikey14", "normalized_smiles", "molecular_formula"]]
        .rename(columns={"inchikey14": "key14_shipped", "normalized_smiles": "smiles"})
        .reset_index(drop=True)
    )
    mass_map = df.groupby("inchikey14")["M_est"].median()
    struct["exact_mass"] = struct["key14_shipped"].map(mass_map)
    if canonicalise:
        # scorer-consistent identity: library hits and the pool share key14_std
        struct = standardise_structures(struct, cache_path=cache_path, n_jobs=n_jobs)
        std_map = dict(zip(struct["key14_shipped"], struct["key14_std"]))
        shipped = pd.Series(index.key14)
        index.key14 = shipped.map(std_map).fillna(shipped).to_numpy(dtype=object)
    return index, struct


def annotate_structures(struct: pd.DataFrame, max_n: int | None = None) -> pd.DataFrame:
    rows = struct if max_n is None else struct.iloc[:max_n]
    recs = []
    for smiles in rows["smiles"].tolist():
        recs.append(standardise(smiles))
    extra = pd.DataFrame(recs)
    out = rows.reset_index(drop=True).copy()
    for col in extra.columns:
        out[col] = extra[col].values
    return out


def save_structure_table(struct: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    struct.to_parquet(path, index=False)


def load_structure_table(path: Path) -> pd.DataFrame:
    return pd.read_parquet(path)
