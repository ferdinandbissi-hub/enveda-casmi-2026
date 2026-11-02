from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from casmi.chemistry import ANALOG_SHIFTS, add_neutral_mass, normalise_adduct, ppm_error
from casmi.index import LibraryIndex
from casmi.spectra import clean_peaks, cosine_similarity, entropy_similarity, modified_cosine


@dataclass
class Candidate:
    smiles: str
    key14: str
    score: float
    cosine: float = 0.0
    entropy: float = 0.0
    analog: float = 0.0
    n_hits: int = 0
    abs_ppm: float = 1e6
    source: str = "library"


@dataclass
class QuerySpectrum:
    mz: np.ndarray
    intensity: np.ndarray
    precursor_mz: float
    adduct: str | None
    neutral_mass: float


def prepare_query_row(row: pd.Series) -> QuerySpectrum:
    prec = float(row["precursor_mz"])
    adduct = normalise_adduct(row.get("adduct"))
    mz, inten = clean_peaks(row["ms2_mzs"], row["ms2_normalized_intensities"], precursor_mz=prec)
    M = add_neutral_mass(pd.DataFrame([{"precursor_mz": prec, "adduct": row.get("adduct")}])).iloc[0]
    return QuerySpectrum(mz=mz, intensity=inten, precursor_mz=prec, adduct=adduct, neutral_mass=float(M))


def _accumulate(store: dict[str, Candidate], smiles, key14, **kwargs) -> None:
    if not smiles or not key14 or (isinstance(key14, float) and np.isnan(key14)):
        return
    key = str(key14)
    cand = store.get(key)
    if cand is None:
        store[key] = Candidate(smiles=str(smiles), key14=key, **kwargs)
        return
    cand.n_hits += int(kwargs.get("n_hits", 0))
    cand.cosine = max(cand.cosine, kwargs.get("cosine", 0.0))
    cand.entropy = max(cand.entropy, kwargs.get("entropy", 0.0))
    cand.analog = max(cand.analog, kwargs.get("analog", 0.0))
    cand.abs_ppm = min(cand.abs_ppm, kwargs.get("abs_ppm", 1e6))
    cand.score = max(cand.score, kwargs.get("score", 0.0))


def library_search(
    queries: list[QuerySpectrum],
    library: LibraryIndex,
    ppm: float = 10.0,
    analog_da: float = 180.0,
    max_refs_per_query: int = 4000,
    exclude_keys: set[str] | None = None,
    exclude_indices: set[int] | None = None,
) -> dict[str, Candidate]:
    """Search the spectral library and analog window; merge hits by key14."""
    store: dict[str, Candidate] = {}
    exclude_keys = exclude_keys or set()
    exclude_indices = exclude_indices or set()

    for q in queries:
        if not np.isfinite(q.precursor_mz) or len(q.mz) == 0:
            continue
        exact_idx = library.window(q.precursor_mz, ppm)
        analog_idx = library.window(q.precursor_mz, (analog_da / max(q.precursor_mz, 1.0)) * 1e6)

        def score_refs(indices: np.ndarray, analog_mode: bool) -> None:
            if len(indices) > max_refs_per_query:
                # keep closest precursor masses
                prec = library.precursor_mz[indices]
                keep = np.argpartition(np.abs(prec - q.precursor_mz), max_refs_per_query)[:max_refs_per_query]
                indices = indices[keep]
            for j in indices:
                j = int(j)
                if j in exclude_indices:
                    continue
                key = library.key14[j]
                if key in exclude_keys:
                    continue
                adduct = library.adduct[j]
                if not analog_mode and q.adduct and adduct and adduct != q.adduct:
                    continue
                ref_mz, ref_i = library.mz[j], library.intensity[j]
                if len(ref_mz) == 0:
                    continue
                cos = cosine_similarity(q.mz, q.intensity, ref_mz, ref_i)
                ent = entropy_similarity(q.mz, q.intensity, ref_mz, ref_i)
                mcos = modified_cosine(
                    q.mz, q.intensity, ref_mz, ref_i, q.precursor_mz, float(library.precursor_mz[j])
                )
                ppm_abs = abs(ppm_error(q.precursor_mz, float(library.precursor_mz[j])))
                if analog_mode:
                    dmass = abs(float(library.precursor_mz[j]) - q.precursor_mz)
                    known = any(abs(dmass - shift) <= 0.02 for shift in ANALOG_SHIFTS.values())
                    analog = (ent ** 4) * (1.2 if known else 0.4)
                    score = 0.6 * analog + 0.4 * mcos
                    source = "analog"
                else:
                    analog = 0.0
                    score = 2.4 * ent + 1.6 * cos + 1.2 * mcos - 0.01 * min(ppm_abs, 50.0)
                    source = "library"
                _accumulate(
                    store,
                    library.smiles[j],
                    key,
                    score=score,
                    cosine=max(cos, mcos),
                    entropy=ent,
                    analog=analog,
                    n_hits=1,
                    abs_ppm=ppm_abs if np.isfinite(ppm_abs) else 1e6,
                    source=source,
                )

        score_refs(exact_idx, analog_mode=False)
        # analog refs that were not already exact-window
        exact_set = set(exact_idx.tolist())
        analog_only = np.array([i for i in analog_idx if i not in exact_set], dtype=np.int64)
        if len(analog_only):
            score_refs(analog_only, analog_mode=True)

    return store


def mass_fill(
    store: dict[str, Candidate],
    structures: pd.DataFrame,
    consensus_mass: float,
    ppm: float = 10.0,
    top_n: int = 400,
    exclude_keys: set[str] | None = None,
) -> None:
    """Add pool structures inside the consensus-mass window, closest ppm first."""
    if not np.isfinite(consensus_mass) or structures.empty or "exact_mass" not in structures.columns:
        return
    masses = structures["exact_mass"].to_numpy(dtype=np.float64)
    ok = np.isfinite(masses)
    lo, hi = consensus_mass * (1 - ppm * 1e-6), consensus_mass * (1 + ppm * 1e-6)
    hit = np.flatnonzero(ok & (masses >= lo) & (masses <= hi))
    if len(hit) == 0:
        return
    ppm_abs_all = np.abs(masses[hit] - consensus_mass) / consensus_mass * 1e6
    hit = hit[np.argsort(ppm_abs_all, kind="stable")]
    smiles_col = "smiles_std" if "smiles_std" in structures.columns else "smiles"
    key_col = "key14_std" if "key14_std" in structures.columns else "key14_shipped"
    keys = structures[key_col].to_numpy(dtype=object)
    smis = structures[smiles_col].to_numpy(dtype=object)
    exclude_keys = exclude_keys or set()
    added = 0
    for idx in hit:
        key = keys[idx]
        if key is None or (isinstance(key, float) and np.isnan(key)) or str(key) in exclude_keys:
            continue
        ppm_abs = abs(ppm_error(consensus_mass, float(masses[idx])))
        _accumulate(
            store, smis[idx], key,
            score=0.15 - 0.002 * min(ppm_abs, 50.0),
            cosine=0.0, entropy=0.0, analog=0.0, n_hits=0, abs_ppm=ppm_abs, source="mass",
        )
        added += 1
        if added >= top_n:
            break


def blend_score(c: Candidate) -> float:
    return (
        2.6 * c.entropy
        + 1.8 * c.cosine
        + 1.1 * c.analog
        + 0.12 * np.log1p(c.n_hits)
        - 0.008 * min(c.abs_ppm, 80.0)
        + (0.35 if c.source == "library" else 0.0)
    )


def rank_candidates(store: dict[str, Candidate], k: int = 25) -> list[Candidate]:
    ranked = sorted(store.values(), key=lambda c: blend_score(c), reverse=True)
    out: list[Candidate] = []
    seen: set[str] = set()
    for cand in ranked:
        if cand.key14 in seen:
            continue
        seen.add(cand.key14)
        cand.score = blend_score(cand)
        out.append(cand)
        if len(out) >= k:
            break
    return out
