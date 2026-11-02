from __future__ import annotations

import numpy as np

DEFAULT_MIN_REL = 0.01
DEFAULT_MAX_PEAKS = 128
PREC_HEADROOM = 2.0


def to_arrays(mz, intensity) -> tuple[np.ndarray, np.ndarray]:
    mz = np.asarray(mz, dtype=np.float64)
    intensity = np.asarray(intensity, dtype=np.float64)
    if mz.ndim != 1:
        mz = mz.reshape(-1)
    if intensity.ndim != 1:
        intensity = intensity.reshape(-1)
    n = min(len(mz), len(intensity))
    return mz[:n], intensity[:n]


def clean_peaks(
    mz,
    intensity,
    precursor_mz: float | None = None,
    min_rel: float = DEFAULT_MIN_REL,
    max_peaks: int = DEFAULT_MAX_PEAKS,
) -> tuple[np.ndarray, np.ndarray]:
    mz, intensity = to_arrays(mz, intensity)
    if len(mz) == 0:
        return mz, intensity
    mask = np.isfinite(mz) & np.isfinite(intensity) & (intensity > 0) & (mz > 0)
    mz, intensity = mz[mask], intensity[mask]
    if len(mz) == 0:
        return mz, intensity
    if precursor_mz is not None and np.isfinite(precursor_mz):
        keep = mz <= float(precursor_mz) + PREC_HEADROOM
        mz, intensity = mz[keep], intensity[keep]
        if len(mz) == 0:
            return mz, intensity
    base = intensity.max()
    if base <= 0:
        return np.array([]), np.array([])
    intensity = intensity / base
    keep = intensity >= min_rel
    mz, intensity = mz[keep], intensity[keep]
    if len(mz) > max_peaks:
        idx = np.argpartition(intensity, -max_peaks)[-max_peaks:]
        mz, intensity = mz[idx], intensity[idx]
    order = np.argsort(mz)
    return mz[order], intensity[order]


def _greedy_matches(mz_a: np.ndarray, mz_b: np.ndarray, tol_da: float) -> list[tuple[int, int]]:
    """Greedy 1-1 peak matching within an absolute Da tolerance."""
    ia = ib = 0
    pairs: list[tuple[int, int, float]] = []
    while ia < len(mz_a) and ib < len(mz_b):
        delta = mz_a[ia] - mz_b[ib]
        if abs(delta) <= tol_da:
            pairs.append((ia, ib, abs(delta)))
            ia += 1
            ib += 1
        elif delta < 0:
            ia += 1
        else:
            ib += 1
    # resolve leftover collisions by keeping closest unused peaks
    used_a, used_b = set(), set()
    matches = []
    for ia_, ib_, _ in sorted(pairs, key=lambda x: x[2]):
        if ia_ in used_a or ib_ in used_b:
            continue
        used_a.add(ia_)
        used_b.add(ib_)
        matches.append((ia_, ib_))
    return matches


def peak_tolerance(mz: np.ndarray, ppm: float = 20.0, abs_da: float = 0.005) -> np.ndarray:
    return np.maximum(mz * ppm * 1e-6, abs_da)


def cosine_similarity(
    mz_a, i_a, mz_b, i_b, ppm: float = 20.0, abs_da: float = 0.005, intensity_power: float = 0.5
) -> float:
    mz_a, i_a = to_arrays(mz_a, i_a)
    mz_b, i_b = to_arrays(mz_b, i_b)
    if len(mz_a) == 0 or len(mz_b) == 0:
        return 0.0
    wa = np.power(np.clip(i_a, 0, None), intensity_power)
    wb = np.power(np.clip(i_b, 0, None), intensity_power)
    # two-pointer with per-peak max(ppm, abs)
    ia = ib = 0
    dot = 0.0
    used_b: set[int] = set()
    while ia < len(mz_a) and ib < len(mz_b):
        tol = max(mz_a[ia] * ppm * 1e-6, abs_da)
        delta = mz_a[ia] - mz_b[ib]
        if abs(delta) <= tol and ib not in used_b:
            dot += wa[ia] * wb[ib]
            used_b.add(ib)
            ia += 1
            ib += 1
        elif delta > 0:
            ib += 1
        else:
            ia += 1
    na = float(np.dot(wa, wa))
    nb = float(np.dot(wb, wb))
    if na <= 0 or nb <= 0:
        return 0.0
    return float(dot / np.sqrt(na * nb))


def modified_cosine(
    mz_a,
    i_a,
    mz_b,
    i_b,
    precursor_a: float,
    precursor_b: float,
    ppm: float = 20.0,
    abs_da: float = 0.005,
) -> float:
    """Cosine allowing a fragment to match either unshifted or shifted by precursor delta."""
    mz_a, i_a = to_arrays(mz_a, i_a)
    mz_b, i_b = to_arrays(mz_b, i_b)
    if len(mz_a) == 0 or len(mz_b) == 0:
        return 0.0
    shift = float(precursor_a) - float(precursor_b)
    wa = np.sqrt(np.clip(i_a, 0, None))
    wb = np.sqrt(np.clip(i_b, 0, None))
    # score both unshifted and shifted copies of B, take greedy max per peak of A
    candidates_b = np.concatenate([mz_b, mz_b + shift])
    weights_b = np.concatenate([wb, wb])
    idx_b = np.concatenate([np.arange(len(mz_b)), np.arange(len(mz_b))])
    order = np.argsort(candidates_b)
    candidates_b, weights_b, idx_b = candidates_b[order], weights_b[order], idx_b[order]

    ia = ib = 0
    used_a: set[int] = set()
    used_orig_b: set[int] = set()
    dot = 0.0
    while ia < len(mz_a) and ib < len(candidates_b):
        tol = max(mz_a[ia] * ppm * 1e-6, abs_da)
        delta = mz_a[ia] - candidates_b[ib]
        if abs(delta) <= tol and ia not in used_a and int(idx_b[ib]) not in used_orig_b:
            dot += wa[ia] * weights_b[ib]
            used_a.add(ia)
            used_orig_b.add(int(idx_b[ib]))
            ia += 1
            ib += 1
        elif delta > 0:
            ib += 1
        else:
            ia += 1
    na = float(np.dot(wa, wa))
    nb = float(np.dot(wb, wb))
    if na <= 0 or nb <= 0:
        return 0.0
    return float(min(1.0, dot / np.sqrt(na * nb)))


def spectral_entropy(intensity: np.ndarray) -> float:
    p = np.clip(intensity.astype(np.float64), 0, None)
    s = p.sum()
    if s <= 0:
        return 0.0
    p = p / s
    p = p[p > 0]
    return float(-(p * np.log(p)).sum())


def entropy_similarity(
    mz_a, i_a, mz_b, i_b, ppm: float = 20.0, abs_da: float = 0.005
) -> float:
    """Li et al. spectral entropy similarity in [0, 1]."""
    mz_a, i_a = to_arrays(mz_a, i_a)
    mz_b, i_b = to_arrays(mz_b, i_b)
    if len(mz_a) == 0 or len(mz_b) == 0:
        return 0.0
    # merge matched peaks into a mixed spectrum
    ia = ib = 0
    mixed = []
    used_b: set[int] = set()
    unmatched_a = np.ones(len(mz_a), dtype=bool)
    unmatched_b = np.ones(len(mz_b), dtype=bool)
    while ia < len(mz_a) and ib < len(mz_b):
        tol = max(mz_a[ia] * ppm * 1e-6, abs_da)
        delta = mz_a[ia] - mz_b[ib]
        if abs(delta) <= tol and ib not in used_b:
            mixed.append(i_a[ia] + i_b[ib])
            unmatched_a[ia] = False
            unmatched_b[ib] = False
            used_b.add(ib)
            ia += 1
            ib += 1
        elif delta > 0:
            ib += 1
        else:
            ia += 1
    mixed.extend(i_a[unmatched_a].tolist())
    mixed.extend(i_b[unmatched_b].tolist())
    mixed = np.asarray(mixed, dtype=np.float64)
    h_ab = spectral_entropy(mixed)
    h_a = spectral_entropy(i_a)
    h_b = spectral_entropy(i_b)
    denom = np.log(4.0)
    sim = 1.0 - (2.0 * h_ab - h_a - h_b) / denom
    return float(np.clip(sim, 0.0, 1.0))
