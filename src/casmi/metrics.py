from __future__ import annotations

from collections.abc import Iterable, Sequence

import numpy as np
import pandas as pd

from casmi.chemistry import canonical_key14


def first_hit_rank(preds: Sequence[str], true_key14: str, k: int = 25) -> int | None:
    seen: set[str] = set()
    rank = 0
    for smiles in preds:
        if not smiles:
            continue
        key = canonical_key14(smiles)
        if key is None or key in seen:
            continue
        seen.add(key)
        rank += 1
        if key == true_key14:
            return rank
        if rank >= k:
            break
    return None


def reciprocal_rank(preds: Sequence[str], true_key14: str, k: int = 25) -> float:
    rank = first_hit_rank(preds, true_key14, k=k)
    return 0.0 if rank is None else 1.0 / rank


def mrr_at_k(ranks: Iterable[int | None], k: int = 25) -> float:
    vals = []
    for rank in ranks:
        if rank is None or rank > k:
            vals.append(0.0)
        else:
            vals.append(1.0 / rank)
    return float(np.mean(vals)) if vals else 0.0


def recall_at_k(ranks: Iterable[int | None], k: int) -> float:
    vals = [0.0 if r is None else float(r <= k) for r in ranks]
    return float(np.mean(vals)) if vals else 0.0


def parse_prediction_field(field: str) -> list[str]:
    if field is None or (isinstance(field, float) and np.isnan(field)):
        return []
    return [part.strip() for part in str(field).split(";") if part.strip()]


def score_submission(
    submission: pd.DataFrame,
    truth: pd.DataFrame,
    k: int = 25,
    id_col: str = "molecule_id",
    pred_col: str = "smiles",
    truth_key_col: str = "key14_std",
) -> dict[str, float]:
    """Score a competition-format submission against molecule-level truth keys."""
    pred_map = {
        str(row[id_col]): parse_prediction_field(row[pred_col])
        for _, row in submission.iterrows()
    }
    ranks = []
    for _, row in truth.iterrows():
        mol_id = str(row[id_col])
        ranks.append(first_hit_rank(pred_map.get(mol_id, []), str(row[truth_key_col]), k=k))
    return {
        "mrr_at_25": mrr_at_k(ranks, k=k),
        "recall_at_1": recall_at_k(ranks, 1),
        "recall_at_5": recall_at_k(ranks, 5),
        "recall_at_10": recall_at_k(ranks, 10),
        "recall_at_25": recall_at_k(ranks, 25),
        "n": float(len(ranks)),
    }
