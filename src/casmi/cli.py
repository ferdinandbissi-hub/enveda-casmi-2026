from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from casmi.index import build_library_index, save_structure_table
from casmi.metrics import mrr_at_k, recall_at_k
from casmi.paths import artifacts_dir, data_dir
from casmi.predict import predict_molecule


def build_index_main(argv: list[str] | None = None) -> None:
    p = argparse.ArgumentParser(description="Build a spectral library index from train.parquet")
    p.add_argument("--train", type=Path, default=None)
    p.add_argument("--max-rows", type=int, default=None)
    p.add_argument("--out-dir", type=Path, default=None)
    args = p.parse_args(argv)
    train = args.train or (data_dir() / "train.parquet")
    out_dir = args.out_dir or artifacts_dir()
    out_dir.mkdir(parents=True, exist_ok=True)
    library, structures = build_library_index(
        train, max_rows=args.max_rows, cache_path=out_dir / "std_cache.parquet"
    )
    save_structure_table(structures, out_dir / "structures.parquet")
    meta = {
        "n_spectra": int(len(library.precursor_mz)),
        "n_structures": int(len(structures)),
        "max_rows": args.max_rows,
    }
    pd.Series(meta).to_json(out_dir / "index_meta.json")
    print(f"indexed {meta['n_spectra']:,} spectra / {meta['n_structures']:,} structures -> {out_dir}")


def predict_main(argv: list[str] | None = None) -> None:
    p = argparse.ArgumentParser(description="Write a CASMI submission CSV")
    p.add_argument("--train", type=Path, default=None)
    p.add_argument("--test", type=Path, default=None)
    p.add_argument("--out", type=Path, default=None)
    p.add_argument("--max-train-rows", type=int, default=None)
    p.add_argument("--ppm", type=float, default=10.0)
    p.add_argument("--cache", type=Path, default=None, help="parquet cache for standardised structures")
    args = p.parse_args(argv)
    from casmi.predict import run_end_to_end

    path = run_end_to_end(
        train_path=args.train,
        test_path=args.test,
        out_path=args.out,
        max_train_rows=args.max_train_rows,
        ppm=args.ppm,
        cache_path=args.cache,
    )
    print(f"wrote {path}")


def validate_main(argv: list[str] | None = None) -> None:
    """Leave-molecule-out validation: c1, c2 and c3-like masks."""
    p = argparse.ArgumentParser(description="Local MRR@25 on held-out training molecules")
    p.add_argument("--train", type=Path, default=None)
    p.add_argument("--max-train-rows", type=int, default=80_000)
    p.add_argument("--n-query", type=int, default=80)
    p.add_argument("--ppm", type=float, default=10.0)
    p.add_argument("--seed", type=int, default=7)
    p.add_argument("--cache", type=Path, default=None)
    args = p.parse_args(argv)

    train = args.train or (data_dir() / "train.parquet")
    library, structures = build_library_index(train, max_rows=args.max_train_rows, cache_path=args.cache)
    rng = np.random.default_rng(args.seed)
    keys = pd.Series(library.key14).dropna().unique()
    keys = rng.choice(keys, size=min(args.n_query, len(keys)), replace=False)

    def eval_mask(hide_spectra: bool, hide_structure: bool) -> dict[str, float]:
        ranks = []
        for key in keys:
            idx = np.flatnonzero(library.key14 == key)
            if len(idx) == 0:
                continue
            q_idx = int(idx[0])
            qdf = pd.DataFrame(
                [
                    {
                        "precursor_mz": float(library.precursor_mz[q_idx]),
                        "adduct": library.adduct[q_idx],
                        "ms2_mzs": library.mz[q_idx],
                        "ms2_normalized_intensities": library.intensity[q_idx],
                    }
                ]
            )
            cands = predict_molecule(
                qdf,
                library,
                structures,
                ppm=args.ppm,
                exclude_keys={str(key)} if (hide_spectra or hide_structure) else set(),
                exclude_indices={q_idx},
                exclude_structure=hide_structure,
            )
            ranks.append(next((i for i, c in enumerate(cands, 1) if str(c.key14) == str(key)), None))
        return {
            "mrr_at_25": round(mrr_at_k(ranks), 4),
            "recall_at_1": recall_at_k(ranks, 1),
            "recall_at_5": recall_at_k(ranks, 5),
            "recall_at_10": recall_at_k(ranks, 10),
            "recall_at_25": recall_at_k(ranks, 25),
            "n": len(ranks),
        }

    print("c1 (own other spectra visible):", eval_mask(False, False))
    print("c2 (spectra hidden, structure in pool):", eval_mask(True, False))
    print("c3 (spectra AND structure hidden):", eval_mask(True, True))


def main(argv: list[str] | None = None) -> None:
    argv = list(sys.argv[1:] if argv is None else argv)
    cmds = {"predict": predict_main, "validate": validate_main, "build-index": build_index_main}
    if not argv or argv[0] not in cmds:
        print("usage: python -m casmi <predict|validate|build-index> [options]")
        raise SystemExit(2)
    cmds[argv[0]](argv[1:])


if __name__ == "__main__":
    main()
