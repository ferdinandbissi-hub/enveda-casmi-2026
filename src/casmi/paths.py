from __future__ import annotations

import os
from pathlib import Path

COMPETITION_SLUG = "enveda-CASMI26-molecule-id-mass-spectra"


def repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "pyproject.toml").exists() or (parent / "README.md").exists():
            return parent
    return Path.cwd()


def data_dir() -> Path:
    env = os.environ.get("CASMI_DATA_DIR")
    if env:
        return Path(env)
    candidates = [
        Path("/kaggle/input") / COMPETITION_SLUG,
        Path("/kaggle/input/enveda-casmi26-molecule-id-mass-spectra"),
        repo_root() / "data",
        Path.cwd() / "data",
    ]
    for path in candidates:
        if (path / "test.parquet").exists() or (path / "train.parquet").exists():
            return path
    return repo_root() / "data"


def artifacts_dir() -> Path:
    env = os.environ.get("CASMI_ARTIFACTS_DIR")
    if env:
        return Path(env)
    path = repo_root() / "artifacts"
    path.mkdir(parents=True, exist_ok=True)
    return path


def reports_dir() -> Path:
    env = os.environ.get("CASMI_REPORTS_DIR")
    if env:
        return Path(env)
    path = repo_root() / "reports"
    path.mkdir(parents=True, exist_ok=True)
    return path
