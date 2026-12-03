"""Shared helpers: dataset and R-fixture loading."""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np
import pytest

import treewas

ROOT = Path(__file__).resolve().parents[3]
DATASETS = ROOT / "validation" / "datasets"
FIXTURES = ROOT / "crates" / "treewas" / "tests" / "fixtures" / "pipeline"
REFERENCE = ROOT / "crates" / "treewas" / "tests" / "fixtures" / "pipeline_reference"


def dataset(name: str):
    """``(snps_table, phen_dict, tree_path)`` of ``validation/datasets/<name>``."""
    d = DATASETS / name
    snps_file = d / "snps.tsv"
    if not snps_file.exists():
        snps_file = d / "snps.tsv.gz"
    snps = treewas.read_snps(snps_file)
    phen = treewas.read_phen(d / "phen.tsv")
    return snps, phen, d / "tree.nwk"


def fixture_json(fixture: str, name: str, root: Path = FIXTURES):
    """A fixture file; in the reference directory, files identical to upstream's
    are not stored and are read from ``pipeline/``."""
    candidates = [root / fixture / name]
    if root == REFERENCE:
        candidates.append(FIXTURES / fixture / name)
    for path in candidates:
        for p in (path, path.with_name(path.name + ".gz")):  # large fixtures are gzipped
            if p.exists():
                path = p
                break
        else:
            continue
        break
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt") as fh:
        return json.load(fh)


def floats(x) -> np.ndarray:
    """JSON list with null = NA to a float array."""
    return np.array([np.nan if v is None else v for v in x], dtype=float)


@pytest.fixture(scope="session")
def small_binary():
    return dataset("small_binary")
