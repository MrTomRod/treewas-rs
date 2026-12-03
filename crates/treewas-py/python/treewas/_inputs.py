"""Normalisation of user inputs (numpy / pandas / mappings / paths)."""

from __future__ import annotations

import gzip
import os
from collections.abc import Mapping, Sequence
from typing import Any, Optional, Union

import numpy as np
import numpy.typing as npt

from ._treewas import TreeWasError

__all__ = ["TreeWasError"]


def _is_dataframe(x: Any) -> bool:
    return hasattr(x, "index") and hasattr(x, "columns") and hasattr(x, "to_numpy")


def _is_series(x: Any) -> bool:
    return hasattr(x, "index") and hasattr(x, "to_numpy") and not hasattr(x, "columns")


def _names(seq: Any) -> list[str]:
    return [str(x) for x in seq]


def genotype_array(snps: Any) -> npt.NDArray[Any]:
    """2-D numpy array of genotypes (bool / integer / float with NaN)."""
    if _is_dataframe(snps):
        a = snps.to_numpy()
        if a.dtype.kind not in "biuf":  # object / pandas nullable dtypes
            a = snps.to_numpy(dtype="float64", na_value=np.nan)
    elif isinstance(snps, np.ma.MaskedArray):
        a = snps.astype("float64").filled(np.nan)
    else:
        a = np.asarray(snps)
    if a.ndim != 2:
        raise TreeWasError(f"snps must be 2-dimensional, got {a.ndim} dimension(s)")
    if a.dtype.kind not in "biuf":
        raise TreeWasError(
            f"snps must have a bool, integer or float dtype, got {a.dtype}"
        )
    return a


def snps_and_names(
    snps: Any,
    sample_names: Optional[Sequence[Any]],
    locus_names: Optional[Sequence[Any]],
) -> tuple[npt.NDArray[Any], Optional[list[str]], Optional[list[str]]]:
    """Array plus names; explicit names override pandas labels."""
    rows: Optional[list[str]] = None
    cols: Optional[list[str]] = None
    if _is_dataframe(snps):
        rows, cols = _names(snps.index), _names(snps.columns)
    arr = genotype_array(snps)
    if sample_names is not None:
        rows = _names(sample_names)
    if locus_names is not None:
        cols = _names(locus_names)
    return arr, rows, cols


def _is_missing(v: Any) -> bool:
    if v is None:
        return True
    if isinstance(v, (float, np.floating)):
        return bool(v != v)
    return type(v).__name__ in ("NAType", "NaTType")


def _is_number(v: Any) -> bool:
    return isinstance(v, (int, float, bool, np.number, np.bool_))


def phenotype_input(
    phen: Any,
) -> tuple[list[str], Union[npt.NDArray[np.float64], list[Optional[str]]]]:
    """``(names, values)``: values are a float array or a list of ``str | None``."""
    if _is_series(phen):
        names = _names(phen.index)
        values = list(phen.to_numpy(dtype=object))
    elif isinstance(phen, Mapping):
        names = _names(phen.keys())
        values = list(phen.values())
    elif (
        isinstance(phen, (tuple, list))
        and len(phen) == 2
        and not isinstance(phen[0], (str, bytes))
        and isinstance(phen[0], (Sequence, np.ndarray))
        and isinstance(phen[1], (Sequence, np.ndarray))
        and not isinstance(phen[1], (str, bytes))
    ):
        names = _names(phen[0])
        values = list(phen[1])
        if len(names) != len(values):
            raise TreeWasError("phenotype names and values differ in length")
    else:
        raise TreeWasError(
            "phen must be a mapping {name: value}, a pandas Series or a "
            "(names, values) pair"
        )
    present = [v for v in values if not _is_missing(v)]
    if present and all(_is_number(v) for v in present):
        arr = np.array(
            [np.nan if _is_missing(v) else float(v) for v in values], dtype=np.float64
        )
        return names, arr
    return names, [None if _is_missing(v) else str(v) for v in values]


def numeric_phenotype(phen: Any) -> tuple[list[str], npt.NDArray[np.float64]]:
    names, values = phenotype_input(phen)
    if not isinstance(values, np.ndarray):
        raise TreeWasError("a numeric phenotype is required here")
    return names, values


def tree_text(tree: Any) -> str:
    """Newick text from a Newick string or a path to a (possibly gzipped) file."""
    if isinstance(tree, (os.PathLike, bytes)):
        return _read_text(os.fsdecode(tree))
    if not isinstance(tree, str):
        raise TreeWasError("tree must be a Newick string or a path")
    s = tree.strip()
    # Newick text starts with "(" (or a "[" comment); anything else is a path,
    # so paths containing "(" or ";" (e.g. "tree (1).nwk") work.  A name that
    # starts with "(" is still read as a file if such a file exists.
    if s.startswith(("(", "[")) and not (len(s) < 4096 and "\n" not in s and os.path.isfile(s)):
        return s
    if "\n" in s:
        return s
    return _read_text(s)


def _read_text(path: str) -> str:
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as fh:  # type: ignore[operator]
        return fh.read()


def n_subs_input(n_subs: Any) -> Union[None, float, tuple[list[int], list[float]]]:
    """``None``, a number (a distribution with one class, as in R's ``treeWAS()``)
    or ``(names, counts)`` for the native module."""
    if n_subs is None:
        return None
    if isinstance(n_subs, (int, float, np.number)) and not isinstance(n_subs, bool):
        return float(n_subs)
    if _is_series(n_subs):
        n_subs = dict(zip(n_subs.index, n_subs.to_numpy()))
    if isinstance(n_subs, Mapping):
        names = [int(k) for k in n_subs.keys()]
        counts = [float(v) for v in n_subs.values()]
        return names, counts
    if isinstance(n_subs, (Sequence, np.ndarray)) and not isinstance(n_subs, (str, bytes)):
        counts = [float(v) for v in n_subs]
        return list(range(1, len(counts) + 1)), counts
    raise TreeWasError(
        "n_subs must be a number (one class), a sequence of counts "
        "(loci with 1, 2, ... substitutions) or a mapping {n_substitutions: count}"
    )


def correction_input(value: Any) -> str:
    if value is False or value is None:
        return "none"
    return str(value)
