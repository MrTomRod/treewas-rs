"""Input forms: dtypes, memory layouts, pandas, label errors."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import treewas

from conftest import dataset


@pytest.fixture(scope="module")
def base(small_binary):
    snps, phen, tree = small_binary
    kw = dict(seed=1, n_snps_sim=300, tests=["terminal"])
    ref = treewas.treewas(
        snps.snps, phen, tree, sample_names=snps.sample_names, locus_names=snps.locus_names, **kw
    )
    return snps, phen, tree, kw, ref


def _same(a, b):
    np.testing.assert_array_equal(a["terminal"].corr_dat, b["terminal"].corr_dat)
    np.testing.assert_array_equal(a["terminal"].corr_sim, b["terminal"].corr_sim)
    assert a.combined == b.combined


@pytest.mark.parametrize("dtype", [bool, np.int8, np.int32, np.int64, np.uint8, np.float32, np.float64])
def test_dtypes(base, dtype):
    snps, phen, tree, kw, ref = base
    arr = snps.snps.astype(dtype)
    res = treewas.treewas(arr, phen, tree, sample_names=snps.sample_names, locus_names=snps.locus_names, **kw)
    _same(res, ref)


def test_fortran_and_noncontiguous(base):
    snps, phen, tree, kw, ref = base
    f = np.asfortranarray(snps.snps)
    assert f.flags.f_contiguous
    res = treewas.treewas(f, phen, tree, sample_names=snps.sample_names, locus_names=snps.locus_names, **kw)
    _same(res, ref)
    wide = np.repeat(snps.snps, 2, axis=1)[:, ::2]  # strided view
    assert not wide.flags.c_contiguous
    res = treewas.treewas(wide, phen, tree, sample_names=snps.sample_names, locus_names=snps.locus_names, **kw)
    _same(res, ref)


def test_default_locus_names(base):
    snps, phen, tree, kw, _ = base
    res = treewas.treewas(snps.snps, phen, tree, sample_names=snps.sample_names, **kw)
    assert res.locus_names[:3] == ["1", "2", "3"]


def test_float_with_nan_and_removal():
    snps, phen, tree = dataset("small_na")
    assert np.isnan(snps.snps).any()
    res = treewas.treewas(
        snps.snps, phen, tree, sample_names=snps.sample_names,
        locus_names=snps.locus_names, seed=1, n_snps_sim=600,
    )
    assert "L0191" not in res.locus_names  # all-NA locus removed
    assert ("L0191", 32, "all_na") in [tuple(x) for x in res.removed_loci] or any(
        r[0] == "L0191" for r in res.removed_loci
    )
    assert any(r[0] == "n14" for r in res.removed_individuals)
    assert res.phen_kind == "binary"


def test_pandas_frame_and_series(base):
    snps, phen, tree, kw, ref = base
    df = snps.to_frame()
    ser = pd.Series(phen)
    res = treewas.treewas(df, ser, tree, **kw)
    _same(res, ref)
    # nullable dtypes
    res = treewas.treewas(df.astype("Int8"), ser, tree, **kw)
    _same(res, ref)
    res = treewas.treewas(df.astype(bool), ser, tree, **kw)
    _same(res, ref)


def test_phen_forms(base):
    snps, phen, tree, kw, ref = base
    names = list(phen)
    pair = (names, [phen[n] for n in names])
    res = treewas.treewas(snps.to_frame(), pair, tree, **kw)
    _same(res, ref)
    strs = {n: ("yes" if v else "no") for n, v in phen.items()}
    res = treewas.treewas(snps.to_frame(), strs, tree, **kw)
    assert res.phen_kind == "binary"
    assert res["terminal"].threshold > 0


def test_tree_forms(base):
    snps, phen, tree, kw, ref = base
    text = tree.read_text()
    res = treewas.treewas(snps.to_frame(), phen, text, **kw)
    _same(res, ref)
    res = treewas.treewas(snps.to_frame(), phen, str(tree), **kw)
    _same(res, ref)


def test_to_frame_helpers(base):
    *_, ref = base
    df = ref.to_frame()
    assert list(df.index) == ref.locus_names
    assert df["terminal.significant"].sum() == len(ref["terminal"].significant_names)
    sig = ref.significant()
    assert list(sig.index) == ref.combined_table.names
    assert ref["terminal"].significant.to_frame().shape[0] == len(ref["terminal"].significant_names)


def test_missing_sample_names_is_error(base):
    snps, phen, tree, kw, _ = base
    with pytest.raises(treewas.TreeWasError, match="sample_names"):
        treewas.treewas(snps.snps, phen, tree, **kw)


def test_misnamed_labels(base):
    snps, phen, tree, kw, _ = base
    bad = [f"x{n}" for n in snps.sample_names]
    with pytest.raises(treewas.TreeWasError):
        treewas.treewas(snps.snps, phen, tree, sample_names=bad, locus_names=snps.locus_names, **kw)
    bad_phen = {f"x{k}": v for k, v in phen.items()}
    with pytest.raises(treewas.TreeWasError):
        treewas.treewas(snps.to_frame(), bad_phen, tree, **kw)
    with pytest.raises(treewas.TreeWasError, match="sample_names"):
        treewas.treewas(snps.snps, phen, tree, sample_names=snps.sample_names[:-1], **kw)
    dup = list(snps.sample_names)
    dup[1] = dup[0]
    with pytest.raises(treewas.TreeWasError):
        treewas.treewas(snps.snps, phen, tree, sample_names=dup, **kw)


def test_bad_values(base):
    snps, phen, tree, kw, _ = base
    arr = snps.snps.astype(np.int64)
    arr[0, 0] = 5
    with pytest.raises(treewas.TreeWasError, match="genotypes"):
        treewas.treewas(arr, phen, tree, sample_names=snps.sample_names, **kw)
    with pytest.raises(treewas.TreeWasError):
        treewas.treewas(snps.snps.astype(str), phen, tree, sample_names=snps.sample_names, **kw)
    with pytest.raises(treewas.TreeWasError):
        treewas.treewas(snps.snps[0], phen, tree, sample_names=snps.sample_names, **kw)


def test_bad_options(base):
    snps, phen, tree, kw, _ = base
    df = snps.to_frame()
    for bad in (
        {"tests": ["nope"]},
        {"p_value": 2.0},
        {"p_value_by": "x"},
        {"snps_reconstruction": "x"},
        {"p_value_correct": "x"},
        {"phen_type": "x"},
        {"n_subs": "x"},
        {"seed": 2**40, "mode": "reference-r"},
        {"poly_threshold": -0.01},
        {"poly_threshold": 0.5},
        {"poly_threshold": float("nan")},
    ):
        with pytest.raises(treewas.TreeWasError):
            treewas.treewas(df, phen, tree, **{**kw, **bad})
    assert issubclass(treewas.TreeWasError, ValueError)


def test_bad_tree(base):
    snps, phen, tree, kw, _ = base
    with pytest.raises(treewas.TreeWasError):
        treewas.treewas(snps.to_frame(), phen, "((a,b);", **kw)
    with pytest.raises(FileNotFoundError):
        treewas.treewas(snps.to_frame(), phen, "/no/such/tree.nwk", **kw)


def test_p_value_correct_variants(base):
    snps, phen, tree, kw, _ = base
    df = snps.to_frame()
    for v in ("bonf", "fdr", "none", False, None):
        r = treewas.treewas(df, phen, tree, **{**kw, "p_value_correct": v})
        assert r["terminal"].q_values is None
        assert r.combined_table.q_value is None
        assert "terminal.q_value" not in r.to_frame().columns
    for v in ("bh", "by", "fdr_bh", "fdr_by"):
        r = treewas.treewas(df, phen, tree, **{**kw, "n_snps_sim": 10000, "p_value_correct": v, "p_value": 0.05})
        q = r["terminal"].q_values
        assert q is not None and len(q) == len(r.locus_names)
        np.testing.assert_array_equal(
            np.abs(r["terminal"].corr_dat) > r["terminal"].threshold,
            q <= 0.05,
        )
        frame = r.to_frame()
        assert "terminal.q_value" in frame.columns
        if r["terminal"].significant is not None:
            assert r["terminal"].significant.q_value is not None
            assert "q_value" in r["terminal"].significant.to_frame().columns
            assert r.combined_table.q_value is not None
            assert "q_value.terminal" in r.significant().columns


def test_poly_threshold_option(base):
    snps, phen, tree, kw, _ = base
    df = snps.to_frame()
    res_zero = treewas.treewas(df, phen, tree, **{**kw, "poly_threshold": 0.0})
    assert not any("minor-allele count" in w for w in res_zero.warnings)
    res_hi = treewas.treewas(df, phen, tree, **{**kw, "poly_threshold": 0.25})
    assert any("minor-allele count" in w for w in res_hi.warnings)
    res_r = treewas.treewas(
        df, phen, tree, **{**kw, "mode": "reference-r", "poly_threshold": 0.05}
    )
    assert any("deviates from R" in n for n in res_r.notices)


def test_gil_is_released(base):
    """Other Python threads keep running during a computation."""
    import threading
    import time

    snps, phen, tree = dataset("example")
    done = threading.Event()

    def work():
        treewas.treewas(
            snps.snps, phen, tree, sample_names=snps.sample_names,
            locus_names=snps.locus_names, seed=1, threads=1,
        )
        done.set()

    t = threading.Thread(target=work)
    t0 = time.perf_counter()
    t.start()
    ticks = 0
    while not done.is_set():
        time.sleep(0.001)
        ticks += 1
    t.join()
    elapsed = time.perf_counter() - t0
    # a blocked interpreter would manage only a handful of 1 ms ticks
    assert ticks > 0.1 * elapsed / 0.002
