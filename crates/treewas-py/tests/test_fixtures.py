"""End-to-end comparison with the R fixtures (``seed=1``, default options).

``mode="upstream-r"`` is compared with ``fixtures/pipeline/`` (upstream R),
``mode="reference-r"`` with ``fixtures/pipeline_reference/`` (treeWAS +
phangorn with our patches).  The default ``mode="native"`` uses its own random
generator: it is checked for determinism and for agreement with reference R
in the significant loci.
"""

from __future__ import annotations

import numpy as np
import pytest

import treewas

from conftest import FIXTURES, REFERENCE, dataset, fixture_json, floats

CASES = [
    ("small_binary", {}),
    ("continuous", {}),
    ("categorical", {"phen_type": "categorical"}),
    ("example", {}),
]


def _run(name: str, extra: dict, **kw):
    snps, phen, tree = dataset(name)
    return treewas.treewas(
        snps.snps,
        phen,
        tree,
        sample_names=snps.sample_names,
        locus_names=snps.locus_names,
        seed=1,
        **extra,
        **kw,
    )


def _compare(res: treewas.TreeWasResult, name: str, root):
    sc = fixture_json(name, "scores.json", root)
    sg = fixture_json(name, "sig.json", root)
    for test, t in res.tests.items():
        np.testing.assert_allclose(t.corr_dat, floats(sc[test]["corr_dat"]), rtol=1e-12, atol=1e-14)
        np.testing.assert_allclose(t.corr_sim, floats(sc[test]["corr_sim"]), rtol=1e-12, atol=1e-14)
        np.testing.assert_allclose(t.p_values, floats(sg[test]["p_vals"]), rtol=1e-12, atol=1e-14)
        assert t.threshold == pytest.approx(sg[test]["sig_thresh"], rel=1e-12)
        assert t.min_p == pytest.approx(sg[test]["min_p_value"], rel=1e-12)
        names = sg[test]["sig_snps"]["names"] if sg[test]["n_sig"] else []
        assert t.significant_names == list(names)
    assert res.combined == sg["treeWAS.combined"]["combined"]


@pytest.mark.parametrize("name,extra", CASES, ids=[c[0] for c in CASES])
def test_upstream_r_matches_upstream_fixtures(name, extra):
    res = _run(name, extra, mode="upstream-r")
    _compare(res, name, FIXTURES)


@pytest.mark.parametrize("name,extra", CASES, ids=[c[0] for c in CASES])
def test_reference_r_matches_reference_fixtures(name, extra):
    res = _run(name, extra, mode="reference-r")
    assert res.mode == "reference-r" and res.seed == 1
    _compare(res, name, REFERENCE)


@pytest.mark.parametrize("name,extra", CASES, ids=[c[0] for c in CASES])
def test_native_mode(name, extra):
    res = _run(name, extra)
    assert res.mode == "native"
    again = _run(name, extra, threads=1)
    for test, t in res.tests.items():
        # independent of the number of threads, byte for byte
        np.testing.assert_array_equal(t.corr_sim, again.tests[test].corr_sim)
        assert t.threshold == again.tests[test].threshold
    assert res.combined == again.combined
    # same statistical method as reference R: thresholds agree within the
    # Monte-Carlo error and the significant loci are the planted ones
    sg = fixture_json(name, "sig.json", REFERENCE)
    for test, t in res.tests.items():
        assert t.threshold == pytest.approx(sg[test]["sig_thresh"], rel=0.15)
        assert t.min_p == pytest.approx(1 / (len(t.corr_sim) + 1))
    if name in ("small_binary", "example"):
        assert res.combined == sg["treeWAS.combined"]["combined"]


def test_seed_is_reported_when_not_given():
    snps, phen, tree = dataset("small_binary")
    kw = dict(sample_names=snps.sample_names, locus_names=snps.locus_names, tests=["terminal"])
    a = treewas.treewas(snps.snps, phen, tree, **kw)
    b = treewas.treewas(snps.snps, phen, tree, seed=a.seed, **kw)
    np.testing.assert_array_equal(a["terminal"].corr_sim, b["terminal"].corr_sim)


def test_result_shapes_binary():
    res = _run("small_binary", {})
    meta = fixture_json("small_binary", "meta.json")
    assert res.phen_kind == "binary"
    assert len(res.sample_names) == meta["n_tips_used"]
    assert len(res.locus_names) == meta["n_loci_used"]
    assert res.n_snps_sim == meta["n_snps_sim"]
    assert list(res.tests) == ["terminal", "simultaneous", "subsequent"]
    assert res.phen_rec is not None and len(res.phen_rec.values) == meta["n_nodes"]
    assert res.pairwise is None
    assert res.combined_table.counts is not None
    assert res.combined_table.counts.columns == ["G1P1", "G0P0", "G1P0", "G0P1"]
    assert res.tree.endswith(";")
    assert res["terminal"].significant is not None
    assert "treeWAS" in res.summary()


def test_categorical_has_pairwise():
    res = _run("categorical", {"phen_type": "categorical"})
    assert res.phen_kind == "categorical"
    assert res.pairwise is not None and len(res.pairwise) == 6  # C(4, 2)
    p = res.pairwise[0]
    assert set(p.tests) == {"terminal", "simultaneous", "subsequent"}
    assert p.counts.values.shape[0] == len(p.loci)
    assert res.combined_table.counts is not None


def test_pairwise_off():
    res = _run("categorical", {"phen_type": "categorical", "pairwise": False})
    assert res.pairwise is None


def test_continuous_kind():
    res = _run("continuous", {})
    assert res.phen_kind == "continuous"
    assert res.combined_table.counts is None


def test_example_dataset_dimensions():
    res = _run("example", {})
    assert res.n_snps_sim == 10 * len(res.locus_names)


def test_options_tests_and_threads():
    res = _run("small_binary", {"tests": ["terminal"], "threads": 2})
    assert list(res.tests) == ["terminal"]
    full = _run("small_binary", {})
    np.testing.assert_array_equal(res["terminal"].corr_sim, full["terminal"].corr_sim)


def test_keep_matrices():
    res = _run(
        "small_binary",
        {"n_snps_sim": 600, "keep_simulated": True, "keep_reconstruction": True},
    )
    n_nodes = len(res.phen_rec.values)
    assert res.snps_rec.shape == (n_nodes, 300)
    assert res.snps_sim.shape == (30, 600)
    assert res.snps_sim_rec.shape == (n_nodes, 600)
    assert res.snps_sim.dtype == np.uint8


def test_n_subs_forms_agree():
    base = _run("small_binary", {})
    counts = base.n_subs.counts
    names = base.n_subs.names
    as_seq = _run("small_binary", {"n_subs": list(counts)})
    as_map = _run("small_binary", {"n_subs": dict(zip(names.tolist(), counts.tolist()))})
    for r in (as_seq, as_map):
        np.testing.assert_array_equal(r["terminal"].corr_sim, base["terminal"].corr_sim)
    poisson = _run("small_binary", {"n_subs_poisson": 1.5})
    assert poisson.n_subs.poisson_mean == 1.5
    # as in R's treeWAS(), a single number is a one-class distribution
    one = _run("small_binary", {"n_subs": 3})
    assert one.n_subs.poisson_mean is None and list(one.n_subs.counts) == [3.0]
