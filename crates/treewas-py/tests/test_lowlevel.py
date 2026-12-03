"""Building-block functions against the R component fixtures."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import treewas

from conftest import DATASETS, FIXTURES, fixture_json, floats

FX = FIXTURES / "small_binary"


@pytest.fixture(scope="module")
def sb(small_binary):
    return small_binary


def _clean_snps():
    return pd.read_csv(FX / "snps_clean.tsv.gz", sep="\t", index_col=0)


def test_fitch_n_subs(sb):
    snps, _, tree = sb
    got = treewas.fitch_n_subs(
        snps.snps, tree, sample_names=snps.sample_names, locus_names=snps.locus_names
    )
    want = fixture_json("small_binary", "n_subs.json")["fitch_per_locus"]
    assert got.dtype == np.uint32
    np.testing.assert_array_equal(got, want)


def test_fitch_n_subs_dataframe_and_default_order(sb):
    snps, _, tree = sb
    df = snps.to_frame()
    a = treewas.fitch_n_subs(df, tree)
    np.testing.assert_array_equal(
        a, fixture_json("small_binary", "n_subs.json")["fitch_per_locus"]
    )
    # array without names: assumed to be in tip order
    tip_order = df.loc[_tip_labels(tree)]
    b = treewas.fitch_n_subs(tip_order.to_numpy(), tree)
    np.testing.assert_array_equal(a, b)


def _tip_labels(tree) -> list[str]:
    import re

    text = open(tree).read()
    return re.findall(r"[(,]([A-Za-z0-9_.]+):", text)


def test_reconstruct_snps_parsimony(sb):
    snps, _, tree = sb
    rec = treewas.reconstruct_snps(snps.to_frame(), tree)
    want = pd.read_csv(FX / "snps_rec.tsv.gz", sep="\t", index_col=0)
    assert rec.values.shape == want.shape
    assert list(want.index) == rec.node_names
    np.testing.assert_allclose(rec.values, want.to_numpy(float), atol=1e-12)


def test_reconstruct_snps_ml_runs(sb):
    snps, _, tree = sb
    rec = treewas.reconstruct_snps(snps.to_frame(), tree, method="ML")
    assert rec.values.shape[1] == 300
    assert set(np.unique(rec.values)) <= {0.0, 1.0}


def test_reconstruct_phenotype(sb):
    _, phen, tree = sb
    got = treewas.reconstruct_phenotype(phen, tree)
    want = fixture_json("small_binary", "phen_rec.json")
    assert got.node_names == want["names"]
    np.testing.assert_allclose(got.values, floats(want["values"]), atol=1e-12)
    assert got.type == "parsimony"


def test_simulate_snps_matches_r(sb):
    _, _, tree = sb
    ns = fixture_json("small_binary", "n_subs.json")["n_subs_passed_to_snp_sim"]
    sim = treewas.simulate_snps(tree, 3000, ns, seed=1, mode="reference-r")
    want = pd.read_csv(FX / "sim" / "snps_sim_raw.tsv.gz", sep="\t", index_col=0)
    assert sim.snps.shape == want.shape
    assert sim.sample_names == list(want.index)
    np.testing.assert_array_equal(sim.snps, want.to_numpy())
    # poly_threshold forwarded and validated
    sim_hi = treewas.simulate_snps(tree, 50, ns, seed=1, poly_threshold=0.2)
    counts = sim_hi.snps.sum(axis=0)
    assert (counts >= 6).all() and (counts <= sim_hi.snps.shape[0] - 6).all()
    with pytest.raises(treewas.TreeWasError):
        treewas.simulate_snps(tree, 10, ns, seed=1, poly_threshold=0.5)


def test_scores_match_r(sb):
    snps, phen, tree = sb
    sc = fixture_json("small_binary", "scores.json")
    clean = _clean_snps()
    pc = fixture_json("small_binary", "phen_clean.json")
    pv = floats(pc["values"])
    assert list(clean.index) == pc["names"]
    t = treewas.terminal_score(clean.to_numpy(), pv)
    np.testing.assert_allclose(t, floats(sc["terminal"]["corr_dat"]), rtol=1e-12)

    srec = treewas.reconstruct_snps(clean, tree)
    prec = treewas.reconstruct_phenotype(phen, tree)
    s2 = treewas.simultaneous_score(srec.values, prec.values, tree)
    s3 = treewas.subsequent_score(srec.values, prec.values, tree)
    np.testing.assert_allclose(s2, floats(sc["simultaneous"]["corr_dat"]), rtol=1e-12)
    np.testing.assert_allclose(s3, floats(sc["subsequent"]["corr_dat"]), rtol=1e-12)


def test_correct_prop_terminal(sb):
    clean = _clean_snps()
    pv = floats(fixture_json("small_binary", "phen_clean.json")["values"])
    sc = fixture_json("small_binary", "scores_correct_prop.json")
    got = treewas.terminal_score(clean.to_numpy(), pv, correct_prop=True)
    np.testing.assert_allclose(got, floats(sc["correct_prop_true"]["terminal"]["corr_dat"]), rtol=1e-12)


def test_readers_roundtrip():
    d = DATASETS / "small_na"
    snps = treewas.read_snps(d / "snps.tsv")
    assert snps.snps.dtype == np.float32 and np.isnan(snps.snps).any()
    assert len(snps.sample_names) == snps.snps.shape[0]
    clean = treewas.read_snps(DATASETS / "small_binary" / "snps.tsv")
    assert clean.snps.dtype == np.uint8
    tr = treewas.read_snps(DATASETS / "small_binary" / "snps.tsv")
    assert tr.to_frame().shape == tr.snps.shape
    phen = treewas.read_phen(DATASETS / "small_na" / "phen.tsv")
    assert any(v is None for v in phen.values())
    assert set(v for v in phen.values() if v is not None) == {"A", "B"}
    num = treewas.read_phen(DATASETS / "small_binary" / "phen.tsv")
    assert set(num.values()) == {0.0, 1.0}


def test_read_missing_file():
    with pytest.raises(FileNotFoundError):
        treewas.read_snps("/nonexistent/file.tsv")


def test_reconstruct_continuous_phenotype():
    snps, phen, tree = dataset_continuous()
    rec = treewas.reconstruct_phenotype(phen, tree)
    assert rec.type == "ml" and rec.method == "discrete" or rec.method == "continuous"
    assert not np.isnan(rec.values).any()
    forced = treewas.reconstruct_phenotype(phen, tree, continuous=True)
    assert forced.method == "continuous" and forced.type == "ml"


def dataset_continuous():
    from conftest import dataset

    return dataset("continuous")


def test_errors_in_lowlevel(sb):
    snps, phen, tree = sb
    with pytest.raises(treewas.TreeWasError):
        treewas.reconstruct_snps(snps.snps, tree, method="bogus")
    with pytest.raises(treewas.TreeWasError):
        treewas.simulate_snps(tree, 10, None)
    with pytest.raises(treewas.TreeWasError):
        treewas.reconstruct_phenotype({"nope": 1.0, "x": 0.0}, tree)
    with pytest.raises(treewas.TreeWasError):
        treewas.terminal_score(snps.snps, np.zeros(3))
