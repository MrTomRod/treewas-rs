"""Regression tests for the 1.1.1 bugfix release."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import treewas
from treewas._inputs import tree_text

TREE8 = "(((a:1,b:1):1,(c:1,d:1):1):1,((e:1,f:1):1,(g:1,h:1):1):1);"
NAMES = list("abcdefgh")


def test_to_frame_significant_follows_the_significant_set_at_ties():
    # finding 2: score 0.75000000001 vs threshold 0.75 is a native tie
    phen = dict(zip(NAMES, [1, 1, 1, 0.5, 0.5 + 4e-11, 0, 0, 0]))
    snps = pd.DataFrame(
        {"L1": [1, 1, 1, 0, 1, 0, 0, 0], "L2": [0, 1, 0, 1, 0, 1, 0, 1]},
        index=NAMES,
    )
    res = treewas.treewas(
        snps, phen, TREE8, n_subs=1, n_snps_sim=200, p_value=0.01, seed=1
    )
    frame = res.to_frame()
    for name, t in res.tests.items():
        want = set(t.significant.names) if t.significant is not None else set()
        got = set(frame.index[frame[f"{name}.significant"]])
        assert got == want, name
    assert set(frame.index[frame["significant_any"]]) == set(res.combined)


def test_simulate_snps_seed_none_is_random_and_reported():
    # finding 4: seed=None used to mean seed=1
    ns = [5.0, 3.0]
    a = treewas.simulate_snps(TREE8, 50, ns)
    b = treewas.simulate_snps(TREE8, 50, ns)
    assert not np.array_equal(a.snps, b.snps)
    assert a.seed != b.seed
    # the reported seed reproduces the draw
    again = treewas.simulate_snps(TREE8, 50, ns, seed=a.seed)
    np.testing.assert_array_equal(a.snps, again.snps)
    # explicit seeds are reproducible and reported; two-field unpacking works
    snps, names = treewas.simulate_snps(TREE8, 50, ns, seed=7)
    c = treewas.simulate_snps(TREE8, 50, ns, seed=7)
    np.testing.assert_array_equal(snps, c.snps)
    assert c.seed == 7 and names == c.sample_names
    # R modes draw an i32-sized seed
    r = treewas.simulate_snps(TREE8, 20, ns, mode="reference-r")
    assert 0 <= r.seed <= 2**31 - 1


def test_returned_trees_have_a_single_semicolon(small_binary):
    # finding 5
    snps, phen, tree = small_binary
    res = treewas.treewas(
        snps.snps, phen, tree, sample_names=snps.sample_names, locus_names=snps.locus_names,
        seed=1, n_snps_sim=100, tests=["terminal"],
    )
    assert res.tree.endswith(";") and ";;" not in res.tree
    rec = treewas.reconstruct_snps(snps.snps[:, :2], tree, sample_names=snps.sample_names)
    assert rec.tree.endswith(";") and ";;" not in rec.tree


def test_tree_paths_with_parentheses_and_semicolons(tmp_path, small_binary):
    # finding 8
    _, _, tree = small_binary
    text = open(tree).read()
    for name in ("tree (1).nwk", "a;b.nwk", "(odd).nwk"):
        p = tmp_path / name
        p.write_text(text)
        assert tree_text(str(p)) == text
        assert tree_text(p) == text
    assert tree_text("((a:1,b:1):1,c:1);") == "((a:1,b:1):1,c:1);"
    with pytest.raises(FileNotFoundError):
        tree_text(str(tmp_path / "missing (1).nwk"))


def test_zero_threads_is_an_error(small_binary):
    # finding 9
    snps, phen, tree = small_binary
    with pytest.raises(treewas.TreeWasError):
        treewas.treewas(
            snps.snps, phen, tree, sample_names=snps.sample_names, locus_names=snps.locus_names,
            seed=1, n_snps_sim=50, tests=["terminal"], threads=0,
        )
