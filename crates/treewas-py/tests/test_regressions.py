"""Regression tests for the 1.1.1 bugfix release."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import treewas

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
