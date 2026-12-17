import numpy as np
import pandas as pd

from util import enso_sampling as sp


def test_random_subsets_unique_and_sized():
    idx = sp.random_subsets(39, 16, 200, seed=1)
    assert idx.shape == (200, 16)
    assert all(len(set(r)) == 16 for r in idx)
    assert idx.min() >= 0 and idx.max() <= 38


def test_subset_rank_and_p():
    draws = np.arange(100.0)
    rank, p = sp.subset_rank(99.5, draws)
    assert rank == 1.0 and p == 0.0
    rank, p = sp.subset_rank(49.5, draws)
    assert rank == 0.5 and p == 1.0
    rank, p = sp.subset_rank(10.0, draws)            # 10 below, one tie
    assert np.isclose(rank, 0.105) and np.isclose(p, 0.21)
    assert np.isnan(sp.subset_rank(np.nan, draws)[0])
    assert np.isnan(sp.subset_rank(1.0, [np.nan])[0])


def test_compare_subset_selects_extremes():
    d = pd.DataFrame({"x": np.arange(39.0)})
    sel = d.x >= 23                                     # the 16 largest values
    r = sp.compare_subset(d, {"mean": lambda f: float(f.x.mean())}, sel, n_draw=500).iloc[0]
    assert r.full == 19.0 and r.selected == 30.5 and r.rest == 11.0
    assert r["rank"] == 1.0 and r.p_two_sided == 0.0


def test_window_overlap():
    assert sp.window_overlap("1997-05", "1998-05", 1996, 11, 24)
    assert not sp.window_overlap("2004-08", "2005-01", 2005, 2, 24)
    assert sp.window_overlap("2020-09", "2021-04", 2018, 11, 24)       # lead 22 = 2020-09
    assert not sp.window_overlap("2020-11", "2021-04", 2018, 11, 24)   # after lead 23 = 2020-10
