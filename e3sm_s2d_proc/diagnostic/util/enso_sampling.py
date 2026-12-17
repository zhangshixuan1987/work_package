"""Sampling sensitivity (docs/framework.md Experiment D): is a selected subset of start years representative
of the full record?

A statistic of the selected years is compared with the same statistic on random subsets of the same size drawn
without replacement from the full record. The rank of the selected value in that distribution is the evidence; a
two-sided p-value is 2 * min(rank, 1 - rank), with rank = (count below + half the ties) / draws.
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def random_subsets(n, k, n_draw, seed=0):
    """(n_draw, k) positions: random subsets of size k from range(n), each drawn without replacement."""
    rng = np.random.default_rng(seed)
    return np.array([np.sort(rng.choice(n, k, replace=False)) for _ in range(n_draw)])


def subset_rank(value, draws):
    """Rank of ``value`` in ``draws`` (NaN draws left out) and the two-sided p-value."""
    d = np.asarray(draws, float)
    d = d[~np.isnan(d)]
    if np.isnan(value) or d.size == 0:
        return np.nan, np.nan
    rank = ((d < value).sum() + 0.5 * (d == value).sum()) / d.size
    return float(rank), float(2.0 * min(rank, 1.0 - rank))


def compare_subset(frame, stats, selected, n_draw=5000, seed=0):
    """Each statistic on the full frame, on the selected rows and on random subsets of the same size.

    frame: one row per start year; stats: {name: function(frame) -> float}; selected: boolean mask.
    Returns one row per statistic: full, selected, rest (unselected rows), random 5/50/95 %, rank, p."""
    sel = np.asarray(selected, bool)
    idx = random_subsets(len(frame), int(sel.sum()), n_draw, seed)
    rows = []
    for name, f in stats.items():
        draws = np.array([f(frame.iloc[i]) for i in idx])
        v = f(frame[sel])
        rank, p = subset_rank(v, draws)
        rows.append({"statistic": name, "full": f(frame), "selected": v, "rest": f(frame[~sel]),
                     "random_p05": np.nanpercentile(draws, 5), "random_p50": np.nanpercentile(draws, 50),
                     "random_p95": np.nanpercentile(draws, 95), "rank": rank, "p_two_sided": p})
    return pd.DataFrame(rows)


def window_overlap(onset, end, init_year, init_month, nlead):
    """True if the event months [onset, end] overlap the forecast window of a start (leads 0..nlead-1)."""
    p0 = pd.Period(f"{init_year}-{init_month:02d}", "M")
    return not (pd.Period(end, "M") < p0 or pd.Period(onset, "M") > p0 + (nlead - 1))
