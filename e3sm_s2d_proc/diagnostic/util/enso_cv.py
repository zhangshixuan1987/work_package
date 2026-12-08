"""Cross-validation membership, training-only climatologies and category thresholds (ENSO study).

Decisions (configs/enso_study/cv.yaml, docs/enso_study/decisions.md):

* A case is one start (strategy, init_month, init_year); all its members share its role.
* Folds are indexed by the evaluated initialization year y. Both start months, both strategies
  and all members of year y are verified in fold y and nowhere else.
* Primary scheme: training excludes init years y-1, y, y+1 (no wrap), and also any case whose
  target interval overlaps the target interval of a held-out (year-y) case.
* Sensitivity scheme: leave-one-year-out (radius 0, no purge).
* Climatologies and thresholds are estimated from the training cases of the fold only.

Everything here is pure (numpy/pandas/xarray on arrays given by the caller); no file access.
"""

from __future__ import annotations

import hashlib

import numpy as np
import pandas as pd
import xarray as xr


def month_index(year, month):
    return int(year) * 12 + int(month) - 1


def target_interval(init_year, init_month, lead0, lead1):
    """(first, last) month index of the valid months of leads lead0..lead1 (inclusive)."""
    start = month_index(init_year, init_month)
    return start + lead0, start + lead1


def _label(index):
    return f"{index // 12:04d}-{index % 12 + 1:02d}"


def cases_table(strategies, init_months, years):
    return pd.DataFrame([(s, m, y) for s in strategies for m in init_months for y in years],
                        columns=["strategy", "init_month", "init_year"])


def fold_membership(cases, exclude_radius=1, purge_target_overlap=True, target_leads=(0, 23)):
    """Role of every case in every fold.

    Returns a DataFrame with one row per (fold_year, case): role in {"verify", "train", "excluded"}
    and a reason. Fold years are the distinct init years of ``cases``.
    """
    cases = cases.copy()
    lo, hi = zip(*[target_interval(y, m, *target_leads) for y, m in zip(cases.init_year, cases.init_month)])
    cases["target_first"], cases["target_last"] = lo, hi
    rows = []
    for fy in sorted(cases.init_year.unique()):
        held = cases[cases.init_year == fy]
        for c in cases.itertuples(index=False):
            if c.init_year == fy:
                role, reason = "verify", "evaluated year"
            elif abs(c.init_year - fy) <= exclude_radius:
                role, reason = "excluded", f"init year within {exclude_radius} of {fy}"
            else:
                role, reason = "train", ""
                if purge_target_overlap:
                    hit = held[(held.target_first <= c.target_last) & (held.target_last >= c.target_first)]
                    if len(hit):
                        h = hit.iloc[0]
                        a, b = max(c.target_first, h.target_first), min(c.target_last, h.target_last)
                        role = "excluded"
                        reason = (f"target overlap with held-out {h.init_year}-{h.init_month:02d} starts "
                                  f"({_label(a)} to {_label(b)})")
            rows.append({"fold_year": fy, "strategy": c.strategy, "init_month": c.init_month, "init_year": c.init_year,
                         "target": f"{_label(c.target_first)} to {_label(c.target_last)}", "role": role, "reason": reason})
    return pd.DataFrame(rows)


def membership_hash(table):
    """SHA-256 of a membership table (fold, case, role), to show that methods share folds."""
    key = table[["fold_year", "strategy", "init_month", "init_year", "role"]].sort_values(
        ["fold_year", "strategy", "init_month", "init_year"]).to_csv(index=False)
    return hashlib.sha256(key.encode()).hexdigest()


def check_membership(table, cases, target_leads=(0, 23), exclude_radius=1, purge=True):
    """Problems (list of str): every case verified exactly once, verified only in its own year,
    no training case near the evaluated year, no training target overlapping a held-out target."""
    problems = []
    ver = table[table.role == "verify"]
    counts = ver.groupby(["strategy", "init_month", "init_year"]).size()
    if len(counts) != len(cases) or (counts != 1).any():
        problems.append("a case is not verified exactly once")
    if (ver.fold_year != ver.init_year).any():
        problems.append("a case is verified outside its own year")
    tr = table[table.role == "train"]
    if (abs(tr.init_year - tr.fold_year) <= exclude_radius).any():
        problems.append("a training case lies within the exclusion radius")
    if purge:
        for fy, g in tr.groupby("fold_year"):
            held = cases[cases.init_year == fy]
            hl = [target_interval(y, m, *target_leads) for y, m in zip(held.init_year, held.init_month)]
            for c in g.itertuples(index=False):
                a, b = target_interval(c.init_year, c.init_month, *target_leads)
                if any(x0 <= b and x1 >= a for x0, x1 in hl):
                    problems.append(f"fold {fy}: training {c.strategy} {c.init_year}-{c.init_month:02d} overlaps a held-out target")
    return problems


def training_years(table, fold_year, strategy, init_month):
    sel = table[(table.fold_year == fold_year) & (table.role == "train") & (table.strategy == strategy)
                & (table.init_month == init_month)]
    return sorted(sel.init_year.tolist())


# -----------------------------------------------------------------------------
# Climatologies (training only)
# -----------------------------------------------------------------------------
def model_climatology(x, years):
    """Model climatology (lead, ...) of one strategy and start month: the ensemble mean of each
    training start, then the mean over the training starts. ``x``: (init_year, member, lead, ...)."""
    return x.sel(init_year=list(years)).mean("member").mean("init_year")


def obs_at_valid(obs, init_year, init_month, leads):
    """Observed values at the valid months of a start: ``obs`` indexed by (obs_year, obs_month)
    along one dimension. Returns (lead, ...) with NaN where the month is missing."""
    key = {(int(y), int(m)): i for i, (y, m) in enumerate(zip(obs["obs_year"].values, obs["obs_month"].values))}
    dim = obs["obs_year"].dims[0]
    out = []
    for lead in leads:
        k = month_index(init_year, init_month) + lead
        ym = (k // 12, k % 12 + 1)
        out.append(obs.isel({dim: key[ym]}) if ym in key else xr.full_like(obs.isel({dim: 0}), np.nan))
    return xr.concat(out, "lead").drop_vars(["obs_year", "obs_month"], errors="ignore").assign_coords(lead=list(leads))


def obs_climatology(obs, years, init_month, leads):
    """Observed climatology (lead, ...) for one start month: the mean over the training start years
    of the observations at each start's valid months."""
    return xr.concat([obs_at_valid(obs, y, init_month, leads) for y in years], "init_year").mean("init_year")


def terciles(values, quantiles=(1 / 3, 2 / 3), method="linear"):
    """Lower and upper tercile bounds of a 1-D sample (numpy quantile ``method``)."""
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    return tuple(np.quantile(v, quantiles, method=method))


def category(value, bounds):
    """-1 below, 0 inside, +1 above the tercile bounds (ties at a bound go to the middle)."""
    lo, hi = bounds
    return np.where(np.isnan(value), np.nan, np.where(value < lo, -1, np.where(value > hi, 1, 0)))
