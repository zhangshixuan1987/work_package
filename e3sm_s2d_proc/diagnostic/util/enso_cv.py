"""Cross-validation membership, training-only climatologies and category thresholds (ENSO study).

Decisions (configs/cv.yaml, docs/decisions.md):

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


# -----------------------------------------------------------------------------
# Cross-validated anomalies, categories and scores
# -----------------------------------------------------------------------------
def obs_by_start(obs, init_months, years, leads):
    """Observed values at every start's valid months: (init_month, init_year, lead, ...)."""
    return xr.concat([xr.concat([obs_at_valid(obs, y, m, leads) for y in years], "init_year")
                      .assign_coords(init_year=list(years)) for m in init_months], "init_month"
                     ).assign_coords(init_month=list(init_months))


def cv_anomalies(model, obs, table, detrend=False, split=None):
    """Cross-validated anomalies of the evaluated starts.

    ``model``: (strategy, init_month, init_year, member, ...); ``obs``: (init_month, init_year, ...),
    the observations at each start's valid times. In fold y, for every strategy and start month,
    the model climatology is the mean over the fold's training starts of their ensemble means and
    the observed climatology the mean of the observations of the same starts; both are removed
    from the year-y start. With ``detrend`` (sensitivity) the climatologies are instead the
    least-squares lines in start year through the same training values (model: the training
    starts' ensemble means), evaluated at year y; with ``split`` (a start year) they are the means of the
    training starts in year y's regime (``fold_level``). Returns (model_anom, obs_anom with a strategy
    dimension, n_train).
    """
    ma, oa = xr.full_like(model, np.nan), xr.full_like(model.isel(member=0, drop=True), np.nan)
    ntr = xr.DataArray(np.zeros((model.sizes["strategy"], model.sizes["init_month"], model.sizes["init_year"]), int),
                       dims=("strategy", "init_month", "init_year"),
                       coords={k: model[k] for k in ("strategy", "init_month", "init_year")})
    for fy in model["init_year"].values:
        for s in model["strategy"].values:
            for m in model["init_month"].values:
                yrs = training_years(table, int(fy), str(s), int(m))
                x = model.sel(strategy=s, init_month=m)
                o = obs.sel(init_month=m)
                if detrend or split is not None:
                    em = x.sel(init_year=yrs).mean("member").transpose("init_year", ...)
                    ot = o.sel(init_year=yrs).transpose("init_year", ...)
                    mc = xr.DataArray(fold_level(yrs, em.values, fy, detrend, split)[1], dims=em.dims[1:])
                    oc = xr.DataArray(fold_level(yrs, ot.values, fy, detrend, split)[1], dims=ot.dims[1:])
                else:
                    mc, oc = model_climatology(x, yrs), o.sel(init_year=yrs).mean("init_year")
                ma.loc[dict(strategy=s, init_month=m, init_year=fy)] = x.sel(init_year=fy) - mc
                oa.loc[dict(strategy=s, init_month=m, init_year=fy)] = o.sel(init_year=fy) - oc
                ntr.loc[dict(strategy=s, init_month=m, init_year=fy)] = len(yrs)
    return ma, oa, ntr


def cv_tercile_probabilities(model, obs, table, quantiles=(1 / 3, 2 / 3), method="linear", detrend=False,
                             split=None):
    """Tercile probabilities of the evaluated starts and the observed categories.

    For fold y, strategy s and start month m (and each remaining coordinate, e.g. region): model
    thresholds from all members of the training starts pooled, observed thresholds from the
    observations of the training starts (one per start). Model probabilities are the fractions of
    members in each category (-1, 0, +1). With ``detrend`` (sensitivity) the training-start linear
    trend (``fold_level``; model: of the training starts' ensemble means) is removed from the training
    values and, extrapolated, from the year-y values before the thresholds and categories, so the
    bounds are then anomalies. ``split`` does the same with the regime means (``fold_level``).
    Returns (prob (..., category), obs_category, bounds).
    """
    other = [d for d in model.dims if d not in ("strategy", "init_month", "init_year", "member")]
    cats = [-1, 0, 1]
    prob = xr.full_like(model.isel(member=0, drop=True), np.nan).expand_dims(category=cats, axis=-1).copy()
    ocat = xr.full_like(model.isel(member=0, drop=True), np.nan)
    bounds = xr.full_like(model.isel(member=0, drop=True), np.nan).expand_dims(
        source=["model", "obs"], bound=["lower", "upper"]).copy()
    stacked = model.stack(pt=other) if other else model.expand_dims(pt=[0])
    ostacked = obs.stack(pt=other) if other else obs.expand_dims(pt=[0])
    for fy in model["init_year"].values:
        for s in model["strategy"].values:
            for m in model["init_month"].values:
                yrs = training_years(table, int(fy), str(s), int(m))
                x = stacked.sel(strategy=s, init_month=m)
                o = ostacked.sel(init_month=m)
                for p in range(x.sizes["pt"]):
                    xt = x.isel(pt=p).sel(init_year=yrs).transpose("init_year", "member").values
                    ot = np.asarray(o.isel(pt=p).sel(init_year=yrs).values, float)
                    x0 = x.isel(pt=p).sel(init_year=fy).values
                    o0 = float(o.isel(pt=p).sel(init_year=fy).values)
                    if detrend or split is not None:
                        lm, lm0 = fold_level(yrs, xt.mean(1), fy, detrend, split)
                        lo, lo0 = fold_level(yrs, ot, fy, detrend, split)
                        xt, x0, ot, o0 = xt - lm[:, None], x0 - lm0, ot - lo, o0 - lo0
                    bm = terciles(xt.ravel(), quantiles, method)
                    bo = terciles(ot, quantiles, method)
                    c = category(x0, bm)
                    pr = [float(np.mean(c == k)) for k in cats]
                    oc = float(category(np.asarray(o0, float), bo))
                    idx = dict(strategy=s, init_month=m, init_year=fy)
                    idx.update({d: x.isel(pt=p)[d].item() for d in other})
                    prob.loc[idx] = pr
                    ocat.loc[idx] = oc
                    bounds.loc[dict(idx, source="model")] = list(bm)
                    bounds.loc[dict(idx, source="obs")] = list(bo)
    return prob, ocat, bounds


def rps(prob, obs_category):
    """Ranked probability score of tercile forecasts (prob along ``category`` = -1, 0, +1)."""
    cf = prob.cumsum("category")
    co = xr.concat([(obs_category <= k).astype(float).where(obs_category.notnull()) for k in (-1, 0, 1)], "category")
    co = co.assign_coords(category=prob["category"])
    return ((cf - co) ** 2).sum("category", min_count=1).where(obs_category.notnull())


def climatology_rps(obs_category):
    clim = xr.DataArray([1 / 3, 1 / 3, 1 / 3], dims="category", coords={"category": [-1, 0, 1]})
    return rps(clim.broadcast_like(obs_category).transpose(*obs_category.dims, "category"), obs_category)


def acc(f, o, dim="init_year"):
    """Anomaly correlation over ``dim`` (anomalies are not re-centred: they are CV anomalies)."""
    return (f * o).sum(dim) / np.sqrt((f**2).sum(dim) * (o**2).sum(dim))


def bootstrap_years(score, years, n=2000, seed=0):
    """Resample ``years`` with replacement; ``score(sample_years)`` returns a scalar or array.
    Returns an array (n, ...) of resampled scores."""
    rng = np.random.default_rng(seed)
    years = np.asarray(years)
    return np.array([score(years[rng.integers(0, len(years), len(years))]) for _ in range(n)])




# -----------------------------------------------------------------------------
# Training-fold level (mean or linear trend), benchmarks, CRPS, block bootstrap
# -----------------------------------------------------------------------------
def fold_level(train_years, train_values, fold_year, detrend=False, split=None):
    """Reference level of a fold from its training starts only.

    ``train_values`` (n_train, ...). By default the level is the training mean. With ``detrend``, the
    least-squares line in start year through the training values. With ``split`` (a start year), the mean
    of the training starts on the same side of ``split`` (years >= split or < split): each training year
    gets its own regime's mean, the fold year the mean of its regime. Returns (level at each training year
    (n_train, ...), level at ``fold_year`` (...)).
    """
    v = np.asarray(train_values, float)
    if detrend and split is not None:
        raise ValueError("detrend and split are exclusive")
    if split is not None:
        late = np.asarray(train_years) >= split
        if late.all() or not late.any():
            raise ValueError(f"split {split}: the training starts lie on one side only")
        m_late, m_early = v[late].mean(0), v[~late].mean(0)
        lev = np.where(late.reshape((-1,) + (1,) * (v.ndim - 1)), m_late, m_early)
        return lev, (m_late if fold_year >= split else m_early)
    mean = v.mean(0)
    if not detrend:
        return np.broadcast_to(mean, v.shape), mean
    t = np.asarray(train_years, float) - np.mean(train_years)
    tt = t.reshape((-1,) + (1,) * (v.ndim - 1))
    slope = (tt * (v - mean)).sum(0) / (t**2).sum()
    return mean + slope * tt, mean + slope * (float(fold_year) - np.mean(train_years))


def cv_regression(predictors, target, table, strategy, detrend=False, split=None):
    """Cross-validated linear regressions of observed targets on observed predictors.

    ``predictors``: (init_month, init_year, predictor); ``target``: (init_month, init_year, target).
    In fold y (training starts of ``strategy`` and start month m): predictor and target anomalies from
    the training level (``fold_level``); least squares of the target anomalies on the predictor anomalies
    (the anomalies have zero training mean, so this equals a fit with intercept); predictive standard
    deviation s * sqrt(1 + 1/n + x0' (X'X)^-1 x0), s the residual standard deviation with n - p - 1
    degrees of freedom (n - p - 2 with ``detrend`` or ``split``, which fit one more level parameter). Also returns the persistence forecast of the first
    predictor (its anomaly, unscaled) with the RMS of its training errors, and the climatological
    ensemble (the training target anomalies). Dataset (init_month, init_year, target[, clim_member]).
    """
    months, years, tgt = predictors["init_month"].values, predictors["init_year"].values, target["target"].values
    p = predictors.sizes["predictor"]
    shape = (len(months), len(years), len(tgt))
    out = {k: np.full(shape, np.nan) for k in ("mean", "sd", "persistence", "persistence_sd", "obs_anom")}
    coef = np.full(shape + (p,), np.nan)
    clim, ntr = {}, 0
    for i, m in enumerate(months):
        X = predictors.sel(init_month=m).transpose("init_year", "predictor")
        Y = target.sel(init_month=m).transpose("init_year", "target")
        for j, fy in enumerate(years):
            yrs = training_years(table, int(fy), strategy, int(m))
            xl, x0l = fold_level(yrs, X.sel(init_year=yrs).values, fy, detrend, split)
            yl, y0l = fold_level(yrs, Y.sel(init_year=yrs).values, fy, detrend, split)
            xa, ya = X.sel(init_year=yrs).values - xl, Y.sel(init_year=yrs).values - yl
            x0, y0 = X.sel(init_year=fy).values - x0l, Y.sel(init_year=fy).values - y0l
            b, *_ = np.linalg.lstsq(xa, ya, rcond=None)  # (p, target)
            n = len(yrs)
            dof = n - p - (2 if (detrend or split is not None) else 1)
            s = np.sqrt(((ya - xa @ b) ** 2).sum(0) / dof)
            lev = 1.0 + 1.0 / n + x0 @ np.linalg.solve(xa.T @ xa, x0)
            out["mean"][i, j], out["sd"][i, j] = x0 @ b, s * np.sqrt(lev)
            out["persistence"][i, j] = x0[0]
            out["persistence_sd"][i, j] = np.sqrt(((ya - xa[:, [0]]) ** 2).mean(0))
            out["obs_anom"][i, j] = y0
            coef[i, j] = b.T
            clim[(i, j)] = ya
            ntr = max(ntr, n)
    ens = np.full(shape + (ntr,), np.nan)
    for (i, j), ya in clim.items():
        ens[i, j, :, :ya.shape[0]] = ya.T
    dims = ("init_month", "init_year", "target")
    coords = {"init_month": months, "init_year": years, "target": tgt, "predictor": predictors["predictor"].values}
    ds = xr.Dataset({k: (dims, v) for k, v in out.items()}, coords=coords)
    ds["coef"] = (dims + ("predictor",), coef)
    ds["clim_ens"] = (dims + ("clim_member",), ens)
    return ds


def fair_crps(ens, obs, member_dim="member"):
    """Fair CRPS of an ensemble (Ferro 2014): mean_i |x_i - y| - sum_ij |x_i - x_j| / (2 m (m - 1)).
    Members that are NaN are left out (m counts the valid members)."""
    valid = ens.notnull()
    m = valid.sum(member_dim)
    e1 = abs(ens - obs).where(valid).sum(member_dim) / m
    other, vo = ens.rename({member_dim: "_m2"}), valid.rename({member_dim: "_m2"})
    e2 = abs(ens - other).where(valid & vo).sum((member_dim, "_m2")) / (2.0 * m * (m - 1))
    return e1 - e2


def crps_gaussian(mu, sigma, y):
    """CRPS of a Gaussian forecast N(mu, sigma^2) for outcome y (Gneiting et al. 2005)."""
    from scipy.stats import norm
    z = (y - mu) / sigma
    return sigma * (z * (2 * norm.cdf(z) - 1) + 2 * norm.pdf(z) - 1 / np.sqrt(np.pi))


def iid_bootstrap_indices(n, n_boot, seed=0):
    """Plain bootstrap of n positions, drawn as ``bootstrap_years`` and the cv_skill.py intervals do."""
    rng = np.random.default_rng(seed)
    return np.array([rng.integers(0, n, n) for _ in range(n_boot)])


def block_bootstrap_indices(n, block, n_boot, seed=0):
    """Moving-block bootstrap (Kunsch 1989) indices (n_boot, n): blocks of ``block`` consecutive positions
    (not wrapped), starts drawn uniformly from 0..n-block, joined and cut to n. ``block`` = 1 is a plain
    bootstrap."""
    rng = np.random.default_rng(seed)
    nb = int(np.ceil(n / block))
    starts = rng.integers(0, n - block + 1, size=(n_boot, nb))
    return (starts[:, :, None] + np.arange(block)[None, None, :]).reshape(n_boot, -1)[:, :n]
