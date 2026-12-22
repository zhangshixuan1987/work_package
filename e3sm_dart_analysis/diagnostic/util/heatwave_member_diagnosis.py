"""Member-by-member diagnosis of the 2012 onset in the May-1 coupled S2S hindcasts (``jupyter/s2s_heatwave_history``
notebook 31).

Question: does the 2012 forecast miss the observed late-June onset because members predict the wrong circulation,
the wrong land state, the wrong timing, or because temperature responds wrongly when those are about right?

All diagnostics are on a **fixed observed reference**: the observed (ERA5) event of ``diag_event`` (onset ``o``,
peak ``p``, end ``e``; 27 Jun, 28 Jun, 7 Jul 2012 with the 1980-2018 threshold). Windows, in calendar days of the
target year:

* pre-onset week: ``o - pre_onset_days`` to ``o - 1``; onset phase: ``o`` to ``p`` (as ERA5's ``onset_warming``);
  observed event: ``o`` to ``e``; soil water: the 3 days before ``o``; antecedent rain: ``antecedent_days`` before.
* Anomalies: against each one's leave-one-year-out (here leave-2012-out), lead-dependent climatology
  (``HeatwaveHistory.reference``); events: the model-relative threshold for members, ERA5's for ERA5.
* Ridge: ridge-box Z500, CONUS-mean (``map_box``) Z500 and the eddy ridge (box minus CONUS mean).

Steps: (1) per member, timing (nearest onset in ``search_window``), warming, magnitude, persistence, ridge, EF
and soil water, absolute and anomaly, with onset tolerances ``diag_tolerances`` (``diag_tolerance`` primary,
fixed before the analysis) and a chance-matching rate; (2) three alignments of the same trajectories (observed
onset, member onset, matched members only) against the same matched-shift procedure applied to the other years
(no information about 2012: the chance baseline); (3) the onset-phase T2m regression of notebook 25 fitted
without 2012 on the 2012 window and applied to ERA5 and every 2012 member (fitted ridge and EF terms, residual).
All are statistical associations, not causal contributions.
"""
from __future__ import annotations

import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec

from util.heatwave_case import series_events
from util.heatwave_history import _date_ticks, _line, _lw, _marker, _panel_grid, _patch, _shared_legend, _style_panel
from util.heatwave_history import _REF_YEAR, COLORS, _mmdd_index, calendar_days

GROUP_ORDER = ("ERA5", "BruteForce", "JRA55_FOSIRL")


def _nanmean(x, axis=None):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmean(x, axis=axis)


# ---------------------------------------------------------------------------
# Reference event and series
# ---------------------------------------------------------------------------
def reference_event(cfg, events: pd.DataFrame, an: dict) -> dict:
    """The observed event of ``target_year`` whose days include ``diag_event`` (the 27 June onset of the
    daily-mean definition; other heat wave definitions can start it earlier): day indices of onset ``o``, peak
    ``p`` (largest ERA5 anomaly within the event) and end ``e``, plus its ERA5 metrics."""
    ty = cfg.target_year
    days = calendar_days(cfg)
    k = int(np.nonzero(days.strftime("%m-%d") == cfg.diag_event)[0][0])
    ev = events[(events.group == "ERA5") & (events.year == ty)]
    ev = ev[(ev.onset_index <= k) & (ev.onset_index + ev.days > k)]
    if ev.empty:
        raise ValueError(f"no ERA5 event in {ty} covers {cfg.diag_event}")
    ev = ev.iloc[0]
    o, n = int(ev.onset_index), int(ev.days)
    t = an["obs"]["TREFHT"][ty - int(cfg.years[0])]
    p = o + int(np.nanargmax(t[o:o + n]))
    w1 = k + cfg.bridge_onset_days - 1
    return dict(o=o, p=p, e=o + n - 1, onset=days[o].strftime("%m-%d"), peak=days[p].strftime("%m-%d"),
                end=days[o + n - 1].strftime("%m-%d"), days=n, onset_warming=float(ev.onset_warming),
                year=ty, w0=k, w1=w1,
                window=f"{days[k].day} {days[k]:%b}-{days[w1].day} {days[w1]:%b}")


def _series(cfg, model: dict, obs, an: dict, year: int):
    """(group, member, anomalies, raw, threshold anomaly) for ERA5 and every member of ``year``."""
    i = year - int(cfg.years[0])
    out = [("ERA5", -1, {v: x[i] for v, x in an["obs"].items()}, {v: obs[v].values[i] for v in obs.data_vars},
            an["thr_obs"][i])]
    for s in cfg.sources:
        for j in model[s].member.values:
            raw = {v: model[s][v].values[i, j] for v in model[s].data_vars}
            if not np.isfinite(raw["TREFHT"]).any():
                continue
            out.append((s, int(j), {v: x[i, j] for v, x in an[s].items()}, raw, an[(s, "thr_model")][i]))
    return out


def _events_in_window(cfg, a_t, thr):
    """Events of one series with onset in ``search_window``: list of (onset index, end index, peak anomaly)."""
    days = calendar_days(cfg)
    k_lo, k_hi = _mmdd_index(cfg, cfg.search_window[0]), _mmdd_index(cfg, cfg.search_window[1])
    out = []
    for e in series_events(a_t, days, thr, cfg.min_event_days):
        k0 = int((e["onset"] - days[0]).days)
        if k_lo <= k0 <= k_hi:
            out.append((k0, k0 + int(e["days"]) - 1, float(e["peak_anomaly"])))
    return out


def _chance(cfg, onsets: list, tol: int) -> float:
    """Fraction of reference days in ``search_window`` that have an onset of this series within +- ``tol``: the
    rate at which a fixed observed onset would be matched by chance."""
    k_lo, k_hi = _mmdd_index(cfg, cfg.search_window[0]), _mmdd_index(cfg, cfg.search_window[1])
    ref = np.arange(k_lo, k_hi + 1)
    if not onsets:
        return 0.0
    on = np.asarray(onsets)
    return float((np.abs(ref[:, None] - on[None, :]) <= tol).any(1).mean())


# ---------------------------------------------------------------------------
# Step 1: member table on the fixed observed reference
# ---------------------------------------------------------------------------
def member_table(cfg, model: dict, obs, an: dict, ref: dict, year: int | None = None) -> pd.DataFrame:
    """One row per series (ERA5 and every member of ``year``, default the target year) on the observed reference
    windows of ``ref``: timing (nearest onset, lag, status per tolerance, chance), the nearest event (duration,
    peak, its own warming), persistence (event days inside the observed event), T2m (warming across the observed
    onset, event mean and maximum), ridge (box, eddy, CONUS mean; pre-onset and onset phase), land (EF, soil water,
    sensible heat; pre-onset; anomaly and absolute) and antecedent rain."""
    year = cfg.target_year if year is None else year
    o, p, e, P = ref["o"], ref["p"], ref["e"], cfg.pre_onset_days
    L = p - o                                    # onset phase length - 1
    rows = []
    for g, j, a, raw, thr in _series(cfg, model, obs, an, year):
        T = a["TREFHT"]
        ev = _events_in_window(cfg, T, thr)
        flag = np.zeros(T.size, bool)
        for k0, k1, _ in ev:
            flag[k0:k1 + 1] = True
        r = dict(group=g, member=j, year=year, n_events=len(ev),
                 event_days_in_obs=int(flag[o:e + 1].sum()), obs_event_days=e - o + 1,
                 T_warming=_nanmean(T[o:p + 1]) - _nanmean(T[o - P:o]), T_pre=_nanmean(T[o - P:o]),
                 T_phase=_nanmean(T[o:p + 1]), T_event_mean=_nanmean(T[o:e + 1]), T_event_max=np.nanmax(T[o:e + 1]),
                 ridge_pre=_nanmean(a["Z500"][o - P:o]), ridge_phase=_nanmean(a["Z500"][o:p + 1]),
                 ridge_event=_nanmean(a["Z500"][o:e + 1]),
                 eddy_pre=_nanmean(a["Z500_eddy"][o - P:o]), eddy_phase=_nanmean(a["Z500_eddy"][o:p + 1]),
                 eddy_event=_nanmean(a["Z500_eddy"][o:e + 1]), zdom_phase=_nanmean(a["Z500_dom"][o:p + 1]),
                 EF_pre=_nanmean(a["EF"][o - P:o]), EF_pre_abs=_nanmean(raw["EF"][o - P:o]),
                 SM_pre=_nanmean(a["SOILWATER_10CM"][o - 3:o]), SM_pre_abs=_nanmean(raw["SOILWATER_10CM"][o - 3:o]),
                 SHFLX_pre=_nanmean(a["SHFLX"][o - P:o]), SHFLX_pre_abs=_nanmean(raw["SHFLX"][o - P:o]),
                 rain_ante=_nanmean(a["PRECT"][o - cfg.antecedent_days:o]))
        if ev:
            k = int(np.argmin([abs(k0 - o) for k0, _, _ in ev]))
            k0, k1, pk = ev[k]
            r.update(nearest_onset=calendar_days(cfg)[k0].strftime("%m-%d"), lag=k0 - o, nearest_days=k1 - k0 + 1,
                     nearest_peak=pk, own_warming=_nanmean(T[k0:k0 + L + 1]) - _nanmean(T[max(k0 - P, 0):k0]),
                     own_eddy_phase=_nanmean(a["Z500_eddy"][k0:k0 + L + 1]))
        else:
            r.update(nearest_onset="", lag=np.nan, nearest_days=np.nan, nearest_peak=np.nan, own_warming=np.nan,
                     own_eddy_phase=np.nan)
        for tol in cfg.diag_tolerances:
            r[f"status_{tol}"] = ("matched" if ev and abs(r["lag"]) <= tol else
                                  "event outside window" if ev else "no event")
            r[f"chance_{tol}"] = _chance(cfg, [k0 for k0, _, _ in ev], tol)
        rows.append(r)
    return pd.DataFrame(rows)


def timing_summary(cfg, tab: pd.DataFrame) -> pd.DataFrame:
    """Per source and tolerance: members matched, with an event outside the window, without an event in
    ``search_window``; matched fraction against the mean chance rate (``_chance``)."""
    rows = []
    for g, d in tab[tab.group != "ERA5"].groupby("group", sort=False):
        for tol in cfg.diag_tolerances:
            st = d[f"status_{tol}"]
            rows.append(dict(source=g, tolerance_days=tol, primary=tol == cfg.diag_tolerance, members=len(d),
                             matched=int((st == "matched").sum()), outside=int((st == "event outside window").sum()),
                             no_event=int((st == "no event").sum()), matched_fraction=float((st == "matched").mean()),
                             chance_fraction=float(d[f"chance_{tol}"].mean())))
    return pd.DataFrame(rows)


def trajectories(cfg, model: dict, obs, an: dict, year: int, variables=("TREFHT", "Z500_eddy", "EF", "Z500")):
    """(series labels, dict variable -> (series, day) anomaly array, (series, day) event-day flags)."""
    labs, arr, ev = [], {v: [] for v in variables}, []
    for g, j, a, raw, thr in _series(cfg, model, obs, an, year):
        labs.append((g, j))
        for v in variables:
            arr[v].append(a[v])
        f = np.zeros(a["TREFHT"].size, bool)
        for k0, k1, _ in _events_in_window(cfg, a["TREFHT"], thr):
            f[k0:k1 + 1] = True
        ev.append(f)
    return labs, {v: np.stack(x) for v, x in arr.items()}, np.stack(ev)


# ---------------------------------------------------------------------------
# Step 2: timing against amplitude (three alignments) and the chance baseline from the other years
# ---------------------------------------------------------------------------
def _aligned(x: np.ndarray, centers, lags: np.ndarray) -> np.ndarray:
    out = np.full((len(centers), lags.size), np.nan)
    for r, c in enumerate(centers):
        if not np.isfinite(c):
            continue
        idx = int(c) + lags
        ok = (idx >= 0) & (idx < x.shape[1])
        out[r, ok] = x[r, idx[ok]]
    return out


def _view_metrics(T, Z, F, lags, ref, P):
    """Warming (onset phase minus pre-onset week), eddy ridge over the onset phase and event days over the observed
    event length, from (members, lag) arrays aligned at lag 0 (ensemble mean)."""
    L, E = ref["p"] - ref["o"], ref["e"] - ref["o"]
    i0 = int(np.nonzero(lags == 0)[0][0])
    tm = _nanmean(T, 0)
    return dict(warming=_nanmean(tm[i0:i0 + L + 1]) - _nanmean(tm[i0 - P:i0]),
                eddy_phase=_nanmean(_nanmean(Z, 0)[i0:i0 + L + 1]),
                event_days=float(np.nansum(F[:, i0:i0 + E + 1], 1).mean()) if len(F) else np.nan)


def alignment_views(cfg, model: dict, obs, an: dict, ref: dict, year: int | None = None, tol: int | None = None):
    """The same member trajectories of ``year`` (sources pooled) aligned three ways around lag 0: on the observed
    onset (the prediction test), on each member's nearest onset (members with an event; conditional structure),
    and on the onset of matched members only (|lag| <= ``tol``; timing-adjusted). Returns (composites: view x
    variable x lag ensemble means, plus ERA5; metrics per view: n, warming, eddy ridge, event days)."""
    year = cfg.target_year if year is None else year
    tol = cfg.diag_tolerance if tol is None else tol
    lags = np.arange(cfg.diag_lags[0], cfg.diag_lags[1] + 1)
    labs, tr, ev = trajectories(cfg, model, obs, an, year)
    tab = member_table(cfg, model, obs, an, ref, year)
    is_m = np.array([g != "ERA5" for g, _ in labs])
    lag = tab.lag.values
    o, P = ref["o"], cfg.pre_onset_days
    views = {"observed onset": (is_m, np.full(len(labs), o, float)),
             "member onset": (is_m & np.isfinite(lag), o + lag),
             "matched, timing-adjusted": (is_m & (np.abs(lag) <= tol), o + lag)}
    comp, mets = [], []
    for name, (sel, centers) in views.items():
        al = {v: _aligned(tr[v][sel], centers[sel], lags) for v in ("TREFHT", "Z500_eddy", "EF")}
        F = _aligned(ev[sel].astype(float), centers[sel], lags)
        for v, x in al.items():
            comp.append(pd.DataFrame(dict(view=name, variable=v, lag=lags, value=_nanmean(x, 0), n=int(sel.sum()))))
        mets.append(dict(view=name, year=year, n=int(sel.sum()), **_view_metrics(al["TREFHT"], al["Z500_eddy"], F,
                                                                                 lags, ref, P)))
    era = ~is_m
    ctr = np.full(int(era.sum()), o, float)
    al = {v: _aligned(tr[v][era], ctr, lags) for v in ("TREFHT", "Z500_eddy", "EF")}
    for v, x in al.items():
        comp.append(pd.DataFrame(dict(view="ERA5", variable=v, lag=lags, value=x[0], n=1)))
    mets.append(dict(view="ERA5", year=year, n=1, **_view_metrics(al["TREFHT"], al["Z500_eddy"],
                                                                 _aligned(ev[era].astype(float), ctr, lags), lags, ref, P)))
    return pd.concat(comp, ignore_index=True), pd.DataFrame(mets)


def chance_baseline(cfg, model: dict, obs, an: dict, ref: dict, tol: int | None = None) -> pd.DataFrame:
    """The alignment metrics of every other year's members on the target year's reference dates: what each view
    gives with no information about the target year (the same selection and shift; matched fraction included)."""
    rows = []
    for y in range(int(cfg.years[0]), int(cfg.years[1]) + 1):
        if y == cfg.target_year:
            continue
        _, m = alignment_views(cfg, model, obs, an, ref, y, tol)
        m = m[m.view != "ERA5"].copy()
        n_all = int(m.loc[m.view == "observed onset", "n"].iloc[0])
        m["matched_fraction"] = m.n / n_all if n_all else np.nan
        rows.append(m)
    return pd.concat(rows, ignore_index=True)


def compare_with_chance(metrics: pd.DataFrame, chance: pd.DataFrame) -> pd.DataFrame:
    """Each view's target-year metric against the other years' distribution (median, 5-95 %, percentile)."""
    rows = []
    n_all = int(metrics.loc[metrics.view == "observed onset", "n"].iloc[0])
    for r in metrics[metrics.view != "ERA5"].itertuples():
        c = chance[chance.view == r.view]
        for k in ("warming", "eddy_phase", "event_days", "matched_fraction"):
            v = r.n / n_all if k == "matched_fraction" else getattr(r, k)
            cv = c[k].dropna().values
            rows.append(dict(view=r.view, metric=k, value=v, other_years_median=np.median(cv) if cv.size else np.nan,
                             other_years_lo=np.quantile(cv, 0.05) if cv.size else np.nan,
                             other_years_hi=np.quantile(cv, 0.95) if cv.size else np.nan,
                             percentile=float((cv < v).mean() + 0.5 * (cv == v).mean()) if cv.size else np.nan))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Step 3: the onset regression without the target year, applied to it
# ---------------------------------------------------------------------------
def _ols(X, y):
    X1 = np.column_stack([np.ones(len(y)), X])
    beta, *_ = np.linalg.lstsq(X1, y, rcond=None)
    return beta, y - X1 @ beta


def _loyo_r2(X, y, years):
    pred = np.full(len(y), np.nan)
    for yr in np.unique(years):
        tr = years != yr
        beta, _ = _ols(X[tr], y[tr])
        pred[~tr] = np.column_stack([np.ones((~tr).sum()), X[~tr]]) @ beta
    return float(1 - np.nansum((y - pred) ** 2) / np.nansum((y - y.mean()) ** 2))


def out_of_sample_fit(cfg, bt: pd.DataFrame, ridge: str = "ridge_eddy_onset", *, onset: str | None = None,
                      year: int | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Fit T_onset = alpha + a ridge/10 m + b EF_pre/0.1 on the ``bridge_target`` window (27 Jun-4 Jul; EF over
    20-26 Jun) of every year except the target year, per source, for the sources pooled (common a and b, one
    intercept per source) and for ERA5; leave-one-year-out cross-validated R2 of ridge only, EF only and both.
    Applied to the target year: per series and coefficient set (own, common) the ridge term, EF term, intercept,
    fitted and actual T and the residual (also in units of the training residual SD). ``onset``, ``year``: another
    window (a calendar onset in ``bt.onset``) and held-out year (step 5: every observed event)."""
    onset = cfg.bridge_target if onset is None else onset
    year = cfg.target_year if year is None else year
    w = bt[(bt.onset == onset)].dropna(subset=["T_onset", ridge, "EF_pre"])
    train, test = w[w.year != year], w[w.year == year]
    X = lambda d: np.column_stack([d[ridge].values / 10.0, d.EF_pre.values / 0.1])
    coefs, fits = [], {}
    for g in GROUP_ORDER + ("common",):
        if g == "common":
            d = train[train.group != "ERA5"]
            dummies = pd.get_dummies(d.group, drop_first=True).astype(float).values
            Xd = np.column_stack([X(d), dummies])
            beta, res = _ols(Xd, d.T_onset.values)
            icpt = {s: beta[0] + (beta[3 + k - 1] if k else 0.0)
                    for k, s in enumerate(sorted(d.group.unique()))}
            icpt["ERA5"] = float(np.mean(list(icpt.values())))
            fits[g] = (beta[1], beta[2], icpt, float(np.std(res)))
            cv = {}
        else:
            d = train[train.group == g]
            if d.empty:
                continue
            beta, res = _ols(X(d), d.T_onset.values)
            fits[g] = (beta[1], beta[2], {g: beta[0]}, float(np.std(res)))
            yv, yrs = d.T_onset.values, d.year.values
            cv = dict(cv_r2_ridge=_loyo_r2(X(d)[:, :1], yv, yrs), cv_r2_ef=_loyo_r2(X(d)[:, 1:], yv, yrs),
                      cv_r2_both=_loyo_r2(X(d), yv, yrs))
        a, b, ic, sd = fits[g]
        coefs.append(dict(group=g, ridge_index=ridge, n=len(d), a=a, b=b, residual_sd=sd,
                          intercept=np.mean(list(ic.values())), **cv))
    rows = []
    for r in test.itertuples():
        for cset in ("own", "common"):
            key = r.group if cset == "own" else "common"
            if key not in fits:
                continue
            a, b, ic, sd = fits[key]
            rt, et = a * getattr(r, ridge) / 10.0, b * r.EF_pre / 0.1
            alpha = ic.get(r.group, np.nan)
            fit = alpha + rt + et
            rows.append(dict(group=r.group, member=int(r.member), coefficients=cset, ridge=getattr(r, ridge),
                             EF_pre=r.EF_pre, intercept=alpha, ridge_term=rt, ef_term=et, fitted=fit,
                             actual=r.T_onset, residual=r.T_onset - fit, residual_sd_units=(r.T_onset - fit) / sd))
    return pd.DataFrame(coefs), pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Step 5: the same diagnosis for every observed event
# ---------------------------------------------------------------------------
def event_reference(cfg, ev, an: dict) -> dict:
    """``reference_event`` for one ERA5 row of the event table: onset ``o``, peak ``p`` (largest ERA5 anomaly
    within the event), end ``e``."""
    days = calendar_days(cfg)
    o, n, y = int(ev.onset_index), int(ev.days), int(ev.year)
    t = an["obs"]["TREFHT"][y - int(cfg.years[0])]
    p = o + int(np.nanargmax(t[o:o + n]))
    return dict(o=o, p=p, e=o + n - 1, onset=days[o].strftime("%m-%d"), peak=days[p].strftime("%m-%d"),
                end=days[o + n - 1].strftime("%m-%d"), days=n, onset_warming=float(ev.onset_warming), year=y)


def window_table(cfg, an: dict, o: int) -> pd.DataFrame:
    """The regression variables of notebook 25 on the window of onset day ``o`` (every year, ERA5 and every
    member): T2m and ridge over the onset day and the ``bridge_onset_days`` - 1 after, EF over the
    ``pre_onset_days`` before; anomalies against each one's leave-one-year-out climatology."""
    L, P = cfg.bridge_onset_days, cfg.pre_onset_days
    mmdd = calendar_days(cfg)[o].strftime("%m-%d")
    years = np.arange(int(cfg.years[0]), int(cfg.years[1]) + 1)
    rows = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for g in GROUP_ORDER:
            a = an["obs"] if g == "ERA5" else an[g]
            T = a["TREFHT"] if g != "ERA5" else a["TREFHT"][:, None, :]
            get = (lambda v: a[v][:, None, :]) if g == "ERA5" else (lambda v: a[v])
            t_on = np.nanmean(T[..., o:o + L], -1)
            z_on = np.nanmean(get("Z500_eddy")[..., o:o + L], -1)
            zb_on = np.nanmean(get("Z500")[..., o:o + L], -1)
            ef = np.nanmean(get("EF")[..., max(o - P, 0):o], -1)
            for i, y in enumerate(years):
                for j in range(T.shape[1]):
                    if np.isfinite(t_on[i, j]):
                        rows.append(dict(group=g, year=int(y), member=-1 if g == "ERA5" else j, onset=mmdd,
                                         T_onset=t_on[i, j], ridge_eddy_onset=z_on[i, j], ridge_onset=zb_on[i, j],
                                         EF_pre=ef[i, j]))
    return pd.DataFrame(rows)


def all_event_diagnosis(cfg, model: dict, obs, an: dict, events: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Steps 1 and 3 of the target-year diagnosis for every ERA5 event with onset in ``search_window``: the member
    table on that event's dates (members of its year, model threshold; timing with the chance rate, warming,
    eddy ridge, EF, soil water) and the onset regression fitted without its year on a window starting on its
    onset, applied to ERA5 and the members. **Selection control**: ERA5 is selected for being hot on these dates,
    so its residual is positive by construction; the members matched to the event (own event within
    ``diag_tolerance``) are selected the same way, and ``era5_excess_residual`` is ERA5's residual minus theirs. Returns the member rows (all events) and one summary row per event.
    Criteria as in notebook 31: a ridge member has an onset-phase eddy ridge >= ``diag_ridge_fraction`` of
    ERA5's (only when ERA5's is positive); a land member a pre-onset EF anomaly <= half of ERA5's (only when
    ERA5's is negative)."""
    obs_ev = events[(events.group == "ERA5")].sort_values(["year", "onset_index"])
    tol, fr = cfg.diag_tolerance, cfg.diag_ridge_fraction
    members, summary = [], []
    for ev in obs_ev.itertuples():
        ref = event_reference(cfg, ev, an)
        tab = member_table(cfg, model, obs, an, ref, ref["year"])
        _, pred = out_of_sample_fit(cfg, window_table(cfg, an, ref["o"]), "ridge_eddy_onset",
                                    onset=calendar_days(cfg)[ref["o"]].strftime("%m-%d"), year=ref["year"])
        pred = pred[pred.coefficients == "common"][["group", "member", "ridge_term", "ef_term", "fitted", "actual",
                                                     "residual", "residual_sd_units"]]
        tab = tab.merge(pred, on=["group", "member"], how="left")
        tab.insert(0, "event", f"{ref['year']}-{ref['onset']}")
        members.append(tab)
        e, m = tab[tab.group == "ERA5"].iloc[0], tab[tab.group != "ERA5"]
        ridge_ok = m.eddy_phase >= fr * e.eddy_phase if e.eddy_phase > 0 else pd.Series(False, index=m.index)
        land_ok = m.EF_pre <= 0.5 * e.EF_pre if e.EF_pre < 0 else pd.Series(False, index=m.index)
        matched = (m[f"status_{tol}"] == "matched").mean()
        chance = m[f"chance_{tol}"].mean()
        summary.append(dict(
            event=f"{ref['year']}-{ref['onset']}", year=ref["year"], onset=ref["onset"], end=ref["end"],
            days=ref["days"], peak_anomaly=float(ev.peak_anomaly), accumulated_exceedance=float(ev.accumulated_exceedance),
            phase_days=ref["p"] - ref["o"] + 1, members=len(m),
            era5_warming=e.T_warming, member_warming=m.T_warming.median(),
            warming_ratio=m.T_warming.median() / e.T_warming if e.T_warming > 0 else np.nan,
            matched=matched, chance=chance, matched_minus_chance=matched - chance,
            era5_eddy_phase=e.eddy_phase, member_eddy_phase=m.eddy_phase.median(),
            ridge_members=int(ridge_ok.sum()) if e.eddy_phase > 0 else np.nan,
            era5_EF_pre=e.EF_pre, member_EF_pre=m.EF_pre.median(),
            land_members=int(land_ok.sum()) if e.EF_pre < 0 else np.nan,
            both_members=int((ridge_ok & land_ok).sum()),
            era5_SM_pre=e.SM_pre, member_SM_pre=m.SM_pre.median(), era5_rain_ante=e.rain_ante,
            era5_ridge_term=e.ridge_term, era5_ef_term=e.ef_term, era5_fitted=e.fitted, era5_actual=e.actual,
            era5_residual=e.residual, era5_residual_sd=e.residual_sd_units, member_residual=m.residual.median(),
            matched_member_residual=m.loc[m[f"status_{tol}"] == "matched", "residual"].median(),
            era5_excess_residual=e.residual - m.loc[m[f"status_{tol}"] == "matched", "residual"].median()))
    return pd.concat(members, ignore_index=True), pd.DataFrame(summary)


def own_event_residuals(cfg, an: dict, events: pd.DataFrame) -> pd.DataFrame:
    """Every event with onset in ``search_window`` (ERA5; members with the model threshold) scored on its *own*
    window: the onset regression of ``all_event_diagnosis`` (onset day and the 7 after, EF over the week before),
    fitted without the event's year on a window starting at its onset, applied to it. Selection is the same for ERA5
    and the members (each crosses its own threshold on that onset day), so their residual distributions compare
    like with like. Adds the event's peak anomaly and the predictors."""
    ev = events[(events.group == "ERA5") | (events.threshold == "model")]
    days = calendar_days(cfg)
    cols = ["group", "year", "member", "onset_index", "days", "peak_anomaly", "precip_antecedent", "sm_pre"]
    ev = ev[cols].copy()
    out = []
    for o, d in ev.groupby("onset_index"):
        wt = window_table(cfg, an, int(o))
        mmdd = days[int(o)].strftime("%m-%d")
        for y, dy in d.groupby("year"):
            _, pred = out_of_sample_fit(cfg, wt, "ridge_eddy_onset", onset=mmdd, year=int(y))
            pred = pred[pred.coefficients == "common"]
            out.append(dy.merge(pred[["group", "member", "ridge", "EF_pre", "ridge_term", "ef_term", "fitted",
                                      "actual", "residual", "residual_sd_units"]], on=["group", "member"], how="inner"))
    r = pd.concat(out, ignore_index=True)
    r["onset"] = days[r.onset_index.values].strftime("%m-%d")
    r["sample"] = np.where(r.group == "ERA5", "ERA5 events", "model own events")
    return r


def conditioned_residuals(cfg, mem: pd.DataFrame, own: pd.DataFrame, calendar_days_tol: int = 7) -> pd.DataFrame:
    """The residual (onset-phase T2m minus the model's ridge-EF regression) under each conditioning, one row per
    sample value: ERA5 at its events; all members on the observed event dates; members matched to an observed
    event (own onset within ``diag_tolerance``); model members during their own events; those own events with an
    onset within ``calendar_days_tol`` days of an ERA5 event onset (season-matched: each ERA5 event's set weighted
    equally); and own events with a peak anomaly in the range of ERA5's (intensity-matched)."""
    tol = cfg.diag_tolerance
    m = mem[mem.group != "ERA5"]
    e_own = own[own.group == "ERA5"]
    m_own = own[own.group != "ERA5"]
    rows = [e_own.assign(sample="ERA5 events")[["sample", "group", "year", "residual", "EF_pre"]],
            m.assign(sample="all members, observed dates")[["sample", "group", "year", "residual", "EF_pre"]],
            m[m[f"status_{tol}"] == "matched"].assign(sample="matched members, observed dates")[
                ["sample", "group", "year", "residual", "EF_pre"]],
            m_own.assign(sample="model own events")[["sample", "group", "year", "residual", "EF_pre"]]]
    cal = []
    for ev in e_own.itertuples():
        sel = m_own[(m_own.onset_index - ev.onset_index).abs() <= calendar_days_tol]
        if len(sel):
            cal.append(sel.assign(sample="model own events, season-matched", weight=1.0 / len(sel)))
    if cal:
        c = pd.concat(cal, ignore_index=True)
        rows.append(c[["sample", "group", "year", "residual", "EF_pre", "weight"]])
    lo, hi = e_own.peak_anomaly.quantile([0.05, 0.95])
    rows.append(m_own[(m_own.peak_anomaly >= lo) & (m_own.peak_anomaly <= hi)].assign(
        sample="model own events, intensity-matched")[["sample", "group", "year", "residual", "EF_pre"]])
    out = pd.concat(rows, ignore_index=True)
    out["weight"] = out["weight"].fillna(1.0) if "weight" in out else 1.0
    return out


def _wmedian(v, w):
    o = np.argsort(v)
    v, w = v[o], w[o]
    c = np.cumsum(w) / w.sum()
    return float(v[np.searchsorted(c, 0.5)])


def conditioning_summary(cfg, cres: pd.DataFrame) -> pd.DataFrame:
    """Per sample: n, (weighted) median residual with a year-cluster 5-95 % interval, its difference from ERA5's
    events on the same resampled years, and the Spearman r of the residual with the pre-onset EF anomaly (does the
    residual grow for dry onsets within the sample)."""
    by = _boot_years_md(cres.year, cfg.n_boot)
    era = cres[cres["sample"] == "ERA5 events"]

    def med(d, ys=None):
        if ys is not None:
            d = pd.concat([d[d.year == y] for y in ys])
        d = d[np.isfinite(d.residual)]
        return _wmedian(d.residual.values, d.weight.values) if len(d) else np.nan

    e_boot = np.array([med(era, ys) for ys in by])
    rows = []
    for smp, d in cres.groupby("sample", sort=False):
        b = np.array([med(d, ys) for ys in by])
        r, p, n = _perm_spearman(d.EF_pre.astype(float).values, d.residual.astype(float).values, n=2000)
        rows.append(dict(sample=smp, n=int(np.isfinite(d.residual).sum()), median_residual=med(d),
                         lo=np.nanquantile(b, 0.05), hi=np.nanquantile(b, 0.95),
                         minus_era5=med(d) - med(era), minus_era5_lo=np.nanquantile(b - e_boot, 0.05),
                         minus_era5_hi=np.nanquantile(b - e_boot, 0.95), r_residual_EF=r, p_perm=p))
    return pd.DataFrame(rows)


def _boot_years_md(years, n_boot, seed=0):
    rng = np.random.default_rng(seed)
    uniq = np.array(sorted(set(int(y) for y in years)))
    return [rng.choice(uniq, uniq.size) for _ in range(n_boot)]


def criteria_sensitivity(cfg, mem: pd.DataFrame, event: str | None, fractions=(0.5, 0.75, 0.9),
                         sample_events=None) -> pd.DataFrame:
    """Sensitivity of 08's counts to the rules: per timing tolerance (``diag_tolerances``) the median matched -
    chance, the matched members' median residual and ERA5's excess over it (all events; and the target event);
    per ridge fraction the median number of ridge members, the events with none and the target event's count.
    ``sample_events``: the event labels the medians run over (default all); the target is read from every row."""
    keep = (lambda x: x) if sample_events is None else (lambda x: x[x.index.isin(list(sample_events))])
    rows = []
    m, e = mem[mem.group != "ERA5"], mem[mem.group == "ERA5"].set_index("event")
    for tol in cfg.diag_tolerances:
        g = m.groupby("event")
        mmc = g.apply(lambda d: (d[f"status_{tol}"] == "matched").mean() - d[f"chance_{tol}"].mean())
        mres = g.apply(lambda d: d.loc[d[f"status_{tol}"] == "matched", "residual"].median())
        exc = e.residual.reindex(mres.index) - mres
        rows.append(dict(rule=f"timing +-{tol} d", median_matched_minus_chance=keep(mmc).median(),
                         median_matched_residual=keep(mres).median(), median_era5_excess=keep(exc).median(),
                         events_with_matched=int(keep(mres).notna().sum()),
                         target_matched_minus_chance=mmc.get(event, np.nan), target_era5_excess=exc.get(event, np.nan)))
    for fr in fractions:
        cnt = {}
        for ev, d in m.groupby("event"):
            ee = e.loc[ev, "eddy_phase"]
            cnt[ev] = int((d.eddy_phase >= fr * ee).sum()) if ee > 0 else np.nan
        c = pd.Series(cnt)
        cs = keep(c)
        rows.append(dict(rule=f"ridge >= {fr:.0%} of ERA5", median_ridge_members=cs.median(),
                         events_with_none=int((cs == 0).sum()), events_counted=int(cs.notna().sum()),
                         target_ridge_members=c.get(event, np.nan)))
    return pd.DataFrame(rows)


def plot_conditioning(cfg, cres: pd.DataFrame, csum: pd.DataFrame, own: pd.DataFrame, *, title=None, figsize=None):
    """(a) Residual distributions under each conditioning (box: 25-75 %, whiskers 5-95 %, dot: median with the
    year-resampled interval; dashed: ERA5 events' median). (b) Residual against pre-onset EF anomaly for ERA5 events and
    model own events, with quintile medians."""
    import textwrap
    from util.fcst_init_plotting import fs
    fig, axes = _panel_grid(1, 2, figsize=figsize, sharex=False, dates=False, aspect=0.6, panel_width=8.0,
                            width_ratios=(1.4, 1))
    a1, a2 = axes[0]
    order = list(csum["sample"])
    era5, own_c, obs_c = "k", "#e4572e", "#1f6fbf"
    for k, smp in enumerate(order):
        d = cres[cres["sample"] == smp].residual.dropna().values
        q = np.quantile(d, [0.05, 0.25, 0.5, 0.75, 0.95])
        col = era5 if smp.startswith("ERA5") else (own_c if "own" in smp else obs_c)
        a1.add_patch(plt.Rectangle((k - 0.3, q[1]), 0.6, q[3] - q[1], fc=col, alpha=0.25, ec=col, lw=_lw(1.0)))
        a1.plot([k, k], [q[0], q[1]], color=col, lw=_lw(1.4))
        a1.plot([k, k], [q[3], q[4]], color=col, lw=_lw(1.4))
        r = csum[csum["sample"] == smp].iloc[0]
        a1.errorbar(k, r.median_residual, yerr=[[r.median_residual - r.lo], [r.hi - r.median_residual]], fmt="o",
                    color=col, mec="k", mew=_lw(0.8), capsize=5 * _lw(1.0), ms=11 * _lw(1.0), elinewidth=_lw(2.0))
        a1.text(k, q[4] + 0.15, f"n={r.n}", ha="center", fontsize=fs("legend") * 0.75)
    e_med = csum.loc[csum["sample"] == "ERA5 events", "median_residual"].iloc[0]
    a1.axhline(e_med, color="k", ls="--", lw=_lw(1.0))
    a1.set_xticks(range(len(order)), ["\n".join(textwrap.wrap(o.replace(",", ""), 13)) for o in order],
                  fontsize=fs("tick") * 0.8)
    a1.set_xlim(-0.6, len(order) - 0.4)
    _style_panel(a1, cfg, "(a) residual under each conditioning", "residual (K)", zero=True, dates=False, grid="y")
    for smp, col in (("model own events", own_c), ("ERA5 events", era5)):
        d = own[own["sample"] == smp].dropna(subset=["EF_pre", "residual"])
        a2.scatter(d.EF_pre, d.residual, s=(10 if smp.startswith("model") else 55) * _lw(1.0), c=col,
                   alpha=0.25 if smp.startswith("model") else 0.9)
        bins = np.quantile(d.EF_pre, np.linspace(0, 1, 6))
        idx = np.clip(np.digitize(d.EF_pre, bins[1:-1]), 0, 4)
        mx = [d.EF_pre[idx == i].median() for i in range(5)]
        my = [d.residual[idx == i].median() for i in range(5)]
        a2.plot(mx, my, "-o", color=col, lw=_lw(2.6), ms=9 * _lw(1.0), mec="w")
    a2.axvline(0, color="0.6", lw=_lw(0.8))
    _style_panel(a2, cfg, "(b) residual against antecedent dryness", "residual (K)", zero=True, dates=False,
                 xlabel="pre-onset EF anomaly")
    handles = [_marker("o", era5, "ERA5 events"), _marker("o", own_c, "model members on their own events"),
               _marker("o", obs_c, "model members on the observed dates"), _line("k", "ERA5 events' median", ls="--", lw=1.0),
               _patch("0.75", "25-75 % (box), 5-95 % (whiskers)"), _line("0.3", "(b) quintile medians", lw=2.6)]
    _shared_legend(fig, handles, title)
    return fig


def _perm_spearman(x, y, n: int = 5000, seed: int = 0):
    """Spearman r and a two-sided permutation p-value (events treated as exchangeable)."""
    ok = np.isfinite(x) & np.isfinite(y)
    rx, ry = pd.Series(x[ok]).rank().values, pd.Series(y[ok]).rank().values
    r = float(np.corrcoef(rx, ry)[0, 1])
    rng = np.random.default_rng(seed)
    null = np.array([np.corrcoef(rx, rng.permutation(ry))[0, 1] for _ in range(n)])
    return r, float((np.abs(null) >= abs(r)).mean()), int(ok.sum())


def event_diagnosis_summary(cfg, summ: pd.DataFrame, event: str | None = None,
                            sample_events=None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(1) Each metric over all events: median, 5-95 %, and the percentile of ``event`` (default the target-year
    event of ``diag_event``); (2) across events, Spearman r (permutation p) of the ERA5 residual with ERA5's
    preconditioning (pre-onset EF, soil water, antecedent rain) and of the timing and warming metrics with the
    ridge and land member counts. Events overlap in years (several per summer): read the p-values as indicative.
    ``sample_events``: the event labels of the distribution and the relations (default all); the target ``event``
    is read from every row, so it can lie outside the sample (its percentile is then against the sample)."""
    full = summ
    if sample_events is not None:
        summ = summ[summ.event.isin(list(sample_events))]
    metrics = ["matched_minus_chance", "warming_ratio", "member_warming", "ridge_members", "land_members",
               "both_members", "era5_eddy_phase", "member_eddy_phase", "era5_EF_pre", "era5_SM_pre", "era5_residual",
               "era5_residual_sd", "member_residual", "matched_member_residual", "era5_excess_residual"]
    rows = []
    for k in metrics:
        v = summ[k].astype(float).values
        f = v[np.isfinite(v)]
        x = float(full.loc[full.event == event, k].iloc[0]) if event is not None and (full.event == event).any() else np.nan
        rows.append(dict(metric=k, n_events=f.size, median=np.median(f) if f.size else np.nan,
                         lo=np.quantile(f, 0.05) if f.size else np.nan, hi=np.quantile(f, 0.95) if f.size else np.nan,
                         target=x, target_percentile=float((f < x).mean() + 0.5 * (f == x).mean()) if f.size and np.isfinite(x) else np.nan,
                         events_with_none=int((f == 0).sum()) if k.endswith("_members") else np.nan))
    pairs = [("era5_residual", "era5_EF_pre"), ("era5_residual", "era5_SM_pre"), ("era5_residual", "era5_rain_ante"),
             ("era5_excess_residual", "era5_EF_pre"), ("era5_excess_residual", "era5_SM_pre"),
             ("era5_residual", "era5_eddy_phase"), ("member_warming", "member_eddy_phase"),
             ("matched_minus_chance", "era5_eddy_phase"), ("warming_ratio", "era5_EF_pre")]
    rel = []
    for a, b in pairs:
        r, p, n = _perm_spearman(summ[a].astype(float).values, summ[b].astype(float).values)
        rel.append(dict(y=a, x=b, spearman_r=r, p_perm=p, n_events=n))
    return pd.DataFrame(rows), pd.DataFrame(rel)


def plot_all_events(cfg, summ: pd.DataFrame, event: str | None, *, title: str):
    """Six panels over all observed events (target event starred): matched - chance; member against ERA5 warming;
    ridge and land member counts; ERA5 onset-phase T2m split into the regression's ridge, EF and residual terms;
    ERA5 residual against the matched members' (selection control); ERA5's excess residual against its pre-onset
    EF."""
    fig, axes = plt.subplots(2, 3, figsize=(21, 12))
    s = summ.reset_index(drop=True)
    hl = s.event == event if event is not None else pd.Series(False, index=s.index)
    x = np.arange(len(s))
    ax = axes[0, 0]
    ax.bar(x, s.matched_minus_chance, color=np.where(hl, "gold", "0.55"), edgecolor="k", lw=0.4)
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(s.event, rotation=90, fontsize="x-small")
    ax.set_ylabel(f"matched - chance (+-{cfg.diag_tolerance} d)")
    ax.set_title("timing: members of the event's year")
    ax = axes[0, 1]
    ax.scatter(s.era5_warming, s.member_warming, c="0.5", ec="k", s=40)
    ax.scatter(s.era5_warming[hl], s.member_warming[hl], marker="*", s=300, c="gold", ec="k", zorder=5)
    lim = [min(0, s.era5_warming.min()), s.era5_warming.max() * 1.05]
    ax.plot(lim, lim, "k--", lw=0.8)
    ax.axhline(0, color="0.7", lw=0.8)
    ax.set_xlabel("ERA5 warming across the onset (K)")
    ax.set_ylabel("member median warming at the observed onset (K)")
    ax.set_title("warming at the observed onset")
    ax = axes[0, 2]
    jit = np.random.default_rng(0).uniform(-0.15, 0.15, (2, len(s)))
    ax.scatter(s.ridge_members + jit[0], s.land_members + jit[1], c="0.5", ec="k", s=40)
    ax.scatter(s.ridge_members[hl], s.land_members[hl], marker="*", s=300, c="gold", ec="k", zorder=5)
    ax.set_xlabel(f"ridge members (eddy ridge >= {cfg.diag_ridge_fraction:.0%} of ERA5)")
    ax.set_ylabel("land members (EF anomaly <= half of ERA5)")
    ax.set_title(f"of {int(s.members.median())} members; NaN: ERA5 ridge <= 0 or EF anomaly >= 0")
    ax = axes[1, 0]
    o = np.argsort(s.era5_actual.values)
    ax.bar(x, s.era5_ridge_term.values[o], color="#1f6fbf", label="ridge term")
    ax.bar(x, s.era5_ef_term.values[o], bottom=np.where(s.era5_ef_term.values[o] * s.era5_ridge_term.values[o] > 0,
                                                       s.era5_ridge_term.values[o], 0), color="#2ca02c", label="EF term")
    ax.plot(x, s.era5_residual.values[o], "ko", ms=5, label="residual")
    ax.plot(x, s.era5_actual.values[o], "r_", ms=12, mew=2, label="ERA5 T2m (anomaly)")
    for k in np.nonzero(hl.values[o])[0]:
        ax.axvline(k, color="gold", lw=6, alpha=0.4, zorder=0)
    ax.set_xticks(x)
    ax.set_xticklabels(s.event.values[o], rotation=90, fontsize="x-small")
    ax.axhline(0, color="k", lw=0.8)
    ax.set_ylabel("K (regression without the event's year)")
    ax.set_title("ERA5 onset-phase T2m: model regression terms")
    ax.legend(frameon=False, fontsize="small")
    ax = axes[1, 1]
    ax.scatter(s.matched_member_residual, s.era5_residual, c="0.5", ec="k", s=40)
    ax.scatter(s.matched_member_residual[hl], s.era5_residual[hl], marker="*", s=300, c="gold", ec="k", zorder=5)
    lim = [np.nanmin([s.era5_residual.min(), s.matched_member_residual.min()]) - 0.3,
           np.nanmax([s.era5_residual.max(), s.matched_member_residual.max()]) + 0.3]
    ax.plot(lim, lim, "k--", lw=0.8)
    ax.axhline(0, color="0.7", lw=0.8)
    ax.axvline(0, color="0.7", lw=0.8)
    ax.set_xlabel("matched members' median residual (K): selected like ERA5")
    ax.set_ylabel("ERA5 residual (K)")
    ax.set_title(f"selection control: ERA5 minus matched members, median {s.era5_excess_residual.median():+.2f} K")
    ax = axes[1, 2]
    ax.scatter(s.era5_EF_pre, s.era5_excess_residual, c="0.5", ec="k", s=40)
    ax.scatter(s.era5_EF_pre[hl], s.era5_excess_residual[hl], marker="*", s=300, c="gold", ec="k", zorder=5)
    r, p, n = _perm_spearman(s.era5_EF_pre.astype(float).values, s.era5_excess_residual.astype(float).values)
    ax.axhline(0, color="0.7", lw=0.8)
    ax.axvline(0, color="0.7", lw=0.8)
    ax.set_xlabel("ERA5 pre-onset EF anomaly")
    ax.set_ylabel("ERA5 residual beyond the matched members (K)")
    ax.set_title(f"is the excess larger for dry onsets? Spearman r = {r:+.2f} (p = {p:.2f}, {n} events)")
    fig.suptitle(title)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    return fig


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def _row_order(tab: pd.DataFrame) -> list:
    """ERA5 first, then each source's members by decreasing T2m anomaly over the observed event."""
    out = [("ERA5", -1)]
    for g in GROUP_ORDER[1:]:
        d = tab[tab.group == g].sort_values("T_event_mean", ascending=False)
        out += [(g, int(m)) for m in d.member]
    return out


def _heat(ax, cfg, data, labs, order, ref, *, cmap, vlim, title, labels, show_y=True):
    days = calendar_days(cfg)
    k0, k1 = _mmdd_index(cfg, cfg.search_window[0]), _mmdd_index(cfg, cfg.search_window[1])
    idx = [labs.index(r) for r in order]
    im = ax.imshow(data[idx, k0:k1 + 1], aspect="auto", cmap=cmap, vmin=-vlim if vlim else 0, vmax=vlim or 1,
                   interpolation="nearest", extent=(k0 - 0.5, k1 + 0.5, len(idx) - 0.5, -0.5))
    for k in (ref["o"], ref["e"] + 1):
        ax.axvline(k - 0.5, color="k", lw=1.4, ls="--")
    n_bf = sum(1 for g, _ in order if g == "BruteForce")
    for y in (0.5, 0.5 + n_bf):
        ax.axhline(y, color="k", lw=1.2)
    ticks = [_mmdd_index(cfg, d) for d in ("06-01", "06-15", "07-01", "07-15", "07-31")]
    ax.set_xticks(ticks, [days[t].strftime("%d %b") for t in ticks])
    ax.set_yticks(range(len(order)))
    if show_y:
        ax.set_yticklabels([("ERA5" if g == "ERA5" else f"{labels[g][:4]} {m:02d}") for g, m in order],
                           fontsize="x-small")
    else:
        ax.tick_params(labelleft=False)
    ax.set_title(title, fontsize="medium")
    return im


def _draw_heatmaps(axes, cfg, labs, tr, ev, order, ref, labels):
    specs = [(ev.astype(float), "Greys", None, "event days (model threshold; ERA5: ERA5's)"),
             (tr["TREFHT"], "RdBu_r", 6.0, "T2m anomaly (K)"),
             (tr["Z500_eddy"], "PuOr_r", 80.0, "eddy ridge Z500 anomaly (m)"),
             (tr["EF"], "BrBG", 0.15, "EF anomaly")]
    for k, (ax, (d, cm, vl, t)) in enumerate(zip(axes, specs)):
        im = _heat(ax, cfg, d, labs, order, ref, cmap=cm, vlim=vl, title=t, labels=labels, show_y=k == 0)
        if vl:
            plt.colorbar(im, ax=ax, fraction=0.05, pad=0.02)


def plot_member_heatmaps(cfg, tab, labs, tr, ev, ref, labels, *, title: str):
    """Member-by-day heatmaps (same row order in every panel: ERA5, then each source by decreasing T2m over the
    observed event): event days, T2m, eddy ridge, EF anomaly; dashed: observed onset and end."""
    fig, axes = plt.subplots(1, 4, figsize=(24, 8.5), sharey=True)
    _draw_heatmaps(axes, cfg, labs, tr, ev, _row_order(tab), ref, labels)
    fig.suptitle(title)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    return fig


def _draw_lag_scatter(ax, cfg, tab, ref, labels):
    era = ref["onset_warming"]
    tol = cfg.diag_tolerance
    ax.axvspan(-tol, tol, color="0.9", zorder=0, label=f"+-{tol} days (primary)")
    x_none = cfg.diag_lags[1] + 4
    for g in GROUP_ORDER[1:]:
        d = tab[tab.group == g]
        hit = d[np.isfinite(d.lag)]
        ax.scatter(hit.lag, hit.own_warming - era, color=COLORS[g], s=55, label=f"{labels[g]}: nearest event, own onset")
        ax.scatter(hit.lag, hit.T_warming - era, facecolors="none", edgecolors=COLORS[g], s=55, marker="s",
                   label=f"{labels[g]}: at the observed onset")
        none = d[~np.isfinite(d.lag)]
        ax.scatter(np.full(len(none), x_none) + np.linspace(-1, 1, max(len(none), 1))[:len(none)],
                   none.T_warming - era, facecolors="none", edgecolors=COLORS[g], s=55, marker="X")
    ax.axhline(0, color="k", lw=0.8)
    ax.axvline(x_none - 2.5, color="0.6", lw=0.8)
    ax.text(x_none, ax.get_ylim()[1], "no\nevent", ha="center", va="top", fontsize="small")
    ax.set_xlabel("onset lag: nearest member onset - observed onset (days)")
    ax.set_ylabel("warming error vs ERA5 (K)")
    ax.set_title("timing against warming amplitude", fontsize="medium")
    ax.legend(frameon=False, fontsize="x-small", loc="lower left")


def _draw_alignment(ax, comp, base, variable="TREFHT", ylabel="T2m anomaly (K)"):
    styles = {"observed onset": ("k", "-", 2.2), "member onset": ("tab:purple", "-", 1.8),
              "matched, timing-adjusted": ("tab:green", "-", 1.8)}
    if base is not None and len(base):
        ax.fill_between(base.lag, base.lo, base.hi, color="tab:green", alpha=0.15, lw=0,
                        label="matched, other years (5-95 %)")
    for v, (c, ls, lw) in styles.items():
        d = comp[(comp.view == v) & (comp.variable == variable)]
        if len(d):
            ax.plot(d.lag, d.value, color=c, ls=ls, lw=lw, label=f"{v} (n={int(d.n.iloc[0])})")
    d = comp[(comp.view == "ERA5") & (comp.variable == variable)]
    ax.plot(d.lag, d.value, color="r", lw=2.2, ls="--", label="ERA5 2012")
    ax.axvline(0, color="0.5", ls=":")
    ax.axhline(0, color="0.7", lw=0.8)
    ax.set_xlabel("days from onset")
    ax.set_ylabel(ylabel)
    ax.legend(frameon=False, fontsize="x-small", loc="upper left")


def baseline_band(cfg, model, obs, an, ref, variable="TREFHT", tol=None) -> pd.DataFrame:
    """5-95 % over the other years of the matched, timing-adjusted ensemble mean of ``variable`` (the chance band
    of the alignment panel)."""
    curves = []
    for y in range(int(cfg.years[0]), int(cfg.years[1]) + 1):
        if y == cfg.target_year:
            continue
        c, _ = alignment_views(cfg, model, obs, an, ref, y, tol)
        d = c[(c.view == "matched, timing-adjusted") & (c.variable == variable)]
        if len(d) and d.n.iloc[0] > 0:
            curves.append(d.value.values)
            lags = d.lag.values
    a = np.stack(curves)
    return pd.DataFrame(dict(lag=lags, lo=np.nanquantile(a, 0.05, 0), hi=np.nanquantile(a, 0.95, 0)))


def plot_alignment(comp, bands: dict, *, title: str):
    """T2m, eddy ridge and EF anomaly under the three alignments, ERA5 2012, and the matched-shift band of the
    other years."""
    fig, axes = plt.subplots(1, 3, figsize=(20, 5.5))
    for ax, (v, lab) in zip(axes, (("TREFHT", "T2m anomaly (K)"), ("Z500_eddy", "eddy ridge (m)"),
                                   ("EF", "EF anomaly"))):
        _draw_alignment(ax, comp, bands.get(v), v, lab)
    fig.suptitle(title)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    return fig


def _draw_terms(ax, pred, order, labels, cset="own"):
    d = pred[pred.coefficients == cset].set_index(["group", "member"])
    rows = [r for r in order if r in d.index]
    x = np.arange(len(rows))
    rt = np.array([d.loc[r, "ridge_term"] for r in rows])
    et = np.array([d.loc[r, "ef_term"] for r in rows])
    ic = np.array([d.loc[r, "intercept"] for r in rows])
    ax.bar(x, rt, color="tab:purple", width=0.7, label="ridge term")
    ax.bar(x, et, bottom=np.where(np.sign(et) == np.sign(rt), rt, 0), color="tab:brown", width=0.7,
           label="EF term")
    ax.scatter(x, ic + rt + et, color="k", marker="_", s=250, lw=2.5, zorder=4, label="fitted (incl. intercept)")
    ax.scatter(x, [d.loc[r, "actual"] for r in rows], color="r", marker="o", s=40, zorder=5, label="actual")
    ax.axhline(0, color="0.6", lw=0.8)
    ax.set_xticks(x, [("ERA5" if g == "ERA5" else f"{labels[g][:4]} {m:02d}") for g, m in rows], rotation=90,
                  fontsize="x-small")
    ax.set_ylabel("27 Jun-4 Jul T2m anomaly (K)")
    ax.set_title(f"out-of-sample fit without 2012 ({cset} coefficients)", fontsize="medium")
    ax.legend(frameon=False, fontsize="x-small", ncol=2)


def plot_regression_terms(pred, tab, labels, *, title: str):
    fig, axes = plt.subplots(1, 2, figsize=(22, 5.5), sharey=True)
    order = _row_order(tab)
    for ax, cset in zip(axes, ("own", "common")):
        _draw_terms(ax, pred, order, labels, cset)
    fig.suptitle(title)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    return fig


def plot_integrated(cfg, tab, labs, tr, ev, ref, comp, band, pred, labels, *, title: str):
    """The integrated 2012 diagnosis: (a-d) member-by-day event days, T2m, eddy ridge, EF (same rows); (e) onset
    lag against warming error; (f) T2m under the three alignments with the other years' matched band; (g) the
    out-of-sample ridge and EF terms, fitted and actual T2m."""
    fig = plt.figure(figsize=(26, 17))
    gs = GridSpec(2, 4, figure=fig, height_ratios=[1.25, 1], hspace=0.22, wspace=0.18, top=0.95, bottom=0.07,
                  left=0.05, right=0.98)
    top = [fig.add_subplot(gs[0, 0])]
    top += [fig.add_subplot(gs[0, k], sharey=top[0]) for k in (1, 2, 3)]
    order = _row_order(tab)
    _draw_heatmaps(top, cfg, labs, tr, ev, order, ref, labels)
    bottom = [fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1]), fig.add_subplot(gs[1, 2:])]
    _draw_lag_scatter(bottom[0], cfg, tab, ref, labels)
    _draw_alignment(bottom[1], comp, band)
    bottom[1].set_title("T2m under three alignments (sources pooled)", fontsize="medium")
    _draw_terms(bottom[2], pred, order, labels, "own")
    for k, ax in enumerate(top + bottom):
        ax.text(-0.02, 1.02, f"({'abcdefg'[k]})", transform=ax.transAxes, fontweight="bold", va="bottom", ha="right")
    fig.suptitle(title, y=0.995)
    return fig
