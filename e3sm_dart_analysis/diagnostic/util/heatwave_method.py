"""Method and verification target of ``jupyter/s2s_heatwave_history`` (notebook 01; seasonal skill in 14, 2012 in 30).

From a 1 May start, June-July is a 1-3-month lead: the forecastable quantity is the heat wave statistics of the
season (HWN, HWF), verified from the ensemble distribution over 1980-2018, not the calendar dates of individual
events. Onset dates serve as an anchor for compositing processes (10-12, 20-23) and are verified only against chance (24).

* ``detection_examples``: the detection, step by step, on ERA5 example years and on one member of the target year
  (raw temperature, leave-one-year-out climatology and percentile, exceedance, the runs kept and the counted onsets);
* ``seasonal_counts`` and ``criteria_*``: HWN and HWF per season under the main event rules and one-at-a-time
  changes of the percentile, the minimum duration and the temperature (CTX90 / CTM90 / CTN90);
* ``threshold_choice``: the five aspects with the model events detected on each threshold reference (own-climate,
  primary; ERA5's percentile on raw model temperature), the basis of the decision in notebook 01;
* ``seasonal_skill`` and ``seasonal_rank``: skill of the ensemble HWN / HWF over the years (ACC, detrended ACC, MSSS,
  CRPSS, ROC area for an upper-tercile season) and every year's place in the ensemble (2012 among them).
"""
from __future__ import annotations

import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from util.heatwave_case import runs
from util.heatwave_history import (ASPECTS, COLORS, _box_colors, PRIMARY_THRESHOLD, lead_label, THRESHOLD_LABELS, THRESHOLD_MODES, THRESHOLD_SHORT, _line, _lw, _marker,
                                   _panel_grid, _patch, _shared_legend, _style_panel, temperature_name, _boot_years, _crps_ens,
                                   _detrend, _mmdd_index, _roc_area, aspect_summary, calendar_days,
                                   heatwave_aspects, loyo_mean, loyo_quantile)

SEASON_STATS = {"HWF": "HWF: heat-wave days in June-July", "HWN": "HWN: heat waves in June-July"}
SKILL_SCORES = ("ACC", "ACC detrended", "MSSS", "CRPSS", "ROC area (upper tercile)")


def _window(cfg) -> tuple[int, int]:
    return _mmdd_index(cfg, cfg.search_window[0]), _mmdd_index(cfg, cfg.search_window[1])


def _season(anom: np.ndarray, thr: np.ndarray, k_lo: int, k_hi: int, min_days: int) -> tuple[float, float]:
    """(day,) -> (HWN, HWF): the runs of at least ``min_days`` days above ``thr`` with onset in [k_lo, k_hi] (the
    rule of ``event_metrics``); NaN for a missing series."""
    if not np.isfinite(anom).any():
        return np.nan, np.nan
    n = f = 0
    for a, b in runs(np.isfinite(anom) & (anom > thr)):
        if b - a + 1 >= min_days and k_lo <= a <= k_hi:
            n, f = n + 1, f + b - a + 1
    return n, f


def _flags(t: np.ndarray, thr: np.ndarray, k_lo: int, k_hi: int, min_days: int) -> tuple[np.ndarray, np.ndarray]:
    """(day,) -> event class (0 none, 1 run with onset outside the search window, 2 counted) and onset flag."""
    cls, onset = np.zeros(t.size, int), np.zeros(t.size, bool)
    for a, b in runs(np.isfinite(t) & (t > thr)):
        if b - a + 1 >= min_days:
            counted = k_lo <= a <= k_hi
            cls[a:b + 1] = 2 if counted else 1
            onset[a] = counted
    return cls, onset


# ---------------------------------------------------------------------------
# The detection, step by step
# ---------------------------------------------------------------------------
def detection_examples(cfg, model: dict, obs: xr.Dataset, ref: xr.Dataset, years, member: int = 0,
                       model_year: int | None = None) -> pd.DataFrame:
    """One row per (group, year, member, day): raw temperature ``t``, the leave-one-year-out climatology ``clim``
    and percentile ``thr`` of the series (model: its own lead-dependent ones), ``thr_era5`` (ERA5's percentile),
    ``exceed``, ``event`` (0 none, 1 run of >= ``min_event_days`` with onset outside ``search_window``, 2 counted),
    ``onset`` and, for the model, ``event_era5`` (the same with ERA5's percentile on the raw temperature). ERA5 for
    each of ``years``; ``member`` of every source for ``model_year`` (default the target year)."""
    k_lo, k_hi = _window(cfg)
    days = calendar_days(cfg)
    y0 = int(cfg.years[0])
    rows = []

    def add(group, year, mem, t, clim, thr, thr_era5):
        cls, onset = _flags(t, thr, k_lo, k_hi, cfg.min_event_days)
        cls_e, _ = _flags(t, thr_era5, k_lo, k_hi, cfg.min_event_days)
        rows.append(pd.DataFrame(dict(group=group, year=int(year), member=mem, day=np.arange(1, t.size + 1),
                                      date=days.strftime("%m-%d"), t=t, clim=clim, thr=thr, thr_era5=thr_era5,
                                      exceed=(t > thr).astype(int), event=cls, onset=onset.astype(int),
                                      event_era5=cls_e)))

    for y in years:
        i = int(y) - y0
        thr = ref["obs_thr_TREFHT"].values[i]
        add("ERA5", y, -1, obs["TREFHT"].values[i], ref["obs_clim_TREFHT"].values[i], thr, thr)
    my = int(cfg.target_year if model_year is None else model_year)
    i = my - y0
    for s in model:
        r = ref.sel(source=s)
        add(s, my, member, model[s]["TREFHT"].values[i, member], r["model_clim_TREFHT"].values[i],
            r["model_thr_TREFHT"].values[i], ref["obs_thr_TREFHT"].values[i])
    return pd.concat(rows, ignore_index=True)


# ---------------------------------------------------------------------------
# Seasonal statistics under the event rules and their changes
# ---------------------------------------------------------------------------
def seasonal_counts(cfg, t_model: dict, t_obs: np.ndarray, *, percentile: float, min_days: int) -> pd.DataFrame:
    """HWN and HWF per season: ERA5 (``observed`` threshold) and every source with its own leave-one-year-out
    lead-dependent climatology and percentile (``model`` threshold, drift removed). ``t_obs`` (year, day),
    ``t_model`` {source: (year, member, day)}, raw temperature of the definition."""
    h, (k_lo, k_hi) = cfg.half_window, _window(cfg)
    years = np.arange(int(cfg.years[0]), int(cfg.years[1]) + 1)
    rows = []
    clim = loyo_mean(t_obs, h)
    a, th = t_obs - clim, loyo_quantile(t_obs, percentile, h) - clim
    for i, y in enumerate(years):
        n, f = _season(a[i], th[i], k_lo, k_hi, min_days)
        rows.append(dict(group="ERA5", threshold="observed", year=int(y), member=-1, HWN=n, HWF=f))
    for s, t in t_model.items():
        clim = loyo_mean(t, h)
        a, th = t - clim[:, None, :], loyo_quantile(t, percentile, h) - clim
        for i, y in enumerate(years):
            for m in range(t.shape[1]):
                n, f = _season(a[i, m], th[i], k_lo, k_hi, min_days)
                rows.append(dict(group=s, threshold="model", year=int(y), member=m, HWN=n, HWF=f))
    return pd.DataFrame(rows)


def criteria_variants(cfg) -> list[dict]:
    """The main event rules and their one-at-a-time changes (``method_percentiles``, ``method_min_days``,
    ``method_definitions``)."""
    main = dict(definition=cfg.heatwave_definition, percentile=float(cfg.percentile), min_days=int(cfg.min_event_days))
    out = [dict(main, change="main")]
    out += [dict(main, percentile=float(q), change=f"{q * 100:.0f}th percentile") for q in cfg.method_percentiles]
    out += [dict(main, min_days=int(n), change=f">= {n} days") for n in cfg.method_min_days]
    out += [dict(main, definition=d, change=d) for d in cfg.method_definitions if d != cfg.heatwave_definition]
    return out


def criteria_seasons(cfg, temps: dict) -> pd.DataFrame:
    """``seasonal_counts`` under every ``criteria_variants`` rule; ``temps`` {definition: (t_model, t_obs)}."""
    out = []
    for v in criteria_variants(cfg):
        t_model, t_obs = temps[v["definition"]]
        d = seasonal_counts(cfg, t_model, t_obs, percentile=v["percentile"], min_days=v["min_days"])
        out.append(d.assign(**v))
    return pd.concat(out, ignore_index=True)


def _matrix(seasons: pd.DataFrame, group: str, stat: str, years: np.ndarray) -> np.ndarray:
    d = seasons[seasons.group == group]
    if group == "ERA5":
        return d.set_index("year")[stat].reindex(years).values.astype("float64")
    return d.pivot(index="year", columns="member", values=stat).reindex(years).values.astype("float64")


def _rank(values: np.ndarray, i: int) -> float:
    """Share of the other entries of ``values`` below entry ``i`` (ties count half)."""
    v, x = np.delete(values, i), values[i]
    v = v[np.isfinite(v)]
    return float(((v < x).sum() + 0.5 * (v == x).sum()) / v.size) if v.size and np.isfinite(x) else np.nan


def seasonal_rank(cfg, seasons: pd.DataFrame, stats=tuple(SEASON_STATS)) -> pd.DataFrame:
    """Per source, statistic and year: ERA5's value, the ensemble mean and spread, ``obs_in_ensemble`` (share of the
    members below ERA5, ties half: where the outcome fell in the forecast distribution), ``forecast_rank`` (share of
    the other years' ensemble means below this year's: how unusual the forecast is), ``era5_rank`` (the same for
    ERA5), ``p_upper`` (share of members above the model's upper tercile of the other years) and ``obs_upper``
    (ERA5 above its upper tercile of the other years), ``p_any`` (share of members with a heat wave)."""
    years = np.arange(int(cfg.years[0]), int(cfg.years[1]) + 1)
    rows = []
    for s in cfg.sources:
        d = seasons[(seasons.group == s) & (seasons.threshold == "model")]
        any_hw = _matrix(d, s, "HWN", years) > 0
        for st in stats:
            o, m = _matrix(seasons, "ERA5", st, years), _matrix(d, s, st, years)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                f = np.nanmean(m, 1)
                for i, y in enumerate(years):
                    mi = m[i][np.isfinite(m[i])]
                    o_q = np.nanquantile(np.delete(o, i), 2 / 3)
                    m_q = np.nanquantile(np.delete(m, i, 0), 2 / 3)
                    rows.append(dict(source=s, stat=st, year=int(y), era5=o[i], ens_mean=f[i],
                                     ens_p10=np.quantile(mi, 0.1) if mi.size else np.nan,
                                     ens_p90=np.quantile(mi, 0.9) if mi.size else np.nan,
                                     ens_min=mi.min() if mi.size else np.nan, ens_max=mi.max() if mi.size else np.nan,
                                     n_members=int(mi.size),
                                     obs_in_ensemble=float(((mi < o[i]).sum() + 0.5 * (mi == o[i]).sum()) / mi.size)
                                     if mi.size and np.isfinite(o[i]) else np.nan,
                                     forecast_rank=_rank(f, i), era5_rank=_rank(o, i),
                                     p_upper=float((mi > m_q).mean()) if mi.size else np.nan,
                                     obs_upper=float(o[i] > o_q) if np.isfinite(o[i]) else np.nan,
                                     p_any=float(any_hw[i][np.isfinite(m[i])].mean()) if mi.size else np.nan))
    return pd.DataFrame(rows)


def seasonal_skill(cfg, seasons: pd.DataFrame, stats=tuple(SEASON_STATS)) -> pd.DataFrame:
    """Skill of the seasonal statistics over the years, per source (model threshold): ACC of the ensemble mean
    against ERA5, the same with the linear trend removed from both, MSSS against ERA5's leave-one-year-out mean,
    CRPSS of the members against ERA5's other years, and the ROC area of ``p_upper`` for an upper-tercile season
    (``seasonal_rank``). Year-cluster 5-95 % intervals."""
    years = np.arange(int(cfg.years[0]), int(cfg.years[1]) + 1)
    yf = years.astype("float64")
    by = _boot_years(years, cfg.n_boot)
    yidx = {y: i for i, y in enumerate(years)}
    rk = seasonal_rank(cfg, seasons, stats)
    rows = []
    for s in cfg.sources:
        d = seasons[(seasons.group == s) & (seasons.threshold == "model")]
        for st in stats:
            o, m = _matrix(seasons, "ERA5", st, years), _matrix(d, s, st, years)
            r = rk[(rk.source == s) & (rk.stat == st)].set_index("year").reindex(years)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                f = np.nanmean(m, 1)
            clim = np.array([np.nanmean(np.delete(o, i)) for i in range(o.size)])
            fs = np.array([_crps_ens(m[i], o[i]) for i in range(o.size)])
            cs = np.array([_crps_ens(np.delete(o, i), o[i]) for i in range(o.size)])
            f_dt, o_dt = _detrend(f, yf), _detrend(o, yf)

            def scores(ii):
                ii = np.asarray(ii)
                ok = ii[np.isfinite(f[ii]) & np.isfinite(o[ii])]
                with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    cc = (lambda a, b: float(np.corrcoef(a, b)[0, 1]) if ok.size > 2 and np.std(a) > 0 and np.std(b) > 0
                          else np.nan)
                    return {"ACC": cc(f[ok], o[ok]), "ACC detrended": cc(f_dt[ok], o_dt[ok]),
                            "MSSS": 1 - np.nanmean((f[ok] - o[ok]) ** 2) / np.nanmean((clim[ok] - o[ok]) ** 2),
                            "CRPSS": 1 - np.nanmean(fs[ok]) / np.nanmean(cs[ok]),
                            "ROC area (upper tercile)": _roc_area(r.p_upper.values[ok], r.obs_upper.values[ok])}

            est = scores(np.arange(years.size))
            boot = [scores([yidx[y] for y in ys]) for ys in by]
            for sc, v in est.items():
                bv = np.array([b[sc] for b in boot], dtype="float64")
                ok = np.isfinite(bv)
                rows.append(dict(source=s, stat=st, score=sc, value=v,
                                 lo=float(np.quantile(bv[ok], 0.05)) if ok.any() else np.nan,
                                 hi=float(np.quantile(bv[ok], 0.95)) if ok.any() else np.nan,
                                 era5_mean=float(np.nanmean(o)), model_mean=float(np.nanmean(f))))
    return pd.DataFrame(rows)


def criteria_summary(cfg, seasons: pd.DataFrame) -> pd.DataFrame:
    """One row per rule change (``criteria_seasons``) and group: ERA5's mean HWN / HWF, the share of summers with a
    heat wave, the rank correlation of its year-by-year HWF with the main rule's (are the same summers the heat wave
    summers?), the target year's HWF and its rank (1 = most heat-wave days); per source the mean HWN / HWF, the HWF
    ratio to ERA5, the HWF and HWN skill (``seasonal_skill``) and the target year's ``obs_in_ensemble`` and
    ``forecast_rank`` for HWF."""
    years = np.arange(int(cfg.years[0]), int(cfg.years[1]) + 1)
    ty = int(cfg.target_year)
    main = _matrix(seasons[seasons.change == "main"], "ERA5", "HWF", years)
    rows = []
    for change, sv in seasons.groupby("change", sort=False):
        o = {st: _matrix(sv, "ERA5", st, years) for st in SEASON_STATS}
        info = dict(change=change, definition=sv.definition.iloc[0], percentile=sv.percentile.iloc[0],
                    min_days=sv.min_days.iloc[0])
        i = ty - int(cfg.years[0])
        rows.append(dict(info, group="ERA5", mean_HWN=np.nanmean(o["HWN"]), mean_HWF=np.nanmean(o["HWF"]),
                         share_with_heatwave=float(np.nanmean(o["HWN"] > 0)),
                         hwf_rank_corr_with_main=float(pd.Series(o["HWF"]).corr(pd.Series(main), method="spearman")),
                         target_HWF=o["HWF"][i], target_HWF_rank=int((o["HWF"] > o["HWF"][i]).sum() + 1)))
        sk = seasonal_skill(cfg, sv)
        rk = seasonal_rank(cfg, sv, ("HWF",))
        for s in cfg.sources:
            d = sv[(sv.group == s) & (sv.threshold == "model")]
            row = dict(info, group=s, mean_HWN=d.HWN.mean(), mean_HWF=d.HWF.mean(),
                       share_with_heatwave=float((d.HWN > 0).mean()), hwf_ratio=d.HWF.mean() / np.nanmean(o["HWF"]))
            for st in SEASON_STATS:
                for sc in ("ACC", "CRPSS", "ROC area (upper tercile)"):
                    k = sk[(sk.source == s) & (sk.stat == st) & (sk.score == sc)].iloc[0]
                    tag = sc.split(" ")[0]
                    row.update({f"{st}_{tag}": k.value, f"{st}_{tag}_lo": k.lo, f"{st}_{tag}_hi": k.hi})
            t = rk[(rk.source == s) & (rk.year == ty)].iloc[0]
            row.update(target_obs_in_ensemble=t.obs_in_ensemble, target_forecast_rank=t.forecast_rank,
                       target_p_upper=t.p_upper)
            rows.append(row)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------
def _to_c(x):
    return x - 273.15 if np.nanmean(x) > 200 else x


def _detection_panel(ax, cfg, d: pd.DataFrame, *, era5_threshold: bool = False):
    x, t = d.day.values, _to_c(d.t.values)
    clim, thr = _to_c(d.clim.values), _to_c(d.thr.values)
    k_lo, k_hi = _window(cfg)
    ax.axvspan(k_lo + 0.5, k_hi + 1.5, color="0.93", zorder=0)
    for cls, color in ((1, "0.7"), (2, "gold")):
        for a, b in runs(d.event.values == cls):
            ax.axvspan(x[a] - 0.5, x[b] + 0.5, color=color, alpha=0.55, zorder=1, lw=0)
    ax.fill_between(x, thr, t, where=t > thr, color="tab:red", alpha=0.35, interpolate=True, zorder=2, lw=0)
    ax.plot(x, t, "k-", lw=_lw(1.6), zorder=3)
    ax.plot(x, clim, "-", color="tab:blue", lw=_lw(1.6), zorder=3)
    ax.plot(x, thr, "--", color="tab:red", lw=_lw(1.8), zorder=3)
    if era5_threshold:
        ax.plot(x, _to_c(d.thr_era5.values), ":", color="k", lw=_lw(2.0), zorder=3)
        lo = np.nanmin(np.r_[t, clim]) - 0.5
        for a, b in runs(d.event_era5.values > 0):
            ax.plot([x[a] - 0.5, x[b] + 0.5], [lo, lo], "-", color="k", lw=_lw(6), solid_capstyle="butt", zorder=4)
    on = d.onset.values.astype(bool)
    ax.plot(x[on], t[on], "^", color="tab:red", mec="k", ms=11 * _lw(1.0), mew=_lw(1.0), zorder=5)
    ax.set_xlim(x[0] - 0.5, x[-1] + 0.5)


def _detection_handles(cfg, *, era5_threshold: bool = False) -> list:
    h = [_line("k", "daily temperature", lw=1.6), _line("tab:blue", "leave-one-year-out climatology", lw=1.6),
         _line("tab:red", f"{cfg.percentile * 100:.0f}th percentile", ls="--", lw=1.8)]
    if era5_threshold:
        h.append(_line("k", "ERA5 percentile", ls=":", lw=2.0))
    h += [_patch((1.0, 0.39, 0.28, 0.35), "above the percentile"),
          _patch((1.0, 0.84, 0.0, 0.55), f"heat wave (>= {cfg.min_event_days} days), counted"),
          _patch((0.7, 0.7, 0.7, 0.55), "heat wave, onset outside the window"),
          _patch("0.93", "onset window"),
          _marker("^", "tab:red", "counted onset", mfc="tab:red")]
    if era5_threshold:
        h.append(_line("k", "event on the ERA5 threshold", lw=6, solid_capstyle="butt"))
    return h


def plot_detection(cfg, ex: pd.DataFrame, labels: dict, *, title=None, figsize=None):
    """The detection on the ERA5 example years (2 columns, one panel per year): raw temperature, LOYO climatology and
    percentile, the exceedance (red), the runs of >= ``min_event_days`` (gold: counted, onset in ``search_window``
    (light grey band); grey: onset outside) and the counted onsets; one legend below."""
    e = ex[ex.group == "ERA5"]
    years = list(dict.fromkeys(e.year))
    ncol = 2
    nrow = int(np.ceil(len(years) / ncol))
    fig, axes = _panel_grid(nrow, ncol, figsize=figsize, sharey=True)
    for k, y in enumerate(years):
        ax = axes.flat[k]
        d = e[e.year == y]
        _detection_panel(ax, cfg, d)
        n, f = int(d.onset.sum()), int((d.event == 2).sum())
        _style_panel(ax, cfg, f"({chr(97 + k)}) ERA5 {y}: HWN {n}, HWF {f} days", "°C" if k % ncol == 0 else "")
    for ax in axes.flat[len(years):]:
        ax.set_visible(False)
    _shared_legend(fig, _detection_handles(cfg), title)
    return fig


def plot_two_thresholds(cfg, ex: pd.DataFrame, labels: dict, *, year: int | None = None, title=None, figsize=None):
    """One member of every source in the target year, and ERA5 (one panel each, stacked): detection with the model's
    own threshold (primary; gold runs, onset triangles) and with ERA5's percentile on the raw temperature (black
    dotted line, black bars at the bottom). ``year``: default the target year."""
    year = int(cfg.target_year if year is None else year)
    groups = ["ERA5"] + [g for g in dict.fromkeys(ex.group) if g != "ERA5"]
    fig, axes = _panel_grid(len(groups), 1, figsize=figsize, sharey=True, panel_width=14.0, aspect=0.22)
    for k, (ax, g) in enumerate(zip(axes[:, 0], groups)):
        d = ex[(ex.group == g) & (ex.year == year)]
        _detection_panel(ax, cfg, d, era5_threshold=g != "ERA5")
        n, f = int(d.onset.sum()), int((d.event == 2).sum())
        name = "ERA5" if g == "ERA5" else f"{labels.get(g, g)}, member {int(d.member.iloc[0])}"
        _style_panel(ax, cfg, f"({chr(97 + k)}) {name} {year}: HWN {n}, HWF {f} days", "°C")
    _shared_legend(fig, _detection_handles(cfg, era5_threshold=True), title)
    return fig


def plot_era5_catalogue(cfg, events: pd.DataFrame, seasons: pd.DataFrame, *, title=None, figsize=None):
    """ERA5 heat waves 1980-2018, one row per year, coloured alike in both panels (gold: the target year; red: the
    other ``method_years``; grey: every other summer; the target-year row shaded). (a) every event with onset in
    ``search_window``, from onset to end, on the onset window's dates; (b) the June-July total of heat-wave days (HWF),
    one segment per event (HWN = number of segments), total at the bar, and the mean HWF (dashed)."""
    from util.fcst_init_plotting import fs
    from util.heatwave_history import _date_ticks
    years = np.arange(int(cfg.years[0]), int(cfg.years[1]) + 1)
    e = events[events.group == "ERA5"]
    if "change" in seasons:
        seasons = seasons[seasons.change == "main"]
    s = seasons[seasons.group == "ERA5"].set_index("year").reindex(years)
    ty, red, grey = cfg.target_year, "#d62728", "0.62"
    examples = [y for y in cfg.method_years if y != ty]
    color = {y: "gold" if y == ty else (red if y in examples else grey) for y in years}
    fig, axes = _panel_grid(1, 2, figsize=figsize, sharex=False, sharey=True, aspect=1.0, panel_width=8.0,
                            width_ratios=(1.6, 1.0))
    ax, bx = axes[0]
    for a in (ax, bx):
        a.axhspan(ty - 0.5, ty + 0.5, color="#fff3b0", zorder=0)
    for r in e.itertuples():
        ax.barh(r.year, r.days, left=r.onset_index + 0.5, height=0.72, color=color[r.year], edgecolor="k",
                lw=_lw(0.6), zorder=2)
    k_lo, _ = _window(cfg)
    ax.set_xlim(k_lo + 0.5, cfg.n_days + 0.5)
    _style_panel(ax, cfg, "(a) ERA5 heat waves, onset to end", "", dates=False, grid="x")
    _date_ticks(ax, cfg, every=("06-01", "06-16", "07-01", "07-16", "07-31"))
    for y in years:                                   # one segment per event: the bar is the June-July total
        left = 0.0
        for r in e[e.year == y].sort_values("onset_index").itertuples():
            bx.barh(y, r.days, left=left, height=0.72, color=color[y], edgecolor="k", lw=_lw(0.6), zorder=2)
            left += r.days
        if left > 0:
            bx.text(left + 0.5, y, f"{left:.0f}", va="center", fontsize=fs("tick") * 0.75, zorder=3)
    mean = float(np.nanmean(s.HWF.values))
    bx.axvline(mean, color="k", ls="--", lw=_lw(1.2), zorder=1)
    bx.set_xlim(0, np.nanmax(s.HWF.values) * 1.15)
    _style_panel(bx, cfg, "(b) Total heat-wave days, June-July", dates=False,
                 xlabel="HWF (days); one segment per event", grid="x")
    ax.set_yticks(years, [str(y) for y in years], fontsize=fs("tick") * 0.7)
    for lab in ax.get_yticklabels():
        y = int(lab.get_text())
        if y == ty or y in examples:
            lab.set_color("#8a6d00" if y == ty else red)
            lab.set_fontweight("bold")
    ax.set_ylim(years[0] - 0.6, years[-1] + 0.6)
    ax.invert_yaxis()
    _shared_legend(fig, [_patch("gold", f"{ty}"), _patch(red, "example heat summers (" + ", ".join(map(str, examples))
                                                          + ")"), _patch(grey, "other summers"),
                         _line("k", f"mean HWF ({mean:.1f} days)", ls="--", lw=1.2)], title)
    return fig


# ---------------------------------------------------------------------------
# The target year in context (after McKinnon et al. 2016, Fig. 1): peak-day maps, the season, every year
# ---------------------------------------------------------------------------
def event_peak_maps(cfg, events: pd.DataFrame, obs_grid: xr.Dataset, lref: xr.Dataset, model_grids: dict,
                    year: int | None = None) -> xr.Dataset:
    """At the peak day of every counted ERA5 event of the target year (onset order), every analysed cell
    (``lref``: the local reference of ``heatwave_local``): ``anomaly``, the Tmax anomaly against the cell's
    leave-one-year-out calendar-day climatology (ERA5) or lead-day climatology (each source, its own; member mean),
    and ``exceed``, the share above the cell's own ``percentile`` threshold (ERA5 0 or 1; each source the share of
    members). (group, event, cell); ``heatwave_local.to_map`` puts the cells on the map grid. ``year``: default the
    target year."""
    from util.heatwave_local import _flat
    ty = int(cfg.target_year if year is None else year)
    e = events[(events.group == "ERA5") & (events.year == ty)].sort_values("onset_index")
    i = int(np.nonzero(lref.year.values == ty)[0][0])
    f = lref.cell_flat.values
    days = calendar_days(cfg)
    groups = ["ERA5"] + list(model_grids)
    anom = np.full((len(groups), len(e), f.size), np.nan)
    exc = np.full_like(anom, np.nan)
    for j, kp in enumerate(e.peak_index.astype(int)):
        t = _flat(obs_grid["T"].values[i, kp].astype("float64")[None], f)[0]
        anom[0, j] = t - lref.obs_clim.values[i, kp]
        exc[0, j] = t > lref.obs_thr.values[i, kp]
        for g, s in enumerate(model_grids, start=1):
            r = lref.sel(source=s)
            yi = int(np.nonzero(model_grids[s].year.values == ty)[0][0])
            t = _flat(model_grids[s]["T"].values[yi, :, kp].astype("float64"), f)           # (member, cell)
            ok = np.isfinite(t).all(1)
            anom[g, j] = np.nanmean(t[ok] - r.model_clim.values[i, kp], 0)
            exc[g, j] = np.mean(t[ok] > r.model_thr.values[i, kp], 0)
    return xr.Dataset({"anomaly": (("group", "event", "cell"), anom, dict(units="K")),
                       "exceed": (("group", "event", "cell"), exc)},
                      coords=dict(group=groups, event=np.arange(1, len(e) + 1), cell=lref.cell.values,
                                  onset=("event", np.array([str(o) for o in e.onset], dtype="U5")),
                                  days=("event", e.days.values.astype(int)),
                                  peak_index=("event", e.peak_index.values.astype(int)),
                                  peak_date=("event", np.array([days[int(k)].strftime("%m-%d") for k in e.peak_index],
                                                               dtype="U5")),
                                  peak_anomaly=("event", e.peak_anomaly.values.astype(float))),
                      attrs=dict(year=ty, note="ERA5 event peak days; anomaly: ERA5 against its LOYO calendar-day "
                                               "climatology, each source the member mean against its own LOYO "
                                               "lead-day climatology; exceed: share above the cell's own LOYO "
                                               "percentile threshold (ERA5 0/1, sources share of members)"))


def _composite(cfg, picks: dict, obs_grid: xr.Dataset, lref: xr.Dataset, model_grids: dict, note: str) -> xr.Dataset:
    """Mean Tmax anomaly and share above the own ``percentile`` threshold of every analysed cell over ``picks``
    {group: (year index, member, day index) arrays}; ERA5 against its leave-one-year-out calendar-day reference, each
    source against its own lead-dependent one. (group, cell) and the sample size ``n``."""
    from util.heatwave_local import _flat
    f = lref.cell_flat.values
    groups = list(picks)
    anom = np.full((len(groups), f.size), np.nan)
    exc = np.full_like(anom, np.nan)
    n = np.zeros(len(groups), int)
    for g, name in enumerate(groups):
        yi, mi, ki = (np.asarray(x, int) for x in picks[name])
        if name == "ERA5":
            t = _flat(obs_grid["T"].values[yi, ki].astype("float64"), f)
            clim, thr = lref.obs_clim.values[yi, ki], lref.obs_thr.values[yi, ki]
        else:
            t = _flat(model_grids[name]["T"].values[yi, mi, ki].astype("float64"), f)
            rr = lref.sel(source=name)
            clim, thr = rr.model_clim.values[yi, ki], rr.model_thr.values[yi, ki]
        ok = np.isfinite(t).any(1)
        n[g] = int(ok.sum())
        if n[g]:
            anom[g] = np.nanmean(t[ok] - clim[ok], 0)
            exc[g] = np.mean(t[ok] > thr[ok], 0)
    return xr.Dataset({"anomaly": (("group", "cell"), anom, dict(units="K")), "exceed": (("group", "cell"), exc),
                       "n": ("group", n)}, coords=dict(group=groups, cell=lref.cell.values), attrs=dict(note=note))


def event_composite_maps(cfg, events: pd.DataFrame, obs_grid: xr.Dataset, lref: xr.Dataset,
                         model_grids: dict) -> xr.Dataset:
    """Each system's heat waves on the map, composited over its own events: ERA5 over every ERA5 event (onset in
    ``search_window``), each source over every event of every member and year with its own threshold, each at its
    peak day (the day of the highest regional anomaly). No forecast is matched to an observed date: this compares
    how the heat waves of each system look, not whether they were predicted (``_composite``)."""
    y0 = int(lref.year.values[0])
    picks = {}
    for name in ["ERA5"] + list(model_grids):
        ev = events[(events.group == "ERA5")] if name == "ERA5" else \
            events[(events.group == name) & (events.threshold == PRIMARY_THRESHOLD)]
        picks[name] = (ev.year.values - y0, np.maximum(ev.member.values, 0), ev.peak_index.values)
    return _composite(cfg, picks, obs_grid, lref, model_grids,
                      "peak day of every own event (ERA5: observed threshold; sources: own threshold, all members)")


def hot_day_composite_maps(cfg, an: dict, obs_grid: xr.Dataset, lref: xr.Dataset, model_grids: dict) -> xr.Dataset:
    """Each system's central-U.S. hot days on the map: every day of the onset window on which the regional-mean Tmax
    anomaly is above its own 90th-percentile threshold anomaly (ERA5: ERA5's; each source: its own lead-dependent,
    every member), composited (``_composite``). No forecast is matched to an observed date."""
    k_lo, k_hi = _window(cfg)
    picks = {}
    o = an["obs"]["TREFHT"] > an["thr_obs"]
    o[:, :k_lo] = o[:, k_hi + 1:] = False
    yi, ki = np.nonzero(o)
    picks["ERA5"] = (yi, np.zeros_like(yi), ki)
    for s in model_grids:
        m = an[s]["TREFHT"] > an[(s, "thr_model")][:, None, :]
        m[:, :, :k_lo] = m[:, :, k_hi + 1:] = False
        picks[s] = np.nonzero(m)
    return _composite(cfg, picks, obs_grid, lref, model_grids,
                      "every central-U.S. hot day of 1 Jun-31 Jul (regional Tmax above its own 90th percentile)")


def plot_event_composites(cfg, comp: xr.Dataset, lref: xr.Dataset, labels: dict, *, unit: str = "events",
                          title=None, figsize=None, anom_lim: float = 6.0):
    """Rows: (a) mean Tmax anomaly over the composited days (``event_composite_maps``: the peaks of the system's
    own heat waves; ``hot_day_composite_maps``: its central-U.S. hot days), (b) share of those days on which each
    cell is above its own 90th percentile; columns ERA5 and each source; ``unit`` names the sample, counted per member
    for the sources (each member is one 39-summer realisation, like ERA5). Model panels carry the central-U.S.
    mean and the CONUS pattern correlation with ERA5 (cos-lat weighted)."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    from util.fcst_init_plotting import fs
    from util.heatwave_grid_skill import _states
    from util.heatwave_local import grid_coords, to_map
    groups = list(comp.group.values)
    W = 2 * (8.0 + (fs("tick") * 3.2 + fs("label") * 1.6) / 72) + 0.45
    map_h = (W - 2.4) / len(groups) * 0.6
    fig, axes = plt.subplots(2, len(groups), figsize=figsize or (W, 2 * (map_h + 0.5) + 1.3), squeeze=False,
                             layout="constrained")
    fig.get_layout_engine().set(w_pad=0.04, h_pad=0.04, wspace=0.02, hspace=0.02)
    st = _states()
    lon, lat = grid_coords(lref)
    central = lref.cell_weight.values > 0
    wc = np.cos(np.deg2rad(lref.cell_lat.values))
    cen_map = to_map(lref, central.astype(float))
    rows = (("anomaly", "RdBu_r", (-anom_lim, anom_lim), "Tmax anomaly (K)", "mean anomaly"),
            ("exceed", "YlOrRd", (0.0, 1.0), f"share of {unit} above own 90th pct", "share above"))
    for r, (var, cmap, lim, cblab, short) in enumerate(rows):
        e = comp[var].sel(group="ERA5").values
        for j, g in enumerate(groups):
            ax = axes[r, j]
            v = comp[var].sel(group=g).values
            pc = ax.pcolormesh(lon, lat, to_map(lref, v), cmap=cmap, vmin=lim[0], vmax=lim[1], shading="nearest")
            st.boundary.plot(ax=ax, color="0.55", lw=_lw(0.4))
            ax.contour(lon, lat, np.nan_to_num(cen_map), levels=[0.5], colors="m", linewidths=_lw(1.6))
            ax.set_xlim(-125.5, -66.5)
            ax.set_ylim(24.0, 50.0)
            ax.set_aspect(1.25)
            ax.set_xticks([])
            ax.set_yticks([])
            cm = float((v[central] * wc[central]).sum() / wc[central].sum())
            name = "ERA5" if g == "ERA5" else labels.get(g, g)
            n = int(comp.n.sel(group=g))
            count = f"{n} {unit}" if g == "ERA5" else f"{n / cfg.members:.1f} {unit} per member"
            txt = f"({chr(97 + r)}{j + 1}) {name}, {count}"
            ax.set_title(txt, fontsize=fs("title") * 0.8, loc="left")
            note = f"central U.S. {cm:.2f}" if var == "exceed" else f"central U.S. {cm:+.1f} K"
            if g != "ERA5":
                ok = np.isfinite(v) & np.isfinite(e)
                a, b = v[ok] - np.average(v[ok], weights=wc[ok]), e[ok] - np.average(e[ok], weights=wc[ok])
                rc = float(np.sum(wc[ok] * a * b) / np.sqrt(np.sum(wc[ok] * a * a) * np.sum(wc[ok] * b * b)))
                note += f"\nr with ERA5 {rc:.2f}"
            ax.text(0.02, 0.03, note, transform=ax.transAxes, fontsize=fs("tick") * 0.75, va="bottom",
                    bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=1.5))
        cb = fig.colorbar(pc, ax=axes[r, :], shrink=0.9, pad=0.01, extend="both" if var == "anomaly" else "neither")
        cb.set_label(cblab, fontsize=fs("label") * 0.75)
        cb.ax.tick_params(labelsize=fs("tick") * 0.85)
    _shared_legend(fig, [Line2D([], [], color="m", lw=_lw(2.2), label="central-U.S. region")], title)
    return fig


def _year_colors(cfg) -> dict:
    """Catalogue colours per year: gold the target year, red the other ``method_years``, grey the rest."""
    ty = int(cfg.target_year)
    examples = [y for y in cfg.method_years if y != ty]
    return {y: "gold" if y == ty else ("#d62728" if y in examples else "0.62")
            for y in range(int(cfg.years[0]), int(cfg.years[1]) + 1)}


def plot_event_maps(cfg, maps: xr.Dataset, lref: xr.Dataset, labels: dict, *, title=None, figsize=None,
                    map_lim: float = 10.0, member_share: float = 0.3):
    """The target year's events on the map, after McKinnon et al. (2016, Fig. 1a): one column per counted ERA5 event
    (its peak day), one row per group. Shading: Tmax anomaly (ERA5; each source its member mean against its own
    lead-day climatology). Black outline: ERA5 cells above their own 90th percentile; for a source, cells where at
    least ``member_share`` of the members are (chance: 1 - ``percentile``). Magenta: the central-U.S. region."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    from util.fcst_init_plotting import fs
    from util.heatwave_grid_skill import _states
    from util.heatwave_local import grid_coords, to_map
    groups, nev = list(maps.group.values), int(maps.event.size)
    W = 2 * (8.0 + (fs("tick") * 3.2 + fs("label") * 1.6) / 72) + 0.45
    map_h = (W - 1.6) / nev * 0.6
    fig, axes = plt.subplots(len(groups), nev, figsize=figsize or (W, len(groups) * (map_h + 0.45) + 1.4),
                             squeeze=False, layout="constrained")
    fig.get_layout_engine().set(w_pad=0.04, h_pad=0.04, wspace=0.02, hspace=0.02)
    st = _states()
    lon, lat = grid_coords(lref)
    central = to_map(lref, (lref.cell_weight.values > 0).astype(float))
    for r, g in enumerate(groups):
        for j in range(nev):
            ax = axes[r, j]
            m = maps.sel(group=g).isel(event=j)
            pc = ax.pcolormesh(lon, lat, to_map(lref, m.anomaly.values), cmap="RdBu_r", vmin=-map_lim, vmax=map_lim,
                               shading="nearest")
            st.boundary.plot(ax=ax, color="0.55", lw=_lw(0.4))
            lev = 0.5 if g == "ERA5" else member_share
            ax.contour(lon, lat, np.nan_to_num(to_map(lref, m.exceed.values)), levels=[lev], colors="k",
                       linewidths=_lw(1.4))
            ax.contour(lon, lat, np.nan_to_num(central), levels=[0.5], colors="m", linewidths=_lw(1.6))
            ax.set_xlim(-125.5, -66.5)
            ax.set_ylim(24.0, 50.0)
            ax.set_aspect(1.25)
            ax.set_xticks([])
            ax.set_yticks([])
            d = pd.Timestamp(f"2001-{str(m.peak_date.values)}").strftime("%-d %b")
            if g == "ERA5":
                t = f"({chr(97 + r)}{j + 1}) ERA5, {d} {int(maps.attrs['year'])} ({lead_label(int(m.peak_index) + 1)})"
            else:
                t = f"({chr(97 + r)}{j + 1}) {labels.get(g, g)} mean"
            ax.set_title(t, fontsize=fs("title") * 0.72, loc="left")
    cb = fig.colorbar(pc, ax=axes, shrink=0.6, pad=0.01, extend="both")
    cb.set_label("Tmax anomaly (K)", fontsize=fs("label") * 0.9)
    cb.ax.tick_params(labelsize=fs("tick") * 0.9)
    handles = [Line2D([], [], color="k", lw=_lw(1.4),
                      label=f"above own 90th percentile (ERA5: the cell; E3SM: >= {member_share:.0%} of members, "
                            f"chance {1 - cfg.percentile:.0%})"),
               Line2D([], [], color="m", lw=_lw(2.2), label="central-U.S. region")]
    _shared_legend(fig, handles, title)
    return fig


def plot_year_distributions(cfg, an: dict, labels: dict, *, title=None, figsize=None):
    """Every year's distribution of the daily regional Tmax anomaly in the onset window, after McKinnon et al.
    (2016, Fig. 1b): one panel per group (ERA5 against its own climatology; each source all members pooled, against
    its own lead-day climatology). Black bar: median; dashed: the group's mean threshold anomaly over the window;
    on the model panels the ERA5 median (black diamond). Colours as in the catalogue."""
    from matplotlib.lines import Line2D

    from util.fcst_init_plotting import fs
    y0 = int(cfg.years[0])
    years = np.arange(y0, int(cfg.years[1]) + 1)
    k_lo, k_hi = _window(cfg)
    col = _year_colors(cfg)
    obs = an["obs"]["TREFHT"][:, k_lo:k_hi + 1]
    obs_med = np.nanmedian(obs, 1)
    groups = [("ERA5", obs, an["thr_obs"])] + [(s, an[s]["TREFHT"][:, :, k_lo:k_hi + 1], an[(s, "thr_model")])
                                               for s in cfg.sources]
    fig, axes = _panel_grid(len(groups), 1, figsize=figsize, sharex=True, sharey=True, panel_width=16.0,
                            aspect=0.2, dates=False)
    for r, (g, a, th) in enumerate(groups):
        ax = axes[r, 0]
        data = [x[np.isfinite(x)] for x in (a.reshape(a.shape[0], -1))]
        parts = ax.violinplot(data, positions=years, widths=0.85, showextrema=False, bw_method=0.35)
        for y, body in zip(years, parts["bodies"]):
            body.set_facecolor(col[int(y)])
            body.set_edgecolor("0.25")
            body.set_linewidth(_lw(0.5))
            body.set_alpha(0.85)
        med = np.array([np.median(d) for d in data])
        ax.hlines(med, years - 0.3, years + 0.3, color="k", lw=_lw(2.0), zorder=3)
        if g != "ERA5":
            ax.plot(years, obs_med, "D", mfc="white", mec="k", mew=_lw(1.4), ms=7 * _lw(1.0), zorder=4)
        ax.axhline(float(np.nanmean(th[:, k_lo:k_hi + 1])), color="0.35", ls="--", lw=_lw(1.4), zorder=1)
        name = "ERA5" if g == "ERA5" else f"{labels.get(g, g)} (10 members)"
        _style_panel(ax, cfg, f"({chr(97 + r)}) {name}", "K", zero=True, dates=False, grid="y")
    ax = axes[-1, 0]
    ax.set_xlim(years[0] - 0.8, years[-1] + 0.8)
    ax.set_xticks(years[::2] if years[0] % 2 == 0 else years[1::2])
    ax.tick_params(labelsize=fs("tick"))
    w0 = pd.Timestamp("2001-" + cfg.search_window[0]).strftime("%-d %b")
    w1 = pd.Timestamp("2001-" + cfg.search_window[1]).strftime("%-d %b")
    handles = [_patch("gold", f"{cfg.target_year}"), _patch("#d62728", "example heat summers"),
               _patch("0.62", "other years"), Line2D([], [], color="k", lw=_lw(2.0), label="median"),
               _marker("D", "k", "ERA5 median", mfc="white", ms=7, mew=1.4),
               _line("0.35", "mean 90th-percentile threshold anomaly (own)", ls="--", lw=1.4)]
    _shared_legend(fig, handles, title or None)
    axes[0, 0].text(1.0, 1.02, f"daily central-U.S. Tmax anomaly, {w0}-{w1}", transform=axes[0, 0].transAxes,
                    ha="right", va="bottom", fontsize=fs("title") * 0.9)
    return fig


def year_counts(cfg, seasons: pd.DataFrame, an: dict) -> pd.DataFrame:
    """Per (group, year, member): ``hot_days``, the days of the onset window above that day's own 90th-percentile
    threshold (ERA5: ERA5's; each source: its own lead-dependent one), and ``HWF`` / ``HWN`` of the main rule
    (``seasons``: the main-rule rows of ``criteria_seasons``)."""
    k_lo, k_hi = _window(cfg)
    y0 = int(cfg.years[0])
    rows = []
    o = an["obs"]["TREFHT"][:, k_lo:k_hi + 1] > an["thr_obs"][:, k_lo:k_hi + 1]
    for i in range(o.shape[0]):
        rows.append(dict(group="ERA5", year=y0 + i, member=-1, hot_days=int(o[i].sum())))
    for s in cfg.sources:
        a = an[s]["TREFHT"][:, :, k_lo:k_hi + 1]
        th = an[(s, "thr_model")][:, None, k_lo:k_hi + 1]
        ok = np.isfinite(a).all(2)
        hot = (a > th).sum(2)
        for i in range(a.shape[0]):
            for m in range(a.shape[1]):
                if ok[i, m]:
                    rows.append(dict(group=s, year=y0 + i, member=m, hot_days=int(hot[i, m])))
    out = pd.DataFrame(rows)
    sv = seasons[["group", "year", "member", "HWN", "HWF"]]
    return out.merge(sv, on=["group", "year", "member"], how="left")


def plot_year_counts(cfg, counts: pd.DataFrame, labels: dict, *, stat: str = "hot_days", title=None, figsize=None):
    """Every year's ``stat`` (``hot_days`` or ``HWF``), the companion of ``plot_year_distributions``: (a) ERA5, one
    bar per year; one panel per source with its 10 members per year (box 25-75 %, capped whiskers min-max,
    black bar the median) and the ERA5 value (white diamond). Dashed: the group's mean over the years. Colours as in the
    catalogue."""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Rectangle

    from util.fcst_init_plotting import fs
    years = np.arange(int(cfg.years[0]), int(cfg.years[1]) + 1)
    col = _year_colors(cfg)
    k_lo, k_hi = _window(cfg)
    n_win = k_hi - k_lo + 1
    names = {"hot_days": f"days above the own 90th percentile (of {n_win})", "HWF": "heat-wave days (HWF)"}
    e = counts[counts.group == "ERA5"].set_index("year")[stat].reindex(years)
    groups = ["ERA5"] + list(cfg.sources)
    fig, axes = _panel_grid(len(groups), 1, figsize=figsize, sharex=True, sharey=True, panel_width=16.0,
                            aspect=0.2, dates=False)
    for r, g in enumerate(groups):
        ax = axes[r, 0]
        if g == "ERA5":
            ax.bar(years, e.values, width=0.6, color=[_box_colors(col[int(y)])[0] for y in years],
                   edgecolor=[_box_colors(col[int(y)])[1] for y in years], lw=_lw(1.4), zorder=2)
            mean = float(np.nanmean(e.values))
        else:
            d = counts[counts.group == g]
            for y in years:
                v = d.loc[d.year == y, stat].dropna().values
                if not v.size:
                    continue
                q0, q25, q50, q75, q100 = np.percentile(v, [0, 25, 50, 75, 100])
                fc, ec = _box_colors(col[int(y)])
                ax.vlines(y, q0, q25, color=ec, lw=_lw(1.8), zorder=2)
                ax.vlines(y, q75, q100, color=ec, lw=_lw(1.8), zorder=2)
                ax.hlines([q0, q100], y - 0.18, y + 0.18, color=ec, lw=_lw(1.8), zorder=2)
                ax.add_patch(Rectangle((y - 0.3, q25), 0.6, max(q75 - q25, 0.15), facecolor=fc, edgecolor=ec,
                                       lw=_lw(1.4), zorder=3))
                ax.hlines(q50, y - 0.3, y + 0.3, color="k", lw=_lw(2.6), zorder=4)
            ax.plot(years, e.values, "D", mfc="white", mec="k", mew=_lw(1.4), ms=7 * _lw(1.0), zorder=5)
            mean = float(d[stat].mean())
        ax.axhline(mean, color="0.35", ls="--", lw=_lw(1.4), zorder=1)
        name = "ERA5" if g == "ERA5" else f"{labels.get(g, g)} (10 members)"
        _style_panel(ax, cfg, f"({chr(97 + r)}) {name}", "days", dates=False, grid="y")
        ax.set_ylim(bottom=0)
    ax = axes[-1, 0]
    ax.set_xlim(years[0] - 0.8, years[-1] + 0.8)
    ax.set_xticks(years[::2] if years[0] % 2 == 0 else years[1::2])
    w0 = pd.Timestamp("2001-" + cfg.search_window[0]).strftime("%-d %b")
    w1 = pd.Timestamp("2001-" + cfg.search_window[1]).strftime("%-d %b")
    axes[0, 0].text(1.0, 1.02, f"{names[stat]}, {w0}-{w1}", transform=axes[0, 0].transAxes, ha="right",
                    va="bottom", fontsize=fs("title") * 0.9)
    def _cat(c, label):
        fc, ec = _box_colors(c)
        return _patch(fc, label, edgecolor=ec, lw=_lw(1.4))
    handles = [_cat("gold", f"{cfg.target_year}"), _cat("#d62728", "example heat summers"), _cat("0.62", "other years"),
               _patch("white", "members 25-75 %", edgecolor="0.3", lw=_lw(1.4)),
               Line2D([], [], color="k", lw=_lw(2.6), label="member median"),
               Line2D([], [], color="0.3", lw=_lw(1.8), marker="_", ms=12 * _lw(1.0), mew=_lw(1.8),
                      label="member range (min-max)"),
               _marker("D", "k", "ERA5", mfc="white", ms=7, mew=1.4),
               _line("0.35", "mean over the years", ls="--", lw=1.4)]
    _shared_legend(fig, handles, title)
    return fig


# ---------------------------------------------------------------------------
# Threshold reference: own-climate (primary) against ERA5's percentile on raw model temperature
# ---------------------------------------------------------------------------
def threshold_choice(cfg, events: pd.DataFrame, series: pd.DataFrame, an: dict) -> pd.DataFrame:
    """The five aspects (``aspect_summary``) with ERA5 on its own threshold and every source's events detected on
    the three references: ``model`` (own lead-dependent leave-one-year-out climatology and percentile), ``observed``
    (ERA5's percentile applied to the raw model temperature) and ``obs_height`` (own climatology plus ERA5's
    threshold height: the construction of hind_heatwave_2012). HWM and HWA are anomalies against each series' own
    climatology in both cases; only the event selection differs."""
    asp = heatwave_aspects(cfg, events, series, an, modes=THRESHOLD_MODES)
    return aspect_summary(asp, cfg, modes=THRESHOLD_MODES)


def plot_threshold_choice(cfg, summ: pd.DataFrame, ref: xr.Dataset, labels: dict, *, title=None, figsize=None):
    """(a) the model's Tmax drift against ERA5 by lead (climatology minus ERA5's, mean over years); (b)-(f) each
    aspect's ratio to ERA5 with its year-cluster 5-95 % interval: own-climate threshold (filled circle), ERA5
    threshold on raw model temperature (open circle), own climatology + ERA5 threshold height (open square)."""
    from util.fcst_init_plotting import fs
    styles = {"model": ("o", None), "observed": ("o", "white"), "obs_height": ("s", "white")}
    nm = len(THRESHOLD_MODES)
    npan = 1 + len(ASPECTS)
    ncol = 2
    nrow = int(np.ceil(npan / ncol))
    fig, axes = _panel_grid(nrow, ncol, figsize=figsize, sharex=False, aspect=0.45)
    ax, day = axes.flat[0], np.arange(1, cfg.n_days + 1)
    for s in cfg.sources:
        ax.plot(day, ref["drift_TREFHT"].sel(source=s).mean("year"), color=COLORS[s], lw=_lw(2.2))
    k0, k1 = _window(cfg)
    ax.axvspan(k0 + 1, k1 + 1, color="0.92", zorder=0)
    _style_panel(ax, cfg, f"(a) Model minus ERA5 {temperature_name(cfg)} climatology", "K", zero=True)
    ticks = [THRESHOLD_SHORT[m] for s in cfg.sources for m in THRESHOLD_MODES]
    for k, (a, ax) in enumerate(zip(ASPECTS, axes.flat[1:])):
        for j, s in enumerate(cfg.sources):
            for i, mode in enumerate(THRESHOLD_MODES):
                r = summ[(summ.aspect == a) & (summ.group == s) & (summ.threshold == mode)]
                if r.empty:
                    continue
                r = r.iloc[0]
                marker, mfc = styles[mode]
                ax.errorbar(nm * j + i, r.vs_era5, yerr=[[r.vs_era5 - r.vs_lo], [r.vs_hi - r.vs_era5]], fmt=marker,
                            ms=14 * _lw(1.0), color=COLORS[s], mfc=mfc or COLORS[s], mew=_lw(2.6), capsize=10,
                            elinewidth=_lw(2.6), capthick=_lw(2.6))
        ax.axhline(1, color="k", lw=_lw(1.0))
        ax.set_xticks(range(nm * len(cfg.sources)), ticks, fontsize=fs("tick") * 0.85)
        ax.set_xlim(-0.6, nm * len(cfg.sources) - 0.4)
        for j, s in enumerate(cfg.sources[1:], start=1):
            ax.axvline(nm * j - 0.5, color="0.6", lw=_lw(0.8))
        _style_panel(ax, cfg, f"({chr(98 + k)}) {a}, model / ERA5", "ratio" if (k + 1) % ncol == 0 else "", dates=False,
                     grid="y")
    for ax in axes.flat[npan:]:
        ax.set_visible(False)
    handles = [_line(COLORS[s], labels[s]) for s in cfg.sources]
    handles += [_marker(styles[m][0], "0.3", THRESHOLD_LABELS[m], mfc=styles[m][1], ms=12, mew=2.6)
                for m in THRESHOLD_MODES]
    _shared_legend(fig, handles, title)
    return fig


def _criterion_label(cfg, change: str) -> str:
    """Readable row label of a criterion change (``criteria`` rows)."""
    names = {"CTX90": "daily max", "CTM90": "daily mean", "CTN90": "daily min"}
    if change == "main":
        return f"main ({names.get(cfg.heatwave_definition, cfg.heatwave_definition)})"
    if change.startswith(">= "):
        return "\u2265 " + change[3:]
    if change in names:
        return f"{names[change]} ({change})"
    return change


def plot_criteria(cfg, summ: pd.DataFrame, labels: dict, *, title=None, figsize=None):
    """One row per rule (main on top, shaded), 2 x 2 panels. (a) mean HWF of ERA5 and each source (model threshold);
    (b) rank correlation of ERA5's year-by-year HWF with the main rule's, and the target year's rank; (c) ACC of the
    ensemble-mean HWF with its 5-95 % interval; (d) target year: share of members below ERA5's HWF (filled) and the
    forecast's rank among the years (open)."""
    from util.fcst_init_plotting import fs
    changes = list(dict.fromkeys(summ.change))
    y = np.arange(len(changes))[::-1]
    pos = dict(zip(changes, y))
    srcs = list(cfg.sources)
    off = dict(zip(srcs, np.linspace(-0.17, 0.17, len(srcs))))
    ms, ty = 12 * _lw(1.0), cfg.target_year
    bar = dict(capsize=8, elinewidth=_lw(2.4), capthick=_lw(2.4), mew=_lw(2.4))
    fig, axes = _panel_grid(2, 2, figsize=figsize, sharex=False, sharey=True, aspect=0.09 * len(changes) + 0.1)
    for ax in axes.flat:
        ax.axhspan(pos["main"] - 0.5, pos["main"] + 0.5, color="0.93", zorder=0)
        for yb in y[:-1] - 0.5:
            ax.axhline(yb, color="0.85", lw=_lw(0.6), zorder=0)
    e = summ[summ.group == "ERA5"]
    ax = axes[0, 0]
    ax.plot([e.mean_HWF[e.change == c].iloc[0] for c in changes], [pos[c] for c in changes], "D", color="k",
            ms=ms * 1.05, zorder=4)
    for s in srcs:
        d = summ[summ.group == s].set_index("change")
        ax.plot(d.mean_HWF.reindex(changes), [pos[c] + off[s] for c in changes], "o", color=COLORS[s], ms=ms, zorder=3)
    _style_panel(ax, cfg, "(a) Heat-wave days in June-July", dates=False, xlabel="mean HWF (days)", grid="x")
    ax = axes[0, 1]
    for c in changes:
        r = e[e.change == c].iloc[0]
        rho = float(r.hwf_rank_corr_with_main)
        ax.barh(pos[c], rho, color="0.75", height=0.55, zorder=2)
        ax.text(0.03, pos[c], f"{ty}: rank {int(r.target_HWF_rank)}, {r.target_HWF:.0f} d",
                fontsize=fs("tick") * 0.85, va="center", zorder=3)
        ax.text(rho + 0.02, pos[c], f"{rho:.2f}", fontsize=fs("tick") * 0.85, va="center", zorder=3)
    ax.set_xlim(0, 1.15)
    _style_panel(ax, cfg, "(b) ERA5 summers: agreement with the main rule", dates=False,
                 xlabel="Spearman r of year-to-year HWF", grid="x")
    ax = axes[1, 0]
    for s in srcs:
        d = summ[summ.group == s].set_index("change").reindex(changes)
        yy = np.array([pos[c] + off[s] for c in changes])
        ax.errorbar(d.HWF_ACC, yy, xerr=[d.HWF_ACC - d.HWF_ACC_lo, d.HWF_ACC_hi - d.HWF_ACC], fmt="o", color=COLORS[s],
                    ms=ms, zorder=3, **bar)
    ax.axvline(0, color="k", lw=_lw(1.0))
    _style_panel(ax, cfg, "(c) Skill: ACC of ensemble-mean HWF", dates=False, xlabel="ACC (bar: 5-95 %)", grid="x")
    ax = axes[1, 1]
    for s in srcs:
        d = summ[summ.group == s].set_index("change").reindex(changes)
        yy = np.array([pos[c] + off[s] for c in changes])
        ax.plot(d.target_obs_in_ensemble, yy, "o", color=COLORS[s], ms=ms, zorder=3)
        ax.plot(d.target_forecast_rank, yy, "s", mfc="white", color=COLORS[s], ms=ms, mew=_lw(2.4), zorder=3)
    ax.axvline(0.5, color="0.5", ls="--", lw=_lw(1.0))
    ax.text(0.5, 1.0, " median", transform=ax.get_xaxis_transform(), color="0.4", fontsize=fs("tick") * 0.8,
            va="bottom", ha="center")
    ax.set_xlim(-0.03, 1.07)
    _style_panel(ax, cfg, f"(d) Where {ty} falls", dates=False,
                 xlabel="fraction below (0 = lowest, 1 = highest)", grid="x")
    axes[0, 0].set_yticks(y, [_criterion_label(cfg, c) for c in changes])
    handles = [_marker("D", "k", "ERA5")] + [_marker("o", COLORS[s], labels[s]) for s in srcs]
    handles += [_marker("o", "0.3", f"(d) ERA5 {ty} HWF among the {ty} members"),
                _marker("s", "0.3", f"(d) {ty} ensemble-mean HWF among all years", mfc="white", mew=2.4)]
    _shared_legend(fig, handles, title)
    return fig


def plot_seasonal_forecast(cfg, seasons: pd.DataFrame, rank: pd.DataFrame, skill: pd.DataFrame, labels: dict,
                           stat: str = "HWF", *, title=None, figsize=None):
    """One row per source. Left: every year's members (box 10-90 %, capped whiskers min-max, black line the member
    mean) and ERA5 (diamond); gold: the target year. Right: ensemble mean against ERA5 with the ACC, detrended ACC,
    MSSS, CRPSS and ROC area."""
    from util.fcst_init_plotting import fs
    from util.heatwave_history import _box_colors, _line, _lw, _marker, _panel_grid, _patch, _shared_legend, _style_panel
    years = np.arange(int(cfg.years[0]), int(cfg.years[1]) + 1)
    srcs = list(cfg.sources)
    fig, axes = _panel_grid(len(srcs), 2, figsize=figsize, sharex=False, dates=False, width_ratios=(3, 1),
                            panel_width=9.0, aspect=0.45)
    o = _matrix(seasons, "ERA5", stat, years)
    ymax = float(np.nanmax(o))
    i_t = int(cfg.target_year) - int(cfg.years[0])
    for row, s in enumerate(srcs):
        m = _matrix(seasons[(seasons.group == s) & (seasons.threshold == "model")], s, stat, years)
        ymax = max(ymax, float(np.nanmax(m)))
        ax = axes[row, 0]
        for i, y in enumerate(years):
            mi = m[i][np.isfinite(m[i])]
            if not mi.size:
                continue
            fc, ec = _box_colors("gold" if y == cfg.target_year else COLORS[s])
            q10, q90 = np.quantile(mi, (0.1, 0.9))
            ax.plot([y, y], [mi.min(), q10], "-", color=ec, lw=_lw(1.2), zorder=2)
            ax.plot([y, y], [q90, mi.max()], "-", color=ec, lw=_lw(1.2), zorder=2)
            for v in (mi.min(), mi.max()):
                ax.plot([y - 0.18, y + 0.18], [v, v], "-", color=ec, lw=_lw(1.2), zorder=2)
            ax.add_patch(plt.Rectangle((y - 0.32, q10), 0.64, max(q90 - q10, 0.15), facecolor=fc, edgecolor=ec,
                                       lw=_lw(1.0), zorder=3))
            ax.plot([y - 0.32, y + 0.32], [mi.mean()] * 2, "-", color="k", lw=_lw(2.0), zorder=4)
        ax.plot(years, o, "D", color="k", ms=8 * _lw(1.0), zorder=5)
        ax.set_xlim(years[0] - 0.8, years[-1] + 0.8)
        _style_panel(ax, cfg, f"({chr(97 + 2 * row)}) {labels[s]}: members and ERA5", {"HWF": "HWF (days)", "HWN": "HWN (events)"}.get(stat, stat),
                     dates=False, grid="y")
        bx = axes[row, 1]
        f = np.nanmean(m, 1)
        bx.plot(f, o, "o", color=COLORS[s], ms=8 * _lw(1.0), zorder=3)
        bx.plot(f[i_t], o[i_t], "*", color="gold", mec="k", ms=22 * _lw(1.0), zorder=5)
        bx.annotate(str(cfg.target_year), (f[i_t], o[i_t]), xytext=(0, -16 * _lw(1.0)), textcoords="offset points",
                    ha="center", va="top", fontsize=fs("tick") * 0.8)
        sk = skill[(skill.source == s) & (skill.stat == stat)].set_index("score")
        txt = "\n".join(f"{sc}: {sk.value[sc]:.2f} [{sk.lo[sc]:.2f}, {sk.hi[sc]:.2f}]" for sc in SKILL_SCORES
                        if sc in sk.index)
        bx.text(0.03, 0.97, txt, transform=bx.transAxes, va="top", fontsize=fs("tick") * 0.65,
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=1.5))
        _style_panel(bx, cfg, f"({chr(98 + 2 * row)}) ensemble mean vs ERA5", "ERA5", dates=False,
                     xlabel="ensemble mean")
    for row in range(len(srcs)):
        axes[row, 0].set_ylim(-0.5, ymax * 1.05 + 0.5)
        axes[row, 1].set_ylim(-0.5, ymax * 1.75 + 0.5)       # room for the scores above the points
    axes[-1, 0].set_xlabel("year", fontsize=fs("label"))
    handles = [_marker("D", "k", "ERA5", ms=8)]
    handles += [_patch(_box_colors(COLORS[s])[0], f"{labels[s]} members (10-90 %, whiskers min-max)",
                       edgecolor=_box_colors(COLORS[s])[1]) for s in srcs]
    handles += [_line("k", "member mean", lw=2.0),
                _patch(_box_colors("gold")[0], f"{cfg.target_year}", edgecolor=_box_colors("gold")[1])]
    _shared_legend(fig, handles, title)
    return fig


def plot_rank(cfg, rank: pd.DataFrame, labels: dict, *, title: str, figsize=None):
    """Per statistic: every year's forecast rank (ensemble mean among the years) against ERA5's rank, the target year
    starred, with the share of members below ERA5 in the target year. Upper right: a forecast that stood out in a
    season that did."""
    stats = list(dict.fromkeys(rank.stat))
    fig, axes = plt.subplots(1, len(stats), figsize=figsize or (8 * len(stats), 7), squeeze=False)
    for ax, st in zip(axes[0], stats):
        lines = []
        for s in cfg.sources:
            d = rank[(rank.source == s) & (rank.stat == st)]
            ax.plot(d.forecast_rank, d.era5_rank, "o", color=COLORS[s], alpha=0.6, ms=7, label=labels[s])
            t = d[d.year == cfg.target_year].iloc[0]
            ax.plot(t.forecast_rank, t.era5_rank, "*", color=COLORS[s], mec="k", ms=22, zorder=5)
            lines.append(f"{labels[s]} {cfg.target_year}: forecast rank {t.forecast_rank:.2f}, ERA5 in ensemble "
                         f"{t.obs_in_ensemble:.2f}, P(upper tercile) {t.p_upper:.1f}")
        ax.axvline(0.5, color="0.5", ls="--", lw=1)
        ax.axhline(0.5, color="0.5", ls="--", lw=1)
        ax.set_xlim(-0.03, 1.03)
        ax.set_ylim(-0.03, 1.03)
        ax.set_xlabel("forecast: share of other years' ensemble means below")
        ax.set_ylabel("ERA5: share of other years below")
        ax.set_title(f"{SEASON_STATS[st]}; stars: {cfg.target_year}")
        ax.text(0.02, 0.98, "\n".join(lines), transform=ax.transAxes, va="top", fontsize="x-small")
        ax.grid(alpha=0.3)
        ax.legend(frameon=False, loc="lower right")
    fig.suptitle(title)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    return fig
