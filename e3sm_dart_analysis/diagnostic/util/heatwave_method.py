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
from util.heatwave_history import (ASPECTS, COLORS, THRESHOLD_MODES, THRESHOLD_SHORT, _boot_years, _crps_ens,
                                   _date_ticks, _detrend, _mmdd_index, _roc_area, aspect_summary, calendar_days,
                                   heatwave_aspects, loyo_mean, loyo_quantile)

SEASON_STATS = {"HWF": "HWF: heat-wave days per summer", "HWN": "HWN: heat waves per summer"}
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
def detection_examples(cfg, model: dict, obs: xr.Dataset, ref: xr.Dataset, years, member: int = 0) -> pd.DataFrame:
    """One row per (group, year, member, day): raw temperature ``t``, the leave-one-year-out climatology ``clim``
    and percentile ``thr`` of the series (model: its own lead-dependent ones), ``thr_era5`` (ERA5's percentile),
    ``exceed``, ``event`` (0 none, 1 run of >= ``min_event_days`` with onset outside ``search_window``, 2 counted),
    ``onset`` and, for the model, ``event_era5`` (the same with ERA5's percentile on the raw temperature). ERA5 for
    each of ``years``; ``member`` of every source for the target year."""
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
    i = int(cfg.target_year) - y0
    for s in model:
        r = ref.sel(source=s)
        add(s, cfg.target_year, member, model[s]["TREFHT"].values[i, member], r["model_clim_TREFHT"].values[i],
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
    ax.plot(x, t, "k-", lw=1.4, zorder=3, label="daily temperature")
    ax.plot(x, clim, "-", color="tab:blue", lw=1.2, zorder=3, label="LOYO climatology")
    ax.plot(x, thr, "--", color="tab:red", lw=1.4, zorder=3, label=f"LOYO {cfg.percentile * 100:.0f}th percentile")
    if era5_threshold:
        thr_e = _to_c(d.thr_era5.values)
        ax.plot(x, thr_e, ":", color="k", lw=1.4, zorder=3, label="ERA5 percentile")
        lo = np.nanmin(np.r_[t, clim]) - 0.5
        for a, b in runs(d.event_era5.values > 0):
            ax.plot([x[a] - 0.5, x[b] + 0.5], [lo, lo], "-", color="k", lw=5, solid_capstyle="butt", zorder=4)
    on = d.onset.values.astype(bool)
    ax.plot(x[on], t[on], "^", color="tab:red", mec="k", ms=10, zorder=5, label="counted onset")
    _date_ticks(ax, cfg)
    ax.set_xlim(x[0] - 0.5, x[-1] + 0.5)
    ax.grid(alpha=0.25)


def plot_detection(cfg, ex: pd.DataFrame, labels: dict, *, title: str, figsize=None):
    """The detection on the ERA5 example years (one panel per year): raw temperature, LOYO climatology and percentile,
    the exceedance (red), the runs of >= ``min_event_days`` (gold: counted, onset in ``search_window`` (light grey
    band); grey: onset outside) and the counted onsets."""
    e = ex[ex.group == "ERA5"]
    years = list(dict.fromkeys(e.year))
    ncol = 2
    nrow = int(np.ceil(len(years) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=figsize or (20, 4.6 * nrow), squeeze=False, sharex=True)
    for k, y in enumerate(years):
        ax = axes.flat[k]
        d = e[e.year == y]
        _detection_panel(ax, cfg, d)
        n, f = int(d.onset.sum()), int((d.event == 2).sum())
        ax.set_title(f"ERA5 {y}: HWN {n}, HWF {f} days")
        ax.set_ylabel("temperature (°C)")
    for ax in axes.flat[len(years):]:
        ax.set_visible(False)
    axes.flat[0].legend(frameon=False, fontsize="small", loc="lower right", ncol=2)
    fig.suptitle(title)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    return fig


def plot_two_thresholds(cfg, ex: pd.DataFrame, labels: dict, *, title: str, figsize=None):
    """One member of every source in the target year, and ERA5: detection with the model's own threshold (primary;
    gold runs, onset triangles) and with ERA5's percentile on the raw temperature (black bars at the bottom)."""
    groups = ["ERA5"] + [g for g in dict.fromkeys(ex.group) if g != "ERA5"]
    fig, axes = plt.subplots(1, len(groups), figsize=figsize or (8 * len(groups), 5.8), sharey=True)
    for ax, g in zip(np.atleast_1d(axes), groups):
        d = ex[(ex.group == g) & (ex.year == cfg.target_year)]
        _detection_panel(ax, cfg, d, era5_threshold=g != "ERA5")
        n, f = int(d.onset.sum()), int((d.event == 2).sum())
        name = "ERA5" if g == "ERA5" else f"{labels.get(g, g)}, member {int(d.member.iloc[0])}"
        ax.set_title(f"{name} {cfg.target_year}: HWN {n}, HWF {f} days")
    np.atleast_1d(axes)[0].set_ylabel("temperature (°C)")
    h, lab = np.atleast_1d(axes)[-1].get_legend_handles_labels()
    h.append(plt.Line2D([], [], color="k", lw=5, solid_capstyle="butt"))
    lab.append("event on the ERA5 threshold")
    fig.legend(h, lab, frameon=False, loc="lower center", ncol=len(h))
    fig.suptitle(title)
    fig.tight_layout(rect=(0, 0.07, 1, 0.94))
    return fig


def plot_era5_catalogue(cfg, events: pd.DataFrame, seasons: pd.DataFrame, *, title: str, n_label: int = 5,
                        figsize=None):
    """ERA5 heat waves 1980-2018. Left: every event with onset in ``search_window`` from onset to end (gold: the
    target year). Right: HWF per summer with HWN at the bar; the ``n_label`` summers with most heat-wave days named."""
    years = np.arange(int(cfg.years[0]), int(cfg.years[1]) + 1)
    e = events[events.group == "ERA5"]
    if "change" in seasons:
        seasons = seasons[seasons.change == "main"]
    s = seasons[seasons.group == "ERA5"].set_index("year").reindex(years)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=figsize or (18, 11), sharey=True, gridspec_kw=dict(width_ratios=(2.2, 1)))
    for r in e.itertuples():
        c = "gold" if r.year == cfg.target_year else "tab:red"
        ax.barh(r.year, r.days, left=r.onset_index + 0.5, height=0.7, color=c, edgecolor="k", lw=0.6)
    k_lo, k_hi = _window(cfg)
    ax.axvspan(k_lo + 0.5, k_hi + 1.5, color="0.93", zorder=0)
    _date_ticks(ax, cfg)
    ax.set_xlim(0.5, cfg.n_days + 0.5)
    ax.set_ylabel("year")
    ax.set_title("ERA5 heat waves (onset to end); grey band: onset window")
    ax.grid(axis="x", alpha=0.3)
    top = s.HWF.sort_values(ascending=False).index[:n_label]
    colors = ["gold" if y == cfg.target_year else ("tab:red" if y in top else "0.6") for y in years]
    bx.barh(years, s.HWF.values, color=colors, edgecolor="k", lw=0.5, height=0.7)
    for y in years:
        if s.HWN[y] > 0:
            bx.text(s.HWF[y] + 0.4, y, f"{int(s.HWN[y])}" + (f"  ({y})" if y in top else ""), va="center",
                    fontsize="small")
    bx.set_xlabel("HWF (days); number: HWN")
    bx.set_title("heat-wave days per summer")
    bx.grid(axis="x", alpha=0.3)
    ax.set_ylim(years[0] - 0.8, years[-1] + 0.8)
    fig.suptitle(title)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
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


def plot_threshold_choice(cfg, summ: pd.DataFrame, ref: xr.Dataset, labels: dict, *, title: str, figsize=None):
    """(a) the model's Tmax drift against ERA5 by lead (climatology minus ERA5's, mean over years); (b)-(f) each
    aspect's ratio to ERA5 with its year-cluster 5-95 % interval: own-climate threshold (filled circle), ERA5
    threshold on raw model temperature (open circle), own climatology + ERA5 threshold height (open square)."""
    styles = {"model": ("o", None), "observed": ("o", "white"), "obs_height": ("s", "white")}
    nm = len(THRESHOLD_MODES)
    fig, axes = plt.subplots(1, 1 + len(ASPECTS), figsize=figsize or (4.2 * (1 + len(ASPECTS)), 4.8))
    ax, day = axes[0], np.arange(1, cfg.n_days + 1)
    for s in cfg.sources:
        ax.plot(day, ref["drift_TREFHT"].sel(source=s).mean("year"), color=COLORS[s], lw=2, label=labels[s])
    k0, k1 = _window(cfg)
    ax.axvspan(k0 + 1, k1 + 1, color="0.9", zorder=0)
    ax.axhline(0, color="0.5", lw=0.8)
    ax.set_xlabel("lead day (1 = 1 May)")
    ax.set_title("(a) model minus ERA5 climatology (K)")
    ax.legend(frameon=False, fontsize="small")
    for k, (a, ax) in enumerate(zip(ASPECTS, axes[1:])):
        for j, s in enumerate(cfg.sources):
            for i, mode in enumerate(THRESHOLD_MODES):
                r = summ[(summ.aspect == a) & (summ.group == s) & (summ.threshold == mode)]
                if r.empty:
                    continue
                r = r.iloc[0]
                marker, mfc = styles[mode]
                x = nm * j + i
                ax.errorbar(x, r.vs_era5, yerr=[[r.vs_era5 - r.vs_lo], [r.vs_hi - r.vs_era5]], fmt=marker, ms=9,
                            color=COLORS[s], mfc=mfc or COLORS[s], mew=1.8, capsize=4)
        ax.axhline(1, color="k", lw=1)
        ax.set_xticks(range(nm * len(cfg.sources)))
        ax.set_xticklabels([f"{labels[s]}\n{THRESHOLD_SHORT[m]}" for s in cfg.sources
                            for m in THRESHOLD_MODES], fontsize="small", rotation=90)
        ax.set_title(f"({chr(98 + k)}) {a} / ERA5")
        ax.grid(axis="y", alpha=0.3)
    fig.suptitle(title)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    return fig


def plot_criteria(cfg, summ: pd.DataFrame, labels: dict, *, title: str, figsize=None):
    """One row per rule (main on top). (a) mean HWF of ERA5 and each source (model threshold); (b) rank correlation
    of ERA5's year-by-year HWF with the main rule's, and the target year's rank; (c) ACC of the ensemble-mean HWF with
    its 5-95 % interval; (d) target year: share of members below ERA5's HWF and the forecast's rank among the years."""
    changes = list(dict.fromkeys(summ.change))
    y = np.arange(len(changes))[::-1]
    pos = dict(zip(changes, y))
    srcs = list(cfg.sources)
    off = dict(zip(srcs, np.linspace(-0.15, 0.15, len(srcs))))
    fig, axes = plt.subplots(1, 4, figsize=figsize or (22, 1.0 * len(changes) + 3), sharey=True)
    e = summ[summ.group == "ERA5"]
    ax = axes[0]
    ax.plot([e.mean_HWF[e.change == c].iloc[0] for c in changes], [pos[c] for c in changes], "D", color="k", ms=9,
            label="ERA5")
    for s in srcs:
        d = summ[summ.group == s].set_index("change")
        ax.plot(d.mean_HWF.reindex(changes), [pos[c] + off[s] for c in changes], "o", color=COLORS[s], ms=9,
                label=labels[s])
    ax.set_xlabel("mean HWF (days per summer)")
    ax.set_title("(a) heat-wave days per summer")
    ax.legend(frameon=False, fontsize="small")
    ax = axes[1]
    ax.barh([pos[c] for c in changes], [e.hwf_rank_corr_with_main[e.change == c].iloc[0] for c in changes], color="0.6",
            height=0.5)
    for c in changes:
        r = e[e.change == c].iloc[0]
        ax.text(0.02, pos[c] + 0.3, f"{cfg.target_year}: rank {int(r.target_HWF_rank)}, {r.target_HWF:.0f} d",
                fontsize="small", va="center")
    ax.set_xlim(0, 1.05)
    ax.set_xlabel("Spearman r with the main rule")
    ax.set_title("(b) ERA5: same heat-wave summers?")
    for k, (col, ttl) in enumerate((("HWF_ACC", "(c) ACC of ensemble-mean HWF"),)):
        ax = axes[2 + k]
        for s in srcs:
            d = summ[summ.group == s].set_index("change").reindex(changes)
            yy = np.array([pos[c] + off[s] for c in changes])
            ax.errorbar(d[col], yy, xerr=[d[col] - d[f"{col}_lo"], d[f"{col}_hi"] - d[col]], fmt="o", color=COLORS[s],
                        ms=8, capsize=3, label=labels[s])
        ax.axvline(0, color="k", lw=1)
        ax.set_xlabel("ACC (5-95 %)")
        ax.set_title(ttl)
    ax = axes[3]
    for s in srcs:
        d = summ[summ.group == s].set_index("change").reindex(changes)
        yy = np.array([pos[c] + off[s] for c in changes])
        ax.plot(d.target_obs_in_ensemble, yy, "o", color=COLORS[s], ms=9, label=f"{labels[s]}: ERA5 in the ensemble")
        ax.plot(d.target_forecast_rank, yy, "s", mfc="none", color=COLORS[s], ms=9, mew=2,
                label=f"{labels[s]}: forecast among years")
    ax.axvline(0.5, color="0.5", ls="--", lw=1)
    ax.set_xlim(-0.03, 1.03)
    ax.set_xlabel("share below")
    ax.set_title(f"(d) {cfg.target_year} HWF")
    ax.legend(frameon=False, fontsize="x-small", loc="lower left")
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(changes)
    for ax in axes:
        ax.grid(axis="x", alpha=0.3)
    fig.suptitle(title)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    return fig


def plot_seasonal_forecast(cfg, seasons: pd.DataFrame, rank: pd.DataFrame, skill: pd.DataFrame, labels: dict,
                           stat: str = "HWF", *, title: str, figsize=None):
    """One row per source. Left: every year's members (box 10-90 %, whiskers min-max) and ERA5 (diamond); gold: the
    target year. Right: ensemble mean against ERA5 with the ACC, detrended ACC, CRPSS and ROC area."""
    years = np.arange(int(cfg.years[0]), int(cfg.years[1]) + 1)
    srcs = list(cfg.sources)
    fig, axes = plt.subplots(len(srcs), 2, figsize=figsize or (22, 5.5 * len(srcs)), squeeze=False,
                             gridspec_kw=dict(width_ratios=(3, 1)))
    o = _matrix(seasons, "ERA5", stat, years)
    for row, s in enumerate(srcs):
        m = _matrix(seasons[(seasons.group == s) & (seasons.threshold == "model")], s, stat, years)
        ax = axes[row, 0]
        for i, y in enumerate(years):
            mi = m[i][np.isfinite(m[i])]
            if not mi.size:
                continue
            c = "gold" if y == cfg.target_year else COLORS[s]
            q10, q90 = np.quantile(mi, (0.1, 0.9))
            ax.plot([y, y], [mi.min(), mi.max()], "-", color=c, lw=1)
            ax.add_patch(plt.Rectangle((y - 0.3, q10), 0.6, max(q90 - q10, 0.15), facecolor=c, alpha=0.45,
                                       edgecolor=c))
            ax.plot([y - 0.3, y + 0.3], [mi.mean()] * 2, "-", color="k" if y == cfg.target_year else c, lw=2)
        ax.plot(years, o, "D", color="k", ms=6, label="ERA5")
        ax.set_xlim(years[0] - 0.8, years[-1] + 0.8)
        ax.set_ylabel(SEASON_STATS[stat])
        ax.set_title(f"{labels[s]}: members (box 10-90 %, line: mean) and ERA5")
        ax.grid(alpha=0.3)
        ax.legend(frameon=False, loc="upper left")
        bx = axes[row, 1]
        f = np.nanmean(m, 1)
        bx.plot(f, o, "o", color=COLORS[s], ms=6)
        i = int(cfg.target_year) - int(cfg.years[0])
        bx.plot(f[i], o[i], "*", color="gold", mec="k", ms=18, zorder=5)
        bx.annotate(str(cfg.target_year), (f[i], o[i]), xytext=(-10, 0), textcoords="offset points", ha="right",
                    va="center", fontsize="small")
        sk = skill[(skill.source == s) & (skill.stat == stat)].set_index("score")
        txt = "\n".join(f"{sc}: {sk.value[sc]:.2f} [{sk.lo[sc]:.2f}, {sk.hi[sc]:.2f}]" for sc in SKILL_SCORES
                        if sc in sk.index)
        bx.text(0.03, 0.97, txt, transform=bx.transAxes, va="top", fontsize="x-small")
        bx.set_xlabel("ensemble mean")
        bx.set_ylabel("ERA5")
        bx.set_title(f"{labels[s]}: {stat} over {len(years)} years")
        bx.grid(alpha=0.3)
    fig.suptitle(title)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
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
