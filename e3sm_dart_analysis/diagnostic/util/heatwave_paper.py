"""Data and figures of the redesigned heat-wave paper (``jupyter/heatwave_paper``, notebooks fig1-fig8; plan:
``jupyter/heatwave_paper/STORYLINE.md``).

Three questions: can E3SMv3 make and predict heat waves (figures 2, 3); which circulation errors cost the 2012 forecast
(4, 5, 6); why does a corrected circulation not bring all the heat back (7, 8). Figure 1 is the experiment design.

One set of definitions for figures 4-8:

* Tmax: land mean of 35-45N, 105-85W, daily maximum.
* Ridge: mean over 35-50N, 110-80W of the eddy Z500 anomaly, i.e. minus its mean over the wide sector 20-76N,
  140E-30W (``heatwave_precursor.ridge_index``); not the CONUS-mean version of the December manuscript.
* Two baselines for the 2012 runs: ``anomaly`` (model minus the AMIP climatology, ERA5 minus its own, 2001-2014 without
  2012) and ``actual`` (model minus ERA5). Coupled hindcasts: each against its own leave-one-year-out climatology.
* The 2012 runs save Z500 at 00Z, the coupled ones as daily means. Where the two are compared (figure 7) the 00Z states
  at the start and end of a day are averaged (``to_daily_mean``), for the runs and for ERA5.
* Intervals: 5-95 %, resampling years (coupled) or members (2012 runs).
"""
from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import xarray as xr

from util import heatwave_deficit as HD
from util import heatwave_nudging as HN
from util import heatwave_persistence as PS
from util.heatwave_case import climatologies, model_box, observed_box, region_mean, region_weights
from util.heatwave_precursor import _coarse_coords, _coarsen, eddy, ridge_index
from util.hind_case_io import cached_dataset, cached_table

FREE, ASIA, PAC = "DA_COUPLED", "NUDGE_ASIA", "NUDGE_PAC"
ONSET, EVENT = ("2012-06-23", "2012-06-28"), ("2012-06-23", "2012-07-07")
TROUGH = ("2012-06-24", "2012-07-06")
PHASES = {"10-16 June": ("2012-06-10", "2012-06-16"), "17-20 June": ("2012-06-17", "2012-06-20"),
          "21-22 June": ("2012-06-21", "2012-06-22"), "23-28 June": ONSET, "29 June-7 July": ("2012-06-29", "2012-07-07")}
ROLES = {"none": "CLIM_BASE", "atmosphere": "CLIMO_LND", "land": "CLIMO_ATM", "both": "DA_COUPLED"}   # what DART supplies
JUNE_STARTS = ("2012-06-04", "2012-06-09")
SOURCES = ("BruteForce", "JRA55_FOSIRL")
S2S_COLORS = {"ERA5": "k", "BruteForce": "#e4572e", "JRA55_FOSIRL": "#1f6fbf"}
EVENT_DAYS = 6                       # figure 7: first days of an event, 23-28 June in 2012
MARKED = {1980: "#e6b800", 2011: "#3a86d4", 2012: "#d6278f"}   # the three summers with most ERA5 heat-wave days


# ----------------------------------------------------------------------
# Common
# ----------------------------------------------------------------------
def paper_context(*, input_data_root, work_dir, diagnostic_output_root, observation_root, land_support_dir, amip_root,
                  s2s_hindcast_root, era5land_root, region, ridge_box, config_group="heatwave_2012", workflow="heatwave_paper"):
    """Settings and cached products of both hindcast sets, and the output folders of the paper."""
    from configs.fcst_init_experiment_config import select_configs, set_case_names
    from configs.hind_lead_eval_cases import HeatwaveHistorySettings, HeatwaveSettings, RunPaths
    from configs.output_paths import workflow_output_dirs
    from util.heatwave_history import HeatwaveHistory
    from util.heatwave_workflow import HeatwaveCase
    roots = [Path(p) for p in (input_data_root, work_dir, diagnostic_output_root, observation_root, land_support_dir, amip_root)]
    s2s = HeatwaveHistorySettings(paths=RunPaths(*roots, workflow_name="s2s_heatwave_history"), hindcast_root=Path(s2s_hindcast_root),
                                  era5land_root=Path(era5land_root), region=region, ridge_box=ridge_box)
    configs = select_configs(config_group, {})
    set_case_names(configs)
    case = HeatwaveCase(HeatwaveSettings(paths=RunPaths(*roots, workflow_name="hind_heatwave_2012"), configs=tuple(configs),
                                         region=region, ridge_box=ridge_box))
    data_dir, figure_dir = workflow_output_dirs(workflow, output_root=roots[2])
    if s2s.ridge_box != case.cfg.ridge_box or s2s.region != case.cfg.region:
        raise ValueError("the two hindcast sets use different boxes")
    return SimpleNamespace(s2s=s2s, hist=HeatwaveHistory(s2s), case=case, cfg=case.cfg, data_dir=data_dir, figure_dir=figure_dir,
                           labels={"ERA5": "ERA5", **s2s.source_labels})


def boot_mean(x, n: int = 10000, seed: int = 0) -> tuple[float, float, float]:
    """Mean of ``x`` and its 5-95 % range from resampling."""
    x = np.asarray(x, float)
    b = x[np.random.default_rng(seed).integers(0, len(x), (n, len(x)))].mean(1)
    return float(x.mean()), *map(float, np.percentile(b, [5, 95]))


def boot_starts(groups, n: int = 10000, seed: int = 0) -> tuple[float, float, float]:
    """Mean over the groups (start dates) of their member means; members resampled within each group."""
    rng = np.random.default_rng(seed)
    b = np.mean([np.asarray(g)[rng.integers(0, len(g), (n, len(g)))].mean(1) for g in groups], 0)
    return float(np.mean([np.mean(g) for g in groups])), *map(float, np.percentile(b, [5, 95]))


def to_daily_mean(x: xr.DataArray) -> xr.DataArray:
    """Daily mean of a 00Z state labelled by the day it ends: mean with the state ending the day before."""
    return 0.5 * (x + x.shift(time=1))


def _mean(x, span):
    return x.sel(time=slice(*span)).mean("time")


# ----------------------------------------------------------------------
# Anomaly reference (all of figures 4-8)
# ----------------------------------------------------------------------
def nudged_series(ctx) -> tuple[xr.Dataset, xr.Dataset, xr.Dataset]:
    """(model, reference, eddy Z500) of the free and nudged 9 June runs, as saved by hind notebooks 20 and 21."""
    d = ctx.case.data_dir
    n = xr.load_dataset(d / "nudging_june9.nc")
    land = pd.read_csv(d / "robustness_land_references.csv", parse_dates=["time"])
    m, r = HD.add_derived(xr.load_dataset(d / "deficit_model.nc"), xr.load_dataset(d / "deficit_reference.nc"), n, ctx.cfg, land)
    return m, r, n


def reference_check(m: xr.Dataset, r: xr.Dataset, spans: dict) -> pd.DataFrame:
    """Tmax of every run minus ERA5 by span: actual, and as anomalies; the difference is the climatological bias."""
    rows = []
    for name, sp in spans.items():
        bias = float(_mean(r.TREFHTMX_clim_amip - r.TREFHTMX_clim_obs, sp))
        for c in m.config.values:
            v, lo, hi = boot_mean(_mean(m.TREFHTMX.sel(config=c) - r.TREFHTMX_obs, sp).values)
            rows.append(dict(span=name, run=str(c), actual=v, lo=lo, hi=hi, model_climatology_bias=bias, anomaly=v - bias))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------
# Figure 4: phases of the late-May starts
# ----------------------------------------------------------------------
def phase_members(ctx) -> tuple[pd.DataFrame, pd.Series]:
    """Phase means of Tmax anomaly, ridge, standardized root-zone water and evaporative fraction (%) of every late-May
    member of the four DART / free-running combinations, and ERA5's (ERA5-Land's) values."""
    d = ctx.case.data_dir
    reg, path = xr.open_dataset(d / "regional_series.nc"), xr.open_dataset(d / "pathway_series.nc")
    pre = xr.open_dataset(d / "precursor_fields.nc")
    ref = pd.read_csv(d / "robustness_land_references.csv", parse_dates=["time"]).set_index("time")
    ref = xr.Dataset({k: ("time", ref[k].to_numpy()) for k in ref}, coords=dict(time=ref.index))
    z, zo = ridge_index(ctx.cfg, pre.Z), ridge_index(ctx.cfg, pre.obs)
    ef = lambda lh, sh: 100 * lh / (lh + sh)
    rows, obs = [], {}
    for ph, sp in PHASES.items():
        w = _mean(ref, sp)
        obs["Tmax", ph] = float(_mean(reg.obs_anom, sp))
        obs["ridge", ph] = float(_mean(zo, sp))
        obs["soil", ph] = float((w.obs_SM_1M - w.clim_obs_SM_1M) / w.sd_obs_SM_1M)
        obs["EF", ph] = float(ef(_mean(path.obs_LHFLX, sp), _mean(path.obs_SHFLX, sp)) - 100 * w.clim_obs_EF_ATM)
        for c in ROLES.values():
            s = dict(config=c)
            q = {"Tmax": _mean(reg.anom_amip.sel(**s), sp).values, "ridge": _mean(z.sel(**s), sp).values,
                 "soil": ((_mean(path.SM_1M.sel(**s), sp) - w.clim_amip_SM_1M) / w.sd_amip_SM_1M).values,
                 "EF": (ef(_mean(path.LHFLX.sel(**s), sp), _mean(path.SHFLX.sel(**s), sp)) - 100 * w.clim_amip_EF_ATM).values}
            for i, init in enumerate(reg.init.values):
                for j in range(reg.sizes["member_index"]):
                    rows.append(dict(config=c, init=str(init)[:10], member=j, phase=ph, **{k: float(v[i, j]) for k, v in q.items()}))
    return pd.DataFrame(rows), pd.Series(obs)


def phase_budget(mem: pd.DataFrame, obs: pd.Series) -> pd.DataFrame:
    """Error by quantity, phase and configuration; for the DART configurations also the share of the free-running
    configuration's error that is removed (NaN when that error is not clearly different from zero)."""
    rows, rng = [], np.random.default_rng(0)
    for q in ("Tmax", "ridge", "soil", "EF"):
        for ph in PHASES:
            g = {r: [v[q].to_numpy() for _, v in mem[(mem.config == c) & (mem.phase == ph)].groupby("init")] for r, c in ROLES.items()}
            B = {r: np.mean([x[rng.integers(0, len(x), (4000, len(x)))].mean(1) for x in v], 0) - obs[q, ph] for r, v in g.items()}
            E = {r: np.mean([x.mean() for x in v]) - obs[q, ph] for r, v in g.items()}
            clear = np.prod(np.percentile(B["none"], [5, 95])) > 0
            for r in ROLES:
                lo, hi = np.percentile(B[r], [5, 95])
                row = dict(quantity=q, phase=ph, dart=r, observed=obs[q, ph], error=E[r], lo=lo, hi=hi)
                if r != "none":
                    row["effect"] = E[r] - E["none"]
                    row["effect_lo"], row["effect_hi"] = np.percentile(B[r] - B["none"], [5, 95])
                    if clear:
                        s = 100 * (1 - B[r] / B["none"])
                        row["removed"], (row["removed_lo"], row["removed_hi"]) = 100 * (1 - E[r] / E["none"]), np.percentile(s, [5, 95])
                rows.append(row)
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------
# Figure 5: start date
# ----------------------------------------------------------------------
def june_series(ctx, config: str = FREE) -> xr.Dataset:
    """Daily ridge and Tmax (anomaly and minus ERA5) of the 4 and 9 June starts of ``config`` (E3SM-DART/DART), 20 members."""
    case, cfg, p = ctx.case, ctx.cfg, ctx.cfg.paths
    kw = dict(observation_root=p.observation_root, amip_root=p.amip_root, amip_cases=cfg.amip_cases, land_support_dir=p.land_support_dir)
    days = pd.date_range(*cfg.precursor_days)
    k, names = cfg.precursor_coarsen, case.members[config]
    read = lambda v, box: model_box(config, cfg.season, v, names, box, n_days=40, data_root=p.input_data_root, workers=cfg.workers,
                                    land_support_dir=p.land_support_dir, inits=[np.datetime64(i, "D") for i in JUNE_STARTS])
    cz = climatologies("Z500", *cfg.obs_period, case.years, cfg.precursor_box, **kw).sel(time=days)
    ct = climatologies("TREFHTMX", *cfg.obs_period, case.years, cfg.map_box, **kw).sel(time=days)
    z, t = read("Z500", cfg.precursor_box), read("TREFHTMX", cfg.map_box)
    lat, lon = _coarse_coords(cz.lat.values, cz.lon.values, k)
    to = observed_box("TREFHTMX", *cfg.precursor_days, cfg.map_box, observation_root=p.observation_root)
    w = HD._mask_weights(cfg, to.lat.values, to.lon.values)
    out = []
    for init in z.init.values:
        run = days[days >= init]                               # every day up to the last one kept must be simulated
        x = case.on_calendar(z, init).sel(time=run) - cz.clim_amip.sel(time=run).values
        e = xr.DataArray(eddy(_coarsen(x.values, k), lat), dims=("member", "time", "lat", "lon"),
                         coords=dict(member=list(names), time=run, lat=lat, lon=lon))
        a = region_mean(case.on_calendar(t, init).sel(time=run), w)
        ds = xr.Dataset(dict(ridge=ridge_index(cfg, e), tmax=a - region_mean(ct.clim_amip.sel(time=run), w).values,
                             tmax_actual=a - region_mean(to.sel(time=run), w).values)).reset_coords(drop=True)
        if not np.isfinite(ds.to_array().values).all():
            raise ValueError(f"start {init}: missing days")
        out.append(ds.reindex(time=days))
    return xr.concat(out, pd.DatetimeIndex(z.init.values, name="init"))


def start_members(ctx) -> pd.DataFrame:
    """Ridge and Tmax error of every E3SM-DART/DART member over the onset and the whole event, by start date."""
    stamp = ctx.case.stamp("amip_cases", "clim_years", "exclude_years", "precursor_box", "map_box", "region", "ridge_box") + f"|june2|{JUNE_STARTS}"
    j = cached_dataset(ctx.data_dir / "june_starts.nc", lambda: june_series(ctx), stamp, force=ctx.case.force_inputs)
    d = ctx.case.data_dir
    pre, reg = xr.open_dataset(d / "precursor_fields.nc"), xr.open_dataset(d / "regional_series.nc")
    zo, to = ridge_index(ctx.cfg, pre.obs), reg.obs_anom
    May = dict(config=FREE)
    may = xr.Dataset(dict(ridge=ridge_index(ctx.cfg, pre.Z.sel(**May)),
                          tmax=reg.anom_amip.sel(**May).rename(member_index="member"),
                          tmax_actual=reg.anom_none.sel(**May).rename(member_index="member") - to)).reset_coords(drop=True)
    names, rows = list(ctx.case.members[FREE]), []
    for ds in (may, j):
        for name, sp in (("23-28 June", ONSET), ("23 June-7 July", EVENT)):
            q = dict(ridge=_mean(ds.ridge, sp) - float(_mean(zo, sp)), tmax_anomaly=_mean(ds.tmax, sp) - float(_mean(to, sp)),
                     tmax_actual=_mean(ds.tmax_actual, sp))
            for i, init in enumerate(ds.init.values):
                for e, m in enumerate(names):
                    rows.append(dict(init=str(init)[:10], member=m, span=name, **{k: float(v.isel(init=i, member=e)) for k, v in q.items()}))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------
# Figure 6: paired nudging effects
# ----------------------------------------------------------------------
PAIRS = {"Asia - free": (ASIA, FREE), "Pacific - free": (PAC, FREE), "Pacific - Asia": (PAC, ASIA)}


def paired_effects(ctx, n: xr.Dataset) -> pd.DataFrame:
    """Paired member differences of ridge, trough and Tmax between the three 9 June runs, with the 5-95 % range."""
    s = {"ridge (m)": (ridge_index(ctx.cfg, n.Z), ridge_index(ctx.cfg, n.obs)), "trough (m)": (PS.box_series(n.Z, PS.UP_BOX), PS.box_series(n.obs, PS.UP_BOX)),
         "Tmax (K)": (n.tmax, n.tmax_obs)}
    rows = []
    for name, (m, o) in s.items():
        for lab, sp in (("23-28 June", ONSET), ("29 June-7 July", PHASES["29 June-7 July"]), ("23 June-7 July", EVENT)):
            x = _mean(m, sp)
            for pair, (a, b) in PAIRS.items():
                v, lo, hi = boot_mean((x.sel(config=a) - x.sel(config=b)).values)
                rows.append(dict(measure=name, span=lab, pair=pair, difference=v, lo=lo, hi=hi, first=float(x.sel(config=a).mean()),
                                 second=float(x.sel(config=b).mean()), ERA5=float(_mean(o, sp))))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------
# Figure 7: heat for a given ridge
# ----------------------------------------------------------------------
def event_points(ctx) -> pd.DataFrame:
    """Tmax anomaly and ridge over the first ``EVENT_DAYS`` days, and the evaporative fraction (%) of the 7 days before.
    ``kind``: own events of ERA5 and of each coupled member, coupled members on ERA5's event dates (``fixed``)."""
    hist, cfg = ctx.hist, ctx.s2s
    an, ev = hist.anomalies(), hist.events()
    Z = {g: ridge_index(cfg, xr.open_dataset(hist.data_dir / f"history_precursor_z500_{g}.nc").Z500_eddy) for g in ("ERA5", *SOURCES)}

    def series(g, v):                    # (year, member, day)
        a = np.asarray(an["obs" if g == "ERA5" else g][v])
        return a if a.ndim == 3 else a[:, None]
    T, EF = ({g: series(g, v) for g in Z} for v in ("TREFHT", "EF"))
    R = {g: np.asarray(z.transpose(*[d for d in ("year", "member", "day") if d in z.dims])) for g, z in Z.items()}
    R = {g: a if a.ndim == 3 else a[:, None] for g, a in R.items()}
    rows = []

    def add(kind, g, year, mem, k, onset):
        w = slice(k, k + EVENT_DAYS)
        if k + EVENT_DAYS > cfg.n_days:                 # cut by the end of the hindcast
            return
        y = year - cfg.years[0]
        rows.append(dict(kind=kind, group=g, year=year, member=mem, onset=onset, Tmax=float(T[g][y, mem, w].mean()),
                         ridge=float(R[g][y, mem, w].mean()), EF=100 * float(np.nanmean(EF[g][y, mem, k - 7:k]))))
    era = ev[ev.group == "ERA5"]
    for e in era.itertuples():
        add("own", "ERA5", e.year, 0, e.onset_index, e.onset)
        for g in SOURCES:
            for m in range(cfg.members):
                add("fixed", g, e.year, m, e.onset_index, e.onset)
    for e in ev[(ev.threshold == "model") & ev.group.isin(SOURCES)].itertuples():
        add("own", e.group, e.year, int(e.member), e.onset_index, e.onset)
    return pd.DataFrame(rows)


def run_points(ctx, m: xr.Dataset, r: xr.Dataset, n: xr.Dataset) -> pd.DataFrame:
    """The same measures of the 9 June members and of ERA5 2012 in the 2012 reference (daily-mean ridge)."""
    z, zo = (_mean(to_daily_mean(ridge_index(ctx.cfg, x)), ONSET) for x in (n.Z, n.obs))
    pre = ("2012-06-16", "2012-06-22")
    ef = lambda lh, sh: 100 * _mean(lh, pre) / (_mean(lh, pre) + _mean(sh, pre))
    e = ef(m.LHFLX, m.SHFLX) - ef(r.LHFLX_clim_amip, r.SHFLX_clim_amip)
    t = _mean(n.tmax, ONSET)
    rows = [dict(run=str(c), member=str(k), Tmax=float(t.sel(config=c, member=k)), ridge=float(z.sel(config=c, member=k)),
                 EF=float(e.sel(config=c, member=k))) for c in n.config.values for k in n.member.values]
    rows.append(dict(run="ERA5", member="", Tmax=float(_mean(n.tmax_obs, ONSET)), ridge=float(zo),
                     EF=float(ef(r.LHFLX_obs, r.SHFLX_obs) - ef(r.LHFLX_clim_obs, r.SHFLX_clim_obs))))
    return pd.DataFrame(rows)


def _ols(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    return np.linalg.lstsq(np.column_stack([np.ones(len(y)), x]), y, rcond=None)[0]


LINES = {"ERA5 events": ("own", ("ERA5",)), "E3SM events": ("own", SOURCES), "E3SM on ERA5's dates": ("fixed", SOURCES)}


def ridge_lines(pts: pd.DataFrame, *, predictors=("ridge",), n_boot: int = 2000) -> dict:
    """{line: coefficients (first the estimate, then the year resamples)} of Tmax on ``predictors``; 2012 left out."""
    out = {}
    for name, (kind, groups) in LINES.items():
        d = pts[(pts.kind == kind) & pts.group.isin(groups) & (pts.year != 2012)]
        X, y = d[list(predictors)].to_numpy(), d.Tmax.to_numpy()
        rng, years = np.random.default_rng(0), d.year.unique()
        where = {q: np.flatnonzero(d.year.to_numpy() == q) for q in years}
        B = [_ols(X, y)]
        for _ in range(n_boot):
            i = np.concatenate([where[q] for q in rng.choice(years, len(years))])
            B.append(_ols(X[i], y[i]))
        out[name] = np.array(B)
    return out


def departures(pts: pd.DataFrame, runs: pd.DataFrame, lines: dict, *, predictors=("ridge",)) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(1) ERA5 events' departures from ERA5's line fitted without the event's own year, ranked; (2) the 9 June runs' and
    ERA5 2012's mean departures from each line, with the range from resampling members and the line's years together."""
    p = list(predictors)
    e = pts[(pts.kind == "own") & (pts.group == "ERA5")].copy()
    e["departure"] = [r.Tmax - _ols(o[p].to_numpy(), o.Tmax.to_numpy()) @ np.r_[1, [getattr(r, k) for k in p]]
                      for r in e.itertuples() for o in [e[e.year != r.year]]]
    e["rank"] = e.departure.rank(ascending=False).astype(int)
    e["n"] = len(e)
    rows, rng = [], np.random.default_rng(1)
    for name, B in lines.items():
        for run, g in runs.groupby("run", sort=False):
            X, y = np.column_stack([np.ones(len(g)), g[p].to_numpy()]), g.Tmax.to_numpy()
            b = []
            for c in B[1:]:
                i = rng.integers(0, len(g), len(g))
                b.append((y[i] - X[i] @ c).mean())
            lo, hi = np.percentile(b, [5, 95])
            rows.append(dict(line=name, run=run, departure=float((y - X @ B[0]).mean()), lo=lo, hi=hi))
    return e.sort_values("rank"), pd.DataFrame(rows)


# ----------------------------------------------------------------------
# Figures 2 and 3: the coupled hindcasts
# ----------------------------------------------------------------------
def trough_distribution(ctx, days: int = 13) -> tuple[dict, float]:
    """All ``days``-day means of the upstream trough (daily-mean eddy Z500, June-July 1980-2018) of ERA5 (without 2012) and
    the coupled members, and ERA5's 2012 value over ``TROUGH``."""
    out, target = {}, None
    for g in ("ERA5", *SOURCES):
        u = PS.box_series(xr.open_dataset(ctx.hist.data_dir / f"history_precursor_z500_{g}.nc").Z500_eddy, PS.UP_BOX)
        if g == "ERA5":
            k = (pd.Timestamp(TROUGH[0]) - pd.Timestamp("2012-05-01")).days
            target = float(u.sel(year=2012).isel(day=slice(k, k + days)).mean())
            u = u.sel(year=u.year != 2012)
        x = u.isel(day=slice(31, 92)).rolling(day=days).mean().values
        out[g] = x[np.isfinite(x)]
    return out, target


# ----------------------------------------------------------------------
# Plot helpers
# ----------------------------------------------------------------------
SHADE = "#fee8a8"
ERR = dict(elinewidth=2.6, capsize=8, capthick=2.6, ms=13, mew=2.4)


def _panel(ax, title, ylabel="", xlabel="", zero=False):
    ax.set_title(title, loc="left")
    ax.set_ylabel(ylabel), ax.set_xlabel(xlabel)
    if zero:
        ax.axhline(0, color="k", lw=1.3, zorder=1)
    for s in ax.spines.values():
        s.set_visible(True)


def _legend(fig, H, ncol):
    """One boxed legend below all panels; ``H``: handles with labels."""
    from util.fcst_init_plotting import LEGEND_BOX, fs
    fig.legend(H, [h.get_label() for h in H], loc="outside lower center", ncol=ncol, fontsize=fs("legend"), **LEGEND_BOX)


def _line(color, label, **k):
    from matplotlib.lines import Line2D
    return Line2D([], [], **{**dict(color=color, lw=4, label=label), **k})


def _dot(color, label, marker="o", **k):
    from matplotlib.lines import Line2D
    return Line2D([], [], **{**dict(color=color, ls="", marker=marker, ms=13, label=label), **k})


def _err(ax, x, y, lo, hi, color, *, open_=False, marker="o", **k):
    ax.errorbar(x, y, yerr=[[y - lo], [hi - y]], fmt=marker, color=color, mfc="w" if open_ else color, mec=color, zorder=4, **{**ERR, **k})


def _box(ax, box, pc, **k):
    (s, n), (w, e) = box["lat"], box["lon"]
    ax.plot([w, e, e, w, w], [s, s, n, n, s], transform=pc, **k)


def _figure(width, height, figsize=None, **k):
    import matplotlib.pyplot as plt
    from util.fcst_init_plotting import fig_size
    return plt.figure(figsize=figsize or fig_size(width, height), layout="constrained", **k)


# ----------------------------------------------------------------------
# Figure 1: experiments
# ----------------------------------------------------------------------
def observed_timeline(ctx, last: str = "2012-08-09") -> pd.DataFrame:
    """ERA5 regional Tmax and its calendar-day 90th percentile (deg C), 16 May to ``last``."""
    from util.heatwave_case import percentile_threshold
    cfg, p, start = ctx.cfg, ctx.cfg.paths, ctx.cfg.obs_period[0]

    def build():
        x = observed_box("TREFHTMX", start, last, cfg.map_box, observation_root=p.observation_root)
        w = HD._mask_weights(cfg, x.lat.values, x.lon.values)
        q = percentile_threshold("TREFHTMX", start, last, ctx.case.years, cfg.map_box, w, q=cfg.percentile, half_window=cfg.half_window,
                                 observation_root=p.observation_root)
        return pd.DataFrame(dict(time=x.time.values, tmax=region_mean(x, w).values - 273.15, threshold=q.thr_region.values - 273.15))
    t = cached_table(ctx.data_dir / "observed_timeline.csv", build, ctx.case.stamp("region", "clim_years", "exclude_years", "percentile", "half_window")
                     + f"|{start}|{last}", force=ctx.case.force_inputs)
    return t.assign(time=pd.to_datetime(t.time))


DESIGN = (    # label, start dates, color, members, what it tests
    ("Free-running states", "may", "CLIM_BASE", "20", "no 2012 information"),
    ("DART atmosphere", "may", "CLIMO_LND", "20", "initial atmosphere"),
    ("DART land", "may", "CLIMO_ATM", "20", "initial land"),
    ("DART atmosphere and land", "all", "DA_COUPLED", "20", "full initialization, start date"),
    ("Asia winds nudged", "june", ASIA, "10", "error from upstream"),
    ("Pacific winds nudged", "june", PAC, "10", "error in the jet and wave train"),
)
STARTS = dict(may=("2012-05-16", "2012-05-21", "2012-05-26", "2012-05-31"), june=("2012-06-09",))
STARTS["all"] = STARTS["may"] + JUNE_STARTS


def plot_design(ctx, t: pd.DataFrame, styles: dict, *, figsize=None):
    """(a) ERA5 Tmax and its 90th percentile with the heat waves; (b) the runs, a bar per start; (c) the nudged regions."""
    import cartopy.crs as ccrs
    import matplotlib.dates as mdates
    from matplotlib.patches import Patch, Rectangle
    from util.fcst_init_plotting import fs
    fig = _figure(13.5, 13.0, figsize)
    gs = fig.add_gridspec(4, 1, height_ratios=[1.0, 1.75, 1.35, 0.01])
    a, b = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
    hot = (t.tmax > t.threshold).to_numpy()
    edge = np.flatnonzero(np.diff(np.r_[0, hot, 0]))
    waves = [(t.time[i], t.time[j - 1]) for i, j in edge.reshape(-1, 2) if j - i >= ctx.cfg.min_event_days]
    main = max(waves, key=lambda w: w[1] - w[0])
    half = pd.Timedelta(hours=12)
    for ax in (a, b):
        for w in waves:
            ax.axvspan(w[0] - half, w[1] + half, color="#f4a259" if w == main else SHADE, alpha=0.45, lw=0)
        ax.set_xlim(t.time.iloc[0] - pd.Timedelta(days=1), t.time.iloc[-1] + pd.Timedelta(days=1))
        ax.set_xticks(pd.to_datetime(["2012-05-16", "2012-06-01", "2012-06-16", "2012-07-01", "2012-07-16", "2012-08-01"]))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%-d %b"))
    a.plot(t.time, t.tmax, color="k", lw=3.4)
    a.plot(t.time, t.threshold, color="0.45", lw=2.8, ls="--")
    _panel(a, "(a) Central U.S. daily maximum temperature, 2012", "°C")
    y, ticks = 0.0, []
    for label, starts, key, n, what in DESIGN:
        c, s = HN.COLORS.get(key) if key in (ASIA, PAC) else styles[key]["color"], STARTS[starts]
        top = y
        for d in s:
            d0 = pd.Timestamp(d)
            b.add_patch(Rectangle((mdates.date2num(d0), y - 0.36), 60, 0.72, facecolor=c, alpha=0.55, lw=0))
            b.plot(d0, y, "o", color=c, ms=9, mec="k", mew=1)
            y += 1
        ticks.append(((top + y - 1) / 2, f"{label}\n({what}; {n} members)"))
        y += 1.1
    b.set_ylim(y - 0.4, -1), b.set_yticks([k for k, _ in ticks]), b.set_yticklabels([k for _, k in ticks], fontsize=0.85 * fs("tick"))
    b.tick_params(axis="y", length=0)
    b.grid(False)
    _panel(b, "(b) 2012 runs with observed sea surface temperature: 61 days from each start")
    pc = ccrs.PlateCarree()
    m = fig.add_subplot(gs[2], projection=ccrs.PlateCarree(central_longitude=180))
    m.coastlines(lw=0.8, color="0.35")
    for key, (tx, ty) in ((ASIA, (100, 32)), (PAC, (182.5, 45))):
        (s, n), (w, e) = HN.WINDOWS[key]["lat"], HN.WINDOWS[key]["lon"]
        m.fill([w, e, e, w], [s, s, n, n], facecolor=HN.COLORS[key], alpha=0.35, transform=pc)
        _box(m, HN.WINDOWS[key], pc, color=HN.COLORS[key], lw=3)
        m.text(tx, ty, HN.LABELS[key].replace("E3SM, ", "").replace(" ", "\n"), ha="center", va="center", transform=pc, fontsize=fs("tick"))
    _box(m, ctx.cfg.ridge_box, pc, color="k", lw=3)
    _box(m, PS.UP_BOX, pc, color="0.35", lw=3, ls=(0, (3, 1.2)))
    _box(m, ctx.cfg.region, pc, color="m", lw=3)
    m.set_extent([40, 320, -5, 80], crs=pc)
    m.set_aspect("auto")
    m.set_xticks([60, 100, 140, 180, 220, 260, 300], crs=pc), m.set_xticklabels(["60E", "100E", "140E", "180", "140W", "100W", "60W"])
    m.set_yticks([0, 30, 60], crs=pc), m.set_yticklabels(["0", "30N", "60N"])
    m.grid(False)
    _panel(m, "(c) Nudged regions and index boxes")
    _legend(fig, [_line("k", "ERA5 Tmax"), _line("0.45", "90th percentile", ls="--"), Patch(color="#f4a259", alpha=0.45, label="main heat wave"),
                  Patch(color=SHADE, alpha=0.6, label="other heat waves"), Patch(fc="none", ec="m", lw=3, label="Tmax region"),
                  Patch(fc="none", ec="k", lw=3, label="ridge box"), Patch(fc="none", ec="0.35", lw=3, ls="--", label="trough box")], 4)
    return fig


# ----------------------------------------------------------------------
# Figure 2: realism beside skill
# ----------------------------------------------------------------------
def plot_realism_skill(ctx, ev, asp, infl, onset, *, figsize=None):
    """(a, b) event length and peak; (c) heat-wave days per summer; (d) correlation with and without 2012; (e) onset timing."""
    fig = _figure(13.5, 13.0, figsize)
    gs = fig.add_gridspec(4, 2, height_ratios=[1, 1, 1, 0.01])
    G, L = ("ERA5", *SOURCES), ctx.labels
    E = {g: ev[(ev.group == g) & (ev.threshold == ("observed" if g == "ERA5" else "model"))] for g in G}
    ax = fig.add_subplot(gs[0, 0])
    k = np.arange(3, 16)
    for i, g in enumerate(G):
        n = np.clip(E[g].days, None, 15)
        ax.plot(k, [100 * (n >= j).mean() for j in k], "-o", color=S2S_COLORS[g], lw=3.2, ms=8, zorder=5 - i)
    ax.set_xticks([3, 6, 9, 12, 15])
    _panel(ax, "(a) Event length", "Share of events (%)", "Days or longer")
    ax = fig.add_subplot(gs[0, 1])
    b = np.arange(2.5, 11.1, 1)
    for i, g in enumerate(G):
        h, _ = np.histogram(E[g].peak_anomaly, b)
        ax.step(np.r_[b[0], b], np.r_[0, 100 * h / h.sum(), 0], where="post", color=S2S_COLORS[g], lw=3.2)
        ax.plot(E[g].peak_anomaly.mean(), 72 - 5 * i, "v", color=S2S_COLORS[g], ms=15)
    ax.set_ylim(0, 78)
    _panel(ax, "(b) Peak Tmax anomaly (triangles: mean)", "Share of events (%)", "K")
    ax = fig.add_subplot(gs[1, :])
    a = asp[asp.group == "ERA5"].set_index("year").HWF
    ax.bar(a.index, a, color="0.75", width=0.8, zorder=1)
    ax.bar([2012], [a[2012]], color="0.75", edgecolor="k", lw=3, width=0.8, zorder=2)
    for g, dx in zip(SOURCES, (-0.17, 0.17)):
        q = asp[(asp.group == g) & (asp.threshold == "model")].groupby("year").HWF
        ax.vlines(q.mean().index + dx, q.min(), q.max(), color=S2S_COLORS[g], lw=2.6, alpha=0.55, zorder=3)
        ax.plot(q.mean().index + dx, q.mean(), "o", color=S2S_COLORS[g], ms=8, zorder=4)
    ax.text(2011.4, a[2012] - 1, "2012", ha="right", va="top", fontsize="medium")
    ax.set_xlim(1979.2, 2018.8)
    _panel(ax, "(c) Heat-wave days in June-July (dots: ensemble mean, lines: all members)", "Days")
    ax = fig.add_subplot(gs[2, 0])
    q = infl[(infl.stat == "HWF") & (infl.score == "ACC")].set_index(["source", "years"])
    for i, y in enumerate(("all years", "without 2012")):
        for g, dx in zip(SOURCES, (-0.12, 0.12)):
            z = q.loc[(g, y)]
            _err(ax, i + dx, z.value, z.lo, z.hi, S2S_COLORS[g])
    ax.set_xticks([0, 1]), ax.set_xticklabels(["all years", "without 2012"]), ax.set_xlim(-0.5, 1.5)
    _panel(ax, "(d) Heat-wave days, forecast from 1 May", "Correlation", zero=True)
    ax = fig.add_subplot(gs[2, 1])
    o = onset[onset.statistic == "P_minus_chance"].set_index(["source", "window"])
    for i, w in enumerate((3, 7, 14)):
        for g, dx in zip(SOURCES, (-0.12, 0.12)):
            z = 100 * o.loc[(g, w), ["value", "lo", "hi"]].astype(float)
            _err(ax, i + dx, z.value, z.lo, z.hi, S2S_COLORS[g])
    ax.set_xticks(range(3)), ax.set_xticklabels(["±3 days", "±7 days", "±14 days"]), ax.set_xlim(-0.5, 2.5)
    _panel(ax, "(e) Members with the right onset date", "Above chance (%)", zero=True)
    _legend(fig, [_line(S2S_COLORS[g], L[g]) for g in G], 3)
    return fig


# ----------------------------------------------------------------------
# Figure 3: circulation and ridge persistence
# ----------------------------------------------------------------------
HAZARD = {"up_k": "Upstream trough\nshallower", "down_k": "Downstream heights\nhigher", "amp_k": "Ridge\nstronger", "clear_k": "Skies\nclearer",
          "dry_k": "Land\ndrier"}


def plot_circulation(ctx, comp: xr.Dataset, hz: pd.DataFrame, trough: dict, target: float, *, vmax: float = 60.0, figsize=None):
    """(a-i) eddy Z500 before and at onset, ERA5 and both sources; (j) what goes with the end of a ridge; (k) the 13-day
    upstream trough in all summers, with 2012."""
    import cartopy.crs as ccrs
    from matplotlib.patches import Patch
    from util.fcst_init_plotting import fs
    fig = _figure(14.0, 14.5, figsize)
    gs = fig.add_gridspec(5, 6, height_ratios=[1, 1, 1, 1.45, 0.01])
    pc, W, G = ccrs.PlateCarree(), ("d-7 to d-3", "d-2 to d0", "d+1 to d+5"), ("ERA5", *SOURCES)
    names = ("7 to 3 days before", "2 days before to onset", "1 to 5 days after")
    lev = [x for x in np.arange(-vmax, vmax + 1, 10) if x]
    axm = []
    for i, g in enumerate(G):
        for j, w in enumerate(W):
            ax = fig.add_subplot(gs[i, 2 * j:2 * j + 2], projection=ccrs.PlateCarree(central_longitude=235))
            z, lo, hi = (comp[v].sel(group=g, window=w) for v in ("maps", "maps_lo", "maps_hi"))
            im = ax.contourf(comp.lon, comp.lat, z, levels=lev, cmap="RdBu_r", extend="both", transform=pc)
            yy, xx = np.meshgrid(comp.lat, comp.lon, indexing="ij")
            s = ((lo > 0) | (hi < 0)).values
            ax.scatter(xx[s], yy[s], s=2.0, c="k", lw=0, transform=pc)
            ax.coastlines(lw=0.6, color="0.35")
            _box(ax, ctx.cfg.ridge_box, pc, color="k", lw=2.4)
            _box(ax, PS.UP_BOX, pc, color="0.35", lw=2.4, ls=(0, (3, 1.2)))
            ax.set_extent([150, 325, 21, 75], crs=pc), ax.set_aspect("auto"), ax.grid(False)
            ax.set_title(f"({'abcdefghi'[3 * i + j]}) {ctx.labels[g]}, {names[j]}", loc="left", fontsize=0.72 * fs("title"))
            axm.append(ax)
    cb = fig.colorbar(im, ax=axm, orientation="vertical", pad=0.01, aspect=34, shrink=0.9)
    cb.set_ticks([-60, -40, -20, 20, 40, 60]), cb.set_label("Eddy Z500 anomaly (m)", labelpad=12)
    ax = fig.add_subplot(gs[3, :3])
    q = hz[hz.kind == "coef"].set_index(["group", "predictor"])
    for i, p in enumerate(HAZARD):
        for g, dx in zip(G, (-0.22, 0, 0.22)):
            z = 100 * q.loc[(g, p), ["value", "lo", "hi"]].astype(float)
            _err(ax, i + dx, z.value, z.lo, z.hi, S2S_COLORS[g], ms=11)
    ax.set_xticks(range(len(HAZARD))), ax.set_xticklabels(HAZARD.values(), fontsize=0.66 * fs("tick"))
    _panel(ax, "(j) Change in the daily chance a ridge ends", "% points per s.d.", zero=True)
    ax = fig.add_subplot(gs[3, 3:])
    b = np.arange(-90, 91, 10)
    for g in G:
        h, _ = np.histogram(np.clip(trough[g], -89, 89), b)
        ax.step(np.r_[b[0], b], np.r_[0, 100 * h / h.sum(), 0], where="post", color=S2S_COLORS[g], lw=3.2)
    ax.axvline(target, color="k", lw=3.2, ls="--")
    ax.set_ylim(0, None), ax.set_xlim(-90, 90)
    _panel(ax, "(k) 13-day upstream trough, June-July", "Share (%)", "Eddy Z500 anomaly (m)")
    _legend(fig, [_line(S2S_COLORS[g], ctx.labels[g]) for g in G] + [_line("k", "ERA5, 24 June-6 July 2012", ls="--"),
            Patch(fc="none", ec="k", lw=3, label="ridge box"), Patch(fc="none", ec="0.35", lw=3, ls="--", label="trough box")], 3)
    return fig


# ----------------------------------------------------------------------
# Figure 4: DART effect by phase
# ----------------------------------------------------------------------
DART = {"none": "free-running states", "atmosphere": "DART atmosphere", "land": "DART land", "both": "DART both"}
QUANTITY = {"Tmax": ("Tmax", "K"), "ridge": ("Ridge", "m"), "soil": ("Root-zone water", "s.d."), "EF": ("Evaporative fraction", "%")}


def plot_phases(b: pd.DataFrame, styles: dict, *, figsize=None):
    """Left: error by phase; right: share of the free-running error removed (only where that error is clear)."""
    fig = _figure(14.0, 15.0, figsize)
    gs = fig.add_gridspec(5, 2, height_ratios=[1, 1, 1, 1, 0.01])
    q = b.set_index(["quantity", "phase", "dart"])
    ph = list(PHASES)
    tick = [p.replace("June-7", "June-\n7") for p in ph]
    for i, (v, (name, unit)) in enumerate(QUANTITY.items()):
        e, s = fig.add_subplot(gs[i, 0]), fig.add_subplot(gs[i, 1])
        for j, p in enumerate(ph):
            for r, dx in zip(ROLES, (-0.27, -0.09, 0.09, 0.27)):
                z, c = q.loc[(v, p, r)], styles[ROLES[r]]["color"]
                _err(e, j + dx, z.error, z.lo, z.hi, c, ms=10)
                if r != "none" and np.isfinite(z.removed):
                    _err(s, j + dx, z.removed, z.removed_lo, z.removed_hi, c, ms=10)
            if not np.isfinite(q.loc[(v, p, "both")].removed):
                s.text(j, 50, "no clear\nerror", ha="center", va="center", fontsize="x-small", color="0.4")
        for ax in (e, s):
            ax.set_xticks(range(len(ph))), ax.set_xticklabels(tick if i == 3 else [""] * len(ph), fontsize="x-small"), ax.set_xlim(-0.5, len(ph) - 0.5)
        s.axhline(100, color="0.4", lw=1.6, ls="--")
        s.set_ylim(-40, 200)
        _panel(e, f"({'aceg'[i]}) {name}: error", unit, zero=True)
        _panel(s, f"({'bdfh'[i]}) {name}: error removed", "%", zero=True)
    _legend(fig, [_dot(styles[c]["color"], DART[r]) for r, c in ROLES.items()], 4)
    return fig


# ----------------------------------------------------------------------
# Figure 5: start date
# ----------------------------------------------------------------------
def plot_starts(s: pd.DataFrame, *, figsize=None):
    """Ridge and Tmax error of E3SM-DART/DART against the start date, over the onset and the whole event."""
    fig = _figure(13.5, 9.0, figsize)
    gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 0.01])
    inits, rng, k = sorted(s.init.unique()), np.random.default_rng(3), 0
    x = np.array([(pd.Timestamp(i) - pd.Timestamp(inits[0])).days for i in inits], float)
    lab = [f"{pd.Timestamp(i):%-d %b}\n(wk {(pd.Timestamp(ONSET[0]) - pd.Timestamp(i)).days // 7 + 1})" for i in inits]
    for i, (v, name, unit) in enumerate((("ridge", "Ridge", "m"), ("tmax", "Tmax", "K"))):
        for j, sp in enumerate(("23-28 June", "23 June-7 July")):
            ax = fig.add_subplot(gs[i, j])
            for col, open_, dx in ((("ridge", False, 0),) if v == "ridge" else (("tmax_actual", False, -0.45), ("tmax_anomaly", True, 0.45))):
                for x0, init in zip(x, inits):
                    y = s[(s.init == init) & (s.span == sp)][col].to_numpy()
                    if not open_:
                        ax.scatter(x0 + dx + rng.uniform(-0.5, 0.5, len(y)), y, s=26, color=HN.COLORS[FREE], alpha=0.35, lw=0)
                    _err(ax, x0 + dx, *boot_mean(y), HN.COLORS[FREE], open_=open_)
            ax.set_xticks(x), ax.set_xticklabels(lab, fontsize="small"), ax.set_xlim(-2, x[-1] + 2)
            _panel(ax, f"({'abcd'[k]}) {name} error, {sp}", unit, zero=True)
            k += 1
    c = HN.COLORS[FREE]
    _legend(fig, [_dot(c, "ensemble mean (Tmax: actual)"), _dot(c, "ensemble mean, anomalies", mfc="w", mew=2.4), _dot(c, "members", ms=6, alpha=0.4)], 3)
    return fig


# ----------------------------------------------------------------------
# Figure 6: nudging
# ----------------------------------------------------------------------
PAIR_COLORS = {"Asia - free": HN.COLORS[ASIA], "Pacific - free": HN.COLORS[PAC], "Pacific - Asia": "0.4"}


def plot_nudging(ctx, n: xr.Dataset, pe: pd.DataFrame, *, vmax: float = 80.0, figsize=None):
    """(a-d) eddy Z500 of 23 June-7 July; (e, f) daily ridge and Tmax anomaly; (g, h) paired differences by phase."""
    import cartopy.crs as ccrs
    from matplotlib.patches import Patch
    order, pc = (FREE, ASIA, PAC), ccrs.PlateCarree()
    fig = _figure(13.5, 15.0, figsize)
    gs = fig.add_gridspec(5, 2, height_ratios=[1, 1, 1.15, 1.0, 0.01])
    lev, axm = [x for x in np.arange(-vmax, vmax + 1, 10) if x], []
    maps = [("ERA5", _mean(n.obs, EVENT))] + [(HN.LABELS[c], _mean(n.Z.sel(config=c), EVENT).mean("member")) for c in order]
    for k, (name, z) in enumerate(maps):
        ax = fig.add_subplot(gs[k // 2, k % 2], projection=ccrs.PlateCarree(central_longitude=235))
        im = ax.contourf(z.lon, z.lat, z, levels=lev, cmap="RdBu_r", extend="both", transform=pc)
        ax.coastlines(lw=0.7, color="0.35")
        _box(ax, ctx.cfg.ridge_box, pc, color="k", lw=3)
        _box(ax, PS.UP_BOX, pc, color="0.35", lw=3, ls=(0, (3, 1.2)))
        c = order[k - 1] if k else None
        if c == PAC:                     # the Asian window ends at 140E, west of the maps (figure 1)
            (s, u), (w, e) = HN.WINDOWS[c]["lat"], HN.WINDOWS[c]["lon"]
            s = max(s, float(n.lat.min()))
            ax.fill([w, e, e, w], [s, s, u, u], facecolor="none", edgecolor=HN.COLORS[c], hatch="//", lw=3, transform=pc)
        ax.set_extent([140.5, 329, 21, 75], crs=pc), ax.set_aspect("auto"), ax.grid(False)
        ax.set_xticks([180, 220, 260, 300], crs=pc), ax.set_xticklabels(["180", "140W", "100W", "60W"])
        ax.set_yticks([30, 50, 70], crs=pc), ax.set_yticklabels(["30N", "50N", "70N"])
        ax.set_title(f"({'abcd'[k]}) {name}", loc="left")
        axm.append(ax)
    cb = fig.colorbar(im, ax=axm, orientation="vertical", pad=0.01, aspect=30, shrink=0.9)
    cb.set_ticks([-80, -60, -40, -20, 20, 40, 60, 80]), cb.set_label("Eddy Z500 anomaly (m)", labelpad=12)
    t = n.time.to_index()
    for j, (title, m, o, unit) in enumerate((("(e) Ridge", ridge_index(ctx.cfg, n.Z), ridge_index(ctx.cfg, n.obs), "m"),
                                             ("(f) Tmax anomaly", n.tmax, n.tmax_obs, "K"))):
        ax = fig.add_subplot(gs[2, j])
        HD._dates(ax, t)
        ax.axvspan(pd.Timestamp(EVENT[0]) - pd.Timedelta(hours=12), pd.Timestamp(EVENT[1]) + pd.Timedelta(hours=12), color=SHADE, alpha=0.5, lw=0)
        HD._daily(ax, t, m, order)
        ax.plot(t, o, color="k", lw=3.4)
        _panel(ax, title, unit, zero=True)
    spans = ("23-28 June", "29 June-7 July", "23 June-7 July")
    q = pe.set_index(["measure", "span", "pair"])
    for j, (meas, title, unit) in enumerate((("ridge (m)", "(g) Ridge: paired differences", "m"), ("Tmax (K)", "(h) Tmax: paired differences", "K"))):
        ax = fig.add_subplot(gs[3, j])
        for i, sp in enumerate(spans):
            for p, dx in zip(PAIRS, (-0.2, 0, 0.2)):
                z = q.loc[(meas, sp, p)]
                _err(ax, i + dx, z.difference, z.lo, z.hi, PAIR_COLORS[p])
        ax.set_xticks(range(3)), ax.set_xticklabels(["23-28 June", "29 June-\n7 July", "23 June-\n7 July"]), ax.set_xlim(-0.5, 2.5)
        _panel(ax, title, unit, zero=True)
    _legend(fig, [_line("k", "ERA5")] + [_line(HN.COLORS[c], HN.LABELS[c]) for c in order]
            + [_dot(c, p.replace(" - ", " minus ")) for p, c in PAIR_COLORS.items()]
            + [Patch(fc="none", ec="k", lw=3, label="ridge box"), Patch(fc="none", ec="0.35", lw=3, ls="--", label="trough box"),
               Patch(fc="none", ec="0.4", hatch="//", label="nudged region")], 4)
    return fig


# ----------------------------------------------------------------------
# Figure 7: heat for a given ridge
# ----------------------------------------------------------------------
LINE_COLORS = {"ERA5 events": "k", "E3SM events": "#c98b2b", "E3SM on ERA5's dates": "#4a7c59"}


def plot_heat_ridge(pts, runs, lines, ranked, dep, *, figsize=None):
    """(a) own events, (b) members on fixed dates with the 2012 runs, (c) ERA5's events ranked by heat for their ridge,
    (d) departures of the 2012 runs from the two model lines and of ERA5 2012 from ERA5's."""
    fig = _figure(14.0, 12.5, figsize)
    gs = fig.add_gridspec(3, 2, height_ratios=[1.25, 1, 0.01])
    x = np.array([-80, 110])

    def line(ax, name):
        B = lines[name]
        g = np.linspace(*x, 40)
        y = B[1:, :1] + B[1:, 1:2] * g
        ax.fill_between(g, *np.percentile(y, [5, 95], 0), color=LINE_COLORS[name], alpha=0.2, lw=0)
        ax.plot(g, B[0, 0] + B[0, 1] * g, color=LINE_COLORS[name], lw=3.4, zorder=3)
    mod = pts.group.isin(SOURCES)
    era = pts[(pts.kind == "own") & (pts.group == "ERA5")]
    main = era[(era.year == 2012) & (era.onset == "06-23")].iloc[0]
    a = fig.add_subplot(gs[0, 0])
    d = pts[(pts.kind == "own") & mod]
    a.scatter(d.ridge, d.Tmax, s=22, color=LINE_COLORS["E3SM events"], alpha=0.35, lw=0)
    a.scatter(era.ridge, era.Tmax, s=90, color=[MARKED.get(y, "k") for y in era.year], edgecolor="k", lw=1.2, zorder=4)
    line(a, "E3SM events"), line(a, "ERA5 events")
    a.scatter(main.ridge, main.Tmax, s=620, marker="*", color=MARKED[2012], edgecolor="k", lw=1.4, zorder=6)
    _panel(a, "(a) Heat waves, first 6 days", "Tmax anomaly (K)", "Ridge (m)")
    b = fig.add_subplot(gs[0, 1])
    d = pts[(pts.kind == "fixed") & mod]
    b.scatter(d.ridge, d.Tmax, s=22, color=LINE_COLORS["E3SM on ERA5's dates"], alpha=0.35, lw=0)
    line(b, "E3SM on ERA5's dates")
    for c in (FREE, ASIA, PAC):
        g = runs[runs.run == c]
        b.scatter(g.ridge, g.Tmax, s=80, color=HN.COLORS[c], edgecolor="w", lw=0.8, zorder=4)
        b.scatter(g.ridge.mean(), g.Tmax.mean(), s=380, marker="D", color=HN.COLORS[c], edgecolor="k", lw=2, zorder=5)
    b.scatter(main.ridge, main.Tmax, s=620, marker="*", color=MARKED[2012], edgecolor="k", lw=1.4, zorder=6)
    _panel(b, "(b) E3SM members on fixed dates", "Tmax anomaly (K)", "Ridge (m)")
    for ax in (a, b):
        ax.set_xlim(*x), ax.set_ylim(-7, 10)
        ax.axhline(0, color="k", lw=1), ax.axvline(0, color="k", lw=1)
    c = fig.add_subplot(gs[1, 0])
    big = ranked.year.isin(MARKED)
    c.bar(ranked["rank"], ranked.departure, color=[MARKED.get(y, "0.75") for y in ranked.year])
    for e in ranked[big].itertuples():
        day = pd.Timestamp(f"{e.year}-{e.onset}")
        c.text(e.rank, max(e.departure, 0) + 0.06, f"{day:%-d %b %Y}", ha="center", va="bottom", rotation=90, fontsize="x-small")
    c.set_ylim(ranked.departure.min() - 0.2, ranked.departure.max() + 1.3)
    _panel(c, "(c) ERA5 events: heat above ERA5's line", "K", f"Rank among {len(ranked)} events", zero=True)
    e = fig.add_subplot(gs[1, 1])
    q = dep.set_index(["line", "run"])
    for i, (ln, who) in enumerate((("E3SM on ERA5's dates", (FREE, ASIA, PAC)), ("E3SM events", (FREE, ASIA, PAC)))):
        for r, dx in zip(who, (-0.2, 0, 0.2)):
            z = q.loc[(ln, r)]
            _err(e, i + dx, z.departure, z.lo, z.hi, HN.COLORS[r], marker="D")
    v = ranked[(ranked.year == 2012) & (ranked.onset == "06-23")].departure.iloc[0]
    e.plot(2, v, "*", color=MARKED[2012], mec="k", ms=26)
    e.set_xticks(range(3)), e.set_xticklabels(["from E3SM on\nERA5's dates", "from E3SM\nevents", "ERA5 2012 from\nERA5 events"], fontsize="small"), e.set_xlim(-0.5, 2.5)
    _panel(e, "(d) June 2012: heat above each line", "K", zero=True)
    _legend(fig, [_dot("k", "ERA5 event"), _dot(MARKED[2012], "ERA5, 23-28 June 2012", "*", ms=20, mec="k")]
            + [_dot(v, f"ERA5, {k}", mec="k") for k, v in MARKED.items()] + [_line(LINE_COLORS[k], k) for k in LINES]
            + [_dot(HN.COLORS[k], HN.LABELS[k] + " (diamond: mean)", "D") for k in (FREE, ASIA, PAC)], 4)
    return fig


# ----------------------------------------------------------------------
# Figure 8: processes
# ----------------------------------------------------------------------
def _processes(m, r) -> list:
    """(name, runs, ERA5 or ERA5-Land, satellite, unit) of figure 8, unsmoothed; anomalies but the cloud effect."""
    an = lambda v: (m[v] - r[f"{v}_clim_amip"], r[f"{v}_obs"] - r[f"{v}_clim_obs"])
    rain, gpcp = an("PRECT")
    return [("Ridge", m.ridge, r.ridge_obs, None, "m"),
            ("Cloud effect on shortwave (actual)", m.SWCRE, r.SWCRE_obs, r.SWCRE_ceres, "W m$^{-2}$"),
            ("Surface shortwave", *an("FSDS"), r.FSDS_ceres - r.FSDS_clim_ceres, "W m$^{-2}$"),
            ("Rain, accumulated", rain.cumsum("time"), None, gpcp.cumsum("time"), "mm"),
            ("Root-zone water", m.SMz, r.SMz_obs, None, "s.d."),
            ("Latent heat flux", *an("LHFLX"), None, "W m$^{-2}$"), ("Sensible heat flux", *an("SHFLX"), None, "W m$^{-2}$"),
            ("850 hPa southerly wind", *an("V850"), None, "m s$^{-1}$"), ("850 hPa temperature", *an("T850"), None, "K"),
            ("Tmax", *an("TREFHTMX"), None, "K")]


DAILY = ("Ridge", "Rain, accumulated", "Root-zone water", "Tmax")      # figure 8: not smoothed


def process_means(m, r, spans: dict) -> pd.DataFrame:
    """Ensemble and reference values of figure 8 by span: means, for accumulated rain the value on the last day."""
    rows = []
    for name, x, o, sat, unit in _processes(m, r):
        f = (lambda y, sp: y.sel(time=sp[1])) if "accumulated" in name else _mean
        for lab, sp in spans.items():
            row = dict(process=name, unit=unit, span=lab)
            row.update({HN.LABELS[c]: float(f(x.sel(config=c), sp).mean()) for c in (FREE, ASIA, PAC)})
            row.update(ERA5=np.nan if o is None else float(f(o, sp)), satellite=np.nan if sat is None else float(f(sat, sp)))
            rows.append(row)
    return pd.DataFrame(rows)


def plot_processes(ctx, m, r, n, *, last: str = "2012-07-07", figsize=None):
    """Daily anomalies from the ridge to Tmax, in physical order (3-day running means but the ridge, rain, soil and Tmax)."""
    order = (FREE, ASIA, PAC)
    s = lambda x: x.rolling(time=3, center=True, min_periods=1).mean()
    P = [(k, *((x if x is None or k in DAILY else s(x)) for x in v), u) for k, *v, u in _processes(m, r)]
    fig = _figure(14.0, 17.0, figsize)
    gs = fig.add_gridspec(6, 2, height_ratios=[1] * 5 + [0.01])
    t = m.time.to_index()
    for k, (title, x, o, sat, unit) in enumerate(P):
        ax = fig.add_subplot(gs[k // 2, k % 2])
        HD._dates(ax, t)
        ax.axvspan(pd.Timestamp(EVENT[0]) - pd.Timedelta(hours=12), pd.Timestamp(EVENT[1]) + pd.Timedelta(hours=12), color=SHADE, alpha=0.5, lw=0)
        HD._daily(ax, t, x, order)
        for y, ls in ((o, "-"), (sat, (0, (3, 1.3)))):
            if y is not None:
                ax.plot(t, y, color="k", lw=3.2, ls=ls)
        ax.set_xlim(t[0], pd.Timestamp(last) + pd.Timedelta(hours=12))
        _panel(ax, f"({'abcdefghij'[k]}) {title}", unit, zero=True)
    _legend(fig, [_line(HN.COLORS[c], HN.LABELS[c]) for c in order] + [_line("k", "ERA5 (soil: ERA5-Land)"),
            _line("k", "CERES (cloud, shortwave), GPCP (rain)", ls=(0, (3, 1.3)))], 3)
    return fig
