"""What keeps a central-U.S. ridge in place once it forms (``s2s_heatwave_history`` 34).

Ridge episodes are defined from the ridge itself, not from heat waves: a day with the ridge-box eddy Z500 (sector
eddy of ``heatwave_precursor``) at or above ``ridge_day_m`` after two days below it starts an episode, which lasts
while the ridge stays at or above the threshold (one-day dips bridged). Each episode's length (persistence) is set
against what stands at its start:

* ``amp``: the ridge on the first day (control: a stronger start lasts longer by construction);
* ``down`` / ``up``: eddy Z500 downstream (40-60N, 80-50W; a downstream ridge or block) and upstream (35-55N,
  140-115W; the trough feeding the ridge) on the first day;
* ``speed``: the eastward phase speed of the 35-50N wave train over the three days before (deg/day; a stalled
  pattern is near zero);
* ``fsds`` / ``cld`` / ``omega``: the regional downward shortwave, total cloud and 500-hPa vertical velocity
  anomalies on the first day (the cloud-shortwave feedback of the main text's section 6.5);
* ``ef`` / ``soil``: the regional evaporative fraction and 0-10 cm soil water anomalies over the five days before
  (land).

Standardized multiple regression of the length on these, per dataset, with year-resampled intervals; long against
short episodes as composite maps. Associations, not causal attributions: the start-day quantities are themselves
partly the ridge's own doing.
"""
from __future__ import annotations

from dataclasses import replace

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from util.fcst_init_plotting import fs
from util.heatwave_history import (_boot_years, _lw, _panel_title, loyo_mean, read_model, read_observations)
from util.heatwave_precursor import _box_weights, _draw_map, _map_axes, ridge_index

ENV_VARIABLES = ("FSDS", "CLDTOT", "OMEGA500")
DOWN_BOX = dict(lat=(40.0, 60.0), lon=(280.0, 310.0))
UP_BOX = dict(lat=(35.0, 55.0), lon=(220.0, 245.0))
BAND_LON = (180.0, 310.0)
PREDICTORS = {"amp": "ridge on day 0 (m)", "down": "downstream eddy Z500, day 0 (m)",
              "up": "upstream eddy Z500, day 0 (m)", "speed": "wave phase speed, days -3 to 0 (deg/day)",
              "fsds": "shortwave anomaly, day 0 (W m-2)", "cld": "cloud anomaly, day 0",
              "omega": "omega500 anomaly, day 0 (hPa/day)", "ef": "EF anomaly, days -5 to -1",
              "soil": "0-10 cm soil water anomaly, days -5 to -1 (kg m-2)"}
INDEX_LABELS = {"clear": "clear sky / subsidence, day 0 (index)", "dry": "dry land, days -5 to -1 (index)"}
MAIN_PREDICTORS = ("amp", "down", "up", "speed", "clear", "dry")     # the correlated radiation and land terms combined



# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------
def cached_environment(hist, *, force: bool = False) -> dict:
    """{group: (year, [member,] day) regional daily FSDS, CLDTOT and OMEGA500} cached as
    ``history_persistence_env_<group>.nc`` in the workflow's main data directory."""
    from configs.output_paths import workflow_output_dirs
    from util.hind_case_io import cached_dataset
    cfg, p = hist.cfg, hist.cfg.paths
    c2 = replace(cfg, variables=ENV_VARIABLES)
    data_dir, _ = workflow_output_dirs(p.workflow_name, output_root=p.diagnostic_output_root)
    stamp = c2.stamp("years", "members", "n_days", "init_month", "region", "case_template", "sources",
                     "variables") + "|env1"
    out = {"ERA5": cached_dataset(data_dir / "history_persistence_env_ERA5.nc",
                                  lambda: read_observations(c2, p.observation_root, p.land_support_dir), stamp,
                                  force=force)}
    for s in cfg.sources:
        out[s] = cached_dataset(data_dir / f"history_persistence_env_{s}.nc",
                                lambda s=s: read_model(c2, s, p.land_support_dir), stamp, force=force)
    return out


def _anom(x: np.ndarray, half: int) -> np.ndarray:
    """(year, [member,] day) minus its leave-one-year-out daily mean (members pooled)."""
    clim = loyo_mean(x, half)
    return x - (clim if x.ndim == 2 else clim[:, None, :])


def _ef(lh: np.ndarray, sh: np.ndarray, min_turbulent: float = 10.0) -> np.ndarray:
    tot = lh + sh
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(tot > min_turbulent, lh / tot, np.nan)


def daily_inputs(cfg, fields: dict, series: dict, env: dict) -> dict:
    """{group: dict of (year, member, day) arrays}: ridge, downstream and upstream eddy Z500, the 35-50N band
    profile (year, member, day, lon) and the regional anomalies (FSDS, CLDTOT, OMEGA500, EF, soil water). ERA5
    gets a member axis of one."""
    out = {}
    for g, f in fields.items():
        z = f.Z500_eddy
        if "member" not in z.dims:
            z = z.expand_dims(member=[0], axis=1)
        d = {"ridge": ridge_index(cfg, z).values}
        for k, box in (("down", DOWN_BOX), ("up", UP_BOX)):
            b = z.sel(lat=slice(*box["lat"]), lon=slice(*box["lon"]))
            w = np.cos(np.deg2rad(b.lat))
            d[k] = ((b * w).sum("lat").mean("lon") / w.sum()).values
        band = z.sel(lat=slice(*cfg.ridge_box["lat"]), lon=slice(*BAND_LON))
        w = np.cos(np.deg2rad(band.lat))
        d["band"] = ((band * w).sum("lat") / w.sum()).transpose("year", "member", "day", "lon").values
        d["band_lon"] = band.lon.values
        s, e, half = series[g], env[g], cfg.half_window

        def an(x):
            a = _anom(x, half)
            return a[:, None, :] if a.ndim == 2 else a

        d["fsds"], d["cld"], d["omega"] = (an(e[v].values) for v in ENV_VARIABLES)
        d["ef"] = an(_ef(s["LHFLX"].values, s["SHFLX"].values))
        d["soil"] = an(s["SOILWATER_10CM"].values)
        d["years"] = f.year.values
        out[g] = d
    return out


# ---------------------------------------------------------------------------
# Episodes
# ---------------------------------------------------------------------------
def _runs(flag: np.ndarray, gap: int) -> list[tuple[int, int]]:
    """(start, end) inclusive runs of True, bridging dips of at most ``gap`` days."""
    idx = np.flatnonzero(flag)
    if idx.size == 0:
        return []
    runs, s, e = [], idx[0], idx[0]
    for i in idx[1:]:
        if i - e - 1 <= gap:
            e = i
        else:
            runs.append((s, e)); s = e = i
    runs.append((s, e))
    return runs


def _speed(band: np.ndarray, t0: int, t1: int, dlon: float, max_shift: int = 10) -> float:
    """Mean eastward shift (deg/day) of the band profile from day to day over t0..t1 (best-correlating shift)."""
    out = []
    for t in range(t0, t1):
        a, b = band[t], band[t + 1]
        if not (np.isfinite(a).all() and np.isfinite(b).all()):
            continue
        best, rbest = 0, -np.inf
        for s in range(-max_shift, max_shift + 1):
            x, y = (a[: a.size - s], b[s:]) if s >= 0 else (a[-s:], b[: b.size + s])
            r = np.corrcoef(x, y)[0, 1]
            if r > rbest:
                best, rbest = s, r
        out.append(best * dlon)
    return float(np.mean(out)) if out else np.nan


def episodes(cfg, inputs: dict, *, first: str = "06-01", last: str = "07-15", end: str = "07-31", gap: int = 1,
             fresh: int = 2, cap: int = 21, origin: str | None = None) -> pd.DataFrame:
    """One row per ridge episode starting ``first``..``last`` (after ``fresh`` days below the threshold): group,
    year, member, start (day index from the start month), ``length`` (days, censored at ``end``: ``censored``) and
    the predictors of ``PREDICTORS``."""
    d0 = pd.Timestamp(f"2001-{origin or f'{cfg.init_month:02d}-01'}")    # day index 0 (``origin``: "MM-DD")
    i_first, i_last, i_end = ((pd.Timestamp(f"2001-{x}") - d0).days for x in (first, last, end))
    thr = cfg.ridge_day_m
    rows = []
    for g, d in inputs.items():
        dlon = float(np.diff(d["band_lon"][:2])[0])
        ny, nm, nd = d["ridge"].shape
        for yi in range(ny):
            for mi in range(nm):
                r = d["ridge"][yi, mi, : i_end + 1]
                if not np.isfinite(r).any():
                    continue
                for s, e in _runs(r >= thr, gap):
                    if s < max(i_first, fresh + 3) or s > i_last or (r[s - fresh: s] >= thr).any():
                        continue
                    length = e - s + 1
                    pre = slice(s - 5, s)
                    rows.append(dict(
                        group=g, year=int(d["years"][yi]), member=mi, start=s, length=min(length, cap),
                        censored=bool(e >= i_end or length >= cap),
                        amp=r[s], down=d["down"][yi, mi, s], up=d["up"][yi, mi, s],
                        speed=_speed(d["band"][yi, mi], s - 3, s, dlon),
                        fsds=d["fsds"][yi, mi, s], cld=d["cld"][yi, mi, s], omega=d["omega"][yi, mi, s],
                        ef=np.nanmean(d["ef"][yi, mi, pre]), soil=np.nanmean(d["soil"][yi, mi, pre])))
    return pd.DataFrame(rows)


def add_indices(ep: pd.DataFrame) -> pd.DataFrame:
    """``clear`` = mean z-score of shortwave, minus cloud and omega500 (they correlate at 0.7-0.9); ``dry`` = minus
    the mean z-score of EF and soil water (0.8). z-scores within each group."""
    ep = ep.copy()

    def z(x):
        return (x - x.mean()) / x.std()

    for _, d in ep.groupby("group"):
        parts = [z(d[v]) * sg for v, sg in (("fsds", 1), ("cld", -1), ("omega", 1)) if d[v].notna().any()]
        ep.loc[d.index, "clear"] = pd.concat(parts, axis=1).mean(1) if parts else np.nan   # the terms present
        ep.loc[d.index, "dry"] = -(z(d.ef) + z(d.soil)) / 2
    return ep


def tercile_lengths(ep: pd.DataFrame, predictors=MAIN_PREDICTORS) -> pd.DataFrame:
    """Mean episode length in the lower, middle and upper tercile of each predictor, per group."""
    rows = []
    for g, d in ep.groupby("group", sort=False):
        for p in predictors:
            q = pd.qcut(d[p], 3, labels=["low", "mid", "high"])
            for k, v in d.groupby(q, observed=True).length.mean().items():
                rows.append(dict(group=g, predictor=p, tercile=k, length=v))
    return pd.DataFrame(rows)


HAZARD_PREDICTORS = ("amp_k", "trend_k", "down_k", "up_k", "clear_k", "dry_k")
HAZARD_LABELS = {"amp_k": "ridge on day k (m)", "trend_k": "ridge change from day k-1 (m)",
                 "down_k": "downstream eddy Z500, day k (m)", "up_k": "upstream eddy Z500, day k (m)",
                 "clear_k": "clear sky / subsidence, day k (index)", "dry_k": "dry land, day k (index)"}


def hazard_table(cfg, inputs: dict, ep: pd.DataFrame) -> pd.DataFrame:
    """One row per day k of every episode (not its censored end): ``end`` = 1 when the episode ends after day k,
    with the state on day k (ridge, its one-day change, downstream and upstream eddy Z500, the clear-sky and dry-land
    indices from the same-day anomalies, z-scored within the group over all June-July days)."""
    rows = []
    for g, d in inputs.items():
        e = ep[ep.group == g]
        ny = len(d["years"])
        zs = {}
        for k in ("fsds", "cld", "omega", "ef", "soil"):
            x = d[k][..., 31:92] if d[k].shape[-1] >= 92 else d[k]
            mu, sd = np.nanmean(x), np.nanstd(x)
            zs[k] = (d[k] - mu) / sd if np.isfinite(sd) and sd > 0 else np.full_like(d[k], np.nan)
        yi = {int(y): i for i, y in enumerate(d["years"])}
        for r in e.itertuples():
            i = yi[int(r.year)]
            for k in range(int(r.length)):
                t = int(r.start) + k
                last = k == int(r.length) - 1
                if last and r.censored:
                    break
                clear = np.nanmean([zs["fsds"][i, r.member, t], -zs["cld"][i, r.member, t], zs["omega"][i, r.member, t]])
                dry = -np.nanmean([zs["ef"][i, r.member, t], zs["soil"][i, r.member, t]])
                rows.append(dict(group=g, year=r.year, member=r.member, start=r.start, day=k, end=int(last),
                                 amp_k=d["ridge"][i, r.member, t], trend_k=d["ridge"][i, r.member, t] - d["ridge"][i, r.member, t - 1],
                                 down_k=d["down"][i, r.member, t], up_k=d["up"][i, r.member, t], clear_k=clear, dry_k=dry))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Statistics
# ---------------------------------------------------------------------------
def _ols_std(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    ok = np.isfinite(x).all(1) & np.isfinite(y)
    x, y = x[ok], y[ok]
    xs = (x - x.mean(0)) / x.std(0)
    X = np.column_stack([np.ones(len(y)), xs])
    return np.linalg.lstsq(X, y, rcond=None)[0][1:]          # days per SD


def persistence_model(cfg, ep: pd.DataFrame, predictors=tuple(PREDICTORS), *, n_boot: int = 1000,
                      seed: int = 0, target: str = "length") -> pd.DataFrame:
    """Per group: standardized multiple-regression coefficients (days of persistence per SD of the predictor)
    and the simple correlations with the length; 5-95 % from resampling years (episodes of a year together);
    ``diff``: the group minus ERA5 on the same resampled years."""
    groups = list(ep.group.unique())
    years = np.sort(ep.year.unique())
    boot = _boot_years(years, n_boot, seed)
    P = list(predictors)
    res = {}
    for g in groups:
        e = ep[ep.group == g]
        by = {y: e[e.year == y] for y in years}
        coefs, cors = [], []
        for k in range(len(boot) + 1):
            ys = years if k == 0 else boot[k - 1]
            s = pd.concat([by[y] for y in ys if len(by[y])], ignore_index=True)
            x, y = s[P].to_numpy(float), s[target].to_numpy(float)
            coefs.append(_ols_std(x, y))
            cors.append([pd.Series(x[:, j]).corr(pd.Series(y)) for j in range(len(P))])
        res[g] = (np.array(coefs), np.array(cors), len(e))
    rows = []
    for g, (cb, rb, n) in res.items():
        for j, p in enumerate(P):
            for kind, arr in (("coef", cb), ("r", rb)):
                lo, hi = np.nanpercentile(arr[1:, j], [5, 95])
                row = dict(group=g, predictor=p, kind=kind, value=arr[0, j], lo=lo, hi=hi, n=n)
                if g != "ERA5" and "ERA5" in res:
                    dd = arr[:, j] - (res["ERA5"][0] if kind == "coef" else res["ERA5"][1])[:, j]
                    row.update(diff=dd[0], diff_lo=np.nanpercentile(dd[1:], 5), diff_hi=np.nanpercentile(dd[1:], 95))
                rows.append(row)
    return pd.DataFrame(rows)


def episode_summary(ep: pd.DataFrame) -> pd.DataFrame:
    """Episodes per member-season, length distribution and censoring per group."""
    g = ep.groupby("group")
    return pd.DataFrame({"episodes": g.size(), "per_season": g.size() / g.apply(lambda d: d[["year", "member"]]
                                                                               .drop_duplicates().shape[0]),
                         "length_mean": g.length.mean(), "length_median": g.length.median(),
                         "share_ge6": g.length.apply(lambda x: (x >= 6).mean()),
                         "censored": g.censored.mean()})


def predicted_length(cfg, ep: pd.DataFrame, row: pd.Series, group: str, predictors=tuple(PREDICTORS)) -> float:
    """Length predicted for ``row`` by the (unstandardized) multiple regression fitted on ``group``."""
    e = ep[ep.group == group]
    P = list(predictors)
    x, y = e[P].to_numpy(float), e.length.to_numpy(float)
    ok = np.isfinite(x).all(1) & np.isfinite(y)
    X = np.column_stack([np.ones(ok.sum()), x[ok]])
    b = np.linalg.lstsq(X, y[ok], rcond=None)[0]
    return float(b[0] + np.dot(b[1:], row[P].to_numpy(float)))


def long_short_maps(cfg, fields: dict, ep: pd.DataFrame, *, long_days: int = 6, short_days: int = 3,
                    lag: int = 0) -> xr.Dataset:
    """Eddy Z500 on day ``lag`` of long (>= ``long_days``) and short (<= ``short_days``) episodes per group, and
    their difference."""
    out = {}
    for g, f in fields.items():
        z = f.Z500_eddy.values
        z = z[:, None] if z.ndim == 4 else z
        e = ep[ep.group == g]
        yi = {y: i for i, y in enumerate(f.year.values)}
        def mean(sel):
            return np.nanmean([z[yi[r.year], r.member, r.start + lag] for r in sel.itertuples()], 0)
        out[g] = (mean(e[e.length >= long_days]), mean(e[e.length <= short_days]),
                  int((e.length >= long_days).sum()), int((e.length <= short_days).sum()))
    ref = next(iter(fields.values()))
    return xr.Dataset({"long": (("group", "lat", "lon"), np.stack([v[0] for v in out.values()])),
                       "short": (("group", "lat", "lon"), np.stack([v[1] for v in out.values()]))},
                      coords=dict(group=list(out), lat=ref.lat.values, lon=ref.lon.values),
                      attrs={f"n_{g}": f"{v[2]} long, {v[3]} short" for g, v in out.items()})


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------
def plot_coefficients(cfg, pm: pd.DataFrame, labels: dict, *, kind: str = "coef", scale: float = 1.0,
                      xlabel: str | None = None, panel: str | None = None, title=None, figsize=None,
                      unit: str = "episodes"):
    """One row per predictor: the coefficient (or correlation) of each group with 5-95 %."""
    from util.heatwave_history import COLORS, _panel_grid, _shared_legend
    P = list(dict.fromkeys(pm.predictor))
    groups = list(dict.fromkeys(pm.group))
    fig, axes = _panel_grid(1, 1, figsize=figsize, dates=False, aspect=0.9, panel_width=9.0)
    ax = axes.flat[0]
    d = pm[pm.kind == kind]
    for k, g in enumerate(groups):
        s = d[d.group == g].set_index("predictor").reindex(P)
        y = np.arange(len(P)) + (k - (len(groups) - 1) / 2) * 0.22
        c = COLORS.get(g, f"C{k}")
        s = s.assign(value=s.value * scale, lo=s.lo * scale, hi=s.hi * scale)
        ax.errorbar(s.value, y, xerr=[s.value - s.lo, s.hi - s.value], fmt="o", ms=11, color=c, capsize=4,
                    lw=_lw(2), label=f"{labels.get(g, g)} ({int(s.n.iloc[0])} {unit})")
    ax.axvline(0, color="0.4", lw=_lw(1))
    ax.set_yticks(range(len(P)))
    ax.set_yticklabels([{**PREDICTORS, **INDEX_LABELS, **HAZARD_LABELS}.get(p, p) for p in P], fontsize=fs("tick"))
    ax.invert_yaxis()
    ax.set_xlabel(xlabel or ("days of persistence per SD of the predictor" if kind == "coef" else
                             "correlation with persistence"), fontsize=fs("label"))
    ax.set_title(_panel_title(panel or ("(a) what goes with a longer ridge episode" if kind == "coef" else
                                        "(a) simple correlations")), loc="left", fontsize=fs("title"))
    _shared_legend(fig, ax.get_legend_handles_labels()[0], title=title, ncol=len(groups))
    return fig


def plot_long_short(cfg, maps: xr.Dataset, labels: dict, *, vmax: float = 60.0, title=None, figsize=None):
    """Rows: groups; columns: long episodes, short episodes, long minus short (eddy Z500 on the first day)."""
    fig, axes = _map_axes(maps.sizes["group"], 3, figsize, panel=(5.6, 2.3))
    lev = np.linspace(-vmax, vmax, 13)
    lat, lon = maps.lat.values, maps.lon.values
    cf = None
    for i, g in enumerate(maps.group.values):
        n = maps.attrs.get(f"n_{g}", "")
        for j, (name, a) in enumerate((("long", maps.long.sel(group=g).values),
                                       ("short", maps.short.sel(group=g).values),
                                       ("long minus short", (maps.long - maps.short).sel(group=g).values))):
            cf = _draw_map(axes[i, j], cfg, lat, lon, a, lev)
            for box in (DOWN_BOX, UP_BOX):
                (a0, a1), (o0, o1) = box["lat"], box["lon"]
                axes[i, j].plot([o0, o1, o1, o0, o0], [a0, a0, a1, a1, a0], color="m", lw=_lw(1.2),
                                transform=__import__("cartopy.crs").crs.PlateCarree())
            axes[i, j].set_title(_panel_title(f"({chr(97 + i)}{j + 1}) {labels.get(g, g)}, {name}"
                                              + (f" [{n}]" if j == 0 else "")), loc="left", fontsize=fs("title") * 0.72)
    cb = fig.colorbar(cf, ax=axes.ravel().tolist(), orientation="horizontal", shrink=0.5, pad=0.02)
    cb.set_label("eddy Z500 on the first ridge day (m); green: ridge box; magenta: downstream and upstream boxes",
                 fontsize=fs("label"))
    cb.ax.tick_params(labelsize=fs("tick"))
    if title:
        fig.suptitle(title, fontsize=fs("suptitle"))
    return fig



def _coef_axis(ax, pm, labels, *, kind="coef", scale=1.0, xlabel="", panel="", P=None):
    """One coefficient panel: a row per predictor, each group with its 5-95 % interval; returns the handles."""
    from util.heatwave_history import COLORS
    P = P or list(dict.fromkeys(pm.predictor))
    groups = list(dict.fromkeys(pm.group))
    d = pm[pm.kind == kind]
    for k, g in enumerate(groups):
        s = d[d.group == g].set_index("predictor").reindex(P)
        y = np.arange(len(P)) + (k - (len(groups) - 1) / 2) * 0.22
        s = s.assign(value=s.value * scale, lo=s.lo * scale, hi=s.hi * scale)
        ax.errorbar(s.value, y, xerr=[s.value - s.lo, s.hi - s.value], fmt="o", ms=11, color=COLORS.get(g, f"C{k}"),
                    capsize=4, lw=_lw(2), label=labels.get(g, g))
    ax.axvline(0, color="0.4", lw=_lw(1))
    ax.set_yticks(range(len(P)))
    ax.set_yticklabels([{**PREDICTORS, **INDEX_LABELS, **HAZARD_LABELS}.get(p, p) for p in P], fontsize=fs("tick"))
    ax.set_ylim(len(P) - 0.5, -0.5)
    ax.set_xlabel(xlabel, fontsize=fs("label"))
    ax.set_title(_panel_title(panel), loc="left", fontsize=fs("title"))
    ax.tick_params(labelsize=fs("tick"))
    ax.grid(alpha=0.3, lw=_lw(0.6), axis="x")
    return ax.get_legend_handles_labels()[0]


def plot_persistence_pair(cfg, pm: pd.DataFrame, hm: pd.DataFrame, labels: dict, *, title=None, figsize=None):
    """Paper figure block: (a) episode length on the first-day state (days per SD), (b) daily end probability on the
    state of each day (percentage points per SD); ERA5 and both model sources with 5-95 %."""
    from util.heatwave_history import _panel_grid, _shared_legend
    fig, axes = _panel_grid(1, 2, figsize=figsize, sharex=False, dates=False, aspect=1.0, panel_width=6.5)
    h = _coef_axis(axes.flat[0], pm, labels, xlabel="days of persistence per SD",
                   panel="(a) episode length, first-day state")
    _coef_axis(axes.flat[1], hm, labels, scale=100.0, xlabel="percentage points per SD",
               panel="(b) daily end probability")
    _shared_legend(fig, h, title=title, ncol=len(h))
    return fig


def plot_long_minus_short(cfg, maps: xr.Dataset, labels: dict, *, vmax: float = 60.0, title=None, figsize=None):
    """Paper figure block: long minus short episodes (eddy Z500 on the first ridge day), one map per group."""
    import cartopy.crs as ccrs
    G = list(maps.group.values)
    fig, axes = _map_axes(1, len(G), figsize, panel=(6.2, 2.6))
    lev = np.linspace(-vmax, vmax, 13)
    cf = None
    for j, g in enumerate(G):
        ax = axes[0, j]
        cf = _draw_map(ax, cfg, maps.lat.values, maps.lon.values, (maps.long - maps.short).sel(group=g).values, lev)
        for box in (DOWN_BOX, UP_BOX):
            (a0, a1), (o0, o1) = box["lat"], box["lon"]
            ax.plot([o0, o1, o1, o0, o0], [a0, a0, a1, a1, a0], color="m", lw=_lw(1.2), transform=ccrs.PlateCarree())
        ax.set_title(_panel_title(f"({chr(97 + j)}) {labels.get(g, g)}, long minus short"), loc="left",
                     fontsize=fs("title") * 0.85)
    cb = fig.colorbar(cf, ax=axes.ravel().tolist(), orientation="horizontal", shrink=0.5, pad=0.03)
    cb.set_label("eddy Z500 on the first ridge day, long minus short episodes (m)", fontsize=fs("label"))
    cb.ax.tick_params(labelsize=fs("tick"))
    if title:
        fig.suptitle(title, fontsize=fs("suptitle"))
    return fig

# ---------------------------------------------------------------------------
# The 2012 prescribed-SST members (hind_heatwave_2012 18)
# ---------------------------------------------------------------------------
def hind_inputs(cfg, hf: xr.Dataset, pathway: xr.Dataset) -> dict:
    """``daily_inputs`` for the 2012 runs: {configuration: arrays (init, member, day)} from the sector fields of
    ``heatwave_precursor.hind_fields`` (day 0 = their first day) and the regional pathway series (``LandPathway
    .series``: FSDS, EF_ATM, SM_1M as each member's departure from its configuration-and-start mean on the same day,
    so that climatology and forced signal drop out); ERA5 under "ERA5" (departures from the 2001-2014
    climatology are not available here: its shortwave and land terms are left out)."""
    days = hf.time.values
    out = {}
    band_lat = slice(*cfg.ridge_box["lat"])

    def box_mean(z, box):
        b = z.sel(lat=slice(*box["lat"]), lon=slice(*box["lon"]))
        w = np.cos(np.deg2rad(b.lat))
        return ((b * w).sum("lat").mean("lon") / w.sum()).values

    def band(z):
        b = z.sel(lat=band_lat, lon=slice(*BAND_LON))
        w = np.cos(np.deg2rad(b.lat))
        return ((b * w).sum("lat") / w.sum())

    for c in hf.config.values:
        z = hf.Z.sel(config=c)
        d = {"ridge": ridge_index(cfg, z).values, "down": box_mean(z, DOWN_BOX), "up": box_mean(z, UP_BOX)}
        d["band"] = band(z).transpose("init", "member", "time", "lon").values
        d["band_lon"] = band(z).lon.values
        for k, v in (("fsds", "FSDS"), ("ef", "EF_ATM"), ("soil", "SM_1M")):
            x = pathway[v].sel(config=c).reindex(time=days)
            x = x.rename(member_index="member") if "member_index" in x.dims else x
            x = (x - x.mean("member")).transpose("init", "member", "time").values
            n = d["ridge"].shape[1]
            d[k] = x[:, :n] if x.shape[1] >= n else np.pad(x, ((0, 0), (0, n - x.shape[1]), (0, 0)),
                                                             constant_values=np.nan)
        d["cld"] = d["omega"] = np.full_like(d["ridge"], np.nan)
        d["years"] = np.arange(hf.sizes["init"])
        out[str(c)] = d
    z = hf.obs.expand_dims(init=[0], member=[0])
    d = {"ridge": ridge_index(cfg, z).values, "down": box_mean(z, DOWN_BOX), "up": box_mean(z, UP_BOX)}
    d["band"] = band(z).transpose("init", "member", "time", "lon").values
    d["band_lon"] = band(z).lon.values
    for k in ("fsds", "cld", "omega", "ef", "soil"):
        d[k] = np.full_like(d["ridge"], np.nan)
    d["years"] = np.array([0])
    out["ERA5"] = d
    return out


def member_persistence(ep: pd.DataFrame, predictors, *, groups=("group", "year"), n_boot: int = 1000,
                       seed: int = 0) -> pd.DataFrame:
    """Pooled regression of episode length on ``predictors`` with ``groups`` means removed from every variable
    (configuration and start: the member spread only), standardized; days per SD with 5-95 % from resampling
    episodes within each group; and the within-group correlations."""
    m = ep.dropna(subset=list(predictors)).copy()
    cols = list(predictors) + ["length"]
    dm = m[cols] - m.groupby(list(groups))[cols].transform("mean")
    x = dm[list(predictors)].to_numpy(float)
    x = (x - x.mean(0)) / x.std(0)
    y = dm.length.to_numpy(float)
    keys = [g.index.values for _, g in m.reset_index(drop=True).groupby(list(groups))]
    rng = np.random.default_rng(seed)

    def fit(idx):
        return np.linalg.lstsq(np.column_stack([np.ones(idx.size), x[idx]]), y[idx], rcond=None)[0][1:]

    base = fit(np.arange(len(y)))
    boot = np.array([fit(np.concatenate([rng.choice(k, k.size) for k in keys])) for _ in range(n_boot)])
    r = [float(np.corrcoef(x[:, j], y)[0, 1]) for j in range(x.shape[1])]
    return pd.DataFrame(dict(predictor=list(predictors), coef=base, lo=np.percentile(boot, 5, 0),
                             hi=np.percentile(boot, 95, 0), r=r, n=len(y)))


def box_series(z: xr.DataArray, box: dict) -> xr.DataArray:
    """Cos-lat weighted mean of eddy Z500 ``z`` (..., lat, lon) over ``box``."""
    b = z.sel(lat=slice(*box["lat"]), lon=slice(*box["lon"]))
    w = np.cos(np.deg2rad(b.lat))
    return (b * w).sum("lat").mean("lon") / w.sum()


def trough_test(hf: xr.Dataset, names: dict, span, *, trough_m: float = -30.0, s2s: xr.Dataset | None = None):
    """Upstream eddy Z500 (``UP_BOX``) over ``span``: per F20TR member (and May-1 member with ``s2s``) its mean
    (``up_mean``) and the days at or below ``trough_m`` (``trough_days``); ERA5's values as a dict."""
    sl = dict(time=slice(*(np.datetime64(x, "ns") for x in span)))
    up, upo = box_series(hf.Z, UP_BOX).sel(**sl), box_series(hf.obs, UP_BOX).sel(**sl)
    obs = dict(up_mean=float(upo.mean()), trough_days=int((upo <= trough_m).sum()), days=int(upo.size))
    rows = []
    for c in up.config.values:
        for init in up.init.values:
            for j, name in enumerate(names[str(c)]):
                x = up.sel(config=c, init=init).isel(member=j).values
                if np.isfinite(x).all():
                    rows.append(dict(config=str(c), init=str(init)[:10], member=name, up_mean=float(x.mean()),
                                     trough_days=int((x <= trough_m).sum())))
    if s2s is not None:
        us = box_series(s2s.Z, UP_BOX).sel(**sl)
        for src in us.source.values:
            for j in us.member.values:
                x = us.sel(source=src, member=j).values
                rows.append(dict(config=str(src), init="05-01", member=f"EN{j + 1:02d}", up_mean=float(x.mean()),
                                 trough_days=int((x <= trough_m).sum())))
    return pd.DataFrame(rows), obs


def climatological_rank(fields_era5: xr.Dataset, value: float, *, days: int, first_day: int = 31,
                        last_day: int = 91) -> float:
    """Share of the ``days``-day means of ERA5's upstream eddy Z500 in June-July 1980-2018 (all years) below
    ``value``."""
    u = box_series(fields_era5.Z500_eddy, UP_BOX).isel(day=slice(first_day, last_day + 1))
    x = u.rolling(day=days).mean().values
    x = x[np.isfinite(x)]
    return float((x < value).mean())


def plot_trough_2012(cfg, hf: xr.Dataset, tt: pd.DataFrame, obs: dict, *, order, labels: dict, styles: dict,
                     span, s2s: xr.Dataset | None = None, title=None, figsize=None):
    """(a) Daily upstream eddy Z500 (the trough anchoring the ridge) and (b) the ridge-box eddy Z500, ERA5 against
    the members of every configuration (ensemble mean, 10-90 % shaded); (c) each member's mean over ``span``
    (box 25-75 %, whiskers 5-95 %), ERA5 dashed."""
    from util.heatwave_history import _panel_grid, _shared_legend
    fig, axes = _panel_grid(1, 3, figsize=figsize, sharex=False, dates=False, aspect=0.75, panel_width=6.0)
    t = pd.DatetimeIndex(hf.time.values)
    x = (t - pd.Timestamp(span[0])).days
    handles = []
    for k, (ser, lab) in enumerate(((lambda z: box_series(z, UP_BOX), "upstream eddy Z500 (m)"),
                                    (lambda z: ridge_index(cfg, z), "ridge-box eddy Z500 (m)"))):
        ax = axes.flat[k]
        for c in [o for o in order if o in hf.config.values]:
            v = ser(hf.Z.sel(config=c)).stack(m=("init", "member")).transpose("time", "m").values
            col = styles.get(c, {}).get("color", "0.5")
            ax.fill_between(x, np.nanpercentile(v, 10, 1), np.nanpercentile(v, 90, 1), color=col, alpha=0.12, lw=0)
            h, = ax.plot(x, np.nanmean(v, 1), color=col, lw=_lw(2), label=labels.get(c, c))
            if k == 0:
                handles.append(h)
        h, = ax.plot(x, ser(hf.obs).values, color="k", lw=_lw(3), label="ERA5 2012")
        if k == 0:
            handles.append(h)
        ax.axvspan(0, (pd.Timestamp(span[1]) - pd.Timestamp(span[0])).days, color="gold", alpha=0.15, lw=0)
        ax.axhline(0, color="0.5", lw=_lw(1))
        ax.set_xlabel(f"days from {pd.Timestamp(span[0]):%-d %B}", fontsize=fs("label"))
        ax.set_ylabel(lab, fontsize=fs("label"))
        ax.set_title(_panel_title(f"({chr(97 + k)}) {'upstream trough' if k == 0 else 'ridge'}"), loc="left",
                     fontsize=fs("title"))
    ax = axes.flat[2]
    groups = list(order) + ([s for s in s2s.source.values] if s2s is not None else [])
    data = [tt.loc[tt.config == g, "up_mean"].values for g in groups]
    bp = ax.boxplot(data, widths=0.6, patch_artist=True, whis=(5, 95), showfliers=False,
                    medianprops=dict(color="k", lw=_lw(1.5)))
    for p, g in zip(bp["boxes"], groups):
        p.set_facecolor(styles.get(g, {}).get("color", "0.7")); p.set_alpha(0.75)
    ax.axhline(obs["up_mean"], color="k", ls="--", lw=_lw(2))
    ax.set_xticks(range(1, len(groups) + 1))
    ax.set_xticklabels([labels.get(g, g) for g in groups], rotation=35, ha="right", fontsize=fs("tick") * 0.85)
    ax.set_ylabel("upstream eddy Z500 (m)", fontsize=fs("label"))
    ax.set_title(_panel_title(f"(c) member means, {pd.Timestamp(span[0]):%-d %b}-{pd.Timestamp(span[1]):%-d %b}"), loc="left", fontsize=fs("title"))
    handles.append(plt.Line2D([], [], color="gold", alpha=0.4, lw=8, label="trough window"))
    handles.append(plt.Line2D([], [], color="k", ls="--", lw=_lw(2), label="ERA5 2012 window mean"))
    _shared_legend(fig, handles, title=title, ncol=min(len(handles), 4))
    return fig
