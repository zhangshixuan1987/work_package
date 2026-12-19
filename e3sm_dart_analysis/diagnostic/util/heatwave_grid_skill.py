"""Per-cell heat skill of the S2S May-1 hindcasts over CONUS, grouped by land-atmosphere coupling strength
(``jupyter/s2s_heatwave_history`` 03; ``METHODS.md`` section 3).

Every 1-degree land cell of the nine NOAA climate regions (state-based, Karl and Koss 1984) is scored on its own
series with the rules of the regional analysis: the heat wave definition's temperature, leave-one-year-out (LOYO)
calendar-day climatology and percentile pooled over +- ``half_window`` days (and over members for the model:
each source's own lead-dependent threshold, drift removed), and June-July targets: the hot-day count, the heat wave
days (runs of at least ``min_event_days``) and the mean anomaly. Skill is the ACC over the start years of the
member-mean target against ERA5.

Cells are ranked within their region by two observed coupling indices (ERA5 / ERA5-Land, JJA of the start years)
and split in terciles (strong / moderate / weak):

* ``ef_t``: minus the interannual correlation of the JJA-mean evaporative fraction and the JJA-mean temperature
  (both detrended): large where a dry, low-EF summer is a hot summer.
* ``tci``: the terrestrial coupling index of Dirmeyer (2011), sigma(SM) x dLH/dSM = cov(SM', LH') / sigma(SM') of
  the daily JJA anomalies (0-10 cm ERA5-Land soil water, ERA5 latent heat flux), W m-2.
"""
from __future__ import annotations

import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from util.fcst_init_data import _ERA5_DAILY, _normalize
from util.heatwave_case import _parallel_map
from util.heatwave_history import _SM_FILE, COLORS, _mmdd_index, _member_paths, _detrend, file_variable

STATES_SHAPEFILE = Path.home() / ".local/share/cartopy/shapefiles/natural_earth/cultural/ne_50m_admin_1_states_provinces_lakes.shp"
# NOAA NCEI U.S. climate regions (Karl and Koss 1984), in panel order (3 x 3)
CLIMATE_REGIONS = {
    "Northwest": ("Washington", "Oregon", "Idaho"),
    "N. Rockies & Plains": ("Montana", "Wyoming", "North Dakota", "South Dakota", "Nebraska"),
    "Upper Midwest": ("Minnesota", "Wisconsin", "Michigan", "Iowa"),
    "West": ("California", "Nevada"),
    "Southwest": ("Utah", "Colorado", "Arizona", "New Mexico"),
    "Ohio Valley": ("Missouri", "Illinois", "Indiana", "Ohio", "Kentucky", "Tennessee", "West Virginia"),
    "Northeast": ("Maine", "New Hampshire", "Vermont", "Massachusetts", "Rhode Island", "Connecticut", "New York",
                  "New Jersey", "Pennsylvania", "Delaware", "Maryland", "District of Columbia"),
    "South": ("Kansas", "Oklahoma", "Texas", "Arkansas", "Louisiana", "Mississippi"),
    "Southeast": ("Alabama", "Georgia", "Florida", "South Carolina", "North Carolina", "Virginia"),
}
COUPLING = {"ef_t": "-corr(EF, T) of JJA means (ERA5)", "tci": "TCI = sigma(SM) dLH/dSM (ERA5-Land 0-10 cm, ERA5 LH)"}
COUPLING_SHORT = {"ef_t": "EF-T coupling", "tci": "SM-LH coupling (TCI)"}
TARGETS = {"hot_days": "hot days", "heatwave_days": "heat wave days", "mean_anomaly": "mean anomaly"}
TERCILES = ("Strong", "Moderate", "Weak")
TERCILE_COLORS = {"Strong": "#a6611a", "Moderate": "0.65", "Weak": "#018571"}
OBS_SEASON = ("06-01", "08-31")                  # coupling season (JJA), observations only
_GRID_VERSION = "|grid_v1"


# ---------------------------------------------------------------------------
# Region mask
# ---------------------------------------------------------------------------
def region_grid(lat: np.ndarray, lon: np.ndarray) -> np.ndarray:
    """(lat, lon) index into ``CLIMATE_REGIONS`` of the cell centre's state, -1 outside the nine regions."""
    import geopandas as gpd
    import regionmask
    st = gpd.read_file(STATES_SHAPEFILE)
    st = st[st.admin == "United States of America"].reset_index(drop=True)
    lon180 = np.where(lon > 180, lon - 360, lon)
    state = regionmask.from_geopandas(st, names="name", overlap=False).mask(lon180, lat).values
    names = st["name"].values
    lookup = {s: k for k, states in enumerate(CLIMATE_REGIONS.values()) for s in states}
    out = np.full(state.shape, -1, int)
    ok = np.isfinite(state)
    out[ok] = [lookup.get(names[int(i)], -1) for i in state[ok]]
    return out


# ---------------------------------------------------------------------------
# Reading
# ---------------------------------------------------------------------------
def _read_member_grid(job):
    path, box, n_days = job
    if not Path(path).is_file():
        return None
    with xr.open_dataset(path, decode_times=False) as ds:
        da = ds[Path(path).name.rsplit("_", 2)[0]].sel(lat=slice(*box["lat"]), lon=slice(*box["lon"]))
        v = da.values[:n_days].astype("float32")
    return v if v.shape[0] == n_days else None


def read_model_grid(cfg, source: str) -> xr.Dataset:
    """(year, member, day, lat, lon) daily temperature of ``heatwave_definition`` on ``map_box``."""
    years = np.arange(cfg.years[0], cfg.years[1] + 1)
    box = cfg.map_box
    jobs = [(_member_paths(cfg, source, int(y), int(m))["TREFHT"], box, cfg.n_days)
            for y in years for m in range(cfg.members)]
    print(f"[READ] {source}: {len(jobs)} members of gridded {cfg.temperature_variable} ({cfg.workers} workers)", flush=True)
    res = _parallel_map(_read_member_grid, jobs, cfg.workers)
    shape = next(r.shape for r in res if r is not None)
    data = np.full((years.size, cfg.members) + shape, np.nan, "float32")
    for k, r in enumerate(res):
        if r is not None:
            data[divmod(k, cfg.members)] = r
    p = _member_paths(cfg, source, int(years[0]), 0)["TREFHT"]
    with xr.open_dataset(p, decode_times=False) as ds:
        g = ds.sel(lat=slice(*box["lat"]), lon=slice(*box["lon"]))
        lat, lon = g.lat.values, g.lon.values
    return xr.Dataset({"T": (("year", "member", "day", "lat", "lon"), data, dict(units="K"))},
                      coords=dict(year=years, member=np.arange(cfg.members), day=np.arange(1, cfg.n_days + 1),
                                  lat=lat, lon=lon))


def _read_sm_grid(job):
    """ERA5-Land soil water above ``depth_cm`` (kg m-2) on the days, 2 x 2 means onto the 1-degree cells."""
    path, box, depth_cm, days = job
    lon0, lon1 = (x - 360.0 if x > 180 else x for x in box["lon"])
    sub = dict(lat=slice(box["lat"][0] - 0.5, box["lat"][1] + 0.5), lon=slice(lon0 - 0.5, lon1 + 0.5))
    with xr.open_dataset(path) as ds:
        edges = ds["layer_interfaces_cm"].values
        top = np.clip(np.minimum(edges[1:], depth_cm) - edges[:-1], 0.0, None)
        k = np.nonzero(top > 0)[0]
        sm = ds["sm10"].isel(levsoi=k).sel(time=days, **sub)
        water = (sm.fillna(0) * xr.DataArray(top[k] * 10.0, dims="levsoi")).sum("levsoi")
        water = water.where(sm.notnull().all("levsoi")).load()
    water = water.assign_coords(lon=water.lon % 360)
    # 0.5-degree centres x.25 / x.75 -> the 1-degree cell x.5 (exact 2 x 2 blocks; any missing quarter -> NaN)
    out = water.coarsen(lat=2, lon=2, boundary="trim").mean(skipna=False)
    return out.assign_coords(lat=np.round(out.lat.values, 2), lon=np.round(out.lon.values, 2))


def read_obs_grid(cfg, observation_root) -> xr.Dataset:
    """ERA5 temperature on the hindcast days (year, day, lat, lon) and the JJA coupling inputs (year, jday, ...):
    temperature, LHFLX, SHFLX (ERA5) and 0-10 cm soil water (ERA5-Land, ``soil_depth_cm``)."""
    years = np.arange(cfg.years[0], cfg.years[1] + 1)
    box, fv = cfg.map_box, file_variable(cfg, "TREFHT")
    t_days, j_days, fields = [], [], {"LHFLX": [], "SHFLX": [], "T_jja": []}
    for y in years:
        days = pd.date_range(f"{y}-{cfg.init_month:02d}-01", periods=cfg.n_days, freq="D")
        jja = pd.date_range(f"{y}-{OBS_SEASON[0]}", f"{y}-{OBS_SEASON[1]}", freq="D")
        for var, key in ((fv, "T"), ("LHFLX", "LHFLX"), ("SHFLX", "SHFLX")):
            with xr.open_dataset(Path(observation_root) / _ERA5_DAILY.format(name=var, year=int(y))) as ds:
                da = _normalize(ds[var])
                da = da.assign_coords(time=da.time.dt.floor("D")).sel(lat=slice(*box["lat"]), lon=slice(*box["lon"]))
                if key == "T":
                    t_days.append(da.reindex(time=days.values).values.astype("float32"))
                    fields["T_jja"].append(da.reindex(time=jja.values).values.astype("float32"))
                    lat, lon = da.lat.values, da.lon.values
                else:
                    fields[key].append(da.reindex(time=jja.values).values.astype("float32"))
    jobs = [(Path(cfg.era5land_root) / _SM_FILE.format(year=int(y)), box, cfg.soil_depth_cm,
             pd.date_range(f"{y}-{OBS_SEASON[0]}", f"{y}-{OBS_SEASON[1]}", freq="D").values) for y in years]
    print(f"[READ] ERA5-Land 0-{cfg.soil_depth_cm:g} cm soil water, {len(jobs)} years", flush=True)
    sm = [r.reindex(lat=lat, lon=lon).values.astype("float32") for r in _parallel_map(_read_sm_grid, jobs, min(cfg.workers, 8))]
    d5, dj = ("year", "day", "lat", "lon"), ("year", "jday", "lat", "lon")
    return xr.Dataset({"T": (d5, np.stack(t_days), dict(units="K")),
                       "T_jja": (dj, np.stack(fields["T_jja"]), dict(units="K")),
                       "LHFLX": (dj, np.stack(fields["LHFLX"]), dict(units="W m-2")),
                       "SHFLX": (dj, np.stack(fields["SHFLX"]), dict(units="W m-2")),
                       "SM": (dj, np.stack(sm), dict(units="kg m-2", source="ERA5-Land"))},
                      coords=dict(year=years, day=np.arange(1, cfg.n_days + 1), jday=np.arange(1, len(jja) + 1),
                                  lat=lat, lon=lon))


# ---------------------------------------------------------------------------
# Coupling indices (observed, JJA)
# ---------------------------------------------------------------------------
def _corr0(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Correlation along axis 0 (NaN-aware, cells with < 3 pairs -> NaN)."""
    ok = np.isfinite(a) & np.isfinite(b)
    n = ok.sum(0)
    a, b = np.where(ok, a, np.nan), np.where(ok, b, np.nan)
    with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        da, db = a - np.nanmean(a, 0), b - np.nanmean(b, 0)
        r = np.nansum(da * db, 0) / np.sqrt(np.nansum(da ** 2, 0) * np.nansum(db ** 2, 0))
    return np.where(n >= 3, r, np.nan)


def _detrend0(x: np.ndarray, t: np.ndarray) -> np.ndarray:
    flat = x.reshape(x.shape[0], -1)
    out = np.stack([_detrend(flat[:, i], t) for i in range(flat.shape[1])], 1)
    return out.reshape(x.shape)


def coupling_indices(cfg, obs: xr.Dataset) -> xr.Dataset:
    """``ef_t`` and ``tci`` per cell (``COUPLING``)."""
    t = obs.year.values.astype(float)
    lh, sh = obs["LHFLX"].values.astype("float64"), obs["SHFLX"].values.astype("float64")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        lh_s, tot_s = np.nanmean(lh, 1), np.nanmean(lh + sh, 1)                       # (year, lat, lon)
        ef = np.where(tot_s > 10.0, lh_s / tot_s, np.nan)
        tm = np.nanmean(obs["T_jja"].values.astype("float64"), 1)
        ef_t = -_corr0(_detrend0(ef, t), _detrend0(tm, t))
        sm = obs["SM"].values.astype("float64")
        sm_a, lh_a = sm - np.nanmean(sm, 0), lh - np.nanmean(lh, 0)               # calendar-day anomalies
        sm_a, lh_a = sm_a.reshape(-1, *sm.shape[2:]), lh_a.reshape(-1, *lh.shape[2:])
        ok = np.isfinite(sm_a) & np.isfinite(lh_a)
        sm_a, lh_a = np.where(ok, sm_a, np.nan), np.where(ok, lh_a, np.nan)
        cov = np.nanmean((sm_a - np.nanmean(sm_a, 0)) * (lh_a - np.nanmean(lh_a, 0)), 0)
        tci = cov / np.nanstd(sm_a, 0)
    tci = np.where(ok.sum(0) > 30, tci, np.nan)
    return xr.Dataset({"ef_t": (("lat", "lon"), ef_t, dict(long_name=COUPLING["ef_t"], units="1")),
                       "tci": (("lat", "lon"), tci, dict(long_name=COUPLING["tci"], units="W m-2"))},
                      coords=dict(lat=obs.lat, lon=obs.lon))


# ---------------------------------------------------------------------------
# Per-cell LOYO references, targets and ACC
# ---------------------------------------------------------------------------
def _windows(n_days: int, half: int):
    return [(max(0, d - half), min(n_days, d + half + 1)) for d in range(n_days)]


def loyo_mean_cells(x: np.ndarray, half: int) -> np.ndarray:
    """(year, member, day, cell) -> (year, day, cell): mean over the other years, all members, +- ``half`` days."""
    ok = np.isfinite(x)
    s, n = np.where(ok, x, 0.0).sum(1), ok.sum(1).astype("float64")              # (year, day, cell)
    S = np.stack([s[:, a:b].sum(1) for a, b in _windows(x.shape[2], half)], 1)
    N = np.stack([n[:, a:b].sum(1) for a, b in _windows(x.shape[2], half)], 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return (S.sum(0)[None] - S) / (N.sum(0)[None] - N)


def loyo_quantile_cells(x: np.ndarray, q: float, half: int) -> np.ndarray:
    """(year, member, day, cell) -> (year, day, cell): the ``q`` quantile over the other years (all members) and
    +- ``half`` days; missing members (all-NaN rows) are dropped."""
    ny, nc = x.shape[0], x.shape[-1]
    out = np.full((ny, x.shape[2], nc), np.nan)
    for d, (a, b) in enumerate(_windows(x.shape[2], half)):
        block = x[:, :, a:b].reshape(ny, -1, nc)
        keep = np.isfinite(block).all(-1)                                           # (year, rows)
        for y in range(ny):
            m = np.ones(ny, bool)
            m[y] = False
            v = block[m][keep[m]]
            if v.shape[0]:
                out[y, d] = np.quantile(v, q, axis=0)
    return out


def _run_days(exc: np.ndarray, k: int) -> np.ndarray:
    """(..., day) bool -> bool: the day lies in a run of at least ``k`` days of ``exc`` (as ``_event_days``)."""
    n = exc.shape[-1]
    if k <= 1:
        return exc
    start = np.ones(exc.shape[:-1] + (n - k + 1,), bool)
    for j in range(k):
        start &= exc[..., j:n - k + 1 + j]
    out = np.zeros_like(exc)
    for j in range(k):
        out[..., j:n - k + 1 + j] |= start
    return out


def _targets(t: np.ndarray, clim: np.ndarray, thr: np.ndarray, valid: np.ndarray, a: int, b: int, k: int) -> dict:
    """June-July targets of (year, [member,] day, cell) series; ``clim`` / ``thr`` broadcast against ``t``."""
    exc = np.isfinite(t) & (t > thr)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        out = {"hot_days": exc[..., a:b + 1, :].sum(-2).astype("float64"),
               "heatwave_days": _run_days(np.moveaxis(exc, -2, -1), k)[..., a:b + 1].sum(-1).astype("float64"),
               "mean_anomaly": np.nanmean((t - clim)[..., a:b + 1, :], -2)}
    return {n: np.where(valid, v, np.nan) for n, v in out.items()}


def grid_skill(cfg, model: dict, obs: xr.Dataset, regions: np.ndarray, coupling: xr.Dataset) -> xr.Dataset:
    """Per-cell ACC (and ACC with the linear trend removed from both) of the June-July targets, per source,
    with the region index and the coupling indices of every cell."""
    h, q, k = cfg.half_window, cfg.percentile, cfg.min_event_days
    a, b = _mmdd_index(cfg, cfg.search_window[0]), _mmdd_index(cfg, cfg.search_window[1])
    cells = np.nonzero(regions.ravel() >= 0)[0]
    nlat, nlon = regions.shape
    years = obs.year.values.astype(float)

    def flat(x):                                                                   # (..., lat, lon) -> (..., cell)
        return x.reshape(x.shape[:-2] + (-1,))[..., cells]

    o = flat(obs["T"].values.astype("float64"))[:, None]                           # (year, 1, day, cell)
    o_clim, o_thr = loyo_mean_cells(o, h)[:, None], loyo_quantile_cells(o, q, h)[:, None]
    o_tg = {n: v[:, 0] for n, v in _targets(o, o_clim, o_thr, np.isfinite(o).any(2), a, b, k).items()}
    acc = np.full((len(model), len(TARGETS), 2, nlat * nlon), np.nan)
    for i, (s, ds) in enumerate(model.items()):
        print(f"[COMPUTE] {s}: LOYO climatology and {q:.0%} threshold on {cells.size} cells", flush=True)
        m = flat(ds["T"].values.astype("float64"))                                  # (year, member, day, cell)
        m_clim, m_thr = loyo_mean_cells(m, h)[:, None], loyo_quantile_cells(m, q, h)[:, None]
        m_tg = _targets(m, m_clim, m_thr, np.isfinite(m).any(2), a, b, k)
        for j, n in enumerate(TARGETS):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                f = np.nanmean(m_tg[n], 1)                                         # (year, cell)
            acc[i, j, 0, cells] = _corr0(f, o_tg[n])
            acc[i, j, 1, cells] = _corr0(_detrend0(f, years), _detrend0(o_tg[n], years))
    acc = acc.reshape(len(model), len(TARGETS), 2, nlat, nlon)
    return xr.Dataset({"acc": (("source", "target", "trend", "lat", "lon"), acc),
                       "region": (("lat", "lon"), regions),
                       "ef_t": coupling["ef_t"], "tci": coupling["tci"]},
                      coords=dict(source=list(model), target=list(TARGETS), trend=["raw", "detrended"],
                                  lat=obs.lat, lon=obs.lon),
                      attrs=dict(regions="|".join(CLIMATE_REGIONS), note="ACC over the start years of the "
                                 "member-mean June-July target against ERA5; LOYO references; model threshold"))


# ---------------------------------------------------------------------------
# Terciles and statistics
# ---------------------------------------------------------------------------
def cell_table(gs: xr.Dataset, labels: dict) -> pd.DataFrame:
    """One row per (cell, source, target, trend), with the coupling terciles within the region."""
    names = list(CLIMATE_REGIONS)
    d = gs.to_dataframe().reset_index()
    d = d[d.region >= 0].copy()
    d["region"] = [names[int(r)] for r in d.region]
    cell = d.drop_duplicates(["lat", "lon"])[["lat", "lon", "region", "ef_t", "tci"]].copy()
    for c in COUPLING:
        rank = cell.groupby("region")[c].rank(pct=True, method="first")
        cell[f"tercile_{c}"] = np.select([rank > 2 / 3, rank > 1 / 3, rank > 0], ["Strong", "Moderate", "Weak"], "")
    d = d.drop(columns=["ef_t", "tci", "region"]).merge(cell, on=["lat", "lon"])
    d["source_label"] = d.source.map(labels)
    return d


def tercile_summary(cells: pd.DataFrame) -> pd.DataFrame:
    """Per (coupling, region, source, target, trend, tercile): n, mean, median ACC and the Welch t-test p-value of
    the tercile against the other two (cells are spatially correlated: p is nominal); tercile ``All`` = region."""
    from scipy.stats import ttest_ind
    rows = []
    for c in COUPLING:
        col = f"tercile_{c}"
        for key, g in cells[cells[col] != ""].groupby(["region", "source", "target", "trend"], sort=False):
            g = g[np.isfinite(g.acc)]
            for t in TERCILES + ("All",):
                v = g.acc.values if t == "All" else g.loc[g[col] == t, "acc"].values
                rest = g.loc[g[col] != t, "acc"].values
                p = (float(ttest_ind(v, rest, equal_var=False).pvalue) if t != "All" and v.size > 2 and rest.size > 2
                     else np.nan)
                rows.append(dict(coupling=c, **dict(zip(("region", "source", "target", "trend"), key)), tercile=t,
                                 n=int(v.size), mean=float(np.mean(v)) if v.size else np.nan,
                                 median=float(np.median(v)) if v.size else np.nan, p_welch=p))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def _stars(p: float) -> str:
    return "" if not np.isfinite(p) else "***" if p < 0.01 else "**" if p < 0.05 else "*" if p < 0.1 else ""


def plot_grid_skill(cfg, cells: pd.DataFrame, summ: pd.DataFrame, labels: dict, *, coupling: str = "ef_t",
                    target: str = "hot_days", trend: str = "raw", title: str):
    """3 x 3 regions: per-cell ACC by coupling tercile, split violins (left: first source, right: second, hatched),
    cells as dots, diamond = mean, bar = median; dashed / dotted: the region mean of each source; numbers above:
    tercile means; below: cells and Welch-test stars (tercile against the other two)."""
    s0, s1 = cfg.sources
    col = f"tercile_{coupling}"
    d = cells[(cells.target == target) & (cells.trend == trend) & (cells[col] != "") & np.isfinite(cells.acc)]
    sm = summ[(summ.coupling == coupling) & (summ.target == target) & (summ.trend == trend)].set_index(
        ["region", "source", "tercile"])
    fig, axes = plt.subplots(3, 3, figsize=(17, 14), sharey=True)
    rng = np.random.default_rng(0)
    lo = min(-0.3, np.floor(d.acc.min() * 10) / 10) - 0.15                          # room for the text rows
    hi = max(0.8, np.ceil(d.acc.max() * 10) / 10) + 0.1
    for ax, reg in zip(axes.flat, CLIMATE_REGIONS):
        for x, t in enumerate(TERCILES):
            for s, side, sgn in ((s0, "low", -1), (s1, "high", 1)):
                v = d.loc[(d.region == reg) & (d.source == s) & (d[col] == t), "acc"].values
                if v.size < 2:
                    continue
                vp = ax.violinplot([v], positions=[x], widths=0.8, showextrema=False, side=side)
                for body in vp["bodies"]:
                    body.set_facecolor(TERCILE_COLORS[t])
                    body.set_alpha(0.55 if s == s0 else 0.3)
                    body.set_edgecolor(TERCILE_COLORS[t])
                    if s == s1:
                        body.set_hatch("///")
                xs = x + sgn * rng.uniform(0.04, 0.22, v.size)
                ax.scatter(xs, v, s=7, color=TERCILE_COLORS[t], alpha=0.8, lw=0, zorder=3)
                ax.plot([x + sgn * 0.02, x + sgn * 0.3], [np.median(v)] * 2, color="k", lw=1.6, zorder=4)
                ax.scatter([x + sgn * 0.13], [np.mean(v)], marker="D", s=40, color="white", edgecolor="k", zorder=5)
            r0, r1 = (sm.loc[(reg, s, t)] if (reg, s, t) in sm.index else None for s in (s0, s1))
            if r0 is not None and r1 is not None:
                ax.text(x, hi - 0.02, f"{r0['mean']:.2f} | {r1['mean']:.2f}", ha="center", va="top", fontweight="bold",
                        color=TERCILE_COLORS[t], fontsize="small")
                ax.text(x, lo + 0.02, f"n={r0['n']}  {_stars(r0.p_welch) or '-'} | {_stars(r1.p_welch) or '-'}",
                        ha="center", va="bottom", color=TERCILE_COLORS[t], fontsize="x-small", fontweight="bold")
        for s, ls in ((s0, "--"), (s1, ":")):
            if (reg, s, "All") in sm.index:
                r = sm.loc[(reg, s, "All")]
                ax.axhline(r["mean"], color="k", ls=ls, lw=1.1)
        a0 = sm.loc[(reg, s0, "All")] if (reg, s0, "All") in sm.index else None
        a1 = sm.loc[(reg, s1, "All")] if (reg, s1, "All") in sm.index else None
        ax.axhline(0, color="0.6", lw=0.8)
        ax.set_xlim(-0.6, 2.6)
        ax.set_ylim(lo, hi)
        ax.set_xticks(range(3))
        ax.set_xticklabels(["Strong", "Mod.", "Weak"])
        ax.set_title(reg, fontweight="bold", loc="left")
        if a0 is not None and a1 is not None:
            ax.set_title(f"All = {a0['mean']:.2f} | {a1['mean']:.2f} (n={a0['n']})", loc="right", fontsize="small")
        ax.grid(axis="y", alpha=0.3)
    for ax in axes[:, 0]:
        ax.set_ylabel("per-cell ACC (within region)")
    handles = [Patch(facecolor=TERCILE_COLORS[t], alpha=0.55, label=f"{t} {lab}") for t, lab in
               zip(TERCILES, ("(top third)", "(middle third)", "(bottom third)"))]
    handles += [Patch(facecolor="0.7", alpha=0.55, label=f"left half: {labels[s0]}"),
                Patch(facecolor="0.7", alpha=0.3, hatch="///", label=f"right half: {labels[s1]}"),
                Line2D([], [], color="k", ls="--", label=f"region mean, {labels[s0]}"),
                Line2D([], [], color="k", ls=":", label=f"region mean, {labels[s1]}"),
                Line2D([], [], color="k", lw=1.6, label="median"),
                Line2D([], [], marker="D", color="white", markeredgecolor="k", ls="", label="mean"),
                Line2D([], [], ls="", label="* p<0.10 ** p<0.05 *** p<0.01 (Welch t-test vs the other two;\n"
                                            "nominal: neighbouring cells are not independent)")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.02), ncol=4, frameon=False, fontsize="small")
    fig.suptitle(title)
    fig.tight_layout(rect=(0, 0.1, 1, 0.95))
    return fig


def plot_grid_maps(cfg, gs: xr.Dataset, labels: dict, *, target: str = "hot_days", title: str):
    """Maps: the two coupling indices and the per-cell ACC of ``target`` per source, region outlines."""
    import geopandas as gpd
    st = gpd.read_file(STATES_SHAPEFILE)
    st = st[st.admin == "United States of America"]
    lon = np.where(gs.lon.values > 180, gs.lon.values - 360, gs.lon.values)
    lat = gs.lat.values
    inside = gs.region.values >= 0
    panels = [("ef_t", gs.ef_t.values, COUPLING_SHORT["ef_t"] + " (-corr)", "BrBG_r", (-1.0, 1.0)),
              ("tci", gs.tci.values, COUPLING_SHORT["tci"] + " (W m-2)", "BrBG_r", None)]
    panels += [(s, gs.acc.sel(source=s, target=target, trend="raw").values, f"{labels[s]}: ACC, {TARGETS[target]} Jun-Jul",
                "RdBu_r", (-0.6, 0.6)) for s in cfg.sources]
    fig, axes = plt.subplots(2, 2, figsize=(17, 10))
    for ax, (key, v, ttl, cmap, lim) in zip(axes.flat, panels):
        v = np.where(inside, v, np.nan)
        if lim is None:
            m = np.nanquantile(np.abs(v), 0.98)
            lim = (-m, m)
        pc = ax.pcolormesh(lon, lat, v, cmap=cmap, vmin=lim[0], vmax=lim[1], shading="nearest")
        st.boundary.plot(ax=ax, color="0.4", lw=0.4)
        for reg, states in CLIMATE_REGIONS.items():
            st[st.name.isin(states)].dissolve().boundary.plot(ax=ax, color="k", lw=1.0)
        ax.set_xlim(-125.5, -66.5)
        ax.set_ylim(24.0, 50.0)
        ax.set_aspect(1.25)
        ax.set_title(ttl)
        fig.colorbar(pc, ax=ax, shrink=0.8)
    fig.suptitle(title)
    fig.tight_layout()
    return fig


__all__ = ["CLIMATE_REGIONS", "COUPLING", "TARGETS", "region_grid", "read_model_grid", "read_obs_grid",
           "coupling_indices", "grid_skill", "cell_table", "tercile_summary", "plot_grid_skill", "plot_grid_maps"]
