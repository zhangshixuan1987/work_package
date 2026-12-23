"""Gridded land-atmosphere coupling and per-cell heat skill of the S2S May-1 hindcasts over CONUS
(``jupyter/s2s_heatwave_history`` 13 coupling representation, 14 skill; ``METHODS.md`` section 1).

Every 1-degree land cell of the nine NOAA climate regions (state-based, Karl and Koss 1984) is treated on its own
series.

Coupling (03), June-July of the start years (``COUPLING_SEASON``; the hindcasts end on 31 July), for ERA5 /
ERA5-Land and for each member of each source (the model's own coupling, 1-3 months after the start):

* ``ef_t``: minus the interannual correlation of the June-July-mean evaporative fraction and the June-July-mean
  temperature of the heat wave definition (both detrended): large where a dry, low-EF summer is a hot summer.
* ``tci``: the terrestrial coupling index of Dirmeyer (2011), sigma(SM) x dLH/dSM = cov(SM', LH') / sigma(SM') of
  the daily anomalies (0-10 cm soil water, latent heat flux), W m-2.

A source's coupling is the mean of its members' values (each from 39 years, like ERA5's); the member spread is the
sampling range.

Skill (04): the heat wave definition's temperature, leave-one-year-out (LOYO) calendar-day climatology and
percentile pooled over +- ``half_window`` days (and over members for the model: each source's own lead-dependent
threshold, drift removed), and June-July targets: the hot-day count, the heat wave days (runs of at least
``min_event_days``) and the mean anomaly. Skill is the ACC over the start years of the member-mean target against
ERA5. Cells are ranked within their region by a coupling index and split in terciles (strong / moderate / weak),
either by the observed coupling (``basis="obs"``, the same cells for both sources) or by each source's own
(``basis="model"``).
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
COUPLING = {"ef_t": "-corr(EF, T) of June-July means", "tci": "TCI = sigma(SM) dLH/dSM, 0-10 cm soil water"}
COUPLING_SHORT = {"ef_t": "EF-T coupling", "tci": "SM-LH coupling (TCI)"}
COUPLING_UNITS = {"ef_t": "", "tci": "W m-2"}       # EF-T: a correlation
BASIS = {"obs": "observed", "model": "each source's own"}
TARGETS = {"hot_days": "hot days", "heatwave_days": "heat wave days", "mean_anomaly": "mean anomaly"}
TERCILES = ("Strong", "Moderate", "Weak")
TERCILE_COLORS = {"Strong": "#a6611a", "Moderate": "0.65", "Weak": "#018571"}
OBS_SEASON = ("06-01", "08-31")                  # days of the cached ERA5 / ERA5-Land coupling inputs (JJA)
COUPLING_SEASON = ("06-01", "07-31")             # coupling season: inside the hindcasts (1 May-31 July)
OBS_LABEL = "ERA5"
_INPUT_VERSION = "|grid_v1"                      # gridded inputs (history_grid_T_*, history_grid_obs, history_grid_flux_*)
_GRID_VERSION = "|grid_v2"                       # products (history_grid_coupling, history_grid_skill)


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


FLUX_FIELDS = {"LHFLX": "LHFLX", "SHFLX": "SHFLX", "SM": "SOILWATER_10CM"}   # dataset name: hindcast variable


def _coupling_days(cfg) -> tuple[int, int]:
    """First and last hindcast-day index of ``COUPLING_SEASON``."""
    return _mmdd_index(cfg, COUPLING_SEASON[0]), _mmdd_index(cfg, COUPLING_SEASON[1])


def _read_member_fields(job):
    paths, box, a, b = job
    out = {}
    for name, path in paths.items():
        if not Path(path).is_file():
            return None
        with xr.open_dataset(path, decode_times=False) as ds:
            da = ds[FLUX_FIELDS[name]].sel(lat=slice(*box["lat"]), lon=slice(*box["lon"]))
            v = da.values[a:b + 1].astype("float32")
        if v.shape[0] != b - a + 1:
            return None
        out[name] = v
    return out


def read_model_flux_grid(cfg, source: str) -> xr.Dataset:
    """(year, member, jday, lat, lon) daily LHFLX, SHFLX (atmosphere) and 0-10 cm soil water (land) of one source
    in ``COUPLING_SEASON`` on ``map_box``."""
    years = np.arange(cfg.years[0], cfg.years[1] + 1)
    box, (a, b) = cfg.map_box, _coupling_days(cfg)
    jobs = []
    for y in years:
        for m in range(cfg.members):
            p = _member_paths(cfg, source, int(y), int(m))
            jobs.append(({k: p[v] for k, v in FLUX_FIELDS.items()}, box, a, b))
    print(f"[READ] {source}: {len(jobs)} members of gridded {', '.join(FLUX_FIELDS.values())} ({cfg.workers} workers)",
          flush=True)
    res = _parallel_map(_read_member_fields, jobs, cfg.workers)
    shape = next(r["LHFLX"].shape for r in res if r is not None)
    data = {k: np.full((years.size, cfg.members) + shape, np.nan, "float32") for k in FLUX_FIELDS}
    for k, r in enumerate(res):
        if r is not None:
            for name in FLUX_FIELDS:
                data[name][divmod(k, cfg.members)] = r[name]
    with xr.open_dataset(jobs[0][0]["LHFLX"], decode_times=False) as ds:
        g = ds.sel(lat=slice(*box["lat"]), lon=slice(*box["lon"]))
        lat, lon = g.lat.values, g.lon.values
    dims = ("year", "member", "jday", "lat", "lon")
    units = {"LHFLX": "W m-2", "SHFLX": "W m-2", "SM": "kg m-2"}
    return xr.Dataset({k: (dims, v, dict(units=units[k], variable=FLUX_FIELDS[k])) for k, v in data.items()},
                      coords=dict(year=years, member=np.arange(cfg.members), jday=np.arange(1, b - a + 2),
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
# Coupling indices (ERA5 and the model members, June-July)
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


def _ef_t(lh: np.ndarray, sh: np.ndarray, t: np.ndarray, years: np.ndarray) -> np.ndarray:
    """(year, day, lat, lon) -> (lat, lon): minus the correlation of the detrended seasonal-mean EF and T."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        lh_s, tot_s = np.nanmean(lh, 1), np.nanmean(lh + sh, 1)
        ef = np.where(tot_s > 10.0, lh_s / tot_s, np.nan)
        tm = np.nanmean(t, 1)
    return -_corr0(_detrend0(ef, years), _detrend0(tm, years))


def _tci(sm_a: np.ndarray, lh_a: np.ndarray) -> np.ndarray:
    """(year, day, lat, lon) daily anomalies -> (lat, lon): cov(SM', LH') / sd(SM') over all days and years."""
    sm_a, lh_a = sm_a.reshape(-1, *sm_a.shape[2:]), lh_a.reshape(-1, *lh_a.shape[2:])
    ok = np.isfinite(sm_a) & np.isfinite(lh_a)
    sm_a, lh_a = np.where(ok, sm_a, np.nan), np.where(ok, lh_a, np.nan)
    with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        cov = np.nanmean((sm_a - np.nanmean(sm_a, 0)) * (lh_a - np.nanmean(lh_a, 0)), 0)
        tci = cov / np.nanstd(sm_a, 0)
    return np.where(ok.sum(0) > 30, tci, np.nan)


def _anomaly(x: np.ndarray, axes) -> np.ndarray:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return x - np.nanmean(x, axes, keepdims=True)


def coupling_indices(cfg, obs: xr.Dataset) -> xr.Dataset:
    """Observed ``ef_t`` and ``tci`` per cell (``COUPLING``) over ``COUPLING_SEASON``."""
    first = (pd.Timestamp(f"2001-{COUPLING_SEASON[0]}") - pd.Timestamp(f"2001-{OBS_SEASON[0]}")).days
    n = (pd.Timestamp(f"2001-{COUPLING_SEASON[1]}") - pd.Timestamp(f"2001-{COUPLING_SEASON[0]}")).days + 1
    sel = dict(jday=slice(first, first + n))
    t = obs.year.values.astype(float)
    lh, sh = (obs[v].isel(**sel).values.astype("float64") for v in ("LHFLX", "SHFLX"))
    tm, sm = (obs[v].isel(**sel).values.astype("float64") for v in ("T_jja", "SM"))
    return xr.Dataset({"ef_t": (("lat", "lon"), _ef_t(lh, sh, tm, t), dict(long_name=COUPLING["ef_t"], units="1")),
                       "tci": (("lat", "lon"), _tci(_anomaly(sm, 0), _anomaly(lh, 0)),     # calendar-day anomalies
                               dict(long_name=COUPLING["tci"], units="W m-2"))},
                      coords=dict(lat=obs.lat, lon=obs.lon))


def model_coupling(cfg, temp: xr.Dataset, flux: xr.Dataset) -> xr.Dataset:
    """Per member (member, lat, lon) ``ef_t`` and ``tci`` of one source over ``COUPLING_SEASON``: each member's 39
    years as one realization (as ERA5); TCI anomalies from the lead-day climatology over years and members."""
    a, b = _coupling_days(cfg)
    t = flux.year.values.astype(float)
    tm = temp["T"].values[:, :, a:b + 1].astype("float64")
    lh, sh, sm = (flux[v].values.astype("float64") for v in ("LHFLX", "SHFLX", "SM"))
    lh_a, sm_a = _anomaly(lh, (0, 1)), _anomaly(sm, (0, 1))
    ef_t = np.stack([_ef_t(lh[:, m], sh[:, m], tm[:, m], t) for m in range(lh.shape[1])])
    tci = np.stack([_tci(sm_a[:, m], lh_a[:, m]) for m in range(lh.shape[1])])
    d = ("member", "lat", "lon")
    return xr.Dataset({"ef_t": (d, ef_t), "tci": (d, tci)},
                      coords=dict(member=flux.member, lat=flux.lat, lon=flux.lon))


def grid_coupling(cfg, obs: xr.Dataset, temp: dict, flux: dict, regions: np.ndarray) -> xr.Dataset:
    """ERA5 and model coupling per cell: ``ef_t`` / ``tci`` (source, lat, lon; the member mean for the model),
    the member values ``<index>_member`` (model, member, lat, lon) and the region index."""
    o = coupling_indices(cfg, obs)
    mem = {s: model_coupling(cfg, temp[s], flux[s]) for s in flux}
    for s, ds in mem.items():
        if not (np.allclose(ds.lat, o.lat) and np.allclose(ds.lon, o.lon)):
            raise ValueError(f"{s}: model grid differs from the ERA5 grid")
    out = {}
    for c in COUPLING:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            mean = [np.nanmean(mem[s][c].values, 0) for s in mem]
        out[c] = (("source", "lat", "lon"), np.stack([o[c].values] + mean),
                  dict(long_name=COUPLING[c], units=COUPLING_UNITS[c]))
        out[f"{c}_member"] = (("model", "member", "lat", "lon"), np.stack([mem[s][c].values for s in mem]))
    out["region"] = (("lat", "lon"), regions)
    return xr.Dataset(out, coords=dict(source=[OBS_LABEL] + list(mem), model=list(mem),
                                        member=next(iter(mem.values())).member.values, lat=o.lat, lon=o.lon),
                      attrs=dict(regions="|".join(CLIMATE_REGIONS), season="-".join(COUPLING_SEASON)))


def coupling_summary(cpl: xr.Dataset, labels: dict) -> pd.DataFrame:
    """Per (coupling, region incl. CONUS, source): cell mean, the range of the member region means, the bias
    against ERA5 and the cell pattern correlation with ERA5."""
    names = list(CLIMATE_REGIONS)
    reg = cpl.region.values
    rows = []
    for c in COUPLING:
        o = cpl[c].sel(source=OBS_LABEL).values
        for k, r in [(None, "CONUS")] + list(enumerate(names)):
            mask = reg >= 0 if k is None else reg == k
            om = np.nanmean(o[mask])
            for s in cpl.source.values:
                v = cpl[c].sel(source=s).values[mask]
                row = dict(coupling=c, region=r, source=s, source_label=labels.get(s, s), n=int(np.isfinite(v).sum()),
                           mean=float(np.nanmean(v)), member_lo=np.nan, member_hi=np.nan, bias=np.nan, pattern_r=np.nan)
                if s != OBS_LABEL:
                    mm = np.nanmean(cpl[f"{c}_member"].sel(model=s).values[:, mask], 1)
                    ok = np.isfinite(v) & np.isfinite(o[mask])
                    row.update(member_lo=float(mm.min()), member_hi=float(mm.max()), bias=float(np.nanmean(v) - om),
                               pattern_r=float(np.corrcoef(v[ok], o[mask][ok])[0, 1]) if ok.sum() > 2 else np.nan)
                rows.append(row)
    return pd.DataFrame(rows)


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


def grid_skill(cfg, model: dict, obs: xr.Dataset, regions: np.ndarray, ref: xr.Dataset | None = None) -> xr.Dataset:
    """Per-cell ACC (and ACC with the linear trend removed from both) of the June-July targets, per source,
    with the region index of every cell. ``ref``: the shared LOYO reference (``heatwave_local.local_reference``),
    else built here."""
    h, q, k = cfg.half_window, cfg.percentile, cfg.min_event_days
    a, b = _mmdd_index(cfg, cfg.search_window[0]), _mmdd_index(cfg, cfg.search_window[1])
    cells = np.nonzero(regions.ravel() >= 0)[0]
    nlat, nlon = regions.shape
    years = obs.year.values.astype(float)

    def flat(x):                                                                   # (..., lat, lon) -> (..., cell)
        return x.reshape(x.shape[:-2] + (-1,))[..., cells]

    if ref is not None:
        sub = np.nonzero(ref.cell_region.values >= 0)[0]
        assert np.array_equal(ref.cell_flat.values[sub], cells), "reference cells differ from the region cells"
    o = flat(obs["T"].values.astype("float64"))[:, None]                           # (year, 1, day, cell)
    if ref is None:
        o_clim, o_thr = loyo_mean_cells(o, h)[:, None], loyo_quantile_cells(o, q, h)[:, None]
    else:
        o_clim, o_thr = ref.obs_clim.values[..., sub][:, None], ref.obs_thr.values[..., sub][:, None]
    o_tg = {n: v[:, 0] for n, v in _targets(o, o_clim, o_thr, np.isfinite(o).any(2), a, b, k).items()}
    acc = np.full((len(model), len(TARGETS), 2, nlat * nlon), np.nan)
    for i, (s, ds) in enumerate(model.items()):
        m = flat(ds["T"].values.astype("float64"))                                  # (year, member, day, cell)
        if ref is None:
            print(f"[COMPUTE] {s}: LOYO climatology and {q:.0%} threshold on {cells.size} cells", flush=True)
            m_clim, m_thr = loyo_mean_cells(m, h)[:, None], loyo_quantile_cells(m, q, h)[:, None]
        else:
            r = ref.sel(source=s)
            m_clim, m_thr = r.model_clim.values[..., sub][:, None], r.model_thr.values[..., sub][:, None]
        m_tg = _targets(m, m_clim, m_thr, np.isfinite(m).any(2), a, b, k)
        for j, n in enumerate(TARGETS):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                f = np.nanmean(m_tg[n], 1)                                         # (year, cell)
            acc[i, j, 0, cells] = _corr0(f, o_tg[n])
            acc[i, j, 1, cells] = _corr0(_detrend0(f, years), _detrend0(o_tg[n], years))
    acc = acc.reshape(len(model), len(TARGETS), 2, nlat, nlon)
    return xr.Dataset({"acc": (("source", "target", "trend", "lat", "lon"), acc),
                       "region": (("lat", "lon"), regions)},
                      coords=dict(source=list(model), target=list(TARGETS), trend=["raw", "detrended"],
                                  lat=obs.lat, lon=obs.lon),
                      attrs=dict(regions="|".join(CLIMATE_REGIONS), note="ACC over the start years of the "
                                 "member-mean June-July target against ERA5; LOYO references; model threshold"))


# ---------------------------------------------------------------------------
# Terciles and statistics
# ---------------------------------------------------------------------------
def _terciles(values: pd.Series, groups: pd.Series) -> np.ndarray:
    rank = values.groupby(groups).rank(pct=True, method="first")
    return np.select([rank > 2 / 3, rank > 1 / 3, rank > 0], ["Strong", "Moderate", "Weak"], "")


def _tercile_col(coupling: str, basis: str) -> str:
    return f"tercile_{coupling}" + ("_model" if basis == "model" else "")


def cell_table(gs: xr.Dataset, cpl: xr.Dataset, labels: dict) -> pd.DataFrame:
    """One row per (cell, source, target, trend) with the coupling of the cell and its terciles within the region:
    ``<index>`` / ``tercile_<index>`` by ERA5, ``<index>_model`` / ``tercile_<index>_model`` by the row's source."""
    names = list(CLIMATE_REGIONS)
    d = gs.to_dataframe().reset_index()
    d = d[d.region >= 0].copy()
    d["region"] = [names[int(r)] for r in d.region]
    cp = cpl[list(COUPLING)].to_dataframe().reset_index()
    cp = cp.merge(d.drop_duplicates(["lat", "lon"])[["lat", "lon", "region"]], on=["lat", "lon"])
    for c in COUPLING:
        cp[f"tercile_{c}"] = _terciles(cp[c], cp.region + "|" + cp.source)
    obs = cp[cp.source == OBS_LABEL].drop(columns=["source", "region"])
    mod = cp[cp.source != OBS_LABEL].drop(columns="region").rename(
        columns={**{c: f"{c}_model" for c in COUPLING}, **{f"tercile_{c}": f"tercile_{c}_model" for c in COUPLING}})
    d = d.merge(obs, on=["lat", "lon"]).merge(mod, on=["lat", "lon", "source"])
    d["source_label"] = d.source.map(labels)
    return d


def tercile_summary(cells: pd.DataFrame) -> pd.DataFrame:
    """Per (basis, coupling, region, source, target, trend, tercile): n, mean, median ACC and the Welch t-test
    p-value of the tercile against the other two (cells are spatially correlated: p is nominal); tercile ``All`` =
    region."""
    from scipy.stats import ttest_ind
    rows = []
    for basis in BASIS:
        for c in COUPLING:
            col = _tercile_col(c, basis)
            for key, g in cells[cells[col] != ""].groupby(["region", "source", "target", "trend"], sort=False):
                g = g[np.isfinite(g.acc)]
                for t in TERCILES + ("All",):
                    v = g.acc.values if t == "All" else g.loc[g[col] == t, "acc"].values
                    rest = g.loc[g[col] != t, "acc"].values
                    p = (float(ttest_ind(v, rest, equal_var=False).pvalue) if t != "All" and v.size > 2 and rest.size > 2
                         else np.nan)
                    rows.append(dict(basis=basis, coupling=c, **dict(zip(("region", "source", "target", "trend"), key)),
                                     tercile=t, n=int(v.size), mean=float(np.mean(v)) if v.size else np.nan,
                                     median=float(np.median(v)) if v.size else np.nan, p_welch=p))
    return pd.DataFrame(rows)


def skill_coupling_correlation(cells: pd.DataFrame) -> pd.DataFrame:
    """Across all CONUS cells and within regions (mean of the nine), the correlation of the per-cell ACC with the
    coupling index, per (basis, coupling, source, target, trend)."""
    rows = []
    for basis in BASIS:
        for c in COUPLING:
            col = c + ("_model" if basis == "model" else "")
            for key, g in cells.groupby(["source", "target", "trend"], sort=False):
                g = g[np.isfinite(g.acc) & np.isfinite(g[col])]
                within = [np.corrcoef(r.acc, r[col])[0, 1] for _, r in g.groupby("region") if len(r) > 2]
                rows.append(dict(basis=basis, coupling=c, **dict(zip(("source", "target", "trend"), key)), n=len(g),
                                 r_conus=float(np.corrcoef(g.acc, g[col])[0, 1]),
                                 r_within_mean=float(np.mean(within))))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def _stars(p: float) -> str:
    return "" if not np.isfinite(p) else "***" if p < 0.01 else "**" if p < 0.05 else "*" if p < 0.1 else ""


def plot_grid_skill(cfg, cells: pd.DataFrame, summ: pd.DataFrame, labels: dict, *, coupling: str = "ef_t",
                    target: str = "hot_days", trend: str = "raw", basis: str = "obs", title=None, figsize=None):
    """3 x 3 regions: per-cell ACC by coupling tercile (``basis``: ERA5's or each source's own coupling), split
    violins (left: first source, right: second, hatched), cells as dots, diamond = mean, bar = median; dashed /
    dotted: the region mean of each source; numbers above: tercile means; below: cells and Welch-test stars
    (tercile against the other two)."""
    s0, s1 = cfg.sources
    col = _tercile_col(coupling, basis)
    d = cells[(cells.target == target) & (cells.trend == trend) & (cells[col] != "") & np.isfinite(cells.acc)]
    sm = summ[(summ.basis == basis) & (summ.coupling == coupling) & (summ.target == target)
              & (summ.trend == trend)].set_index(
        ["region", "source", "tercile"])
    from util.fcst_init_plotting import fs
    from util.heatwave_history import _host_subplots, _lw, _panel_title, _shared_legend
    hosted = _host_subplots(3, 3, sharey=True)          # a block of a composed figure
    if hosted:
        fig, axes = hosted
    else:
        fig, axes = plt.subplots(3, 3, figsize=figsize or (20, 16), sharey=True, layout="constrained")
        fig.get_layout_engine().set(w_pad=0.06, h_pad=0.06, wspace=0.03, hspace=0.04)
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
        k = list(CLIMATE_REGIONS).index(reg)
        ax.set_title(_panel_title(f"({chr(97 + k)}) {reg}"), loc="left", fontsize=fs("title") * 0.9)
        if a0 is not None and a1 is not None:
            ax.set_title(f"all {a0['mean']:.2f} | {a1['mean']:.2f} (n={a0['n']})", loc="right", fontsize=fs("tick") * 0.8)
        ax.grid(axis="y", alpha=0.3, lw=_lw(0.6))
        ax.tick_params(labelsize=fs("tick"))
        for sp in ax.spines.values():
            sp.set_linewidth(_lw(0.8))
    for ax in axes[:, 0]:
        ax.set_ylabel("per-cell ACC (within region)", fontsize=fs("label"))
    handles = [Patch(facecolor=TERCILE_COLORS[t], alpha=0.55, label=f"{t} {lab} of {BASIS[basis]} coupling")
               for t, lab in zip(TERCILES, ("(top third)", "(middle third)", "(bottom third)"))]
    handles += [Patch(facecolor="0.7", alpha=0.55, label=f"left half: {labels[s0]}"),
                Patch(facecolor="0.7", alpha=0.3, hatch="///", label=f"right half: {labels[s1]}"),
                Line2D([], [], color="k", ls="--", label=f"region mean, {labels[s0]}"),
                Line2D([], [], color="k", ls=":", label=f"region mean, {labels[s1]}"),
                Line2D([], [], color="k", lw=1.6, label="median"),
                Line2D([], [], marker="D", color="white", markeredgecolor="k", ls="", label="mean"),
                Line2D([], [], ls="", label="* p<0.10 ** p<0.05 *** p<0.01 (Welch t-test vs the other two;\n"
                                            "nominal: neighbouring cells are not independent)")]
    _shared_legend(fig, handles, title, ncol=3)
    return fig


def _conus_axes(ax, st):
    for reg, states in CLIMATE_REGIONS.items():
        st[st.name.isin(states)].dissolve().boundary.plot(ax=ax, color="k", lw=1.0)
    ax.set_xlim(-125.5, -66.5)
    ax.set_ylim(24.0, 50.0)
    ax.set_aspect(1.25)


def _states():
    import geopandas as gpd
    st = gpd.read_file(STATES_SHAPEFILE)
    return st[st.admin == "United States of America"]


def _map(ax, st, lon, lat, v, cmap, lim):
    pc = ax.pcolormesh(lon, lat, v, cmap=cmap, vmin=lim[0], vmax=lim[1], shading="nearest")
    st.boundary.plot(ax=ax, color="0.4", lw=0.4)
    _conus_axes(ax, st)
    return pc


def _region_lines(st):
    """Outlines of the climate regions (dissolved state groups), computed once per figure."""
    return [st[st.name.isin(states)].dissolve().boundary for states in CLIMATE_REGIONS.values()]


def _grid_panel(ax, st, regions, lon, lat, v, cmap, lim, title, note):
    """One CONUS map in the style of the heat-wave map figures: states thin grey, climate regions black, no
    ticks, left title, ``note`` boxed in the lower left."""
    from util.fcst_init_plotting import fs
    from util.heatwave_history import _lw, _panel_title
    from util.heatwave_local import _conus
    pc = ax.pcolormesh(lon, lat, v, cmap=cmap, vmin=lim[0], vmax=lim[1], shading="nearest")
    st.boundary.plot(ax=ax, color="0.55", lw=_lw(0.4))
    for b in regions:
        b.plot(ax=ax, color="k", lw=_lw(0.9))
    _conus(ax)
    ax.set_title(_panel_title(title), fontsize=fs("title") * 0.8, loc="left")
    if note:
        ax.text(0.02, 0.03, note, transform=ax.transAxes, fontsize=fs("tick") * 0.7, va="bottom",
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=1.2))
    return pc


def _colorbar(fig, pc, axes, label, **kw):
    from util.fcst_init_plotting import fs
    cb = fig.colorbar(pc, ax=list(axes), **kw)
    cb.set_label(label, fontsize=fs("label") * 0.8)
    cb.ax.tick_params(labelsize=fs("tick") * 0.8)
    return cb


def plot_coupling_maps(cpl: xr.Dataset, summ: pd.DataFrame, labels: dict, *, title=None, figsize=None):
    """Rows ERA5 / ERA5-Land and each source (member mean), columns the two coupling indices, one colour bar per
    column. Each panel gives its CONUS mean; model panels also the CONUS pattern correlation with ERA5 and the mean
    bias."""
    from matplotlib.lines import Line2D
    from util.fcst_init_plotting import fs
    from util.heatwave_history import _lw, _shared_legend
    from util.heatwave_local import _map_figure
    st = _states()
    regions = _region_lines(st)
    lon = np.where(cpl.lon.values > 180, cpl.lon.values - 360, cpl.lon.values)
    lat = cpl.lat.values
    inside = cpl.region.values >= 0
    srcs = list(cpl.source.values)
    fig, axes = _map_figure(len(srcs), len(COUPLING), figsize, map_width=6.0, extra_height=1.0)
    for j, c in enumerate(COUPLING):
        vals = np.where(inside, cpl[c].values, np.nan)
        lim = (-1.0, 1.0) if c == "ef_t" else (lambda m: (-m, m))(float(np.ceil(np.nanquantile(np.abs(vals), 0.98))))
        unit = COUPLING_UNITS[c]
        for i, s in enumerate(srcs):
            r = summ[(summ.coupling == c) & (summ.region == "CONUS") & (summ.source == s)].iloc[0]
            note = f"CONUS {r['mean']:.2f}" + (f" {unit}" if unit else "")
            if s != OBS_LABEL:
                note += f"; r = {r.pattern_r:.2f}, bias {r.bias:+.2f}"
            pc = _grid_panel(axes[i, j], st, regions, lon, lat, vals[i], "BrBG_r", lim,
                             f"({chr(97 + i * len(COUPLING) + j)}) {COUPLING_SHORT[c]}", note)
        _colorbar(fig, pc, axes[:, j], unit or "-corr(EF, T)", location="bottom", shrink=0.8, pad=0.01, aspect=30)
    for i, s in enumerate(srcs):
        axes[i, 0].set_ylabel("ERA5 / ERA5-Land" if s == OBS_LABEL else f"{labels.get(s, s)}\n(member mean)",
                              fontsize=fs("label") * 0.8)
    _shared_legend(fig, [Line2D([], [], color="k", lw=_lw(1.6), label="climate regions")], title)
    return fig


def plot_coupling_regions(summ: pd.DataFrame, labels: dict, *, title=None, figsize=None):
    """Per region (and CONUS) and coupling index: ERA5 against each source's member mean and member range."""
    from util.fcst_init_plotting import fs
    from util.heatwave_history import _lw, _marker, _panel_grid, _shared_legend, _style_panel
    regs = list(CLIMATE_REGIONS) + ["CONUS"]
    srcs = [s for s in summ.source.unique() if s != OBS_LABEL]
    fig, axes = _panel_grid(1, len(COUPLING), figsize=figsize, sharex=False, dates=False, aspect=0.6)
    x = np.arange(len(regs))
    for k, (ax, c) in enumerate(zip(axes[0], COUPLING)):
        d = summ[summ.coupling == c].set_index(["region", "source"])
        ax.plot(x, [d.loc[(r, OBS_LABEL), "mean"] for r in regs], "s", color=COLORS[OBS_LABEL], ms=11 * _lw(1.0),
                zorder=4)
        for n, s in enumerate(srcs):
            off = (n - (len(srcs) - 1) / 2) * 0.24
            m = np.array([d.loc[(r, s), "mean"] for r in regs])
            lo, hi = (np.array([d.loc[(r, s), q] for r in regs]) for q in ("member_lo", "member_hi"))
            ax.errorbar(x + off, m, yerr=[m - lo, hi - m], fmt="o", color=COLORS.get(s, f"C{n}"), ms=10 * _lw(1.0),
                        capsize=6 * _lw(1.0), elinewidth=_lw(1.8), capthick=_lw(1.8), zorder=3)
        ax.axvline(len(regs) - 1.5, color="0.55", lw=_lw(0.9))
        unit = COUPLING_UNITS[c]
        _style_panel(ax, None, f"({chr(97 + k)}) {COUPLING_SHORT[c]}", unit or "-corr(EF, T)", dates=False, grid="y")
        ax.set_xticks(x)
        ax.set_xticklabels(regs, rotation=35, ha="right", rotation_mode="anchor", fontsize=fs("tick"))
        ax.set_xlim(-0.6, len(regs) - 0.4)
    handles = [_marker("s", COLORS[OBS_LABEL], "ERA5 / ERA5-Land", ms=11)]
    handles += [_marker("o", COLORS.get(s, f"C{n}"), f"{labels.get(s, s)}: member mean and range", ms=10)
                for n, s in enumerate(srcs)]
    _shared_legend(fig, handles, title)
    return fig


def plot_grid_maps(cfg, gs: xr.Dataset, labels: dict, *, target: str = "hot_days", title=None, figsize=None):
    """Per-cell ACC of ``target``: rows the sources, columns raw and detrended; one colour bar; climate-region
    outlines; each panel gives its CONUS cell mean."""
    from matplotlib.lines import Line2D
    from util.fcst_init_plotting import fs
    from util.heatwave_history import _lw, _shared_legend
    from util.heatwave_local import _map_figure
    st = _states()
    regions = _region_lines(st)
    lon = np.where(gs.lon.values > 180, gs.lon.values - 360, gs.lon.values)
    lat = gs.lat.values
    inside = gs.region.values >= 0
    fig, axes = _map_figure(len(cfg.sources), 2, figsize, map_width=6.0)
    for i, s in enumerate(cfg.sources):
        for j, trend in enumerate(("raw", "detrended")):
            v = np.where(inside, gs.acc.sel(source=s, target=target, trend=trend).values, np.nan)
            pc = _grid_panel(axes[i, j], st, regions, lon, lat, v, "RdBu_r", (-0.6, 0.6),
                             f"({chr(97 + i)}{j + 1}) ACC{'' if trend == 'raw' else ' detrended'}",
                             f"CONUS cell mean {np.nanmean(v):.2f}")
        axes[i, 0].set_ylabel(labels.get(s, s), fontsize=fs("label") * 0.8)
    _colorbar(fig, pc, axes.ravel(), f"ACC, June-July {TARGETS[target]}", shrink=0.8, pad=0.01, aspect=25)
    _shared_legend(fig, [Line2D([], [], color="k", lw=_lw(1.6), label="climate regions")], title)
    return fig


__all__ = ["CLIMATE_REGIONS", "COUPLING", "BASIS", "TARGETS", "region_grid", "read_model_grid", "read_model_flux_grid",
           "read_obs_grid", "coupling_indices", "model_coupling", "grid_coupling", "coupling_summary", "grid_skill",
           "cell_table", "tercile_summary", "skill_coupling_correlation", "plot_grid_skill", "plot_coupling_maps",
           "plot_coupling_regions", "plot_grid_maps"]
