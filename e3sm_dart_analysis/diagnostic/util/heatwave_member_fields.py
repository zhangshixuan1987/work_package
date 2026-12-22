"""Targeted follow-up of the 2012 member diagnosis (``jupyter/s2s_heatwave_history`` notebook 32): the circulation
fields and the land and energy state behind notebook 31's two failures.

Notebook 08 found that 2012 members miss the observed onset mainly through the circulation (2 of 20 reach 75 % of
ERA5's eddy ridge) and that none has the observed land drying, while ERA5's ridge and EF explain only about half of
its onset-phase T2m with the model's coefficients. This module asks, on **fixed calendar windows** of the
target year that do not depend on the heat wave definition: the diagnosis window ``w0``-``w1`` of the reference
event (``diag_event`` and the ``bridge_onset_days`` - 1 days after it: 27 Jun-4 Jul 2012, the window of notebook
05's bridge and of the regression below) and the ``pre_onset_days`` before it:

* **Circulation**: is the members' ridge too weak, misplaced, short-lived or mistimed? Daily anomaly maps
  (``field_box``) of the eddy Z500 (Z500 minus its ``map_box`` mean, as the eddy ridge index), T2m and 850 hPa
  wind for ERA5 and every member of the target year, against leave-target-year-out climatologies (each source its
  own; +- ``half_window`` days). Per member: pattern correlation (cos-lat weighted, centred) with ERA5's eddy
  Z500 over ``map_box`` in the diagnosis window, amplitude (projection on ERA5's pattern / ERA5's), position of the
  ridge maximum and its distance from ERA5's, and the lag (+-``circ_lag_search`` days) of the best-matching
  pattern. Each member is classed by rules fixed in ``HeatwaveHistorySettings.circ_*``.
* **Land and energy**: root-zone (0-``rootzone_depth_cm``) soil water of ELM (``H2OSOI``) and ERA5-Land (the
  joint_v1 product on the ELM layers; same depth weights), downward and net surface shortwave, net longwave,
  net radiation (FSNS - FLNS), latent and sensible heat; regional (``region``, land) daily means for every year
  and member, anomalies against the leave-one-year-out climatology, and the target year's percentile among the
  other years (model: all members of the other years).
* **The observed residual**: notebook 31's out-of-sample regression (27 Jun window, fitted without the target
  year, sources pooled) with one more term at a time, applied to ERA5 of the target year. Root-zone soil water
  enters standardized by each source's own interannual SD (ELM and ERA5-Land soil water differ in scale).

All terms are statistical associations, not causal contributions.
"""
from __future__ import annotations

import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.gridspec import GridSpec

from util.fcst_init_data import _ERA5_DAILY, _convert, _normalize
from util.heatwave_case import _parallel_map
from util.heatwave_history import (_MODEL_FILE, _SM_FILE, COLORS, _area_mean, _mmdd_index, _read_sm_year, _weights,
                                   calendar_days, loyo_mean)
from util.heatwave_history import _date_ticks, _line, _lw, _marker, _panel_grid, _patch, _shared_legend, _style_panel
from util.heatwave_member_diagnosis import GROUP_ORDER, _loyo_r2, _nanmean, _ols, _row_order

FIELD_VARS = ("Z500", "TREFHT", "U850", "V850")
# model file variable, component and pressure level (Pa; None: a 2-D field)
_MODEL_FIELD = {"Z500": ("Z500", "atm", None), "TREFHT": ("TREFHT", "atm", None),
                "U850": ("U", "atm", 85000.0), "V850": ("V", "atm", 85000.0)}
LAND_VARS = ("ROOTSM", "FSDS", "FSNS", "FLNS", "RN")
LAND_UNITS = {"ROOTSM": "kg m-2", "FSDS": "W m-2", "FSNS": "W m-2", "FLNS": "W m-2", "RN": "W m-2"}
LAND_LABELS = {"ROOTSM": "0-100 cm soil water (root-zone proxy)", "FSDS": "downward SW", "FSNS": "net SW", "FLNS": "net LW (up)",
               "RN": "net radiation", "LHFLX": "latent heat", "SHFLX": "sensible heat", "EF": "EF",
               "SOILWATER_10CM": "0-10 cm surface soil water", "TREFHT": "T2m"}
CIRC_CLASSES = ("ERA5-like", "weak", "mistimed", "misplaced", "other pattern")
CLASS_MARKERS = {"ERA5-like": "*", "weak": "o", "mistimed": "s", "misplaced": "D", "other pattern": "X"}


def _sel_box(da, box):
    return da.sel(lat=slice(*box["lat"]), lon=slice(*box["lon"]))


# ---------------------------------------------------------------------------
# Reading: anomaly fields of the target year
# ---------------------------------------------------------------------------
def _model_field_path(cfg, source: str, year: int, member: int, var: str) -> Path:
    fvar, comp, _ = _MODEL_FIELD[var]
    fvar = cfg.temperature_variable if var == "TREFHT" else fvar
    case = cfg.case_template.format(source=source, year=year, month=cfg.init_month)
    m1 = (pd.Timestamp(year, cfg.init_month, 1) + pd.Timedelta(days=cfg.n_days - 1)).month
    return Path(cfg.hindcast_root) / _MODEL_FILE.format(case=case, member=member, comp=comp, var=fvar, year=year,
                                                         m0=cfg.init_month, m1=m1)


def _read_model_field(path: Path, var: str, box: dict, n_days: int):
    if not path.is_file():
        return None
    _, _, lev = _MODEL_FIELD[var]
    fvar = path.name.rsplit("_", 2)[0]
    with xr.open_dataset(path, decode_times=False) as ds:
        da = ds[fvar] if lev is None else ds[fvar].sel(plev=lev)
        a = _sel_box(da, box).values[:n_days].astype("float32")
    return a if a.shape[0] == n_days else None


def _read_year_fields(job):
    """Sum and count over the members of one (source, year), per variable (day, lat, lon); with ``keep`` also every
    member's fields (a pool task)."""
    cfg, source, year, keep = job
    out = {}
    for v in FIELD_VARS:
        s, n, members = None, None, []
        for m in range(cfg.members):
            a = _read_model_field(_model_field_path(cfg, source, year, m, v), v, cfg.field_box, cfg.n_days)
            if a is None:
                members.append(None)
                continue
            ok = np.isfinite(a)
            s = np.where(ok, a, 0.0).astype("float32") if s is None else s + np.where(ok, a, 0.0)
            n = ok.astype("int16") if n is None else n + ok
            members.append(a if keep else None)
        out[v] = (s, n, members)
    return out


def _read_era5_year(job):
    cfg, observation_root, year = job
    days = pd.date_range(f"{year}-{cfg.init_month:02d}-01", periods=cfg.n_days, freq="D")
    out = {}
    for v in FIELD_VARS:
        fv = cfg.temperature_variable if v == "TREFHT" else v
        with xr.open_dataset(Path(observation_root) / _ERA5_DAILY.format(name=fv, year=int(year))) as ds:
            da = _normalize(ds[fv])
            da = da.assign_coords(time=da.time.dt.floor("D")).reindex(time=days.values)
            da = _sel_box(da, cfg.field_box).load()
            out[v] = (_convert(da, v) if v == "Z500" else da).values.astype("float32")
            lat, lon = da.lat.values, da.lon.values
    return out, lat, lon


def _smooth_days(x: np.ndarray, half: int) -> np.ndarray:
    """Running mean over +- ``half`` days of axis 0 (truncated at the ends; as ``loyo_mean``)."""
    c = np.concatenate([np.zeros((1,) + x.shape[1:]), np.cumsum(x, 0)], 0)
    n = x.shape[0]
    lo = np.maximum(np.arange(n) - half, 0)
    hi = np.minimum(np.arange(n) + half + 1, n)
    return (c[hi] - c[lo]) / (hi - lo).reshape((-1,) + (1,) * (x.ndim - 1))


def _eddy(z: np.ndarray, lat, lon, box) -> np.ndarray:
    """(..., day, lat, lon) Z500 anomaly minus its cos-lat mean over ``box`` (the eddy ridge's CONUS mean)."""
    sel = ((lat[:, None] >= box["lat"][0]) & (lat[:, None] <= box["lat"][1])
           & (lon[None, :] >= box["lon"][0]) & (lon[None, :] <= box["lon"][1]))
    w = np.cos(np.deg2rad(lat))[:, None] * sel
    dom = np.nansum(z * w, (-2, -1)) / np.sum(w * np.isfinite(z), (-2, -1))
    return z - dom[..., None, None]


def read_target_fields(cfg, observation_root) -> xr.Dataset:
    """Anomaly fields of the target year: (series, day, lat, lon) of ``Z500``, ``Z500_eddy``, ``TREFHT``,
    ``U850``, ``V850``; series 0 is ERA5, then every member with output (``group``, ``member`` coordinates).
    Each against its leave-target-year-out daily climatology smoothed over +- ``half_window`` days."""
    ty, h = cfg.target_year, cfg.half_window
    years = [y for y in range(int(cfg.years[0]), int(cfg.years[1]) + 1)]
    print(f"[READ] ERA5 fields {years[0]}-{years[-1]}", flush=True)
    res = _parallel_map(_read_era5_year, [(cfg, observation_root, y) for y in years], min(cfg.workers, 8))
    lat, lon = res[0][1], res[0][2]
    series, groups, members = {v: [] for v in FIELD_VARS}, ["ERA5"], [-1]
    for v in FIELD_VARS:
        clim = _smooth_days(np.nanmean(np.stack([r[0][v] for y, r in zip(years, res) if y != ty]), 0), h)
        series[v].append(res[years.index(ty)][0][v] - clim)
    for s in cfg.sources:
        print(f"[READ] {s}: fields of {len(years)} start years x {cfg.members} members ({cfg.workers} workers)",
              flush=True)
        out = _parallel_map(_read_year_fields, [(cfg, s, y, y == ty) for y in years], cfg.workers)
        tgt = out[years.index(ty)]
        keep = [m for m in range(cfg.members) if all(tgt[v][2][m] is not None for v in FIELD_VARS)]
        for v in FIELD_VARS:
            S = sum(o[v][0] for y, o in zip(years, out) if y != ty and o[v][0] is not None)
            N = sum(o[v][1] for y, o in zip(years, out) if y != ty and o[v][1] is not None)
            with np.errstate(invalid="ignore", divide="ignore"):
                clim = _smooth_days(np.where(N > 0, S / N, np.nan), h)
            series[v] += [tgt[v][2][m] - clim for m in keep]
        groups += [s] * len(keep)
        members += keep
    data = {v: np.stack(series[v]).astype("float32") for v in FIELD_VARS}
    data["Z500_eddy"] = _eddy(data["Z500"], lat, lon, cfg.map_box).astype("float32")
    dims = ("series", "day", "lat", "lon")
    return xr.Dataset({v: (dims, a) for v, a in data.items()},
                      coords=dict(series=np.arange(len(groups)), group=("series", groups), member=("series", members),
                                  day=np.arange(1, cfg.n_days + 1), lat=lat, lon=lon),
                      attrs=dict(year=ty, note="anomalies against the leave-target-year-out climatology"))


# ---------------------------------------------------------------------------
# Reading: regional land and energy series of every year and member
# ---------------------------------------------------------------------------
def _layer_weights(cfg) -> tuple[np.ndarray, np.ndarray]:
    """ELM soil layer nodes and the thickness (cm) of each layer above ``rootzone_depth_cm`` (from the ERA5-Land
    product on the ELM layers)."""
    f = Path(cfg.era5land_root) / _SM_FILE.format(year=int(cfg.years[0]))
    with xr.open_dataset(f) as ds:
        edges, nodes = ds["layer_interfaces_cm"].values, ds["levsoi"].values
    top = np.clip(np.minimum(edges[1:], cfg.rootzone_depth_cm) - edges[:-1], 0.0, None)
    return nodes, top


def _read_member_land(job):
    """Regional daily series of one (source, year, member): root-zone soil water and radiation (a pool task)."""
    cfg, source, year, member, weights, nodes, top = job
    case = cfg.case_template.format(source=source, year=year, month=cfg.init_month)
    m1 = (pd.Timestamp(year, cfg.init_month, 1) + pd.Timedelta(days=cfg.n_days - 1)).month
    path = lambda comp, var: Path(cfg.hindcast_root) / _MODEL_FILE.format(case=case, member=member, comp=comp,
                                                                           var=var, year=year, m0=cfg.init_month,
                                                                           m1=m1)
    box = cfg.region
    out = {}
    p = path("lnd", "H2OSOI")
    if p.is_file():
        with xr.open_dataset(p, decode_times=False) as ds:
            lev = ds["levgrnd"].values
            if not np.allclose(lev[:nodes.size], nodes / (100.0 if nodes.max() > 10 else 1.0), rtol=1e-3):
                raise ValueError(f"{p}: soil layers differ from the ERA5-Land ELM layers")
            k = np.nonzero(top > 0)[0]
            sm = _sel_box(ds["H2OSOI"].isel(levgrnd=k), box).values[:cfg.n_days].astype("float64")
        water = (np.nan_to_num(sm) * (top[k] * 10.0)[None, :, None, None]).sum(1)
        water = np.where(np.isfinite(sm).all(1), water, np.nan)
        out["ROOTSM"] = _area_mean(water, weights)
    for v in ("FSDS", "FSNS", "FLNS"):
        p = path("atm", v)
        if p.is_file():
            with xr.open_dataset(p, decode_times=False) as ds:
                out[v] = _area_mean(_sel_box(ds[v], box).values[:cfg.n_days].astype("float64"), weights)
    return {v: (a if a.size == cfg.n_days else None) for v, a in out.items()}


def read_land_series(cfg, source: str | None, observation_root=None, land_support_dir=None) -> xr.Dataset:
    """(year, member, day) regional series of ``LAND_VARS`` for a source, (year, day) for ERA5 (None): ELM
    or ERA5-Land root-zone soil water (0-``rootzone_depth_cm``), FSDS, FSNS, FLNS and RN = FSNS - FLNS."""
    years = np.arange(cfg.years[0], cfg.years[1] + 1)
    if source is None:
        jobs = [(Path(cfg.era5land_root) / _SM_FILE.format(year=int(y)), cfg.region, cfg.rootzone_depth_cm, int(y),
                 cfg.init_month, cfg.n_days) for y in years]
        out = {"ROOTSM": np.stack(_parallel_map(_read_sm_year, jobs, min(cfg.workers, 8)))}
        weights = None
        for v in ("FSDS", "FSNS", "FLNS"):
            rows = []
            for y in years:
                days = pd.date_range(f"{y}-{cfg.init_month:02d}-01", periods=cfg.n_days, freq="D")
                with xr.open_dataset(Path(observation_root) / _ERA5_DAILY.format(name=v, year=int(y))) as ds:
                    da = _normalize(ds[v])
                    da = _sel_box(da.assign_coords(time=da.time.dt.floor("D")).reindex(time=days.values),
                                  cfg.region).load()
                if weights is None:
                    weights = _weights(da.isel(time=0), cfg, land_support_dir)["region"]
                rows.append(_area_mean(da.values.astype("float64"), weights))
            out[v] = np.stack(rows)
        out["RN"] = out["FSNS"] - out["FLNS"]
        return xr.Dataset({v: (("year", "day"), a, dict(units=LAND_UNITS[v])) for v, a in out.items()},
                          coords=dict(year=years, day=np.arange(1, cfg.n_days + 1)))
    nodes, top = _layer_weights(cfg)
    tmpl = _model_field_path(cfg, source, int(years[0]), 0, "TREFHT")
    with xr.open_dataset(tmpl, decode_times=False) as ds:
        weights = _weights(_sel_box(ds[cfg.temperature_variable].isel(time=0), cfg.region).load(), cfg,
                           land_support_dir)["region"]
    jobs = [(cfg, source, int(y), int(m), weights, nodes, top) for y in years for m in range(cfg.members)]
    print(f"[READ] {source}: land and radiation series of {len(jobs)} members ({cfg.workers} workers)", flush=True)
    res = _parallel_map(_read_member_land, jobs, cfg.workers)
    data = {v: np.full((years.size, cfg.members, cfg.n_days), np.nan) for v in LAND_VARS}
    for k, r in enumerate(res):
        i, j = divmod(k, cfg.members)
        for v, a in r.items():
            if a is not None:
                data[v][i, j] = a
    data["RN"] = data["FSNS"] - data["FLNS"]
    return xr.Dataset({v: (("year", "member", "day"), a, dict(units=LAND_UNITS[v])) for v, a in data.items()},
                      coords=dict(year=years, member=np.arange(cfg.members), day=np.arange(1, cfg.n_days + 1)))


def absolute_climatology(cfg, model: dict, obs: xr.Dataset, land: dict, days=("05-01", "05-15", "06-01", "06-15",
                         "06-27", "07-15", "07-31"), half: int = 3) -> pd.DataFrame:
    """Absolute context for the anomalies: on each of ``days`` (+-``half`` days), the 1980-2018 mean and the
    SD across years (model: across all member-years, i.e. one realization's variability, comparable with ERA5's) of EF, LH, SH (ERA5 and each source) and
    of root-zone soil water (ERA5-Land and ELM, 0-``rootzone_depth_cm``). Model soils differ from ERA5-Land's
    (texture, porosity), so root-zone values are compared in their own units and through the SD, not as an error."""
    rows = []
    for d in days:
        k = _mmdd_index(cfg, d)
        sl = slice(max(k - half, 0), k + half + 1)
        for g in ["ERA5", *cfg.sources]:
            for v in ("EF", "LHFLX", "SHFLX", "ROOTSM"):
                src = (land[g] if v == "ROOTSM" else (obs if g == "ERA5" else model[g]))
                if v not in src:
                    continue
                x = src[v].values
                yv = _nanmean(x[..., sl], -1)              # (year) or (year, member)
                rows.append(dict(date=d, group=g, variable=v, mean=float(np.nanmean(yv)),
                                 interannual_sd=float(np.nanstd(yv)),
                                 n=int(np.isfinite(yv).sum())))
    return pd.DataFrame(rows)


def land_anomalies(cfg, land: dict) -> dict:
    """``land`` ({"ERA5": (year, day), source: (year, member, day)}) minus each one's leave-one-year-out
    climatology: {group: {variable: array}}."""
    h = cfg.half_window
    out = {}
    for g, ds in land.items():
        out[g] = {}
        for v in ds.data_vars:
            x = ds[v].values
            c = loyo_mean(x, h)
            out[g][v] = x - (c if x.ndim == 2 else c[:, None, :])
    return out


# ---------------------------------------------------------------------------
# Circulation metrics per member
# ---------------------------------------------------------------------------
def _box_mask(lat, lon, box):
    return ((lat[:, None] >= box["lat"][0]) & (lat[:, None] <= box["lat"][1])
            & (lon[None, :] >= box["lon"][0]) & (lon[None, :] <= box["lon"][1]))


def _pattern_corr(a, b, w):
    ok = np.isfinite(a) & np.isfinite(b) & (w > 0)
    ww = w[ok] / w[ok].sum()
    a, b = a[ok] - (a[ok] * ww).sum(), b[ok] - (b[ok] * ww).sum()
    return float((ww * a * b).sum() / np.sqrt((ww * a * a).sum() * (ww * b * b).sum()))


def _projection(a, ref, w):
    """Amplitude of ``a`` along ``ref`` (1 = ERA5's pattern at ERA5's strength; uncentred)."""
    ok = np.isfinite(a) & np.isfinite(ref) & (w > 0)
    return float((w[ok] * a[ok] * ref[ok]).sum() / (w[ok] * ref[ok] ** 2).sum())


def _smooth2d(x, k: int):
    """``k`` x ``k`` point running mean (edges: the available points)."""
    from scipy.ndimage import uniform_filter
    ok = np.isfinite(x)
    num = uniform_filter(np.where(ok, x, 0.0), k, mode="nearest")
    den = uniform_filter(ok.astype(float), k, mode="nearest")
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, num / den, np.nan)


def _peak(x, lat, lon, mask, k):
    s = np.where(mask, _smooth2d(x, k), np.nan)
    i, j = np.unravel_index(np.nanargmax(s), s.shape)
    return float(lat[i]), float(lon[j]), float(s[i, j])


def _gc_km(lat0, lon0, lat1, lon1):
    p0, p1, dl = np.deg2rad(lat0), np.deg2rad(lat1), np.deg2rad(lon1 - lon0)
    return float(6371.0 * np.arccos(np.clip(np.sin(p0) * np.sin(p1) + np.cos(p0) * np.cos(p1) * np.cos(dl), -1, 1)))


def circulation_metrics(cfg, fields: xr.Dataset, ref: dict) -> pd.DataFrame:
    """Per series of ``fields``: on ``map_box`` and the diagnosis window (``w0``-``w1`` of ``ref``) the eddy Z500 pattern
    correlation with ERA5 and amplitude (projection on ERA5's pattern); the smoothed ridge maximum (position,
    value, distance from ERA5's); the same correlation and amplitude in the week before the window and over the
    observed event (``o``-``e``); the lag in +-``circ_lag_search`` days at which a window of the same length best
    matches ERA5's window pattern; and the class (``CIRC_CLASSES``, rules ``circ_*``, applied in this order):
    ERA5-like (r >= ``circ_pattern_r`` and amplitude >= ``circ_amplitude``), weak (r >= ``circ_pattern_r``),
    mistimed (best lag |lag| >= ``circ_min_lag`` with r >= ``circ_pattern_r``), misplaced (ridge maximum
    >= ``circ_amplitude`` of ERA5's, more than ``circ_misplaced_km`` away), other pattern. ``peak_on_edge``: the
    maximum lies on the ``map_box`` boundary (the ridge is centred outside CONUS, or the CONUS-mean removal puts
    the maximum there): its position is then a bound, not a location."""
    o, p, e, P = ref["w0"], ref["w1"], ref["e"], cfg.pre_onset_days
    ev0 = ref["o"]
    lat, lon = fields.lat.values, fields.lon.values
    mask = _box_mask(lat, lon, cfg.map_box)
    w = np.cos(np.deg2rad(lat))[:, None] * mask
    z = fields["Z500_eddy"].values
    win = lambda x, i0, i1: _nanmean(x[i0:i1], 0)
    era = z[0]
    E_on, E_pre, E_ev = win(era, o, p + 1), win(era, o - P, o), win(era, ev0, e + 1)
    k = cfg.circ_smooth_points
    e_lat, e_lon, e_max = _peak(E_on, lat, lon, mask, k)
    L = p - o + 1
    rows = []
    for s in range(z.shape[0]):
        x = z[s]
        on = win(x, o, p + 1)
        m_lat, m_lon, m_max = _peak(on, lat, lon, mask, k)
        lags = np.arange(-cfg.circ_lag_search, cfg.circ_lag_search + 1)
        rl = np.array([_pattern_corr(win(x, o + l, o + l + L), E_on, w) if 0 <= o + l and o + l + L <= x.shape[0]
                       else np.nan for l in lags])
        kb = int(np.nanargmax(rl))
        r = dict(group=str(fields.group.values[s]), member=int(fields.member.values[s]),
                 r_onset=_pattern_corr(on, E_on, w), amp_onset=_projection(on, E_on, w),
                 r_pre=_pattern_corr(win(x, o - P, o), E_pre, w), amp_pre=_projection(win(x, o - P, o), E_pre, w),
                 r_event=_pattern_corr(win(x, ev0, e + 1), E_ev, w), amp_event=_projection(win(x, ev0, e + 1), E_ev, w),
                 peak_lat=m_lat, peak_lon=m_lon, peak_value=m_max, peak_ratio=m_max / e_max,
                 peak_distance_km=_gc_km(e_lat, e_lon, m_lat, m_lon),
                 peak_on_edge=bool(m_lat in (lat[mask.any(1)].min(), lat[mask.any(1)].max())
                                   or m_lon in (lon[mask.any(0)].min(), lon[mask.any(0)].max())),
                 best_lag=int(lags[kb]), r_best=float(rl[kb]),
                 amp_best=_projection(win(x, o + lags[kb], o + lags[kb] + L), E_on, w))
        if r["r_onset"] >= cfg.circ_pattern_r and r["amp_onset"] >= cfg.circ_amplitude:
            c = "ERA5-like"
        elif r["r_onset"] >= cfg.circ_pattern_r:
            c = "weak"
        elif abs(r["best_lag"]) >= cfg.circ_min_lag and r["r_best"] >= cfg.circ_pattern_r:
            c = "mistimed"
        elif r["peak_ratio"] >= cfg.circ_amplitude and r["peak_distance_km"] > cfg.circ_misplaced_km:
            c = "misplaced"
        else:
            c = "other pattern"
        r["circulation_class"] = c if s else "ERA5"
        rows.append(r)
    return pd.DataFrame(rows)


def ridge_shift_metrics(cfg, fields: xr.Dataset, ref: dict, *, max_dlat: int = 8, max_dlon: int = 15,
                        min_cover: float = 0.8, near_km: float = 500.0) -> pd.DataFrame:
    """Ridge displacement and amplitude, separately. For each series, the window-mean (``w0``-``w1``) eddy Z500 is
    moved by every whole-degree shift within +-``max_dlat`` / +-``max_dlon`` and compared with ERA5's pattern on
    ``map_box`` (only shifts that keep ``min_cover`` of the box inside the fields). The shift with the highest
    pattern correlation gives the displacement (``shift_km``, at ERA5's ridge latitude) and, at that shift, the
    amplitude along ERA5's pattern (``amp_shift``): the strength the member's wave would have if it were in ERA5's
    place. ``amp_onset`` (no shift) minus ``amp_shift`` is the part of the amplitude deficit owed to placement.
    ``ridge_reading``: in place (shift <= ``near_km``) or displaced, crossed with ERA5-like strength
    (``amp_shift`` >= ``circ_amplitude``) or weak; no matching wave when even the best shift has r below
    ``circ_pattern_r``."""
    lat, lon = fields.lat.values, fields.lon.values
    mask = _box_mask(lat, lon, cfg.map_box)
    w = np.cos(np.deg2rad(lat))[:, None] * mask
    z = _nanmean(fields["Z500_eddy"].values[:, ref["w0"]:ref["w1"] + 1], 1)
    E = z[0]
    e_lat = _peak(E, lat, lon, mask, cfg.circ_smooth_points)[0]
    dlat, dlon = float(np.diff(lat[:2])[0]), float(np.diff(lon[:2])[0])
    ny, nx = E.shape

    def shifted(x, dy, dx):
        """x moved by (dy, dx) grid steps: out[i, j] = x[i - dy, j - dx] (NaN outside)."""
        out = np.full_like(x, np.nan)
        ys, yd = (slice(0, ny - dy), slice(dy, ny)) if dy >= 0 else (slice(-dy, ny), slice(0, ny + dy))
        xs, xd = (slice(0, nx - dx), slice(dx, nx)) if dx >= 0 else (slice(-dx, nx), slice(0, nx + dx))
        out[yd, xd] = x[ys, xs]
        return out

    n_box = mask.sum()
    rows = []
    for s in range(z.shape[0]):
        x = z[s]
        best = (-np.inf, 0, 0)
        for dy in range(-max_dlat, max_dlat + 1):
            for dx in range(-max_dlon, max_dlon + 1):
                xs = shifted(x, dy, dx)
                if (np.isfinite(xs) & mask).sum() < min_cover * n_box:
                    continue
                r = _pattern_corr(xs, E, w)
                if r > best[0]:
                    best = (r, dy, dx)
        r_s, dy, dx = best
        xs = shifted(x, dy, dx)
        km = _gc_km(e_lat, 0.0, e_lat - dy * dlat, -dx * dlon)
        amp_s, amp0 = _projection(xs, E, w), _projection(x, E, w)
        if r_s < cfg.circ_pattern_r:
            reading = "no matching wave"
        else:
            reading = ("in place" if km <= near_km else "displaced") + (
                ", ERA5-like strength" if amp_s >= cfg.circ_amplitude else ", weak")
        rows.append(dict(group=str(fields.group.values[s]), member=int(fields.member.values[s]),
                         r_onset=_pattern_corr(x, E, w), amp_onset=amp0, r_shift=r_s, amp_shift=amp_s,
                         shift_lat=-dy * dlat, shift_lon=-dx * dlon, shift_km=km,
                         placement_loss=amp_s - amp0, ridge_reading="ERA5" if s == 0 else reading))
    return pd.DataFrame(rows)


def class_summary(circ: pd.DataFrame) -> pd.DataFrame:
    m = circ[circ.group != "ERA5"]
    t = pd.crosstab(m.group, m.circulation_class).reindex(columns=list(CIRC_CLASSES), fill_value=0)
    t.loc["all"] = t.sum()
    return t


# ---------------------------------------------------------------------------
# Land and energy on the reference windows
# ---------------------------------------------------------------------------
def _pct(v, pool):
    pool = pool[np.isfinite(pool)]
    return float((pool < v).mean() + 0.5 * (pool == v).mean()) if pool.size and np.isfinite(v) else np.nan


def land_table(cfg, ref: dict, an: dict, land_an: dict, land: dict, raw_atm: dict | None = None) -> pd.DataFrame:
    """Per series of the target year (ERA5 and every member with output): root-zone soil water (3 days before the
    diagnosis window, 1-3 June and 1 May, the initial day; anomaly, absolute and percentile among the other years of
    the same source), and the anomalies of EF, latent and sensible heat, FSDS, FSNS, FLNS, RN and T2m in the week
    before the window (``pre``) and in the window ``w0``-``w1`` (``phase``); percentile of each against the other
    years (model: all their members). With ``raw_atm`` ({group: {variable: array}}, the absolute EF, LHFLX, SHFLX of
    ``HeatwaveHistory.model`` / ``obs``) also the absolute values ``*_abs`` of EF, LH, SH, RN (net radiation, from
    ``land``) and the turbulent sum LH + SH (``TURB``; RN minus it is the ground heat flux and closure)."""
    o, p, P = ref["w0"], ref["w1"], cfg.pre_onset_days
    ty, i = cfg.target_year, cfg.target_year - int(cfg.years[0])
    d1 = _mmdd_index(cfg, "06-01")
    wins = {"pre": (o - P, o), "phase": (o, p + 1)}
    rows = []
    for g in GROUP_ORDER:
        A = {**{v: an["obs" if g == "ERA5" else g][v] for v in ("EF", "LHFLX", "SHFLX", "TREFHT")}, **land_an[g]}
        raw = land[g]
        nm = 1 if g == "ERA5" else A["ROOTSM"].shape[1]
        for j in range(nm):
            get = (lambda x: x[i]) if g == "ERA5" else (lambda x: x[i, j])
            pool = (lambda x: np.delete(x, i, 0)) if g == "ERA5" else (lambda x: np.delete(x, i, 0).reshape(-1, x.shape[-1]))
            if not np.isfinite(get(A["ROOTSM"])).any() and g != "ERA5":
                continue
            r = dict(group=g, member=-1 if g == "ERA5" else j)
            for key, (a0, a1) in (("pre", (o - 3, o)), ("jun1", (d1, d1 + 3)), ("may1", (0, 1))):
                x = _nanmean(get(A["ROOTSM"])[a0:a1])
                r[f"ROOTSM_{key}"] = x
                r[f"ROOTSM_{key}_abs"] = _nanmean(get(raw["ROOTSM"].values)[a0:a1])
                r[f"ROOTSM_{key}_pct"] = _pct(x, _nanmean(pool(A["ROOTSM"])[:, a0:a1], 1))
            sd = np.nanstd(_nanmean(pool(A["ROOTSM"])[:, o - 3:o], 1))
            r["ROOTSM_pre_z"] = r["ROOTSM_pre"] / sd
            for v in ("EF", "LHFLX", "SHFLX", "FSDS", "FSNS", "FLNS", "RN", "TREFHT"):
                for wn, (a0, a1) in wins.items():
                    x = _nanmean(get(A[v])[a0:a1])
                    r[f"{v}_{wn}"] = x
                    r[f"{v}_{wn}_pct"] = _pct(x, _nanmean(pool(A[v])[:, a0:a1], 1))
            for wn, (a0, a1) in wins.items():
                r[f"TURB_{wn}"] = r[f"LHFLX_{wn}"] + r[f"SHFLX_{wn}"]
                if raw_atm is not None:
                    R = {**raw_atm[g], "RN": raw["RN"].values}
                    for v in ("EF", "LHFLX", "SHFLX", "RN"):
                        r[f"{v}_{wn}_abs"] = _nanmean(get(R[v])[a0:a1])
                    r[f"TURB_{wn}_abs"] = r[f"LHFLX_{wn}_abs"] + r[f"SHFLX_{wn}_abs"]
            rows.append(r)
    return pd.DataFrame(rows)


def energy_partition(lt: pd.DataFrame, window: str = "phase") -> pd.DataFrame:
    """ERA5 and member means (per source and all members) of the anomalies of RN, LH, SH and the residual
    RN - LH - SH (ground heat and closure), with ERA5 for comparison."""
    cols = [f"{v}_{window}" for v in ("RN", "LHFLX", "SHFLX", "FSDS", "EF", "TREFHT")]
    out = [lt[lt.group == "ERA5"][cols].mean().rename("ERA5")]
    for g in GROUP_ORDER[1:]:
        out.append(lt[lt.group == g][cols].mean().rename(g))
    out.append(lt[lt.group != "ERA5"][cols].mean().rename("all members"))
    t = pd.DataFrame(out)
    t[f"RN-LH-SH_{window}"] = t[f"RN_{window}"] - t[f"LHFLX_{window}"] - t[f"SHFLX_{window}"]
    return t


ENERGY_TERMS = (("RN", "net radiation"), ("TURB", "LH + SH"), ("LHFLX", "latent heat"), ("SHFLX", "sensible heat"),
                ("EF", "EF"))


def energy_summary(lt: pd.DataFrame) -> pd.DataFrame:
    """Absolute and anomaly values of ``ENERGY_TERMS`` in the week before (``pre``) and in the window (``phase``):
    ERA5, each source's member mean and range, all members."""
    rows = []
    for wn in ("pre", "phase"):
        for v, lab in ENERGY_TERMS:
            for kind, col in (("absolute", f"{v}_{wn}_abs"), ("anomaly", f"{v}_{wn}")):
                if col not in lt:
                    continue
                r = dict(window=wn, term=v, label=lab, kind=kind, ERA5=float(lt.loc[lt.group == "ERA5", col].iloc[0]))
                for g in GROUP_ORDER[1:]:
                    x = lt.loc[lt.group == g, col]
                    r.update({g: float(x.mean()), f"{g}_min": float(x.min()), f"{g}_max": float(x.max())})
                r["all members"] = float(lt.loc[lt.group != "ERA5", col].mean())
                rows.append(r)
    return pd.DataFrame(rows)


def plot_energy_summary(es: pd.DataFrame, labels: dict, *, title: str):
    """Columns: week before, window; rows: absolute, anomaly. Bars: ERA5 and each source's member mean (whisker:
    member range) for net radiation, LH + SH, LH, SH (W/m2); EF on a second axis in the last group."""
    fig, axes = plt.subplots(2, 2, figsize=(16, 9), sharex=True)
    groups = ["ERA5", *GROUP_ORDER[1:]]
    terms = [v for v, _ in ENERGY_TERMS]
    width = 0.8 / len(groups)
    for i, kind in enumerate(("absolute", "anomaly")):
        for j, wn in enumerate(("pre", "phase")):
            ax = axes[i, j]
            ax2 = ax.twinx()
            d = es[(es.kind == kind) & (es.window == wn)].set_index("term")
            for k, g in enumerate(groups):
                for n, v in enumerate(terms):
                    if v not in d.index:
                        continue
                    a = ax2 if v == "EF" else ax
                    y = d.loc[v, g]
                    err = None if g == "ERA5" else [[y - d.loc[v, f"{g}_min"]], [d.loc[v, f"{g}_max"] - y]]
                    a.bar(n + (k - 1) * width, y, width, color=COLORS[g], yerr=err, capsize=3,
                          label=(labels.get(g, g) if n == 0 else None), alpha=0.85 if v != "EF" else 0.6,
                          hatch="//" if v == "EF" else None)
            ax.axhline(0, color="0.5", lw=0.8)
            ax.axvline(len(terms) - 1.5, color="0.7", lw=0.8)
            ax.set_xticks(range(len(terms)), [l for _, l in ENERGY_TERMS])
            ax.set_ylabel("W/m2")
            ax2.set_ylabel("EF (hatched)")
            if kind == "absolute":
                ax2.set_ylim(0, 1)
            else:                       # the same zero line on both axes
                lo, hi = ax.get_ylim()
                lo2, hi2 = ax2.get_ylim()
                s = max(hi2 / hi if hi > 0 else 0, lo2 / lo if lo < 0 else 0)
                ax2.set_ylim(lo * s, hi * s)
            ax.set_title(f"{kind}, {'week before' if wn == 'pre' else 'window'}", fontsize="medium")
            ax.grid(axis="y", alpha=0.3)
    axes[0, 0].legend(frameon=False, fontsize="small")
    fig.suptitle(title)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    return fig


# ---------------------------------------------------------------------------
# The observed residual: notebook 31's regression with one more term
# ---------------------------------------------------------------------------
def window_terms(cfg, land_an: dict, onset_index: int | None = None) -> pd.DataFrame:
    """Per (group, year, member), on the window of onset day ``onset_index`` (default ``bridge_target``): root-zone
    soil water anomaly over the 3 days before (raw and standardized by the source's SD over years and members), and
    onset-phase (``bridge_onset_days``) anomalies of FSDS and RN."""
    i = _mmdd_index(cfg, cfg.bridge_target) if onset_index is None else int(onset_index)
    L = cfg.bridge_onset_days
    years = np.arange(cfg.years[0], cfg.years[1] + 1)
    rows = []
    for g, A in land_an.items():
        exp = (lambda x: x[:, None, :]) if g == "ERA5" else (lambda x: x)
        sm = _nanmean(exp(A["ROOTSM"])[..., i - 3:i], -1)
        cols = {"ROOTSM_pre": sm, "ROOTSM_pre_z": sm / np.nanstd(sm),
                "FSDS_onset": _nanmean(exp(A["FSDS"])[..., i:i + L], -1),
                "RN_onset": _nanmean(exp(A["RN"])[..., i:i + L], -1)}
        nm = sm.shape[1]
        yy, mm = np.meshgrid(years, np.arange(nm), indexing="ij")
        rows.append(pd.DataFrame({"group": g, "year": yy.ravel(), "member": mm.ravel() if g != "ERA5" else -1,
                                  **{k: v.ravel() for k, v in cols.items()}}))
    return pd.concat(rows, ignore_index=True)


EXTRA_TERMS = {"none": ((), (), ""), "ROOTSM_pre_z": (("ROOTSM_pre_z",), (1.0,), "K per SD of root-zone soil water"),
               "FSDS_onset": (("FSDS_onset",), (10.0,), "K per 10 W m-2 of downward SW"),
               "RN_onset": (("RN_onset",), (10.0,), "K per 10 W m-2 of net radiation"),
               "ROOTSM_pre_z+FSDS_onset": (("ROOTSM_pre_z", "FSDS_onset"), (1.0, 10.0), "c: soil water, d: FSDS")}


def extended_fit(cfg, bt: pd.DataFrame, wt: pd.DataFrame, ridge: str = "ridge_eddy_onset") -> pd.DataFrame:
    """T_onset = alpha_source + a ridge/10 m + b EF_pre/0.1 [+ c X/scale] on the ``bridge_target`` window, the
    sources pooled, fitted without the target year; per extra term set ``X`` of ``EXTRA_TERMS``: coefficients,
    leave-one-year-out CV R2 (pooled) and, for ERA5 of the target year, fitted terms and residual (also in
    units of the training residual SD). The intercept for ERA5 is the mean of the source intercepts (as notebook
    06's common coefficients)."""
    w = bt[bt.onset == cfg.bridge_target].merge(wt, on=["group", "year", "member"], how="left")
    rows = []
    for name, (cols, scales, unit) in EXTRA_TERMS.items():
        need = ["T_onset", ridge, "EF_pre"] + list(cols)
        d = w.dropna(subset=need)
        train = d[(d.year != cfg.target_year) & (d.group != "ERA5")]
        era = d[(d.year == cfg.target_year) & (d.group == "ERA5")]
        X = lambda q: np.column_stack([q[ridge].values / 10.0, q.EF_pre.values / 0.1]
                                      + [q[c].values / sc for c, sc in zip(cols, scales)])
        srcs = sorted(train.group.unique())
        dummies = lambda q: np.column_stack([(q.group == s).astype(float).values for s in srcs[1:]])
        beta, res = _ols(np.column_stack([X(train), dummies(train)]), train.T_onset.values)
        nx = X(train).shape[1]
        icpt = [beta[0]] + [beta[0] + beta[1 + nx + k] for k in range(len(srcs) - 1)]
        cv = _loyo_r2(np.column_stack([X(train), dummies(train)]), train.T_onset.values, train.year.values)
        r = dict(extra=name, unit=unit, n=len(train), a=beta[1], b=beta[2], c=beta[3] if nx > 2 else np.nan,
                 d=beta[4] if nx > 3 else np.nan, cv_r2=cv, residual_sd=float(np.std(res)))
        if len(era):
            e = era.iloc[0]
            xe = X(era)[0]
            terms = beta[1:1 + nx] * xe
            fit = float(np.mean(icpt) + terms.sum())
            r.update(era5_ridge_term=terms[0], era5_ef_term=terms[1],
                     era5_extra_term=terms[2:].sum() if nx > 2 else np.nan,
                     era5_extra_value="; ".join(f"{c}={e[c]:.2f}" for c in cols), era5_fitted=fit, era5_actual=e.T_onset,
                     era5_residual=e.T_onset - fit, era5_residual_sd_units=(e.T_onset - fit) / np.std(res))
        rows.append(r)
    return pd.DataFrame(rows)


def _fit_predict(train: pd.DataFrame, test: pd.DataFrame, cols: list, scales: list, ridge: str):
    """Pooled fit (one intercept per source) on ``train``; prediction for ``test`` (ERA5: mean intercept)."""
    X = lambda q: np.column_stack([q[ridge].values / 10.0, q.EF_pre.values / 0.1]
                                  + [q[c].values / sc for c, sc in zip(cols, scales)])
    srcs = sorted(train.group.unique())
    D = lambda q: np.column_stack([(q.group == s_).astype(float).values for s_ in srcs[1:]]) if len(srcs) > 1 \
        else np.zeros((len(q), 0))
    beta, res = _ols(np.column_stack([X(train), D(train)]), train.T_onset.values)
    nx = X(train).shape[1]
    icpt = {srcs[0]: beta[0], **{s_: beta[0] + beta[1 + nx + k] for k, s_ in enumerate(srcs[1:])}}
    a = np.array([icpt.get(g, np.mean(list(icpt.values()))) for g in test.group])
    return a + X(test) @ beta[1:1 + nx], float(np.std(res))


def extended_heldout(cfg, an: dict, land_an: dict, own: pd.DataFrame, ridge: str = "ridge_eddy_onset") -> pd.DataFrame:
    """Out-of-sample test of the extended regressions (``EXTRA_TERMS``) on every event of ``own``
    (``own_event_residuals``: ERA5 events and model own events, each on a window starting at its onset): for each
    term set, fitted on the members of all other years (sources pooled) and applied to the event. Rows with every
    predictor available for every term set (common sample), one row per event and term set."""
    from util.heatwave_member_diagnosis import window_table
    full = sorted({c for cols, _, _ in EXTRA_TERMS.values() for c in cols})
    out = []
    for o, d in own.groupby("onset_index"):
        w = window_table(cfg, an, int(o)).merge(window_terms(cfg, land_an, int(o)), on=["group", "year", "member"],
                                                how="left").dropna(subset=["T_onset", ridge, "EF_pre"] + full)
        for y, dy in d.groupby("year"):
            test = w[(w.year == y)].merge(dy[["group", "member"]], on=["group", "member"])
            if test.empty:
                continue
            train = w[(w.year != y) & (w.group != "ERA5")]
            for name, (cols, scales, _) in EXTRA_TERMS.items():
                pred, sd = _fit_predict(train, test, list(cols), list(scales), ridge)
                out.append(test[["group", "year", "member", "T_onset", "EF_pre"]].assign(
                    onset_index=int(o), terms=name, fitted=pred, residual=test.T_onset.values - pred, residual_sd=sd))
    r = pd.concat(out, ignore_index=True)
    r["sample"] = np.where(r.group == "ERA5", "ERA5 events", "model own events")
    return r


def fixed_window_heldout(cfg, an: dict, land_an: dict, ridge: str = "ridge_eddy_onset") -> pd.DataFrame:
    """Every year on the fixed ``bridge_target`` window (no event selection): each term set fitted on the members
    of the other years and applied to ERA5 and the members of the held-out year. Common sample of rows."""
    from util.heatwave_member_diagnosis import window_table
    o = _mmdd_index(cfg, cfg.bridge_target)
    full = sorted({c for cols, _, _ in EXTRA_TERMS.values() for c in cols})
    w = window_table(cfg, an, o).merge(window_terms(cfg, land_an, o), on=["group", "year", "member"],
                                       how="left").dropna(subset=["T_onset", ridge, "EF_pre"] + full)
    out = []
    for y in sorted(w.year.unique()):
        test, train = w[w.year == y], w[(w.year != y) & (w.group != "ERA5")]
        for name, (cols, scales, _) in EXTRA_TERMS.items():
            pred, _ = _fit_predict(train, test, list(cols), list(scales), ridge)
            out.append(test[["group", "year", "member", "T_onset"]].assign(terms=name, fitted=pred,
                                                                          residual=test.T_onset.values - pred))
    return pd.concat(out, ignore_index=True)


def heldout_summary(ext_ev: pd.DataFrame, ext_fix: pd.DataFrame) -> pd.DataFrame:
    """Per term set: on the events (ERA5 / model own events) the median residual and RMSE, and ERA5's median minus
    the model's; on the fixed window over all years the RMSE and correlation of the held-out prediction for ERA5
    and for the members (the improvement out of sample across years, not only in 2012)."""
    rows = []
    for name in EXTRA_TERMS:
        e = ext_ev[(ext_ev.terms == name)]
        ee, mm = e[e.group == "ERA5"], e[e.group != "ERA5"]
        f = ext_fix[ext_fix.terms == name]
        fe, fm = f[f.group == "ERA5"], f[f.group != "ERA5"]
        rmse = lambda d: float(np.sqrt(np.mean(d.residual ** 2)))
        rows.append(dict(terms=name, n_era5_events=len(ee), n_model_events=len(mm),
                         era5_event_median=ee.residual.median(), model_event_median=mm.residual.median(),
                         era5_minus_model=ee.residual.median() - mm.residual.median(),
                         era5_event_rmse=rmse(ee), model_event_rmse=rmse(mm),
                         fixed_era5_rmse=rmse(fe), fixed_era5_r=float(np.corrcoef(fe.fitted, fe.T_onset)[0, 1]),
                         fixed_member_rmse=rmse(fm), fixed_member_r=float(np.corrcoef(fm.fitted, fm.T_onset)[0, 1])))
    return pd.DataFrame(rows)


def land_error_evolution(cfg, land_an: dict, year: int | None = None, variable: str = "ROOTSM") -> pd.DataFrame:
    """Daily, from the start: the target year's ERA5(-Land) anomaly of ``variable``, each member's, and the member
    error split into the initial error (day 1, 1 May) and the change since (evolution); anomalies are also given in
    units of each one's interannual SD (the soils differ: compare standardized values, not kg m-2)."""
    year = cfg.target_year if year is None else year
    i = year - int(cfg.years[0])
    days = calendar_days(cfg)
    e = land_an["ERA5"][variable]
    e_sd = np.nanstd(np.delete(e, i, 0), 0)
    rows = []
    for g in GROUP_ORDER[1:]:
        a = land_an[g][variable]
        sd = np.nanstd(np.delete(a, i, 0).reshape(-1, a.shape[-1]), 0)
        for j in range(a.shape[1]):
            x = a[i, j]
            if not np.isfinite(x).any():
                continue
            z, ze = x / sd, e[i] / e_sd
            err = z - ze
            rows.append(pd.DataFrame(dict(group=g, member=j, day=days.strftime("%m-%d"), lead=np.arange(1, x.size + 1),
                                          anomaly=x, z=z, era5_anomaly=e[i], era5_z=ze, error_z=err,
                                          initial_error_z=err[0], evolution_z=err - err[0])))
    return pd.concat(rows, ignore_index=True)


def land_memory_skill(cfg, land_an: dict, variable: str = "ROOTSM") -> pd.DataFrame:
    """Across the 39 years, by lead day: correlation of the member-mean anomaly of ``variable`` with ERA5-Land's,
    and of the day-1 member-mean anomaly with ERA5-Land's at that lead (how much of the land state at each lead the
    initial state alone predicts)."""
    e = land_an["ERA5"][variable]
    rows = []
    for g in GROUP_ORDER[1:]:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            m = np.nanmean(land_an[g][variable], 1)                     # (year, day)
        for k in range(m.shape[1]):
            ok = np.isfinite(m[:, k]) & np.isfinite(e[:, k]) & np.isfinite(m[:, 0])
            if ok.sum() < 5:
                continue
            rows.append(dict(source=g, lead=k + 1, r_forecast=float(np.corrcoef(m[ok, k], e[ok, k])[0, 1]),
                             r_initial=float(np.corrcoef(m[ok, 0], e[ok, k])[0, 1]), n_years=int(ok.sum())))
    return pd.DataFrame(rows)


def plot_land_evolution(cfg, evo: pd.DataFrame, mem_skill: pd.DataFrame, labels: dict, ref: dict, *, title=None,
                        figsize=None):
    """(a) The target year's standardized root-zone anomaly: ERA5-Land and every member; (b) member error split into
    the initial error and the evolution since; (c) across years, member-mean vs ERA5-Land correlation by lead, and
    that of the day-1 state alone. Dotted: the observed onset window."""
    fig, axes = _panel_grid(1, 3, figsize=figsize, sharex=False, aspect=0.6, panel_width=6.5)
    axes = axes[0]
    x = np.arange(1, cfg.n_days + 1)
    ax = axes[0]
    for (g, j), d in evo.groupby(["group", "member"]):
        ax.plot(x, d.z, color=COLORS[g], lw=_lw(0.9), alpha=0.6)
    e = evo.drop_duplicates("lead")
    ax.plot(x, e.era5_z, color="k", lw=_lw(3.0))
    ax = axes[1]
    med = evo.groupby("lead")[["error_z", "evolution_z", "initial_error_z"]].median()
    q = evo.groupby("lead").error_z.quantile([0.1, 0.9]).unstack()
    ax.fill_between(x, q[0.1], q[0.9], color="0.82", lw=0)
    ax.plot(x, med.error_z, color="0.2", lw=_lw(2.6))
    ax.plot(x, med.initial_error_z, "--", color="#7b3294", lw=_lw(2.2))
    ax.plot(x, med.evolution_z, color="#d95f02", lw=_lw(2.2))
    ax = axes[2]
    for g, d in mem_skill.groupby("source"):
        ax.plot(d.lead, d.r_forecast, color=COLORS[g], lw=_lw(2.6))
        ax.plot(d.lead, d.r_initial, color=COLORS[g], lw=_lw(1.6), ls="--")
    titles = [(f"(a) {cfg.target_year} root-zone anomaly", "interannual SD"),
              ("(b) member error = initial + evolution", "member - ERA5-Land (SD)"),
              (f"(c) land memory, {cfg.years[0]}-{cfg.years[1]}", "r with ERA5-Land")]
    for ax, (t, yl) in zip(axes, titles):
        for key in ("o", "w0"):
            if key in ref:
                ax.axvline(ref[key] + 1, color="0.4", ls=":", lw=_lw(1.4))
        _style_panel(ax, cfg, t, yl, zero=True)
    groups = [g for g in GROUP_ORDER[1:] if g in set(evo.group)]
    handles = [_line("k", "ERA5-Land", lw=3.0)] + [_line(COLORS[g], labels.get(g, g), lw=2.6) for g in groups]
    handles += [_line("0.2", "member error, median", lw=2.6), _patch("0.82", "member error, 10-90 %"),
                _line("#7b3294", "initial error (1 May)", ls="--", lw=2.2), _line("#d95f02", "evolution since 1 May", lw=2.2),
                _line("0.3", "(c) day-1 state only", ls="--", lw=1.6), _line("0.4", "observed onset window", ls=":", lw=1.4)]
    _shared_legend(fig, handles, title)
    return fig


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def window_eddy_ridge(cfg, fields: xr.Dataset, ref: dict) -> np.ndarray:
    """Eddy ridge of every series of ``fields`` in the diagnosis window: the cos-lat weighted ``ridge_box`` mean of
    the eddy Z500 over ``w0``-``w1``."""
    lat, lon = fields.lat.values, fields.lon.values
    w = np.cos(np.deg2rad(lat))[:, None] * _box_mask(lat, lon, cfg.ridge_box)
    z = _nanmean(fields["Z500_eddy"].values[:, ref["w0"]:ref["w1"] + 1], 1)
    return np.nansum(z * w, (-2, -1)) / w.sum()


def map_groups(cfg, tab: pd.DataFrame, fields: xr.Dataset, labels: dict, ref: dict) -> list[tuple[str, np.ndarray]]:
    """Rows of the map figure: ERA5; every ridge member (eddy ridge in the diagnosis window >=
    ``diag_ridge_fraction`` of ERA5's, from these fields, so independent of the heat wave definition) on its own;
    the matched members (primary tolerance, notebook 31); each source's ensemble mean."""
    g, m = fields.group.values, fields.member.values
    idx = lambda rows: np.array([k for k in range(g.size) if (g[k], m[k]) in rows], int)
    mem = tab[tab.group != "ERA5"]
    out = [("ERA5", np.array([0]))]
    er = window_eddy_ridge(cfg, fields, ref)
    for k in np.nonzero(er >= cfg.diag_ridge_fraction * er[0])[0]:
        if k:
            out.append((f"{labels[str(g[k])]} {int(m[k]):02d} (ridge member)", np.array([k])))
    matched = mem[mem[f"status_{cfg.diag_tolerance}"] == "matched"]
    out.append((f"matched members (n={len(matched)})", idx(set(zip(matched.group, matched.member)))))
    for s in cfg.sources:
        out.append((f"{labels[s]} mean (n={int((g == s).sum())})", np.nonzero(g == s)[0]))
    return out


def plot_maps(cfg, fields: xr.Dataset, groups, ref: dict, *, title: str, tmax: float = 6.0, zstep: float = 20.0,
              quiver_every: int = 4, wind_scale: float = 60.0):
    """Rows: ``groups``; columns: the week before the diagnosis window, the window (``w0``-``w1``), the rest of the
    observed event (``w1``+1 to ``e``). Shading: T2m anomaly;
    contours: eddy Z500 anomaly (every ``zstep`` m, negative dashed); arrows: 850 hPa wind anomaly; box: ridge box;
    dashed box: CONUS (``map_box``, whose mean the eddy Z500 removes)."""
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
    o, p, e, P = ref["w0"], ref["w1"], ref["e"], cfg.pre_onset_days
    days = calendar_days(cfg)
    cols = [("week before", o - P, o), ("diagnosis window", o, p + 1), ("rest of event", p + 1, e + 1)]
    proj = ccrs.LambertConformal(central_longitude=-100, standard_parallels=(33, 45))
    pc = ccrs.PlateCarree()
    fig = plt.figure(figsize=(6.0 * len(cols) + 1, 3.6 * len(groups) + 0.8))
    gs = GridSpec(len(groups), len(cols) + 1, figure=fig, width_ratios=[1] * len(cols) + [0.04], wspace=0.04,
                  hspace=0.12, top=0.95, bottom=0.02, left=0.06, right=0.95)
    lat, lon = fields.lat.values, fields.lon.values
    lv = np.arange(-200, 201, zstep)
    lv = lv[lv != 0]
    for r, (name, idx) in enumerate(groups):
        for c, (cname, a0, a1) in enumerate(cols):
            ax = fig.add_subplot(gs[r, c], projection=proj)
            mean = lambda v: _nanmean(_nanmean(fields[v].values[idx, a0:a1], 1), 0)
            t, z, u, v = mean("TREFHT"), mean("Z500_eddy"), mean("U850"), mean("V850")
            im = ax.pcolormesh(lon, lat, t, transform=pc, cmap="RdBu_r", vmin=-tmax, vmax=tmax, shading="auto")
            cs = ax.contour(lon, lat, z, levels=lv, colors="k", linewidths=0.9, transform=pc)
            ax.clabel(cs, fontsize="xx-small", fmt="%d")
            s = slice(None, None, quiver_every)
            ax.quiver(lon[s], lat[s], u[s, s], v[s, s], transform=pc, scale=wind_scale, width=0.003, color="0.25")
            ax.add_feature(cfeature.COASTLINE, lw=0.5)
            ax.add_feature(cfeature.STATES, lw=0.3, edgecolor="0.5")
            for b, ls in ((cfg.ridge_box, "-"), (cfg.map_box, "--")):
                (a_0, a_1), (o_0, o_1) = b["lat"], b["lon"]
                xs = np.r_[np.linspace(o_0, o_1, 30), np.full(10, o_1), np.linspace(o_1, o_0, 30), np.full(10, o_0)]
                ys = np.r_[np.full(30, a_0), np.linspace(a_0, a_1, 10), np.full(30, a_1), np.linspace(a_1, a_0, 10)]
                ax.plot(xs, ys, color="m", lw=1.2, ls=ls, transform=pc)
            ax.set_extent([float(lon.min()) + 15, float(lon.max()) - 15, float(lat.min()) + 2, float(lat.max())], pc)
            if r == 0:
                ax.set_title(f"{cname}: {days[a0].strftime('%d %b')}-{days[a1 - 1].strftime('%d %b')}",
                             fontsize="medium")
            if c == 0:
                ax.text(-0.04, 0.5, name, transform=ax.transAxes, rotation=90, ha="right", va="center",
                        fontsize="small")
    cax = fig.add_subplot(gs[:, -1])
    fig.colorbar(im, cax=cax, label="T2m anomaly (K)")
    fig.suptitle(title, y=0.99)
    return fig


def hovmoller(cfg, fields: xr.Dataset, groups, *, lat_band=None, day_range=("06-01", "07-20")):
    """(group, day, lon) eddy Z500 anomaly averaged over ``lat_band`` (default: the ridge-box latitudes)."""
    lat_band = lat_band or cfg.ridge_box["lat"]
    lat = fields.lat.values
    sel = (lat >= lat_band[0]) & (lat <= lat_band[1])
    w = np.cos(np.deg2rad(lat[sel]))
    k0, k1 = _mmdd_index(cfg, day_range[0]), _mmdd_index(cfg, day_range[1]) + 1
    z = fields["Z500_eddy"].values[:, k0:k1][:, :, sel]          # (series, day, lat, lon)
    band = np.nansum(z * w[None, None, :, None], 2) / w.sum()
    return {name: _nanmean(band[idx], 0) for name, idx in groups}, np.arange(k0, k1)


def plot_hovmoller(cfg, fields: xr.Dataset, groups, ref: dict, *, title: str, vmax: float = 100.0):
    hov, dd = hovmoller(cfg, fields, groups)
    lon = fields.lon.values
    days = calendar_days(cfg)
    fig, axes = plt.subplots(1, len(hov), figsize=(3.6 * len(hov) + 1, 7), sharey=True)
    for ax, (name, h) in zip(axes, hov.items()):
        im = ax.pcolormesh(lon - 360, dd, h, cmap="PuOr_r", vmin=-vmax, vmax=vmax, shading="auto")
        for k in (ref["o"], ref["e"]):
            ax.axhline(k, color="k", ls="--", lw=1.2)
        ax.axhspan(ref["w0"] - 0.5, ref["w1"] + 0.5, color="0.5", alpha=0.15, lw=0)
        ax.axvspan(cfg.ridge_box["lon"][0] - 360, cfg.ridge_box["lon"][1] - 360, color="m", alpha=0.08, lw=0)
        ax.set_title(name, fontsize="small")
        ax.set_xlabel("longitude")
    ticks = [_mmdd_index(cfg, d) for d in ("06-01", "06-15", "07-01", "07-15")]
    axes[0].set_yticks(ticks, [days[t].strftime("%d %b") for t in ticks])
    axes[0].invert_yaxis()
    fig.colorbar(im, ax=axes, fraction=0.02, pad=0.01, label="eddy Z500 anomaly (m)")
    fig.suptitle(title)
    return fig


def _draw_circ_scatter(ax, circ, labels, cfg, x="r_onset", y="amp_onset", legend=True):
    m = circ[circ.group != "ERA5"]
    for g in GROUP_ORDER[1:]:
        for c in CIRC_CLASSES:
            d = m[(m.group == g) & (m.circulation_class == c)]
            if len(d):
                ax.scatter(d[x], d[y], color=COLORS[g], marker=CLASS_MARKERS[c], s=110 * _lw(1.0), edgecolors="k",
                           lw=_lw(0.6))
    ax.axvline(cfg.circ_pattern_r, color="0.5", ls=":", lw=_lw(1.2))
    ax.axhline(cfg.circ_amplitude, color="0.5", ls=":", lw=_lw(1.2))
    ax.axhline(0, color="0.7", lw=_lw(0.8))
    ax.scatter([1], [1], color="k", marker="*", s=320 * _lw(1.0))
    if legend:
        for c in CIRC_CLASSES:
            ax.scatter([], [], color="0.6", marker=CLASS_MARKERS[c], s=60, label=c)
        for g in GROUP_ORDER[1:]:
            ax.scatter([], [], color=COLORS[g], marker="s", s=60, label=labels[g])
        ax.scatter([], [], color="k", marker="*", s=250, label="ERA5")
        ax.set_xlabel("pattern correlation with ERA5 (eddy Z500, diagnosis window)")
        ax.set_ylabel("amplitude along ERA5's pattern")
        ax.legend(frameon=False, fontsize="x-small", loc="upper left", ncol=2)


def plot_circulation_metrics(cfg, circ: pd.DataFrame, labels: dict, *, title=None, figsize=None):
    """(a) pattern correlation against amplitude in the diagnosis window; (b) week-before against window correlation
    (persistence of the right pattern); (c) best lag and its correlation; (d) ridge maximum position."""
    fig, axes = _panel_grid(1, 4, figsize=figsize, sharex=False, dates=False, aspect=0.85, panel_width=5.0)
    axes = axes[0]
    _draw_circ_scatter(axes[0], circ, labels, cfg, legend=False)
    m = circ[circ.group != "ERA5"]
    for g in GROUP_ORDER[1:]:
        d = m[m.group == g]
        axes[1].scatter(d.r_pre, d.r_onset, color=COLORS[g], s=80 * _lw(1.0), edgecolors="k", lw=_lw(0.5))
        axes[2].scatter(d.best_lag + np.random.default_rng(0).uniform(-0.2, 0.2, len(d)), d.r_best, color=COLORS[g],
                        s=80 * _lw(1.0), edgecolors="k", lw=_lw(0.5))
        axes[3].scatter(d.peak_lon - 360, d.peak_lat, color=COLORS[g], s=(40 + 2 * np.clip(d.peak_value, 0, None)) * _lw(1.0),
                        alpha=0.8, edgecolors="k", lw=_lw(0.5))
    e = circ[circ.group == "ERA5"].iloc[0]
    axes[3].scatter([e.peak_lon - 360], [e.peak_lat], color="k", marker="*", s=360 * _lw(1.0), zorder=5)
    b = cfg.ridge_box
    axes[3].add_patch(plt.Rectangle((b["lon"][0] - 360, b["lat"][0]), np.diff(b["lon"])[0], np.diff(b["lat"])[0],
                                    fill=False, color="m", lw=_lw(1.6)))
    axes[1].plot([-1, 1], [-1, 1], color="0.6", lw=_lw(0.8))
    axes[1].set(xlim=(-1, 1), ylim=(-1, 1))
    axes[2].axhline(cfg.circ_pattern_r, color="0.5", ls=":", lw=_lw(1.2))
    axes[2].axvspan(-cfg.circ_min_lag + 0.5, cfg.circ_min_lag - 0.5, color="0.92", lw=0)
    axes[3].set(xlim=(-125, -65), ylim=(24, 51))
    panels = [("(a) pattern and amplitude", "amplitude along ERA5's pattern", "pattern correlation with ERA5"),
              ("(b) persistence", "pattern r, diagnosis window", "pattern r, week before"),
              ("(c) best-matching lag", "pattern r at that lag", "lag (days; >0: later than observed)"),
              ("(d) ridge maximum (size: m)", "latitude (deg N)", "longitude (deg E)")]
    for ax, (t, yl, xl) in zip(axes, panels):
        _style_panel(ax, cfg, t, yl, dates=False, xlabel=xl)
    handles = [_marker("s", COLORS[g], labels[g]) for g in GROUP_ORDER[1:]]
    handles += [_marker(CLASS_MARKERS[c], "0.6", c) for c in CIRC_CLASSES]
    handles += [_marker("*", "k", "ERA5", ms=16), _line("0.5", "pattern / amplitude rule", ls=":", lw=1.2),
                _patch("0.92", "within the timing tolerance"), _line("m", "ridge box", lw=1.6)]
    _shared_legend(fig, handles, title)
    return fig


LAND_PANELS = (("ROOTSM_jun1", "root-zone SW, 1-3 Jun\n(kg/m2)"), ("ROOTSM_pre", "root-zone SW,\n3 days before (kg/m2)"),
               ("EF_pre", "EF,\nweek before"), ("SHFLX_pre", "SH, week before\n(W/m2)"),
               ("FSDS_phase", "FSDS, window (W/m2)"), ("RN_phase", "RN, window (W/m2)"),
               ("LHFLX_phase", "LH, window (W/m2)"), ("SHFLX_phase", "SH, window (W/m2)"),
               ("TREFHT_phase", "T2m, onset\nphase (K)"))


def plot_land_table(lt: pd.DataFrame, tab: pd.DataFrame, labels: dict, *, title: str):
    """Rows: ERA5, then members in notebook 31's order; columns: ``LAND_PANELS`` anomalies, shaded by the
    percentile among the other years of the same source (blue: low, red: high), annotated with the anomaly."""
    order = [r for r in _row_order(tab) if r in set(zip(lt.group, lt.member))]
    d = lt.set_index(["group", "member"]).loc[order]
    pct = np.array([[d[f"{k}_pct"].iloc[i] for k, _ in LAND_PANELS] for i in range(len(order))])
    val = np.array([[d[k].iloc[i] for k, _ in LAND_PANELS] for i in range(len(order))])
    fig, ax = plt.subplots(figsize=(1.55 * len(LAND_PANELS) + 3, 0.42 * len(order) + 2.2))
    im = ax.imshow(pct, cmap="RdBu_r", vmin=0, vmax=1, aspect="auto")
    for i in range(len(order)):
        for j in range(len(LAND_PANELS)):
            if np.isfinite(val[i, j]):
                fmt = "{:+.2f}" if abs(val[i, j]) < 1 else "{:+.1f}"
                ax.text(j, i, fmt.format(val[i, j]), ha="center", va="center", fontsize="x-small",
                        color="w" if abs(pct[i, j] - 0.5) > 0.38 else "k")
    ax.set_xticks(range(len(LAND_PANELS)), [l for _, l in LAND_PANELS], fontsize="x-small")
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(order)), [("ERA5" if g == "ERA5" else f"{labels[g][:4]} {m:02d}") for g, m in order],
                  fontsize="x-small")
    n_bf = sum(1 for g, _ in order if g == "BruteForce")
    for y in (0.5, 0.5 + n_bf):
        ax.axhline(y, color="k", lw=1.2)
    fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01, label="percentile among the other years")
    ax.set_title(title, fontsize="medium", pad=48)
    fig.tight_layout()
    return fig


def plot_land_series(cfg, land_an: dict, ref: dict, labels: dict, *, title: str,
                     variables=("ROOTSM", "RN", "FSDS")):
    """Target-year regional anomalies, 1 May-31 Jul: ERA5 (thick) and every member (thin), with the 5-95 %
    range of the other years (model: all members)."""
    i = cfg.target_year - int(cfg.years[0])
    days = np.arange(cfg.n_days)
    fig, axes = plt.subplots(1, len(variables), figsize=(7 * len(variables), 5))
    for ax, v in zip(axes, variables):
        for g in GROUP_ORDER[1:]:
            x = land_an[g][v]
            pool = np.delete(x, i, 0).reshape(-1, x.shape[-1])
            if g == GROUP_ORDER[1]:
                ax.fill_between(days, np.nanquantile(pool, 0.05, 0), np.nanquantile(pool, 0.95, 0), color="0.85",
                                lw=0, label="model, other years (5-95 %)")
            for j in range(x.shape[1]):
                ax.plot(days, x[i, j], color=COLORS[g], lw=0.7, alpha=0.6, label=labels[g] if j == 0 else None)
        ax.plot(days, land_an["ERA5"][v][i], color="k", lw=2.4, label="ERA5" + (" (ERA5-Land)" if v == "ROOTSM" else ""))
        for k in (ref["o"], ref["e"]):
            ax.axvline(k, color="k", ls="--", lw=1)
        ax.axvspan(ref["w0"] - 0.5, ref["w1"] + 0.5, color="0.5", alpha=0.15, lw=0)
        ax.axhline(0, color="0.6", lw=0.8)
        ticks = [_mmdd_index(cfg, d) for d in ("05-01", "06-01", "07-01", "07-31")]
        ax.set_xticks(ticks, [calendar_days(cfg)[t].strftime("%d %b") for t in ticks])
        ax.set_title(f"{LAND_LABELS[v]} anomaly ({LAND_UNITS[v]})", fontsize="medium")
    axes[0].legend(frameon=False, fontsize="x-small", loc="lower left")
    fig.suptitle(title)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    return fig


def plot_extended_fit(ext: pd.DataFrame, *, title: str):
    """ERA5's onset-phase T2m: fitted terms and residual under notebook 31's model and with each extra term."""
    fig, ax = plt.subplots(figsize=(12, 6))
    x = np.arange(len(ext))
    parts = (("era5_ridge_term", "ridge", "tab:purple"), ("era5_ef_term", "EF", "tab:brown"),
             ("era5_extra_term", "extra term", "tab:olive"))
    pos, neg = np.zeros(len(ext)), np.zeros(len(ext))
    for col, lab, c in parts:
        v = np.nan_to_num(ext[col].values)
        ax.bar(x, v, bottom=np.where(v >= 0, pos, neg), color=c, width=0.6, label=lab)
        pos, neg = pos + np.clip(v, 0, None), neg + np.clip(v, None, 0)
    ax.scatter(x, ext.era5_fitted, color="k", marker="_", s=600, lw=3, zorder=4, label="fitted (incl. intercept)")
    ax.scatter(x, ext.era5_actual, color="r", s=60, zorder=5, label="ERA5 actual")
    for k, r in enumerate(ext.itertuples()):
        ax.text(k, r.era5_actual + 0.15, f"res {r.era5_residual:+.1f} K\n({r.era5_residual_sd_units:+.1f} SD)\n"
                f"CV R2 {r.cv_r2:.2f}", ha="center", va="bottom", fontsize="x-small")
    ax.set_xticks(x, ["ridge + EF" if e == "none" else "+ " + e.replace("+", "\n+ ") for e in ext.extra],
                  fontsize="small")
    ax.axhline(0, color="0.6", lw=0.8)
    ax.set_ylabel("27 Jun-4 Jul T2m anomaly (K)")
    ax.set_ylim(min(0, neg.min()) - 0.5, ext.era5_actual.max() + 1.6)
    ax.legend(frameon=False, fontsize="small", loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=5)
    ax.set_title(title, fontsize="medium")
    fig.tight_layout()
    return fig


class MemberFields:
    """Cached products of notebook 32 (``history_2012_*`` files of the ``HeatwaveHistory`` data directory)."""

    def __init__(self, hist):
        self.hist, self.cfg = hist, hist.cfg
        self.stamp = hist.input_stamp + self.cfg.stamp("field_box", "map_box", "target_year") + "|fields1"
        self.land_stamp = hist.input_stamp + self.cfg.stamp("rootzone_depth_cm") + "|land1"

    def fields(self) -> xr.Dataset:
        from util.hind_case_io import cached_dataset
        p = self.cfg.paths
        return cached_dataset(self.hist.data_dir / f"history_{self.cfg.target_year}_fields.nc",
                              lambda: read_target_fields(self.cfg, p.observation_root), self.stamp,
                              force=self.hist.force_inputs)

    def land(self) -> dict:
        from util.hind_case_io import cached_dataset
        p = self.cfg.paths
        out = {"ERA5": cached_dataset(self.hist.data_dir / "history_land_obs.nc",
                                      lambda: read_land_series(self.cfg, None, p.observation_root, p.land_support_dir),
                                      self.land_stamp, force=self.hist.force_inputs)}
        for s in self.cfg.sources:
            out[s] = cached_dataset(self.hist.data_dir / f"history_land_{s}.nc",
                                    lambda s=s: read_land_series(self.cfg, s, land_support_dir=p.land_support_dir),
                                    self.land_stamp, force=self.hist.force_inputs)
        return out
