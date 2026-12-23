"""Heat wave onset in the coupled E3SMv3 S2S May-1 hindcasts 1980-2018 (``jupyter/s2s_heatwave_history``).

Background for the 2012 initialization study (``jupyter/s2s_heatwave_history/METHODS.md``): can the coupled model
represent heat wave onset in general, does it forecast the observed events, and is 2012 an exceptional or a
systematic failure? Two hindcast sources (``HeatwaveHistorySettings.sources``), 39 start years x 10 members,
daily output 1 May-31 July; ERA5 (daily means, 1 degree) and ERA5-Land (soil water) as the observations.

Everything is computed on regional daily series: the land of the heat wave region (TREFHT, PRECT, LHFLX, SHFLX,
SOILWATER_10CM and the evaporative fraction EF = LHFLX / (LHFLX + SHFLX)) and the ridge box (Z500, all points).
The event rules are those of the 2012 case study (calendar-day percentile +- ``half_window`` days, at least
``min_event_days`` days). Climatologies and thresholds leave the scored year out (LOYO): for year Y they come
from the other start years, pooled over +- ``half_window`` days (and over members for the model).

Threshold reference (decided in notebook 01, frozen in ``METHODS.md`` section 0):
* **model** (primary, ``PRIMARY_THRESHOLD``): each source's own lead-dependent leave-one-year-out percentile and
  climatology (all members of the scored year left out): heat-wave behaviour relative to each system's climate.
  ERA5 events always use ERA5's own threshold (``threshold`` = ``observed`` on the ERA5 rows).
* **observed**: ERA5's percentile applied to the raw model temperature: exceedance of observed-climate heat
  levels, which combines the model's drift, climatological bias and differences in variability and persistence.
  The event table keeps these events for notebook 01's comparison (``modes=THRESHOLD_MODES``); every other
  product uses the primary reference only.

Uncertainty resamples start years with all members of a year kept together (members share the verifying
year, so they are not independent events).
"""
from __future__ import annotations

import warnings
import zlib
from pathlib import Path

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from configs.hind_lead_eval_cases import MAIN_HEATWAVE_DEFINITION, HeatwaveHistorySettings
from configs.output_paths import workflow_output_dirs
from util.fcst_init_data import _ERA5_DAILY, _convert, _normalize, region_masks
from util.heatwave_case import _parallel_map, climatologies, onset_metrics, runs, series_events
from util.hind_case_io import cached_dataset, cached_table

COMPONENT = {"TREFHT": "atm", "PRECT": "atm", "LHFLX": "atm", "SHFLX": "atm", "Z500": "atm", "SOILWATER_10CM": "lnd",
             "FSDS": "atm", "CLDTOT": "atm", "OMEGA500": "atm"}
DOMAIN = {"Z500": "ridge"}                       # every other variable: the land of the region
MODEL_SCALE = {"PRECT": 8.64e7, "OMEGA500": 864.0}   # m s-1 -> mm day-1; Pa s-1 -> hPa day-1
UNITS = {"TREFHT": "K", "PRECT": "mm day-1", "LHFLX": "W m-2", "SHFLX": "W m-2", "Z500": "m",
         "SOILWATER_10CM": "kg m-2", "EF": "1", "FSDS": "W m-2", "CLDTOT": "1", "OMEGA500": "hPa day-1"}
UNITLESS = ("CLDTOT",)
OBS_NAME = {"SOILWATER_10CM": "ERA5-Land"}       # every other variable: ERA5
_SM_FILE = "sm/era5land_sm_elm10_{year}_l10flat.nc"
_MODEL_FILE = "{case}/EN{member:02d}/post/{comp}/180x360_aave/ts/daily/0yr/{var}_{year}{m0:02d}_{year}{m1:02d}.nc"
_REF_YEAR = 2001                                 # a non-leap year for calendar dates (Feb is never simulated)
_INPUT_KEYS = ("sources", "case_template", "years", "init_month", "members", "n_days", "region", "ridge_box",
               "variables", "soil_depth_cm")
DEFINITION_LABELS = {"CTM90": "CTM90pct: daily-mean T2m", "CTX90": "CTX90pct: daily-maximum T2m (Perkins and Alexander 2013)",
                     "CTN90": "CTN90pct: daily-minimum T2m (Perkins and Alexander 2013)"}


def file_variable(cfg, var: str) -> str:
    """The file variable behind a series name: ``TREFHT`` is the temperature of ``heatwave_definition``."""
    return cfg.temperature_variable if var == "TREFHT" else var


def definition_subdirs(definition: str) -> tuple:
    """Output subfolder of a heat wave definition: none for the main one (``MAIN_HEATWAVE_DEFINITION``)."""
    return () if definition == MAIN_HEATWAVE_DEFINITION else (definition,)


_ANALYSIS_KEYS = _INPUT_KEYS + ("percentile", "half_window", "min_event_days", "search_window", "pre_onset_days",
                                "antecedent_days", "onset_tolerance_days", "skill_windows", "composite_lags",
                                "n_boot", "target_year")
COLORS = {"ERA5": "k", "BruteForce": "#e4572e", "JRA55_FOSIRL": "#1f6fbf"}
PRIMARY_THRESHOLD = "model"                      # the decided threshold reference of the model events (notebook 01)
# notebook 01's threshold-choice comparison only: "observed" = ERA5's threshold on raw model temperature (drift kept);
# "obs_height" = the model's own climatology plus ERA5's threshold height above ERA5's climatology (the construction
# of hind_heatwave_2012, with the own climatology in place of the AMIP one)
THRESHOLD_MODES = ("model", "observed", "obs_height")
THRESHOLD_LABELS = {"model": "model threshold: the model's own 90th pct (main)", "observed": "ERA5 threshold on raw model Tmax",
                    "obs_height": "ERA5 margin: model climatology + (ERA5 90th pct - ERA5 climatology)"}
THRESHOLD_SHORT = {"model": "model\nthreshold", "observed": "ERA5\nthreshold", "obs_height": "ERA5\nmargin"}


def _mode_inputs(an: dict, s: str) -> dict:
    """{threshold mode: (detection anomaly, threshold anomaly)} of source ``s``: (year, member, day) and (year, day)."""
    own, thr_obs = an[s]["TREFHT"], an[(s, "thr_obs")]
    return {"model": (own, an[(s, "thr_model")]), "observed": (an[(s, "obsclim")], thr_obs),
            "obs_height": (own, thr_obs)}


def model_groups(cfg, modes=None) -> list:
    """(group, threshold) pairs of a product: ERA5 on its own threshold, then each source with ``modes``
    (default: the primary reference only)."""
    modes = (PRIMARY_THRESHOLD,) if modes is None else tuple(modes)
    unknown = set(modes) - set(THRESHOLD_MODES)
    if unknown:
        raise ValueError(f"unknown threshold reference(s) {sorted(unknown)}; one of {THRESHOLD_MODES}")
    return [("ERA5", "observed")] + [(s, m) for s in cfg.sources for m in modes]


# ---------------------------------------------------------------------------
# Reading: regional daily series
# ---------------------------------------------------------------------------
def _box_union(*boxes) -> dict:
    return dict(lat=(min(b["lat"][0] for b in boxes), max(b["lat"][1] for b in boxes)),
                lon=(min(b["lon"][0] for b in boxes), max(b["lon"][1] for b in boxes)))


def _weights(template: xr.DataArray, cfg: HeatwaveHistorySettings, land_support_dir) -> dict:
    """cos(lat) weights on the read box: the land of the region and every point of the ridge box."""
    lat, lon = template.lat.values, template.lon.values
    region = region_masks([cfg.region], lat, lon, land_support_dir=land_support_dir).isel(region=0).values
    lat2, lon2 = lat[:, None], lon[None, :]
    ridge = ((lat2 >= cfg.ridge_box["lat"][0]) & (lat2 <= cfg.ridge_box["lat"][1])
             & (lon2 >= cfg.ridge_box["lon"][0]) & (lon2 <= cfg.ridge_box["lon"][1]))
    cosl = np.cos(np.deg2rad(lat2))
    return {"region": (cosl * region).astype("float64"), "ridge": (cosl * ridge).astype("float64")}


def _area_mean(values: np.ndarray, w: np.ndarray) -> np.ndarray:
    """(time, lat, lon) -> (time,): weighted mean over the finite points with weight."""
    ok = np.isfinite(values) & (w > 0)
    den = np.where(ok, w, 0.0).sum((1, 2))
    num = np.where(ok, values * w, 0.0).sum((1, 2))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, num / den, np.nan)


def _member_paths(cfg: HeatwaveHistorySettings, source: str, year: int, member: int) -> dict:
    case = cfg.case_template.format(source=source, year=year, month=cfg.init_month)
    m1 = (pd.Timestamp(year, cfg.init_month, 1) + pd.Timedelta(days=cfg.n_days - 1)).month
    return {v: Path(cfg.hindcast_root) / _MODEL_FILE.format(case=case, member=member, comp=COMPONENT[v],
                                                             var=file_variable(cfg, v), year=year,
                                                             m0=cfg.init_month, m1=m1)
            for v in cfg.variables}


def _read_member(job) -> dict:
    """Regional daily series of one (source, year, member): {variable: (n_days,) or None} (a process-pool task)."""
    paths, box, weights, n_days = job
    out = {}
    for var, path in paths.items():
        if not Path(path).is_file():
            out[var] = None
            continue
        with xr.open_dataset(path, decode_times=False) as ds:
            da = ds[Path(path).name.rsplit("_", 2)[0]].sel(lat=slice(*box["lat"]), lon=slice(*box["lon"]))
            values = da.values[:n_days].astype("float64")
        series = _area_mean(values, weights[DOMAIN.get(var, "region")]) * MODEL_SCALE.get(var, 1.0)
        out[var] = series if series.size == n_days else None
    return out


def read_model(cfg: HeatwaveHistorySettings, source: str, land_support_dir) -> xr.Dataset:
    """(year, member, day) regional daily series of one hindcast source."""
    years = np.arange(cfg.years[0], cfg.years[1] + 1)
    members = np.arange(cfg.members)
    box = _box_union(cfg.region, cfg.ridge_box)
    template = None
    for y in years:
        p = _member_paths(cfg, source, int(y), 0)[cfg.variables[0]]
        if p.is_file():
            with xr.open_dataset(p, decode_times=False) as ds:
                template = ds[file_variable(cfg, cfg.variables[0])].isel(time=0).sel(lat=slice(*box["lat"]), lon=slice(*box["lon"])).load()
            break
    if template is None:
        raise FileNotFoundError(f"{source}: no hindcast output under {cfg.hindcast_root}")
    weights = _weights(template, cfg, land_support_dir)
    jobs = [(_member_paths(cfg, source, int(y), int(m)), box, weights, cfg.n_days) for y in years for m in members]
    print(f"[READ] {source}: {len(jobs)} members x {len(cfg.variables)} variables ({cfg.workers} workers)", flush=True)
    res = _parallel_map(_read_member, jobs, cfg.workers)
    data = {v: np.full((years.size, members.size, cfg.n_days), np.nan) for v in cfg.variables}
    for k, r in enumerate(res):
        i, j = divmod(k, members.size)
        for v, s in r.items():
            if s is not None:
                data[v][i, j] = s
    return xr.Dataset({v: (("year", "member", "day"), a, dict(units=UNITS[v])) for v, a in data.items()},
                      coords=dict(year=years, member=members, day=np.arange(1, cfg.n_days + 1)))


def _read_sm_year(job) -> np.ndarray:
    """ERA5-Land soil water above ``depth_cm`` (kg m-2), regional mean over the ELM soil cells (a pool task)."""
    path, region, depth_cm, year, month, n_days = job
    days = pd.date_range(f"{year}-{month:02d}-01", periods=n_days, freq="D")
    lon0, lon1 = (x - 360.0 if x > 180 else x for x in region["lon"])
    with xr.open_dataset(path) as ds:
        edges = ds["layer_interfaces_cm"].values
        top = np.clip(np.minimum(edges[1:], depth_cm) - edges[:-1], 0.0, None)        # cm of each layer above depth
        k = np.nonzero(top > 0)[0]
        sub = dict(lat=slice(*region["lat"]), lon=slice(lon0, lon1))
        sm = ds["sm10"].isel(levsoi=k).sel(time=days, **sub).values.astype("float64")  # (time, k, lat, lon)
        cell = (ds["cellmask"].sel(**sub).values > 0)
        lat = ds["lat"].sel(lat=sub["lat"]).values
    # m3 m-3 x layer thickness above depth_cm (cm) x 10 kg m-2 per cm of water; NaN unless every layer is defined
    water = (np.nan_to_num(sm) * (top[k] * 10.0)[None, :, None, None]).sum(1)
    water = np.where(np.isfinite(sm).all(1), water, np.nan)
    w = (np.cos(np.deg2rad(lat))[:, None] * cell).astype("float64")
    return _area_mean(water, w)


def read_observations(cfg: HeatwaveHistorySettings, observation_root, land_support_dir) -> xr.Dataset:
    """(year, day) regional daily ERA5 series (and ERA5-Land soil water) on the hindcasts' calendar days."""
    years = np.arange(cfg.years[0], cfg.years[1] + 1)
    box = _box_union(cfg.region, cfg.ridge_box)
    out, weights = {}, None
    for var in cfg.variables:
        if var == "SOILWATER_10CM":
            jobs = [(Path(cfg.era5land_root) / _SM_FILE.format(year=int(y)), cfg.region, cfg.soil_depth_cm, int(y),
                     cfg.init_month, cfg.n_days) for y in years]
            res = _parallel_map(_read_sm_year, jobs, min(cfg.workers, 8))
            out[var] = np.stack(res)
            continue
        rows = []
        for y in years:
            days = pd.date_range(f"{y}-{cfg.init_month:02d}-01", periods=cfg.n_days, freq="D")
            fv = file_variable(cfg, var)
            f = Path(observation_root) / _ERA5_DAILY.format(name=fv, year=int(y))
            with xr.open_dataset(f) as ds:
                da = _normalize(ds[fv])
                units = ds[fv].attrs.get("units", "")
                da = da.assign_coords(time=da.time.dt.floor("D")).reindex(time=days.values)
                da = da.sel(lat=slice(*box["lat"]), lon=slice(*box["lon"])).load()
            if weights is None:
                weights = _weights(da.isel(time=0), cfg, land_support_dir)
            da.attrs["units"] = units
            if var == "PRECT" and units == "m":          # ERA5 daily total precipitation (m) -> mm day-1
                values = da.values * 1000.0
            elif var in UNITLESS:                           # a 0-1 fraction in both datasets: no conversion
                values = da.values
            else:
                values = _convert(da, var).values if var != "PRECT" else da.values
            rows.append(_area_mean(values.astype("float64"), weights[DOMAIN.get(var, "region")]))
        out[var] = np.stack(rows)
    return xr.Dataset({v: (("year", "day"), a, dict(units=UNITS[v], source=OBS_NAME.get(v, "ERA5")))
                       for v, a in out.items()},
                      coords=dict(year=years, day=np.arange(1, cfg.n_days + 1)))


def add_ef(ds: xr.Dataset, min_turbulent: float = 10.0) -> xr.Dataset:
    """EF = LHFLX / (LHFLX + SHFLX) of the regional means (NaN where LHFLX + SHFLX < ``min_turbulent`` W m-2)."""
    tot = ds["LHFLX"] + ds["SHFLX"]
    return ds.assign(EF=(ds["LHFLX"] / tot).where(tot > min_turbulent).assign_attrs(units="1"))


# ---------------------------------------------------------------------------
# Leave-one-year-out climatologies and thresholds
# ---------------------------------------------------------------------------
def _windows(n_days: int, half: int):
    return [(max(0, d - half), min(n_days, d + half + 1)) for d in range(n_days)]


def loyo_mean(x: np.ndarray, half: int) -> np.ndarray:
    """(year, [member,] day) -> (year, day): mean over the other years (and all members) and +- ``half`` days."""
    x = x if x.ndim == 3 else x[:, None, :]
    ok = np.isfinite(x)
    s, n = np.where(ok, x, 0.0).sum(1), ok.sum(1).astype("float64")       # (year, day)
    cs = np.concatenate([np.zeros((s.shape[0], 1)), np.cumsum(s, 1)], 1)
    cn = np.concatenate([np.zeros((n.shape[0], 1)), np.cumsum(n, 1)], 1)
    w = _windows(x.shape[-1], half)
    S = np.stack([cs[:, b] - cs[:, a] for a, b in w], 1)
    N = np.stack([cn[:, b] - cn[:, a] for a, b in w], 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return (S.sum(0)[None] - S) / (N.sum(0)[None] - N)


def loyo_quantile(x: np.ndarray, q: float, half: int) -> np.ndarray:
    """(year, [member,] day) -> (year, day): the ``q`` quantile over the other years (all members) and +- ``half``."""
    x = x if x.ndim == 3 else x[:, None, :]
    ny = x.shape[0]
    out = np.full((ny, x.shape[-1]), np.nan)
    for d, (a, b) in enumerate(_windows(x.shape[-1], half)):
        block = x[:, :, a:b].reshape(ny, -1)
        for y in range(ny):
            v = np.delete(block, y, 0).ravel()
            v = v[np.isfinite(v)]
            if v.size:
                out[y, d] = np.quantile(v, q)
    return out


def build_reference(cfg: HeatwaveHistorySettings, model: dict, obs: xr.Dataset) -> xr.Dataset:
    """The lead-dependent reference (LOYO): ERA5 and model climatologies of every variable, the TREFHT
    percentiles (ERA5 and model) and the model drift (model minus ERA5 climatology). The row of year Y is the
    reference for scoring Y (2012: built without 2012)."""
    h, q = cfg.half_window, cfg.percentile
    vars_ = list(obs.data_vars)
    ds = xr.Dataset(coords=dict(source=list(model), year=obs.year, day=obs.day))
    for v in vars_:
        ds[f"obs_clim_{v}"] = (("year", "day"), loyo_mean(obs[v].values, h))
        ds[f"model_clim_{v}"] = (("source", "year", "day"), np.stack([loyo_mean(model[s][v].values, h) for s in model]))
        ds[f"drift_{v}"] = ds[f"model_clim_{v}"] - ds[f"obs_clim_{v}"]
    ds["obs_thr_TREFHT"] = (("year", "day"), loyo_quantile(obs["TREFHT"].values, q, h))
    ds["model_thr_TREFHT"] = (("source", "year", "day"),
                              np.stack([loyo_quantile(model[s]["TREFHT"].values, q, h) for s in model]))
    ds.attrs.update(percentile=q, half_window=h, years=f"{cfg.years[0]}-{cfg.years[1]}",
                    note="row Y: built from the other start years (leave-one-year-out)")
    return ds


def add_land_drift(cfg, ref: xr.Dataset, land: dict, variables=("ROOTSM",)) -> xr.Dataset:
    """``ref`` with the leave-one-year-out climatologies and drift (ELM minus ERA5-Land) of the land series
    (``land``: {"ERA5": (year, day), source: (year, member, day)}, e.g. root-zone soil water ``ROOTSM``); the soil
    models differ (texture, porosity), so this drift mixes model error with the two models' storage scales."""
    h = cfg.half_window
    out = ref.copy()
    for v in variables:
        if v not in land["ERA5"]:
            continue
        out[f"obs_clim_{v}"] = (("year", "day"), loyo_mean(land["ERA5"][v].values, h))
        out[f"model_clim_{v}"] = (("source", "year", "day"),
                                  np.stack([loyo_mean(land[s][v].values, h) for s in ref.source.values]))
        out[f"drift_{v}"] = out[f"model_clim_{v}"] - out[f"obs_clim_{v}"]
    return out


# ---------------------------------------------------------------------------
# Events and their metrics
# ---------------------------------------------------------------------------
def calendar_days(cfg: HeatwaveHistorySettings) -> pd.DatetimeIndex:
    return pd.date_range(f"{_REF_YEAR}-{cfg.init_month:02d}-01", periods=cfg.n_days, freq="D")


def _mmdd_index(cfg, mmdd: str) -> int:
    return int((pd.Timestamp(f"{_REF_YEAR}-{mmdd}") - calendar_days(cfg)[0]).days)


def anomalies(cfg, model: dict, obs: xr.Dataset, ref: xr.Dataset) -> dict:
    """Anomaly arrays: ``obs`` (year, day) against the ERA5 climatology; per source ``model`` against the model
    climatology and ``model_obsclim`` (TREFHT only) against the ERA5 climatology; threshold anomalies."""
    out = {"obs": {v: obs[v].values - ref[f"obs_clim_{v}"].values for v in obs.data_vars},
           "thr_obs": ref["obs_thr_TREFHT"].values - ref["obs_clim_TREFHT"].values}
    for s in model:
        r = ref.sel(source=s)
        out[s] = {v: model[s][v].values - r[f"model_clim_{v}"].values[:, None, :] for v in obs.data_vars}
        out[(s, "obsclim")] = model[s]["TREFHT"].values - ref["obs_clim_TREFHT"].values[:, None, :]
        out[(s, "thr_model")] = r["model_thr_TREFHT"].values - r["model_clim_TREFHT"].values
        out[(s, "thr_obs")] = ref["obs_thr_TREFHT"].values - ref["obs_clim_TREFHT"].values   # vs ERA5 clim
    return out


def add_eddy_anomalies(cfg, an: dict, dom: dict) -> dict:
    """``an`` with two more anomaly arrays for ERA5 and every source: ``Z500_dom``, the map-box (``map_box``) mean
    Z500 against its leave-one-year-out climatology (as the ridge-box Z500), and ``Z500_eddy``, the ridge-box anomaly
    minus it (the eddy ridge of the 2012 study: the ridge without a domain-wide height change, e.g. the thickness
    of a warmer column). A new dict; the arrays of ``an`` are shared, not copied."""
    out = dict(an)
    h = cfg.half_window
    for g, key in [("ERA5", "obs")] + [(s, s) for s in cfg.sources]:
        d = dom[g].values
        d_anom = d - (loyo_mean(d, h) if g == "ERA5" else loyo_mean(d, h)[:, None, :])
        out[key] = {**an[key], "Z500_dom": d_anom, "Z500_eddy": an[key]["Z500"] - d_anom}
    return out


def event_metrics(detect_t: np.ndarray, thr: np.ndarray, diag_t: np.ndarray, proc: dict, raw: dict, cfg) -> list[dict]:
    """Events of one series with onset in ``search_window`` and their metrics.

    Two T2m references, kept apart. **Detection**: the event days are where ``detect_t`` (the T2m anomaly against
    the detection reference) exceeds ``thr`` (the threshold anomaly against the same reference) for at least
    ``min_event_days``; ``accumulated_exceedance`` is the cumulative threshold exceedance (the sum of
    ``detect_t - thr`` over the event, in K days), and the
    ``*_detect`` columns are the T2m metrics against the detection reference. **Diagnosis**: ``diag_t`` is the T2m
    anomaly against the series' own climatology (ERA5: ERA5's; model: the model's, drift removed), and the T2m
    metrics without suffix use it: peak (day and anomaly), onset-phase anomaly (onset to peak), pre-onset anomaly
    (``pre_onset_days``) and the warming across the onset. For ERA5 and the model threshold the two references are
    the same; for the observed threshold detection is against the ERA5 climatology (raw model T2m above ERA5's
    percentile) and the ``*_detect`` metrics include the model's lead-dependent drift.

    Also: duration, and the process anomalies (``proc``, own climatology) and raw values (``raw``) before
    the onset: rain over ``antecedent_days``, soil water over the 3 days before, EF, SHFLX, LHFLX over the
    pre-onset week, the ridge (Z500) over the pre-onset week and the onset phase; with ``Z500_eddy`` in ``proc``
    (``add_eddy_anomalies``) also the eddy ridge and the map-box mean over the same two windows."""
    days = calendar_days(cfg)
    k_lo, k_hi = _mmdd_index(cfg, cfg.search_window[0]), _mmdd_index(cfg, cfg.search_window[1])
    pre, ant = cfg.pre_onset_days, cfg.antecedent_days
    rows = []

    def mean(a, i0, i1):
        seg = a[max(i0, 0):max(i1, 0)]
        return float(np.nanmean(seg)) if seg.size and np.isfinite(seg).any() else np.nan

    for e in series_events(detect_t, days, thr, cfg.min_event_days, gap_days=int(getattr(cfg, "onset_gap_merge", 0))):
        k0 = int((e["onset"] - days[0]).days)
        if not k_lo <= k0 <= k_hi:
            continue
        k1 = int((e["end"] - days[0]).days)
        t = {}
        for key, a in (("", diag_t), ("_detect", detect_t)):
            kp = k0 + int(np.nanargmax(a[k0:k1 + 1]))
            phase, before = mean(a, k0, kp + 1), mean(a, k0 - pre, k0)
            t.update({f"peak_anomaly{key}": float(a[kp]), f"peak_index{key}": kp, f"onset_phase_anomaly{key}": phase,
                      f"pre_onset_anomaly{key}": before, f"onset_warming{key}": phase - before})
        kp = t["peak_index"]
        rows.append(dict(
            onset=e["onset"].strftime("%m-%d"), end=e["end"].strftime("%m-%d"), onset_index=k0, days=e["days"],
            censored=int(k1 == len(days) - 1), **t,
            accumulated_exceedance=float(np.nansum(detect_t[k0:k1 + 1] - thr[k0:k1 + 1])),
            precip_antecedent=mean(proc["PRECT"], k0 - ant, k0), sm_pre=mean(proc["SOILWATER_10CM"], k0 - 3, k0),
            ef_pre=mean(proc["EF"], k0 - pre, k0), shflx_pre=mean(proc["SHFLX"], k0 - pre, k0),
            lhflx_pre=mean(proc["LHFLX"], k0 - pre, k0), ridge_pre=mean(proc["Z500"], k0 - pre, k0),
            ridge_phase=mean(proc["Z500"], k0, kp + 1),
            **({} if "Z500_eddy" not in proc else dict(
                ridge_eddy_pre=mean(proc["Z500_eddy"], k0 - pre, k0), ridge_eddy_phase=mean(proc["Z500_eddy"], k0, kp + 1),
                zdom_pre=mean(proc["Z500_dom"], k0 - pre, k0), zdom_phase=mean(proc["Z500_dom"], k0, kp + 1))),
            precip_antecedent_raw=mean(raw["PRECT"], k0 - ant, k0), sm_pre_raw=mean(raw["SOILWATER_10CM"], k0 - 3, k0),
            ef_pre_raw=mean(raw["EF"], k0 - pre, k0), shflx_pre_raw=mean(raw["SHFLX"], k0 - pre, k0)))
    return rows


def event_table(cfg, model: dict, obs: xr.Dataset, an: dict, modes=("model", "observed"),
                include_era5: bool = True) -> pd.DataFrame:
    """Every event of ERA5 (``group`` ERA5, threshold observed) and of every member (``group`` = source, threshold
    ``model`` or ``observed``), one row each; series without an event appear in ``series_table``. Detection uses
    ``detect_reference`` (the model with the observed threshold: the ERA5 climatology); every diagnostic anomaly
    without the ``_detect`` suffix is against the series' own climatology (``event_metrics``)."""
    rows = []
    vars_ = list(obs.data_vars)
    for i, y in enumerate(obs.year.values if include_era5 else []):
        raw = {v: obs[v].values[i] for v in vars_}
        proc = {v: x[i] for v, x in an["obs"].items()}
        a_t = an["obs"]["TREFHT"][i]
        for r in event_metrics(a_t, an["thr_obs"][i], a_t, proc, raw, cfg):
            rows.append(dict(group="ERA5", threshold="observed", year=int(y), member=-1,
                             detect_reference="own climatology", **r))
    for s in model:
        inputs = {m: v for m, v in _mode_inputs(an, s).items() if m in modes}
        for i, y in enumerate(model[s].year.values):
            for j in model[s].member.values:
                raw = {v: model[s][v].values[i, j] for v in vars_}
                if not np.isfinite(raw["TREFHT"]).any():
                    continue
                proc = {v: x[i, j] for v, x in an[s].items()}
                own = an[s]["TREFHT"][i, j]
                for mode, (a_all, t_all) in inputs.items():
                    for r in event_metrics(a_all[i, j], t_all[i], own, proc, raw, cfg):
                        rows.append(dict(group=s, threshold=mode, year=int(y), member=int(j),
                                         detect_reference="ERA5 climatology" if mode == "observed" else "own climatology",
                                         **r))
    return pd.DataFrame(rows)


def add_onset_flags(cfg, events: pd.DataFrame, an: dict) -> pd.DataFrame:
    """``events`` with the onset-quality flags of the onset analyses: ``clean_days_before``, the number of days
    before the onset without a regional heat-wave day of the same series (any onset date, so May events count; the
    days back to 1 May when there is none), and ``isolated``: at least ``onset_isolation_days`` of them (the
    pre-onset window is not the tail of an earlier event). Derived from the cached events and anomalies, so adding
    them changes no other column or product."""
    y0 = int(cfg.years[0])
    gap = int(getattr(cfg, "onset_gap_merge", 0))
    cache, clean = {}, np.zeros(len(events), int)
    for n, r in enumerate(events.itertuples()):
        key = (r.group, r.threshold, r.year, r.member)
        if key not in cache:
            i = r.year - y0
            if r.group == "ERA5":
                a, t = an["obs"]["TREFHT"][i], an["thr_obs"][i]
            elif r.threshold == "observed":
                a, t = an[(r.group, "obsclim")][i, r.member], an[(r.group, "thr_obs")][i]
            else:
                a, t = an[r.group]["TREFHT"][i, r.member], an[(r.group, "thr_model")][i]
            cache[key] = _event_days(a, t, cfg.min_event_days, gap)
        hw = cache[key][:int(r.onset_index)]
        before = np.nonzero(hw)[0]
        clean[n] = int(r.onset_index) - 1 - before[-1] if before.size else int(r.onset_index)
    return events.assign(clean_days_before=clean, isolated=clean >= int(cfg.onset_isolation_days))


def onset_sample(events: pd.DataFrame, cfg, sample: str | None = None) -> pd.DataFrame:
    """The events of the onset analyses: ``sample`` (default ``cfg.onset_sample``) "isolated" keeps the onsets
    with a clean pre-onset window (``add_onset_flags``), "all" every event. The target event (``target_event``)
    is a reference, not a sample member: the 2012 CTX90 onset (23 June) follows a 17-20 June event and is not
    isolated; it is shown against the sample, never added to it."""
    sample = sample or cfg.onset_sample
    if sample == "all":
        return events
    if sample == "isolated":
        return events[events.isolated.astype(bool)]
    raise ValueError(f"unknown onset sample {sample!r}: 'isolated' or 'all'")


def target_event(events: pd.DataFrame, cfg) -> pd.DataFrame:
    """The ERA5 event of ``target_year`` whose days include ``diag_event`` (one row; as
    ``heatwave_member_diagnosis.reference_event``): the reference of every Part 2 figure."""
    k = _mmdd_index(cfg, cfg.diag_event)
    e = events[(events.group == "ERA5") & (events.year == cfg.target_year)]
    return e[(e.onset_index <= k) & (e.onset_index + e.days > k)].head(1)


ONSET_VARIANTS = ("main", "all onsets", "1-day gaps bridged", "June onsets", "July onsets", "ending by 31 July")


def onset_variant_events(cfg, events: pd.DataFrame, events_gap: pd.DataFrame | None = None) -> dict:
    """{variant: events} of the onset robustness check (``ONSET_VARIANTS``): the main onset sample
    (``onset_sample``); every onset; the main sample of the event table with 1-day cool spells bridged
    (``events_gap``); onsets in June and in July (forecast weeks 5-9 and 9-13); events ending by 31 July (not
    censored)."""
    main = onset_sample(events, cfg)
    june = main.onset.astype(str).str.startswith("06")
    out = {"main": main, "all onsets": events, "June onsets": main[june], "July onsets": main[~june],
           "ending by 31 July": main[~main.censored.astype(bool)]}
    if events_gap is not None:
        out["1-day gaps bridged"] = onset_sample(events_gap, cfg)
    return {k: out[k] for k in ONSET_VARIANTS if k in out}


def onset_robustness(cfg, variants: dict, series: pd.DataFrame, metrics) -> pd.DataFrame:
    """Each ``REP_METRICS`` column of ``metrics`` in every onset variant (``onset_variant_events``): the statistic of
    ERA5 and of each source and the source against ERA5 with its year-resampled 5-95 % interval
    (``representation_summary``); ``robust``: the variant gives the main sample's verdict, an interval that
    excludes no effect (1 for a ratio, 0 for a difference) with the same sign, or one that includes it."""
    unknown = set(metrics) - set(REP_METRICS)
    if unknown:
        raise KeyError(f"not REP_METRICS columns: {sorted(unknown)}")
    rows = []
    for name, ev in variants.items():
        s = representation_summary(ev, series, cfg, metrics=list(metrics))
        rows.append(s.assign(variant=name, n_events=s.n))
    out = pd.concat(rows, ignore_index=True)
    m = out[out.group != "ERA5"].copy()
    null = np.where(m["compare"] == "ratio", 1.0, 0.0)
    m["excludes_null"] = (m.vs_lo > null) | (m.vs_hi < null)
    m["sign"] = np.sign(m.vs_era5 - null)
    ref = m[m.variant == "main"].set_index(["metric", "group"])[["excludes_null", "sign"]]
    j = m.join(ref, on=["metric", "group"], rsuffix="_main")
    m["robust"] = (j.excludes_null == j.excludes_null_main) & (~j.excludes_null_main | (j.sign == j.sign_main))
    return pd.concat([out[out.group == "ERA5"], m], ignore_index=True)[
        ["variant", "metric", "group", "threshold", "n_events", "value", "lo", "hi", "compare", "vs_era5", "vs_lo",
         "vs_hi"] + [c for c in ("excludes_null", "robust") if c in m]]


def add_event_mean(cfg, events: pd.DataFrame, an: dict) -> pd.DataFrame:
    """``events`` with ``event_mean_anomaly``: the mean daily T2m anomaly over the event against the series' own
    climatology (the anomaly of the diagnostic metrics; HWM averages it over a season's events). Derived from the
    cached events, so adding it changes no other column or product."""
    y0 = int(cfg.years[0])
    out = np.full(len(events), np.nan)
    for n, r in enumerate(events.itertuples()):
        a = an["obs"]["TREFHT"][r.year - y0] if r.group == "ERA5" else an[r.group]["TREFHT"][r.year - y0, r.member]
        out[n] = np.nanmean(a[int(r.onset_index):int(r.onset_index) + int(r.days)])
    return events.assign(event_mean_anomaly=out)


def series_table(cfg, model: dict, obs: xr.Dataset) -> pd.DataFrame:
    """Every series analysed (ERA5 years; source, year, member with data): the denominators of the event rates."""
    rows = [dict(group="ERA5", year=int(y), member=-1) for y in obs.year.values]
    for s in model:
        ok = np.isfinite(model[s]["TREFHT"].values).any(-1)
        rows += [dict(group=s, year=int(y), member=int(m)) for i, y in enumerate(model[s].year.values)
                 for m in model[s].member.values if ok[i, m]]
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Year-cluster bootstrap
# ---------------------------------------------------------------------------
def _year_groups(years: np.ndarray) -> dict:
    return {y: np.nonzero(years == y)[0] for y in np.unique(years)}


def cluster_stat(values, years, stat, *, n_boot: int, seed: int = 0, ci=(0.05, 0.95), boot_years=None):
    """``stat(values)`` and its interval from resampling start years (every value of a year kept together).
    ``boot_years``: the resampled year lists to use (to pair two statistics on the same resamples)."""
    values, years = np.asarray(values, dtype="float64"), np.asarray(years)
    g = _year_groups(years)
    est = stat(values[np.isfinite(values)]) if np.isfinite(values).any() else np.nan
    if boot_years is None:
        rng = np.random.default_rng(seed)
        uniq = np.array(sorted(g))
        boot_years = [rng.choice(uniq, uniq.size) for _ in range(n_boot)]
    boot = []
    for ys in boot_years:
        idx = np.concatenate([g.get(y, np.array([], int)) for y in ys])
        v = values[idx]
        v = v[np.isfinite(v)]
        boot.append(stat(v) if v.size else np.nan)
    boot = np.asarray(boot)
    lo, hi = np.nanquantile(boot, ci) if np.isfinite(boot).any() else (np.nan, np.nan)
    return float(est), float(lo), float(hi), boot


def _boot_years(years, n_boot, seed=0):
    rng = np.random.default_rng(seed)
    uniq = np.array(sorted(set(int(y) for y in years)))
    return [rng.choice(uniq, uniq.size) for _ in range(n_boot)]


REP_METRICS = {   # metric: (statistic, compare as ratio to ERA5)
    "events_per_summer": (np.mean, True), "days": (np.mean, True), "onset_warming": (np.median, True),
    "onset_phase_anomaly": (np.median, True), "peak_anomaly": (np.median, True),
    "onset_phase_anomaly_detect": (np.median, True), "peak_anomaly_detect": (np.median, True),
    "precip_antecedent": (np.median, False), "sm_pre": (np.median, False), "ef_pre": (np.median, False),
    "shflx_pre": (np.median, False), "ridge_pre": (np.median, False), "ridge_phase": (np.median, False),
    "ridge_eddy_pre": (np.median, False), "ridge_eddy_phase": (np.median, False), "zdom_pre": (np.median, False),
    "zdom_phase": (np.median, False),
    "ef_pre_raw": (np.median, False), "precip_antecedent_raw": (np.median, False),
    "event_mean_anomaly": (np.median, True), "accumulated_exceedance": (np.median, True)}


# One concrete event metric per 02 sub-notebook: name -> (description, [(REP_METRICS column, panel label)]). The
# columns of a metric are the same quantity against another reference, in another phase or as an absolute value.
EVENT_METRICS = {
    "duration": ("mean event duration", [("days", "mean event duration (days)")]),
    "event_mean_t2m": ("event-mean T2m anomaly", [("event_mean_anomaly", "event-mean T2m, own clim (K)")]),
    "exceedance": ("cumulative threshold exceedance", [("accumulated_exceedance",
                                                         "cumulative exceedance above own threshold (K day)")]),
    "onset_warming": ("warming across the onset", [("onset_warming", "warming across onset, own clim (K)")]),
    "onset_phase_t2m": ("onset-phase T2m anomaly", [("onset_phase_anomaly", "onset-phase T2m, own clim (K)")]),
    "peak_t2m": ("peak T2m anomaly", [("peak_anomaly", "peak T2m anomaly, own clim (K)")]),
    "antecedent_rain": ("antecedent rainfall", [("precip_antecedent", "antecedent rain anomaly (mm/day)"),
                                                ("precip_antecedent_raw", "antecedent rain, absolute (mm/day)")]),
    "soil_water": ("pre-onset soil water", [("sm_pre", "pre-onset soil water anomaly (kg/m2)")]),
    "evaporative_fraction": ("pre-onset evaporative fraction", [("ef_pre", "pre-onset EF anomaly"),
                                                                ("ef_pre_raw", "pre-onset EF, absolute")]),
    "sensible_heat": ("pre-onset sensible heat flux", [("shflx_pre", "pre-onset sensible heat anomaly (W/m2)")]),
    "ridge_box": ("ridge-box Z500", [("ridge_pre", "pre-onset ridge-box Z500 (m)"),
                                     ("ridge_phase", "onset-phase ridge-box Z500 (m)")]),
    "ridge_eddy": ("eddy ridge", [("ridge_eddy_pre", "pre-onset eddy ridge (m)"),
                                  ("ridge_eddy_phase", "onset-phase eddy ridge (m)")]),
    "conus_z500": ("CONUS-mean Z500", [("zdom_pre", "pre-onset CONUS-mean Z500 (m)"),
                                       ("zdom_phase", "onset-phase CONUS-mean Z500 (m)")]),
}
ONSET_EVENT_METRICS = ("antecedent_rain", "soil_water", "evaporative_fraction", "sensible_heat", "ridge_box",
                       "ridge_eddy", "conus_z500")   # Part 2 metrics (21, 22): summarised on the onset sample


def representation_summary(events: pd.DataFrame, series: pd.DataFrame, cfg, years=None, metrics=None,
                           modes=None) -> pd.DataFrame:
    """Event representation, independent of dates: the statistic of each metric for ERA5 and for every source and
    threshold, with year-cluster intervals, and model against ERA5 (ratio for the heat metrics, difference for the
    process anomalies) on the same resampled years. ``years``: restrict to these start years; ``metrics``: these
    ``REP_METRICS`` columns only (same resampled years, so the same values as in the full table); ``modes``: the
    model threshold references (default: the primary one, ``model_groups``)."""
    if years is not None:
        events, series = events[events.year.isin(years)], series[series.year.isin(years)]
    by = _boot_years(series.year, cfg.n_boot)

    def values(g, mode, metric):
        e = events[(events.group == g) & (events.threshold == mode)]
        if metric != "events_per_summer":
            return e[metric].values, e.year.values
        s = series[series.group == g].set_index(["year", "member"])        # series without an event count 0
        c = e.groupby(["year", "member"]).size().reindex(s.index, fill_value=0)
        return c.values.astype("float64"), np.array([i[0] for i in c.index])

    rows = []
    groups = model_groups(cfg, modes)
    obs_boot = {}
    for metric, (stat, as_ratio) in REP_METRICS.items():
        if metrics is not None and metric not in metrics:
            continue
        for g, mode in groups:
            v, yrs = values(g, mode, metric)
            est, lo, hi, boot = cluster_stat(v, yrs, stat, n_boot=cfg.n_boot, boot_years=by)
            row = dict(metric=metric, group=g, threshold=mode, value=est, lo=lo, hi=hi, n=int(np.isfinite(v).sum()))
            if g == "ERA5":
                obs_boot[metric] = (est, boot)
            else:
                o_est, o_boot = obs_boot[metric]
                with np.errstate(invalid="ignore", divide="ignore"):
                    cmp = boot / o_boot if as_ratio else boot - o_boot
                row.update(compare="ratio" if as_ratio else "difference",
                           vs_era5=est / o_est if as_ratio else est - o_est,
                           vs_lo=float(np.nanquantile(cmp, 0.05)), vs_hi=float(np.nanquantile(cmp, 0.95)))
            rows.append(row)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Surface fluxes before, during and after the onset; calendar-matched comparison
# ---------------------------------------------------------------------------
PHASES = ("pre", "onset", "post")


def phase_fluxes(cfg, events: pd.DataFrame, model: dict, obs: xr.Dataset, an: dict,
                 variables=("EF", "SHFLX", "LHFLX")) -> pd.DataFrame:
    """ERA5 events and the model-threshold member events with, per variable, the anomaly (own climatology) and
    the absolute value (``_raw``) over three ``pre_onset_days`` windows: ``pre`` (the days before the onset),
    ``onset`` (the onset day and after) and ``post`` (the days after the event's last day; NaN when that runs past
    31 July, so censored events have none)."""
    n, y0 = cfg.pre_onset_days, int(cfg.years[0])
    ev = events[((events.group == "ERA5") | (events.threshold == "model"))].reset_index(drop=True)
    out = {f"{v}_{ph}{sfx}": np.full(len(ev), np.nan) for v in variables for ph in PHASES for sfx in ("", "_raw")}
    for k, r in enumerate(ev.itertuples()):
        i, k0 = int(r.year) - y0, int(r.onset_index)
        k1 = k0 + int(r.days) - 1
        wins = {"pre": (k0 - n, k0), "onset": (k0, k0 + n), "post": (k1 + 1, k1 + 1 + n)}
        for v in variables:
            if r.group == "ERA5":
                a, x = an["obs"][v][i], obs[v].values[i]
            else:
                a, x = an[r.group][v][i, int(r.member)], model[r.group][v].values[i, int(r.member)]
            for ph, (i0, i1) in wins.items():
                if i0 < 0 or i1 > a.size:
                    continue
                with np.errstate(invalid="ignore"), warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    out[f"{v}_{ph}"][k] = np.nanmean(a[i0:i1])
                    out[f"{v}_{ph}_raw"][k] = np.nanmean(x[i0:i1])
    return pd.concat([ev, pd.DataFrame(out)], axis=1)


def _wmedian(v, w):
    ok = np.isfinite(v) & np.isfinite(w) & (w > 0)
    if not ok.any():
        return np.nan
    v, w = v[ok], w[ok]
    o = np.argsort(v)
    c = np.cumsum(w[o])
    return float(v[o][np.searchsorted(c, 0.5 * c[-1])])


CALENDAR_METRICS = {   # metric: compare as ratio to ERA5 (heat) or difference
    "onset_warming": True, "onset_phase_anomaly": True, "peak_anomaly": True, "days": True,
    "ridge_eddy_pre": False, "ridge_eddy_phase": False, "ridge_pre": False, "ridge_phase": False,
    "zdom_pre": False, "zdom_phase": False, "precip_antecedent": False, "sm_pre": False,
    **{f"{v}_{ph}{s}": False for v in ("EF", "SHFLX", "LHFLX") for ph in PHASES for s in ("", "_raw")}}


def _onset_bins(cfg, pf: pd.DataFrame, bin_days: int) -> pd.DataFrame:
    k_lo = _mmdd_index(cfg, cfg.search_window[0])
    return pf.assign(onset_bin=((pf.onset_index - k_lo) // bin_days).clip(lower=0).astype(int))


def onset_distribution(cfg, pf: pd.DataFrame, bin_days: int = 10) -> pd.DataFrame:
    """Fraction of the events of ERA5 and of each source (model threshold) with onset in each ``bin_days`` bin."""
    pf = _onset_bins(cfg, pf, bin_days)
    nb, k_lo = int(pf.onset_bin.max()) + 1, _mmdd_index(cfg, cfg.search_window[0])
    rows = []
    for g in ["ERA5", *cfg.sources]:
        c = np.bincount(pf[pf.group == g].onset_bin.to_numpy(), minlength=nb).astype(float)
        rows += [dict(group=g, start=calendar_days(cfg)[k_lo + b * bin_days].strftime("%m-%d"),
                      fraction=c[b] / max(c.sum(), 1), events=int(c[b])) for b in range(nb)]
    return pd.DataFrame(rows)


def calendar_matched_summary(cfg, pf: pd.DataFrame, bin_days: int = 10) -> pd.DataFrame:
    """Model-threshold member events against ERA5 events, as they are (``raw``) and reweighted to ERA5's onset
    calendar (``matched``): each member event gets the weight p_ERA5(bin) / p_source(bin) of its onset bin
    (``bin_days`` from the start of ``search_window``), so a seasonal shift of the model's onsets cannot pass for a
    difference in warming, ridge or fluxes. Medians (weighted for ``matched``); intervals and the differences
    (or ratios) from ERA5 resample start years, weights recomputed in every resample."""
    pf = _onset_bins(cfg, pf, bin_days)
    nb = int(pf.onset_bin.max()) + 1
    era = pf[pf.group == "ERA5"]
    by = _boot_years(era.year, cfg.n_boot)

    def frac(d):
        c = np.bincount(d.onset_bin.to_numpy(), minlength=nb).astype(float)
        return c / max(c.sum(), 1)

    rows = []
    groups = {y: np.nonzero(era.year.to_numpy() == y)[0] for y in np.unique(era.year)}
    for s in cfg.sources:
        mod = pf[pf.group == s]
        mg = {y: np.nonzero(mod.year.to_numpy() == y)[0] for y in np.unique(mod.year)}

        def weights(e, m):
            pe, pm = frac(e), frac(m)
            with np.errstate(invalid="ignore", divide="ignore"):
                r = np.where(pm > 0, pe / pm, 0.0)
            return r[m.onset_bin.to_numpy()]

        w_all = weights(era, mod)
        boots = []
        for ys in by:
            ie = np.concatenate([groups.get(y, np.array([], int)) for y in ys])
            im = np.concatenate([mg.get(y, np.array([], int)) for y in ys])
            e_b, m_b = era.iloc[ie], mod.iloc[im]
            boots.append((e_b, m_b, weights(e_b, m_b)))
        for metric, as_ratio in CALENDAR_METRICS.items():
            if metric not in pf:
                continue
            ve, vm = era[metric].to_numpy(float), mod[metric].to_numpy(float)
            e_est = _wmedian(ve, np.ones_like(ve))
            est = {"raw": _wmedian(vm, np.ones_like(vm)), "matched": _wmedian(vm, w_all)}
            cmp = {"raw": [], "matched": []}
            for e_b, m_b, w_b in boots:
                eb = _wmedian(e_b[metric].to_numpy(float), np.ones(len(e_b)))
                for kind, ww in (("raw", np.ones(len(m_b))), ("matched", w_b)):
                    mb = _wmedian(m_b[metric].to_numpy(float), ww)
                    with np.errstate(invalid="ignore", divide="ignore"):
                        cmp[kind].append(mb / eb if as_ratio else mb - eb)
            for kind in ("raw", "matched"):
                c = np.asarray(cmp[kind], float)
                with np.errstate(invalid="ignore", divide="ignore"):
                    vs = est[kind] / e_est if as_ratio else est[kind] - e_est
                rows.append(dict(metric=metric, source=s, weighting=kind, era5=e_est, model=est[kind],
                                 compare="ratio" if as_ratio else "difference", vs_era5=vs,
                                 vs_lo=float(np.nanquantile(c, 0.05)) if np.isfinite(c).any() else np.nan,
                                 vs_hi=float(np.nanquantile(c, 0.95)) if np.isfinite(c).any() else np.nan,
                                 n_era5=int(np.isfinite(ve).sum()), n_model=int(np.isfinite(vm).sum())))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# The study's seasonal versions of the five heat-wave aspects, using their published labels.
# ---------------------------------------------------------------------------
ASPECTS = {   # aspect: (label, statistic over seasons)
    "HWN": ("HWN: number of events in June-July", np.mean),
    "HWF": ("HWF: total heat-wave days in June-July", np.mean),
    "HWD": ("HWD: longest event in June-July (days)", np.mean),
    "HWM": ("HWM: mean event-mean daily anomaly (K)", np.mean),
    "HWA": ("HWA: hottest-day anomaly in the highest-mean event (K)", np.mean)}


def heatwave_aspects(cfg, events: pd.DataFrame, series: pd.DataFrame, an: dict, modes=None) -> pd.DataFrame:
    """Study adaptations of the five heat-wave aspects, using the Perkins-Alexander labels, one row per season
    (ERA5 year, or source, threshold, year, member). HWN counts events, HWF sums their days, HWD is the longest
    event, HWM equally averages event-mean daily T2m anomalies, and HWA is the peak daily anomaly in the event with
    the highest mean anomaly. HWM and HWA are temperature anomalies (K) against each series' own climatology
    (ERA5's, or the source's lead-dependent one), not absolute temperatures and not exceedances above the
    threshold. A season without an event has HWN = HWF = HWD = 0 and no HWM, HWA. ``modes``: ``model_groups``."""
    y0 = int(cfg.years[0])
    groups = model_groups(cfg, modes)
    rows = []
    for g, mode in groups:
        e = events[(events.group == g) & (events.threshold == mode)].groupby(["year", "member"])
        for r in series[series.group == g].itertuples():
            a = an["obs"]["TREFHT"][r.year - y0] if g == "ERA5" else an[g]["TREFHT"][r.year - y0, r.member]
            row = dict(group=g, threshold=mode, year=int(r.year), member=int(r.member),
                       HWN=0, HWF=0, HWD=0, HWM=np.nan, HWA=np.nan)
            if (r.year, r.member) in e.groups:
                ev = e.get_group((r.year, r.member))
                seg = [a[int(k0):int(k0) + int(d)] for k0, d in zip(ev.onset_index, ev.days)]
                means = np.array([np.nanmean(x) for x in seg])
                row.update(HWN=len(ev), HWF=int(ev.days.sum()), HWD=int(ev.days.max()), HWM=float(np.nanmean(means)),
                           HWA=float(np.nanmax(seg[int(np.nanargmax(means))])))
            rows.append(row)
    return pd.DataFrame(rows)


def aspect_summary(asp: pd.DataFrame, cfg, years=None, aspects=None, modes=None) -> pd.DataFrame:
    """Mean of each aspect (``aspects``: these only) for ERA5 and for every source and threshold, with year-cluster
    5-95 % intervals, and its ratio to ERA5 on the same resampled years. HWN, HWF, HWD average every season (zero
    without an event); HWM, HWA the seasons with an event."""
    if years is not None:
        asp = asp[asp.year.isin(years)]
    by = _boot_years(asp.year, cfg.n_boot)
    rows, obs_boot = [], {}
    groups = model_groups(cfg, modes)
    for a, (_, stat) in ASPECTS.items():
        if aspects is not None and a not in aspects:
            continue
        for g, mode in groups:
            d = asp[(asp.group == g) & (asp.threshold == mode)]
            est, lo, hi, boot = cluster_stat(d[a].values, d.year.values, stat, n_boot=cfg.n_boot, boot_years=by)
            row = dict(aspect=a, group=g, threshold=mode, value=est, lo=lo, hi=hi, n=int(np.isfinite(d[a].values).sum()))
            if g == "ERA5":
                obs_boot[a] = (est, boot)
            else:
                o_est, o_boot = obs_boot[a]
                with np.errstate(invalid="ignore", divide="ignore"):
                    cmp = boot / o_boot
                row.update(vs_era5=est / o_est, vs_lo=float(np.nanquantile(cmp, 0.05)),
                           vs_hi=float(np.nanquantile(cmp, 0.95)))
            rows.append(row)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Onset-aligned composites
# ---------------------------------------------------------------------------
COMPOSITE_VARS = ("TREFHT", "PRECT", "SOILWATER_10CM", "EF", "SHFLX", "Z500", "Z500_eddy", "Z500_dom")


def composites(cfg, events: pd.DataFrame, an: dict) -> xr.Dataset:
    """Mean anomaly around the onset (lags ``composite_lags``) of every event of ERA5 and of each source and
    threshold, with year-cluster 5-95 % intervals. Every variable, T2m included, is against the series' own
    climatology for both thresholds; the threshold only selects the events (observed: raw model T2m above ERA5's
    percentile, i.e. detection against the ERA5 climatology). Both sides are selected by the same threshold crossing, so the
    comparison of ERA5 and model events is like for like (unlike composites of 2012 members on their own onsets)."""
    l0, l1 = cfg.composite_lags
    lags = np.arange(l0, l1 + 1)
    groups = model_groups(cfg)
    out = np.full((len(groups), len(COMPOSITE_VARS), lags.size, 3), np.nan)
    years0 = int(cfg.years[0])
    for gi, (g, mode) in enumerate(groups):
        e = events[(events.group == g) & (events.threshold == mode)]
        if e.empty:
            continue
        by = _boot_years(e.year, cfg.n_boot, seed=gi)
        for vi, v in enumerate(COMPOSITE_VARS):
            src = an["obs"][v] if g == "ERA5" else an[g][v]      # own climatology for every variable and threshold
            seg = np.full((len(e), lags.size), np.nan)
            for k, r in enumerate(e.itertuples()):
                a = src[r.year - years0] if g == "ERA5" else src[r.year - years0, r.member]
                idx = r.onset_index + lags
                ok = (idx >= 0) & (idx < a.size)
                seg[k, ok] = a[idx[ok]]
            yrs = e.year.values
            g_idx = _year_groups(yrs)
            boot = np.stack([np.nanmean(seg[np.concatenate([g_idx[y] for y in ys if y in g_idx])], 0) for ys in by])
            out[gi, vi, :, 0] = np.nanmean(seg, 0)
            out[gi, vi, :, 1:] = np.nanquantile(boot, [0.05, 0.95], axis=0).T
    return xr.Dataset(dict(composite=(("group", "variable", "lag", "stat"), out)),
                      coords=dict(group=[f"{g}|{m}" for g, m in groups], variable=list(COMPOSITE_VARS), lag=lags,
                                  stat=["mean", "lo", "hi"]))


# ---------------------------------------------------------------------------
# Soil water around the onset: 0-100 cm (root-zone proxy) and 0-10 cm, full and common samples
# ---------------------------------------------------------------------------
SOIL_VARS = ("ROOTSM", "SOILWATER_10CM")
SOIL_LABELS = {"ROOTSM": "0-100 cm soil water (root-zone proxy)", "SOILWATER_10CM": "0-10 cm surface soil water"}
SOIL_SAMPLES = ("full", "common")
SOIL_PRE = (-7, -1)          # pre-onset window (lags, days) of the event table


def soil_series(model: dict, obs: xr.Dataset, land: dict) -> dict:
    """{group: {variable: raw array}} of ``SOIL_VARS``: ERA5-Land (year, day), each source (year, member, day).
    ``land``: ``MemberFields.land()`` (0-``rootzone_depth_cm`` ROOTSM); 0-10 cm from the regional series."""
    out = {"ERA5": {"ROOTSM": land["ERA5"]["ROOTSM"].values, "SOILWATER_10CM": obs["SOILWATER_10CM"].values}}
    for s, ds in model.items():
        out[s] = {"ROOTSM": land[s]["ROOTSM"].values, "SOILWATER_10CM": ds["SOILWATER_10CM"].values}
    return out


def soil_common_years(cfg, series: dict) -> np.ndarray:
    """Years where every group has both soil variables over the whole series (a source: at least one member).
    Missing model output (e.g. JRA55_FOSIRL 1980, 1982, 1983, 2004-2009) is never filled."""
    years = np.arange(cfg.years[0], cfg.years[1] + 1)
    ok = np.ones(years.size, bool)
    for g, d in series.items():
        for v in SOIL_VARS:
            full = np.isfinite(d[v]).all(-1)
            ok &= full if full.ndim == 1 else full.any(1)
    return years[ok]


def _soil_anomaly(cfg, x: np.ndarray, keep: np.ndarray) -> np.ndarray:
    """(year, member, day) anomaly against the LOYO climatology built only from the years in ``keep``."""
    x = np.where(keep[:, None, None], x, np.nan)
    return x - loyo_mean(x, cfg.half_window)[:, None, :]


def soil_composites(cfg, events: pd.DataFrame, series: dict) -> tuple[xr.Dataset, pd.DataFrame]:
    """Onset-aligned soil water anomalies of ERA5 events (ERA5-Land) and model-threshold member events, for
    ``SOIL_VARS`` and two samples: ``full`` (every year with data, LOYO climatology over the available years) and
    ``common`` (only the years where ERA5-Land and every source have data, the LOYO climatology rebuilt within
    them). Returns the composites (mean and year-cluster 5-95 %, with event and year counts) and a per-event
    table: the pre-onset (``SOIL_PRE``) mean anomaly and its LOYO percentile among the same calendar window of the
    other years (all members) of the same group and sample. Model and ERA5-Land soils differ (texture, porosity,
    layer water capacity), so levels are not compared; anomalies and percentiles are."""
    years = np.arange(cfg.years[0], cfg.years[1] + 1)
    y0 = int(years[0])
    common = np.isin(years, soil_common_years(cfg, series))
    l0, l1 = cfg.composite_lags
    lags = np.arange(l0, l1 + 1)
    p0, p1 = SOIL_PRE
    groups = [("ERA5", "observed")] + [(s, "model") for s in cfg.sources]
    shape = (len(SOIL_SAMPLES), len(SOIL_VARS), len(groups))
    comp = np.full(shape + (lags.size, 3), np.nan)
    n_ev, n_yr = np.zeros(shape, int), np.zeros(shape, int)
    rows = []
    for si, sample in enumerate(SOIL_SAMPLES):
        for vi, v in enumerate(SOIL_VARS):
            for gi, (g, thr) in enumerate(groups):
                raw = series[g][v].astype("float64")
                raw = raw if raw.ndim == 3 else raw[:, None, :]
                has = np.isfinite(raw).all(-1)                                   # (year, member)
                keep = common if sample == "common" else has.any(1)
                a = _soil_anomaly(cfg, raw, keep)
                e = events[(events.group == g) & (events.threshold == thr)]
                e = e[[keep[r.year - y0] and has[r.year - y0, max(r.member, 0)] for r in e.itertuples()]]
                if e.empty:
                    continue
                seg = np.full((len(e), lags.size), np.nan)
                for k, r in enumerate(e.itertuples()):
                    i, j = r.year - y0, max(r.member, 0)
                    idx = r.onset_index + lags
                    ok = (idx >= 0) & (idx < cfg.n_days)
                    seg[k, ok] = a[i, j, idx[ok]]
                    w0, w1 = r.onset_index + p0, r.onset_index + p1 + 1
                    val = float(np.mean(a[i, j, w0:w1]))
                    other = keep.copy()
                    other[i] = False
                    pool = np.nanmean(a[other][:, :, w0:w1], -1).ravel()
                    pool = pool[np.isfinite(pool)]
                    rows.append(dict(sample=sample, variable=v, group=g, threshold=thr, year=r.year,
                                     member=r.member, onset_index=r.onset_index, pre_anomaly=val,
                                     pre_percentile=100.0 * float(np.mean(pool < val)) if pool.size else np.nan,
                                     pool_size=int(pool.size)))
                by = _boot_years(e.year, cfg.n_boot, seed=gi)
                g_idx = _year_groups(e.year.values)
                boot = np.stack([np.nanmean(seg[np.concatenate([g_idx[y] for y in ys])], 0) for ys in by])
                comp[si, vi, gi, :, 0] = np.nanmean(seg, 0)
                comp[si, vi, gi, :, 1:] = np.nanquantile(boot, [0.05, 0.95], axis=0).T
                n_ev[si, vi, gi], n_yr[si, vi, gi] = len(e), e.year.nunique()
    dims = ("sample", "variable", "group")
    ds = xr.Dataset(dict(composite=(dims + ("lag", "stat"), comp, dict(units="kg m-2")),
                         n_events=(dims, n_ev), n_years=(dims, n_yr)),
                    coords=dict(sample=list(SOIL_SAMPLES), variable=list(SOIL_VARS),
                                group=[f"{g}|{m}" for g, m in groups], lag=lags, stat=["mean", "lo", "hi"]),
                    attrs=dict(common_years=" ".join(str(y) for y in years[common]),
                               note="anomalies against the LOYO climatology of the sample's years; no gap filling"))
    return ds, pd.DataFrame(rows)


def soil_summary(cfg, table: pd.DataFrame) -> pd.DataFrame:
    """Median pre-onset anomaly and LOYO percentile per (sample, variable, group) with year-cluster 5-95 %
    intervals, and the numbers of events and years."""
    rows = []
    for (sample, v, g), d in table.groupby(["sample", "variable", "group"], sort=False):
        r = dict(sample=sample, variable=v, label=SOIL_LABELS[v], group=g, n_events=len(d),
                 n_years=d.year.nunique())
        by = _boot_years(d.year, cfg.n_boot)
        for c in ("pre_anomaly", "pre_percentile"):
            est, lo, hi, _ = cluster_stat(d[c].values, d.year.values, np.median, n_boot=cfg.n_boot, boot_years=by)
            r.update({c: est, f"{c}_lo": lo, f"{c}_hi": hi})
        rows.append(r)
    return pd.DataFrame(rows)


def plot_soil_composites(cfg, comp: xr.Dataset, labels: dict, *, samples=SOIL_SAMPLES, title: str, figsize=None):
    """Rows: ``SOIL_VARS``; columns: ``samples``. Onset-aligned soil water anomaly (kg m-2), mean and year-cluster
    5-95 % of ERA5 events (ERA5-Land) and model-threshold member events, with the event and year counts; grey
    span: the pre-onset window ``SOIL_PRE`` of the event table."""
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(len(comp.variable), len(samples), figsize=figsize or (6.5 * len(samples), 4.2 * len(comp.variable)),
                             squeeze=False, sharex=True, layout="constrained")
    lag = comp.lag.values
    for r, v in enumerate(comp.variable.values):
        for c, sm in enumerate(samples):
            ax = axes[r, c]
            ax.axvspan(SOIL_PRE[0] - 0.5, SOIL_PRE[1] + 0.5, color="0.9")
            ax.axhline(0, color="0.5", lw=0.8)
            ax.axvline(0, color="0.5", lw=0.8, ls="--")
            for g in comp.group.values:
                src = str(g).split("|")[0]
                x = comp.composite.sel(sample=sm, variable=v, group=g)
                n_e = int(comp.n_events.sel(sample=sm, variable=v, group=g))
                n_y = int(comp.n_years.sel(sample=sm, variable=v, group=g))
                col = COLORS.get(src, "0.3")
                ax.plot(lag, x.sel(stat="mean"), color=col, lw=2,
                        label=f"{labels.get(src, src)} ({n_e} events, {n_y} years)")
                ax.fill_between(lag, x.sel(stat="lo"), x.sel(stat="hi"), color=col, alpha=0.15, lw=0)
            ax.set_title(f"{SOIL_LABELS[str(v)]}, {sm} sample", fontsize="medium")
            ax.legend(fontsize="small", loc="lower left")
            if c == 0:
                ax.set_ylabel("anomaly (kg m$^{-2}$)")
            if r == len(comp.variable) - 1:
                ax.set_xlabel("days from onset")
    fig.suptitle(title)
    return fig


# ---------------------------------------------------------------------------
# Forecast skill: daily probabilities and observed events
# ---------------------------------------------------------------------------
def _event_days(anom: np.ndarray, thr: np.ndarray, min_days: int, gap_days: int = 0) -> np.ndarray:
    """(…, day) -> bool: the day lies in a run of at least ``min_days`` days above ``thr`` (cool spells of at most
    ``gap_days`` days bridged first, as ``event_metrics`` with ``onset_gap_merge``)."""
    from util.heatwave_case import bridge_gaps
    flat = anom.reshape(-1, anom.shape[-1])
    out = np.zeros(flat.shape, bool)
    t = np.broadcast_to(thr, anom.shape).reshape(-1, anom.shape[-1])
    for i in range(flat.shape[0]):
        for a, b in runs(bridge_gaps(np.isfinite(flat[i]) & (flat[i] > t[i]), gap_days)):
            if b - a + 1 >= min_days:
                out[i, a:b + 1] = True
    return out.reshape(anom.shape)


def _roc_area(p: np.ndarray, o: np.ndarray) -> float:
    from scipy.stats import rankdata
    ok = np.isfinite(p) & np.isfinite(o)
    p, o = p[ok], o[ok].astype(bool)
    n1, n0 = o.sum(), (~o).sum()
    if n1 == 0 or n0 == 0:
        return np.nan
    r = rankdata(p)
    return float((r[o].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def probability_skill(cfg, model: dict, obs: xr.Dataset, an: dict, modes=None) -> pd.DataFrame:
    """Brier skill score (against the LOYO climatological frequency) and ROC area of the member fraction, for
    two events: the day is above the threshold (``exceedance``) and the day lies in a heat wave (``event day``,
    a run of at least ``min_event_days``), with the threshold references ``modes`` (default: the primary one); and
    the ACC of the window-mean ensemble-mean TREFHT anomaly (drift removed). By window, year-cluster 5-95 %
    intervals."""
    modes = (PRIMARY_THRESHOLD,) if modes is None else tuple(modes)
    h = cfg.half_window
    o_exc = an["obs"]["TREFHT"] > an["thr_obs"]
    o_evt = _event_days(an["obs"]["TREFHT"], an["thr_obs"], cfg.min_event_days)
    clim = {"exceedance": loyo_mean(o_exc.astype("float64"), h), "event day": loyo_mean(o_evt.astype("float64"), h)}
    obs_ev = {"exceedance": o_exc.astype("float64"), "event day": o_evt.astype("float64")}
    windows = {**{k: (_mmdd_index(cfg, a), _mmdd_index(cfg, b)) for k, (a, b) in cfg.skill_windows.items()},
               "Jun-Jul": (_mmdd_index(cfg, cfg.search_window[0]), _mmdd_index(cfg, cfg.search_window[1]))}
    years = obs.year.values
    by = _boot_years(years, cfg.n_boot)
    yidx = {y: i for i, y in enumerate(years)}
    rows = []
    for s in model:
        valid = np.isfinite(model[s]["TREFHT"].values)                                  # (year, member, day)
        probs = {}
        for mode, (a_t, thr) in _mode_inputs(an, s).items():
            if mode not in modes:
                continue
            exc = (a_t > thr[:, None, :]).astype("float64")
            evt = _event_days(a_t, thr[:, None, :], cfg.min_event_days).astype("float64")
            probs[(mode, "exceedance")] = np.where(valid, exc, np.nan)
            probs[(mode, "event day")] = np.where(valid, evt, np.nan)
        for (mode, ev), pm in probs.items():
            p = np.nanmean(pm, 1)                                                       # (year, day)
            o, c = obs_ev[ev], clim[ev]
            for w, (a, b) in windows.items():
                sl = slice(a, b + 1)
                bs, bc = (p[:, sl] - o[:, sl]) ** 2, (c[:, sl] - o[:, sl]) ** 2

                def bss(ys):
                    ii = [yidx[y] for y in ys]
                    return 1 - np.nanmean(bs[ii]) / np.nanmean(bc[ii])

                def roc(ys):
                    ii = [yidx[y] for y in ys]
                    return _roc_area(p[ii, sl].ravel(), o[ii, sl].ravel())

                for name, fn in (("BSS", bss), ("ROC area", roc)):
                    boot = np.array([fn(ys) for ys in by])
                    rows.append(dict(source=s, threshold=mode, event=ev, window=w, score=name, value=fn(years),
                                     lo=np.nanquantile(boot, 0.05), hi=np.nanquantile(boot, 0.95),
                                     obs_frequency=float(np.nanmean(o[:, sl]))))
        em = np.nanmean(an[s]["TREFHT"], 1)
        for w, (a, b) in windows.items():
            f, o = np.nanmean(em[:, a:b + 1], 1), np.nanmean(an["obs"]["TREFHT"][:, a:b + 1], 1)

            def acc(ys):
                ii = [yidx[y] for y in ys]
                return float(np.corrcoef(f[ii], o[ii])[0, 1])

            boot = np.array([acc(ys) for ys in by])
            rows.append(dict(source=s, threshold="model", event="window-mean anomaly", window=w, score="ACC",
                             value=acc(years), lo=np.nanquantile(boot, 0.05), hi=np.nanquantile(boot, 0.95),
                             obs_frequency=np.nan))
    return pd.DataFrame(rows)


def _crps_ens(ens: np.ndarray, y: float) -> float:
    """CRPS of an ensemble (1-d, NaN dropped) for the outcome ``y``."""
    e = ens[np.isfinite(ens)]
    if not e.size or not np.isfinite(y):
        return np.nan
    return float(np.mean(np.abs(e - y)) - 0.5 * np.mean(np.abs(e[:, None] - e[None, :])))


def _detrend(x: np.ndarray, t: np.ndarray) -> np.ndarray:
    ok = np.isfinite(x)
    if ok.sum() < 3:
        return x
    b = np.polyfit(t[ok], x[ok], 1)
    return x - np.polyval(b, t)


def activity_targets(cfg) -> dict:
    """Name -> (kind, first day index, last day index): the weekly hot-day counts (weeks from the first day of
    ``search_window``, whole weeks only), the June-July hot-day total and heat wave days, the June-July mean anomaly."""
    a, b = _mmdd_index(cfg, cfg.search_window[0]), _mmdd_index(cfg, cfg.search_window[1])
    out = {}
    for k in range((b - a + 1) // 7):
        d0 = calendar_days(cfg)[a + 7 * k]
        out[f"hot days, week of {d0:%d %b}"] = ("hot days", a + 7 * k, a + 7 * k + 6)
    out["hot days, Jun-Jul"] = ("hot days", a, b)
    out["heat wave days, Jun-Jul"] = ("heat wave days", a, b)
    out["mean anomaly, Jun-Jul"] = ("mean anomaly", a, b)
    return out


def activity_skill(cfg, model: dict, an: dict, modes=None) -> pd.DataFrame:
    """Skill across aggregation levels from one hot-day catalogue (``activity_targets``): a hot day is above the
    calendar-day percentile (model threshold: each source's own LOYO climatology and percentile, drift removed;
    ``modes`` may add the observed threshold: raw model above ERA5's); heat wave days add the ``min_event_days`` persistence
    filter. Per source and target: ACC of the member-mean count (or anomaly) against ERA5 over years, the same with
    the linear 1980-2018 trend removed from both, MSSS against the LOYO climatological mean of ERA5, and CRPSS of
    the member distribution against the climatological distribution (ERA5 values of the other years). Year-cluster
    5-95 % intervals; leads are days since the start (1 May = lead 1)."""
    modes = (PRIMARY_THRESHOLD,) if modes is None else tuple(modes)
    targets = activity_targets(cfg)
    o_t, o_thr = an["obs"]["TREFHT"], an["thr_obs"]
    obs_q = {"hot days": (o_t > o_thr).astype("float64"),
             "heat wave days": _event_days(o_t, o_thr, cfg.min_event_days).astype("float64"), "mean anomaly": o_t}
    years = np.arange(int(cfg.years[0]), int(cfg.years[1]) + 1)
    by = _boot_years(years, cfg.n_boot)
    yidx = {y: i for i, y in enumerate(years)}
    rows = []
    for s in model:
        valid = np.isfinite(model[s]["TREFHT"].values)
        for mode, (a_t, thr) in _mode_inputs(an, s).items():
            if mode not in modes:
                continue
            mq = {"hot days": np.where(valid, (a_t > thr[:, None, :]).astype("float64"), np.nan),
                  "heat wave days": np.where(valid, _event_days(a_t, thr[:, None, :], cfg.min_event_days), np.nan),
                  "mean anomaly": np.where(valid, a_t, np.nan)}
            for name, (kind, d0, d1) in targets.items():
                if kind == "mean anomaly" and mode != "model":
                    continue
                agg = np.nanmean if kind == "mean anomaly" else np.nansum
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    o = agg(obs_q[kind][:, d0:d1 + 1], -1)                                    # (year,)
                    m = agg(mq[kind][..., d0:d1 + 1], -1)                                     # (year, member)
                    m = np.where(valid[..., d0:d1 + 1].any(-1), m, np.nan)
                    f = np.nanmean(m, 1)
                clim = np.array([np.mean(np.delete(o, i)) for i in range(o.size)])
                fs, cs = np.array([_crps_ens(m[i], o[i]) for i in range(o.size)]), \
                    np.array([_crps_ens(np.delete(o, i), o[i]) for i in range(o.size)])
                f_dt, o_dt = _detrend(f, years.astype(float)), _detrend(o, years.astype(float))

                def scores(ii):
                    with np.errstate(invalid="ignore", divide="ignore"):
                        return _scores(ii)

                def _scores(ii):
                    ok = np.isfinite(f[ii]) & np.isfinite(o[ii])
                    jj = np.asarray(ii)[ok]
                    acc = float(np.corrcoef(f[jj], o[jj])[0, 1]) if ok.sum() > 2 else np.nan
                    acc_dt = float(np.corrcoef(f_dt[jj], o_dt[jj])[0, 1]) if ok.sum() > 2 else np.nan
                    msss = 1 - np.nanmean((f[jj] - o[jj]) ** 2) / np.nanmean((clim[jj] - o[jj]) ** 2)
                    crpss = 1 - np.nanmean(fs[jj]) / np.nanmean(cs[jj])
                    return dict(ACC=acc, **{"ACC detrended": acc_dt}, MSSS=msss, CRPSS=crpss)

                est = scores(list(range(years.size)))
                boot = [scores([yidx[y] for y in ys]) for ys in by]
                for sc, v in est.items():
                    bv = np.array([b[sc] for b in boot], dtype=float)
                    rows.append(dict(source=s, threshold=mode, target=name, kind=kind, lead_first=d0 + 1, lead_last=d1 + 1,
                                     score=sc, value=v, lo=np.nanquantile(bv, 0.05), hi=np.nanquantile(bv, 0.95),
                                     obs_mean=float(np.nanmean(o)), model_mean=float(np.nanmean(f))))
    return pd.DataFrame(rows)


def plot_onset_skill(cfg, skill: pd.DataFrame, per_event: pd.DataFrame, labels: dict, *, title=None, figsize=None):
    """(a) BSS and (b) ROC area of the event-day probability by window (own-climate threshold; an ERA5-threshold
    row, if present, open); (c) matched - chance of every observed event against its year; (d) member warming at the
    observed onset against the observed warming (stars: the target year's events)."""
    fig, axes = _panel_grid(2, 2, figsize=figsize, sharex=False, dates=False, aspect=0.55, panel_width=8.0)
    wins = list(cfg.skill_windows) + ["Jun-Jul"]
    present = set(skill.threshold)
    for ax, score, letter in ((axes[0, 0], "BSS", "a"), (axes[0, 1], "ROC area", "b")):
        for k, s in enumerate(cfg.sources):
            for mode, off, mfc in (("model", -0.15 if len(present) > 1 else 0.0, None), ("observed", 0.15, "white")):
                if mode not in present:
                    continue
                for j, (ev, mk) in enumerate((("event day", "o"), ("exceedance", "s"))):
                    d = skill[(skill.source == s) & (skill.threshold == mode) & (skill.event == ev) & (skill.score == score)]
                    d = d.set_index("window").reindex(wins)
                    x = np.arange(len(wins)) + off + 0.12 * (2 * k + j) - 0.18
                    ax.errorbar(x, d.value, yerr=[d.value - d.lo, d.hi - d.value], fmt=mk, color=COLORS[s],
                                mfc=mfc or COLORS[s], ms=9 * _lw(1.0), capsize=3 * _lw(1.0), elinewidth=_lw(1.6),
                                alpha=1 if ev == "event day" else 0.55)
        ax.axhline(0 if score == "BSS" else 0.5, color="0.45", ls="--", lw=_lw(1.2))
        if score == "BSS" and "observed" in present:   # raw model on the ERA5 threshold scores far below 0: clip
            ax.set_ylim(max(ax.get_ylim()[0], -1.0), min(ax.get_ylim()[1], 0.5))
        ax.set_xticks(range(len(wins)), wins)
        _style_panel(ax, cfg, f"({letter}) {score} of the member fraction", score, dates=False, grid="y")
    ax = axes[1, 0]
    for s in cfg.sources:
        p = per_event[per_event.source == s]
        ax.scatter(p.year, p.matched_minus_chance, color=COLORS[s], s=45 * _lw(1.0), alpha=0.75)
        p12 = p[p.year == cfg.target_year]
        ax.scatter(p12.year, p12.matched_minus_chance, color=COLORS[s], s=260 * _lw(1.0), marker="*", edgecolor="k", zorder=5)
    _style_panel(ax, cfg, "(c) matched - chance per observed event", "member fraction", zero=True, dates=False,
                 xlabel="year")
    ax = axes[1, 1]
    for s in cfg.sources:
        p = per_event[per_event.source == s]
        ax.scatter(p.obs_warming, p.member_warming, color=COLORS[s], s=45 * _lw(1.0), alpha=0.75)
        p12 = p[p.year == cfg.target_year]
        ax.scatter(p12.obs_warming, p12.member_warming, color=COLORS[s], s=260 * _lw(1.0), marker="*", edgecolor="k",
                   zorder=5)
    lim = np.nanmax(np.abs(per_event[["obs_warming", "member_warming"]].values)) * 1.05
    ax.plot([-lim, lim], [-lim, lim], color="0.45", ls="--", lw=_lw(1.2))
    ax.set_xlim(-lim, lim)
    _style_panel(ax, cfg, "(d) warming at the observed onsets", "member mean (K)", zero=True, dates=False,
                 xlabel="ERA5 warming across the onset (K)")
    handles = [_line(COLORS[s], labels[s], lw=6) for s in cfg.sources]
    handles += [_marker("o", "0.35", "event day"), _marker("s", "0.65", "exceedance day"),
                _marker("*", "0.6", f"{cfg.target_year} events", ms=16), _line("0.45", "no skill / 1:1", ls="--", lw=1.2)]
    if "observed" in present:
        handles.append(_marker("o", "0.35", THRESHOLD_LABELS["observed"], mfc="white"))
    _shared_legend(fig, handles, title)
    return fig


def _activity_tick(name: str) -> str:
    """Short tick label of an ``activity_targets`` name: calendar week as its days, season totals on two lines."""
    if name.startswith("hot days, week of "):
        d0 = pd.Timestamp(f"{_REF_YEAR}-{name[len('hot days, week of '):]}")
        d1 = d0 + pd.Timedelta(days=6)
        return f"{d0.day}-{d1.day}\n{d1:%b}" if d0.month == d1.month else f"{d0.day} {d0:%b}-\n{d1.day} {d1:%b}"
    short = {"hot days": "hot\ndays", "heat wave days": "HW\ndays", "mean anomaly": "mean\nanom."}
    return short.get(name.split(",")[0], name)


def plot_activity_skill(cfg, act: pd.DataFrame, labels: dict, *, title=None, figsize=None):
    """Scores (ACC, detrended ACC, MSSS, CRPSS) by aggregation level, model threshold: weekly hot-day counts by
    calendar week, then the June-July hot days, heat wave days and mean anomaly; 5-95 % year-resampled intervals."""
    from util.fcst_init_plotting import fs
    a = act[act.threshold == "model"]
    names = list(dict.fromkeys(a.target))
    nweek = sum(n.startswith("hot days, week") for n in names)
    fig, axes = _panel_grid(2, 2, figsize=figsize, sharex=True, dates=False, aspect=0.42, panel_width=10.0)
    for k, (ax, sc) in enumerate(zip(axes.flat, ("ACC", "ACC detrended", "MSSS", "CRPSS"))):
        for n, s in enumerate(cfg.sources):
            d = a[(a.source == s) & (a.score == sc)].set_index("target").reindex(names)
            x = np.arange(len(names)) + (n - 0.5) * 0.28
            ax.errorbar(x, d.value, yerr=[d.value - d.lo, d.hi - d.value], fmt="o", color=COLORS[s], ms=9 * _lw(1.0),
                        capsize=5 * _lw(1.0), elinewidth=_lw(1.6), capthick=_lw(1.6), zorder=3)
        ax.axvline(nweek - 0.5, color="0.55", ls="--", lw=_lw(0.9))
        _style_panel(ax, cfg, f"({chr(97 + k)}) {sc}", sc, zero=True, dates=False, grid="y")
        ax.set_xticks(range(len(names)))
        ax.set_xticklabels([_activity_tick(nm) for nm in names], fontsize=fs("tick") * 0.85)
        ax.set_xlim(-0.6, len(names) - 0.4)
    for ax in axes[-1]:
        ax.set_xlabel("weekly hot-day counts (calendar week)  |  June-July totals", fontsize=fs("label") * 0.9)
    _shared_legend(fig, [_marker("o", COLORS[s], f"{labels.get(s, s)} (5-95 %)", ms=9) for s in cfg.sources], title)
    return fig


def event_skill(cfg, model: dict, events: pd.DataFrame, an: dict) -> pd.DataFrame:
    """Every member against every observed (ERA5) event of its year with onset in ``search_window``: matched
    (an event overlapping the observed one +- ``onset_tolerance_days``), the chance rate of that member series
    (``onset_metrics`` of the 2012 study), and the member's anomaly and warming around the observed onset. The
    model-relative threshold and climatology are used (timing, not magnitude)."""
    days = calendar_days(cfg)
    obs_ev = events[events.group == "ERA5"]
    y0 = int(cfg.years[0])
    skip = _mmdd_index(cfg, cfg.search_window[0])
    rows = []
    for y, ev_y in obs_ev.groupby("year"):
        spans = pd.DataFrame(dict(onset=[pd.Timestamp(f"{_REF_YEAR}-{d}") for d in ev_y.onset],
                                  end=[pd.Timestamp(f"{_REF_YEAR}-{d}") for d in ev_y.end]))
        for r in ev_y.itertuples():
            k0 = r.onset_index
            peak = days[k0] + pd.Timedelta(days=int(np.nanargmax(an["obs"]["TREFHT"][y - y0][k0:k0 + r.days])))
            window = (pd.Timestamp(f"{_REF_YEAR}-{r.onset}"), pd.Timestamp(f"{_REF_YEAR}-{r.end}"))
            for s in model:
                thr = an[(s, "thr_model")][y - y0]
                for j in model[s].member.values:
                    a = an[s]["TREFHT"][y - y0, j]
                    if not np.isfinite(a).any():
                        continue
                    m = onset_metrics(a, days, thr, window, peak, spans, min_days=cfg.min_event_days,
                                      tolerance_days=cfg.onset_tolerance_days, pre_days=cfg.pre_onset_days,
                                      skip_days=skip)
                    rows.append(dict(source=s, year=int(y), obs_onset=r.onset, obs_end=r.end, obs_days=r.days,
                                     obs_peak_anomaly=r.peak_anomaly, obs_onset_warming=r.onset_warming,
                                     obs_onset_phase_anomaly=r.onset_phase_anomaly,
                                     obs_accumulated_exceedance=r.accumulated_exceedance, member=int(j),
                                     **{k: m[k] for k in ("matched", "chance_match", "onset_error_days",
                                                          "onset_phase_anomaly", "pre_onset_anomaly",
                                                          "onset_warming", "n_false_early_events")}))
    return pd.DataFrame(rows)


def event_skill_summary(cfg, es: pd.DataFrame) -> pd.DataFrame:
    """Per observed event (members averaged): matched - chance, the warming and onset-phase anomaly of the members
    at the observed onset against ERA5; then per source the mean over events with year-cluster intervals."""
    per = (es.groupby(["source", "year", "obs_onset"])
             .agg(matched=("matched", "mean"), chance=("chance_match", "mean"),
                  member_warming=("onset_warming", "mean"), member_phase=("onset_phase_anomaly", "mean"),
                  obs_warming=("obs_onset_warming", "first"), obs_phase=("obs_onset_phase_anomaly", "first"),
                  obs_days=("obs_days", "first"), obs_acc=("obs_accumulated_exceedance", "first"))
             .reset_index())
    per["matched_minus_chance"] = per.matched - per.chance
    rows = []
    for s, p in per.groupby("source"):
        by = _boot_years(p.year, cfg.n_boot)
        for name, v in (("matched", p.matched), ("chance", p.chance), ("matched_minus_chance", p.matched_minus_chance),
                        ("member_warming", p.member_warming), ("obs_warming", p.obs_warming),
                        ("member_phase", p.member_phase), ("obs_phase", p.obs_phase)):
            est, lo, hi, _ = cluster_stat(v.values, p.year.values, np.mean, n_boot=cfg.n_boot, boot_years=by)
            rows.append(dict(source=s, statistic=name, value=est, lo=lo, hi=hi, n_events=len(p)))
    return per, pd.DataFrame(rows)


def run_onsets(anom: np.ndarray, thr: np.ndarray, min_days: int) -> np.ndarray:
    """(…, day) -> bool: first day of every run of at least ``min_days`` days with ``anom > thr`` (any date)."""
    hot = np.isfinite(anom) & np.isfinite(thr) & (anom > thr)
    flat = hot.reshape(-1, hot.shape[-1])
    out = np.zeros(flat.shape, bool)
    for r in range(flat.shape[0]):
        x = np.concatenate([[False], flat[r], [False]]).astype(np.int8)
        d = np.diff(x)
        starts, ends = np.nonzero(d == 1)[0], np.nonzero(d == -1)[0]
        out[r, starts[ends - starts >= min_days]] = True
    return out.reshape(hot.shape)


ONSET_STATUS = ("matched", "mistimed", "no event")


def onset_forecast(cfg, model: dict, events: pd.DataFrame, an: dict) -> pd.DataFrame:
    """Observed-onset forecast assessment: each ERA5 event's onset (search window) is a fixed verification anchor;
    every member with output of every source is kept. Member events are runs of at least ``min_event_days`` days
    above the model threshold (model climatology), with onset on any day. For each tolerance W of
    ``onset_windows`` a member is ``matched`` (an onset within +-W days of the observed onset), ``mistimed`` (no
    such onset, but an onset in ``search_window``) or ``no event`` (no onset in ``search_window``);
    ``onset_error`` is the signed nearest member onset minus the observed one (any date, NaN without onset).
    ``chance`` (primary, calendar leave-one-year-out): the fraction of the same source's member series of the
    other years with an onset within the same calendar dates +-W, i.e. the seasonal base rate of a match."""
    y0 = int(cfg.years[0])
    k_lo, k_hi = (_mmdd_index(cfg, d) for d in cfg.search_window)
    obs_ev = events[events.group == "ERA5"]
    rows = []
    for s in model:
        a = an[s]["TREFHT"]                                                       # (year, member, day)
        thr = an[(s, "thr_model")]                                               # (year, day)
        ons = run_onsets(a, thr[:, None, :], cfg.min_event_days)
        has = np.isfinite(a).any(-1)                                             # (year, member)
        cum = np.concatenate([np.zeros(ons.shape[:2] + (1,), int), np.cumsum(ons, -1)], -1)
        for r in obs_ev.itertuples():
            i, k = r.year - y0, r.onset_index
            other = has.copy()
            other[i] = False
            for W in cfg.onset_windows:
                lo, hi = max(k - W, 0), min(k + W, cfg.n_days - 1)
                hit = (cum[:, :, hi + 1] - cum[:, :, lo]) > 0                    # (year, member)
                chance = float(hit[other].mean())
                for j in np.nonzero(has[i])[0]:
                    o = np.nonzero(ons[i, j])[0]
                    err = o - k
                    near = float(err[np.lexsort((err, np.abs(err)))[0]]) if o.size else np.nan
                    status = ("matched" if hit[i, j] else
                              "mistimed" if ((o >= k_lo) & (o <= k_hi)).any() else "no event")
                    rows.append(dict(source=s, year=int(r.year), obs_onset=r.onset, obs_onset_index=int(k),
                                     obs_days=int(r.days), member=int(j), window=int(W), status=status,
                                     matched=status == "matched", onset_error=near, chance=chance))
    return pd.DataFrame(rows)


def onset_forecast_summary(cfg, of: pd.DataFrame, es: pd.DataFrame | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Per observed event and window (members averaged): the onset probability P (fraction of members matched),
    the primary chance, P - chance and the fractions of mistimed and no-event members. With the event-skill
    table ``es`` the secondary pair is added: the old overlap match (``P_overlap``, an event overlapping the
    observed one +- ``onset_tolerance_days``, independent of W) against its own sliding chance (``chance_sliding``,
    ``onset_metrics``); the two definitions are compared only within each pair. Then per (source, window) the mean over
    events with year-cluster 5-95 % intervals."""
    per = (of.groupby(["source", "window", "year", "obs_onset"], sort=False)
             .agg(P=("matched", "mean"), chance=("chance", "first"),
                  mistimed=("status", lambda x: float((x == "mistimed").mean())),
                  no_event=("status", lambda x: float((x == "no event").mean())),
                  members=("member", "size"), obs_days=("obs_days", "first"))
             .reset_index())
    per["P_minus_chance"] = per.P - per.chance
    stats = ["P", "chance", "P_minus_chance", "mistimed", "no_event"]
    if es is not None and len(es):
        sl = (es.groupby(["source", "year", "obs_onset"])
                .agg(P_overlap=("matched", "mean"), chance_sliding=("chance_match", "mean")))
        per = per.join(sl, on=["source", "year", "obs_onset"])
        per["overlap_minus_chance_sliding"] = per.P_overlap - per.chance_sliding
        stats += ["P_overlap", "chance_sliding", "overlap_minus_chance_sliding"]
    rows = []
    for (s, W), p in per.groupby(["source", "window"], sort=False):
        by = _boot_years(p.year, cfg.n_boot)
        for name in stats:
            est, lo, hi, _ = cluster_stat(p[name].values, p.year.values, np.mean, n_boot=cfg.n_boot, boot_years=by)
            rows.append(dict(source=s, window=int(W), statistic=name, value=est, lo=lo, hi=hi, n_events=len(p),
                             n_years=p.year.nunique()))
    return per, pd.DataFrame(rows)


def plot_onset_forecast(cfg, per: pd.DataFrame, summ: pd.DataFrame, labels: dict, *, title: str, figsize=None):
    """(a) onset probability and chance by tolerance window; (b) member outcome fractions; (c) P - chance of each
    observed event at the primary window (stars: the target year)."""
    wins = list(cfg.onset_windows)
    fig, axes = plt.subplots(1, 3, figsize=figsize or (19, 5.8))
    ax = axes[0]
    for k, s in enumerate(cfg.sources):
        for stat, mk, mfc, off in (("P", "o", None, -0.12), ("chance", "s", "white", 0.12)):
            d = summ[(summ.source == s) & (summ.statistic == stat)].set_index("window").reindex(wins)
            x = np.arange(len(wins)) + off + 0.05 * (k - 0.5)
            ax.errorbar(x, d.value, yerr=[d.value - d.lo, d.hi - d.value], fmt=mk, color=COLORS[s],
                        mfc=mfc or COLORS[s], capsize=3, label=f"{labels.get(s, s)}: {'P' if stat == 'P' else 'chance'}")
    ax.set_xticks(range(len(wins)))
    ax.set_xticklabels([f"+-{w} d" for w in wins])
    ax.set_ylabel("fraction of members")
    ax.set_title("(a) onset probability P and calendar chance")
    ax.legend(frameon=False, fontsize="small")
    ax = axes[1]
    width = 0.8 / len(cfg.sources)
    for k, s in enumerate(cfg.sources):
        bottom = np.zeros(len(wins))
        for stat, alpha in (("P", 1.0), ("mistimed", 0.55), ("no_event", 0.2)):
            d = summ[(summ.source == s) & (summ.statistic == stat)].set_index("window").reindex(wins).value.values
            x = np.arange(len(wins)) + (k - (len(cfg.sources) - 1) / 2) * width
            ax.bar(x, d, width * 0.95, bottom=bottom, color=COLORS[s], alpha=alpha,
                   label=f"{labels.get(s, s)}: {stat.replace('P', 'matched').replace('_', ' ')}")
            bottom += d
    ax.set_xticks(range(len(wins)))
    ax.set_xticklabels([f"+-{w} d" for w in wins])
    ax.set_ylim(0, 1.0)
    ax.set_title("(b) member outcomes: matched, mistimed, no event")
    ax.legend(frameon=False, fontsize="x-small", ncol=2)
    ax = axes[2]
    w0 = 7 if 7 in wins else wins[len(wins) // 2]
    for s in cfg.sources:
        p = per[(per.source == s) & (per.window == w0)]
        ax.scatter(p.year, p.P_minus_chance, color=COLORS[s], s=30, alpha=0.75, label=labels.get(s, s))
        p12 = p[p.year == cfg.target_year]
        ax.scatter(p12.year, p12.P_minus_chance, color=COLORS[s], s=170, marker="*", edgecolor="k", zorder=5)
    ax.axhline(0, color="0.5", ls="--")
    ax.set_xlabel("year")
    ax.set_title(f"(c) P - chance of each observed onset (+-{w0} d); stars: {cfg.target_year}")
    ax.legend(frameon=False)
    fig.suptitle(title)
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------------
# 2012 against the historical distributions; the implication table
# ---------------------------------------------------------------------------
def _rank(values, x) -> float:
    v = np.asarray(values, dtype="float64")
    v = v[np.isfinite(v)]
    return float((v < x).mean() + 0.5 * (v == x).mean()) if v.size and np.isfinite(x) else np.nan


def _event_info(ev) -> dict:
    return dict(onset=ev.onset, end=ev.end, days=int(ev.days), peak_anomaly=float(ev.peak_anomaly),
                onset_warming=float(ev.onset_warming))


def observed_event_2012(cfg, events: pd.DataFrame) -> dict:
    """The observed target-year event: the ERA5 event with the largest cumulative threshold exceedance (K days;
    onset, end, days, peak anomaly, onset warming); empty if ERA5 has none that year."""
    obs = events[(events.group == "ERA5") & (events.year == cfg.target_year)]
    return _event_info(obs.sort_values("accumulated_exceedance", ascending=False).iloc[0]) if len(obs) else {}


def placement_2012(cfg, events: pd.DataFrame, per_event: pd.DataFrame) -> tuple[dict, pd.DataFrame]:
    """The observed 2012 event (the largest cumulative threshold exceedance with onset in ``search_window``) among all ERA5
    events, and the 2012 forecasts among the forecasts of the other observed events (percentile ranks)."""
    ty = cfg.target_year
    obs = events[events.group == "ERA5"]
    e12 = obs[obs.year == ty].sort_values("accumulated_exceedance", ascending=False)
    if e12.empty:
        return {}, pd.DataFrame()
    ev = e12.iloc[0]
    rows = []
    for m in ("days", "peak_anomaly", "onset_phase_anomaly", "onset_warming", "accumulated_exceedance",
              "precip_antecedent", "sm_pre", "ef_pre", "shflx_pre", "ridge_pre", "ridge_phase", "ridge_eddy_pre",
              "ridge_eddy_phase", "zdom_phase"):
        rows.append(dict(kind="observed event (ERA5)", source="ERA5", statistic=m, value_2012=float(ev[m]),
                         historical_median=float(obs[obs.year != ty][m].median()),
                         percentile=_rank(obs[obs.year != ty][m], float(ev[m]))))
    for s, p in per_event.groupby("source"):
        this = p[(p.year == ty) & (p.obs_onset == ev.onset)]
        other = p[p.year != ty]
        if this.empty:
            continue
        for m in ("matched_minus_chance", "matched", "member_warming", "member_phase"):
            rows.append(dict(kind="forecast of the observed event", source=s, statistic=m,
                             value_2012=float(this[m].iloc[0]), historical_median=float(other[m].median()),
                             percentile=_rank(other[m], float(this[m].iloc[0]))))
        w = other.member_warming / other.obs_warming.where(other.obs_warming > 0)
        x = float(this.member_warming.iloc[0] / this.obs_warming.iloc[0])
        rows.append(dict(kind="forecast of the observed event", source=s, statistic="warming_ratio",
                         value_2012=x, historical_median=float(w.median()), percentile=_rank(w, x)))
    return _event_info(ev), pd.DataFrame(rows)


# statistic: (label, unit, the extreme direction for 2012's heat wave: +1 high, -1 low)
RANKING_STATS = {
    "peak_anomaly": ("peak T anomaly", "K", 1), "onset_warming": ("onset warming (phase minus week before)", "K", 1),
    "days": ("event duration", "days", 1),
    "accumulated_exceedance": ("cumulative threshold exceedance", "K days", 1),
    "ridge_eddy_pre": ("eddy ridge, week before", "m", 1), "ridge_eddy_phase": ("eddy ridge, onset phase", "m", 1),
    "ridge_pre": ("ridge box Z500, week before", "m", 1), "ridge_phase": ("ridge box Z500, onset phase", "m", 1),
    "zdom_phase": ("CONUS map-box mean Z500, onset phase", "m", 1),
    "precip_antecedent": ("antecedent rain (30 days) anomaly", "mm/day", -1),
    "sm_pre": ("0-10 cm surface soil water anomaly (3 days before)", "kg/m2", -1),
    "sm_pre_raw": ("0-10 cm surface soil water, absolute", "kg/m2", -1),
    "rootsm_pre": ("0-100 cm soil water (root-zone proxy) anomaly (week before)", "kg/m2", -1),
    "rootsm_pre_raw": ("0-100 cm soil water (root-zone proxy), absolute (week before)", "kg/m2", -1),
    "ef_pre": ("EF anomaly (week before)", "1", -1), "ef_pre_raw": ("EF, absolute (week before)", "1", -1),
    "shflx_pre": ("sensible heat anomaly (week before)", "W/m2", 1),
}


def ranking_2012(cfg, events: pd.DataFrame, land_obs: xr.Dataset | None = None) -> pd.DataFrame:
    """The observed 2012 event ranked among the ERA5 events of 1980-2018 (one population: every ERA5 event with
    onset in ``search_window``, observed threshold; 2012 counted once, its largest event).

    ``rank``: 1 = the most extreme in the heat wave direction of ``RANKING_STATS`` (high temperature and ridge,
    low rain, soil water and EF) among ``n_events`` (2012 included); ``percentile``: share of the other years'
    events below the 2012 value (the convention of ``placement_2012``; for the dry-land terms a low percentile is
    extreme). With ``land_obs`` (ERA5-Land root-zone soil water, ``history_land_obs.nc``) the root-zone terms are
    read over each event's own pre-onset week, and ``calendar_percentile`` places the 2012 value among the same
    calendar week of the other 38 years (all years, not only event years; ``n_calendar``)."""
    ty, pre = cfg.target_year, cfg.pre_onset_days
    obs = events[events.group == "ERA5"].copy()
    if land_obs is not None and "ROOTSM" in land_obs:
        x = land_obs["ROOTSM"]
        yrs = [int(y) for y in x.year.values]
        raw = x.values
        anom = raw - loyo_mean(raw, cfg.half_window)

        def wmean(a, yi, k0):
            seg = a[yi, max(k0 - pre, 0):max(k0, 0)]
            return float(np.nanmean(seg)) if np.isfinite(seg).any() else np.nan
        obs["rootsm_pre"] = [wmean(anom, yrs.index(int(r.year)), int(r.onset_index)) if int(r.year) in yrs else np.nan
                             for r in obs.itertuples()]
        obs["rootsm_pre_raw"] = [wmean(raw, yrs.index(int(r.year)), int(r.onset_index)) if int(r.year) in yrs else np.nan
                                 for r in obs.itertuples()]
    e12 = obs[obs.year == ty].sort_values("accumulated_exceedance", ascending=False)
    if e12.empty:
        return pd.DataFrame()
    ev = e12.iloc[0]
    pop = pd.concat([obs[obs.year != ty], e12.iloc[[0]]])
    rows = []
    for m, (label, unit, sign) in RANKING_STATS.items():
        if m not in pop:
            continue
        v = pop[m].to_numpy(float)
        v = v[np.isfinite(v)]
        x = float(ev[m])
        other = obs[obs.year != ty][m]
        row = dict(statistic=m, label=label, unit=unit, extreme="high" if sign > 0 else "low", value_2012=x,
                   median_other=float(other.median()), n_events=int(v.size),
                   rank=int((sign * v > sign * x).sum() + 1) if np.isfinite(x) else np.nan,
                   percentile=_rank(other, x), calendar_percentile=np.nan, n_calendar=np.nan)
        if m in ("rootsm_pre", "rootsm_pre_raw") and np.isfinite(x):
            a = anom if m == "rootsm_pre" else raw
            k0 = int(ev.onset_index)
            cal = np.array([wmean(a, i, k0) for i, y in enumerate(yrs) if y != ty])
            row.update(calendar_percentile=_rank(cal, x), n_calendar=int(np.isfinite(cal).sum()))
        rows.append(row)
    out = pd.DataFrame(rows)
    out.attrs["onset"] = ev.onset
    return out


def implication(cfg, rep: pd.DataFrame, ess: pd.DataFrame, place: pd.DataFrame, *, weak_ratio: float = 0.8,
                low_percentile: float = 0.1) -> pd.DataFrame:
    """The reading of ``s2s_heatwave_history/METHODS.md`` for each source (evidence, then the implied focus):
    * onset warming systematically too weak: the model-relative warming of member events against ERA5 events has
      its 95 % bound below ``weak_ratio`` -> a common forecast-system or process deficiency;
    * else realistic warming but observed events poorly timed: matched - chance over the observed events has its
      5 % bound at or below 0 -> predictability, atmospheric evolution and probability skill;
    * else onset represented in general but not in 2012: the 2012 matched - chance below the ``low_percentile``
      of the other events -> the event's circulation and land preconditioning;
    * else 2012 is consistent with the historical skill."""
    rows = []
    for s in cfg.sources:
        r = rep[(rep.group == s) & (rep.threshold == PRIMARY_THRESHOLD) & (rep.metric == "onset_warming")]
        t = ess[(ess.source == s) & (ess.statistic == "matched_minus_chance")]
        pl = place[(place.source == s) & (place.statistic == "matched_minus_chance")] if not place.empty else place
        if r.empty or t.empty:
            continue
        r, t = r.iloc[0], t.iloc[0]
        pct = float(pl.percentile.iloc[0]) if len(pl) else np.nan
        if r.vs_hi < weak_ratio:
            finding = "onset warming systematically too weak"
            focus = "a common forecast-system / process deficiency"
        elif t.lo <= 0:
            finding = "realistic warming, observed events poorly timed"
            focus = "predictability, atmospheric evolution and probability skill"
        elif np.isfinite(pct) and pct < low_percentile:
            finding = "onset represented in general, not in 2012"
            focus = "the 2012 circulation and land preconditioning"
        else:
            finding = "2012 consistent with the historical skill"
            focus = "initialization contrasts against this baseline"
        rows.append(dict(source=s, warming_ratio=r.vs_era5, warming_ratio_lo=r.vs_lo, warming_ratio_hi=r.vs_hi,
                         matched_minus_chance=t.value, mmc_lo=t.lo, mmc_hi=t.hi, mmc_2012_percentile=pct,
                         finding=finding, implication=focus))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Transfer of the reference: May-1 coupled hindcasts against the AMIP climatology of the 2012 study
# ---------------------------------------------------------------------------
COMPAT_MONTHS = (5, 6, 7)      # calendar months of the like-for-like (monthly-mean) comparison


def _amip_monthly_box(variable: str, years, box: dict, cfg, *, amip_root, amip_cases, observation_root,
                      land_support_dir) -> dict:
    """Calendar-month box means (``COMPAT_MONTHS``) over ``years``: {"amip": AMIP mean over ``amip_cases``,
    "era5": ERA5 monthly means of its daily series} - the two monthly climatologies behind the AMIP reference of the
    2012 study (``model_climatology`` / ``reference_climatology``, before their interpolation to the day)."""
    from util.fcst_init_data import _amip_monthly_series, _calendar_months, _reference_monthly
    from util.heatwave_case import to_box

    amip = xr.concat([_calendar_months(_amip_monthly_series(variable, c, years, amip_root, land_support_dir))
                      for c in amip_cases], "case").mean("case")
    era5, _ = _reference_monthly(variable, years, observation_root)
    out = {}
    for name, f in (("amip", amip), ("era5", era5)):
        f = to_box(f.sel(month=list(COMPAT_MONTHS)), box).load()
        w = _weights(f.isel(month=0), cfg, land_support_dir)[DOMAIN.get(variable, "region")]
        out[name] = _area_mean(f.transpose("month", "lat", "lon").values.astype("float64"), w)
    return out


def compatibility(cfg, model: dict, obs: xr.Dataset, *, observation_root, amip_root, land_support_dir) -> pd.DataFrame:
    """Model minus ERA5 over ``compat_years`` (without the target year) for the definition temperature (region,
    the ``TREFHT`` slot: Tmax for CTX90) and Z500 (ridge box), in two forms:

    * daily: each May-1 source (coupled, initialized 1 May) by calendar day against ERA5 on the same days, and the
      AMIP - ERA5 climatology the 2012 study removes (``model_climatology`` - ``reference_climatology``: monthly
      means interpolated to the day; ``AMIP - ERA5 (monthly clim)``);
    * monthly means (like for like): May, June and July means of the source drift and of AMIP - ERA5, both from
      calendar-month means over the same years, on the 15th of each month (``... (monthly mean)``, NaN elsewhere).

    The difference shows how much of the May-1 drift is the model's mean (AMIP) bias and how much is coupled /
    initialization drift that an AMIP reference leaves in."""
    have = set(int(y) for y in obs.year.values)
    years = [y for y in range(cfg.compat_years[0], cfg.compat_years[1] + 1) if y != cfg.target_year and y in have]
    ty = cfg.target_year
    start = f"{ty}-{cfg.init_month:02d}-01"
    end = str((pd.Timestamp(start) + pd.Timedelta(days=cfg.n_days - 1)).date())
    dates = calendar_days(cfg)
    month = np.asarray(dates.month)
    mid = np.asarray([(m, 15) for m in COMPAT_MONTHS])
    mid_rows = [int(np.flatnonzero((month == m) & (np.asarray(dates.day) == d))[0]) for m, d in mid]
    rows = {}
    for var, box in (("TREFHT", cfg.region), ("Z500", cfg.ridge_box)):
        read = cfg.temperature_variable if var == "TREFHT" else var     # the AMIP / ERA5 variable of the slot
        sel = obs.sel(year=years)
        for s in model:
            rows[(var, f"{s} - ERA5 (daily)")] = (model[s][var].sel(year=years).mean(("year", "member")).values
                                                 - sel[var].mean("year").values)
        cl = climatologies(read, start, end, years, dict(lat=box["lat"], lon=box["lon"]),
                           observation_root=observation_root, amip_root=amip_root, amip_cases=cfg.amip_cases,
                           land_support_dir=land_support_dir)
        w = _weights(cl["clim_obs"].isel(time=0), cfg, land_support_dir)[DOMAIN.get(var, "region")]
        rows[(var, "AMIP - ERA5 (monthly clim)")] = (_area_mean(cl["clim_amip"].values.astype("float64"), w)
                                                     - _area_mean(cl["clim_obs"].values.astype("float64"), w))
        mon = _amip_monthly_box(read, years, dict(lat=box["lat"], lon=box["lon"]), cfg, amip_root=amip_root,
                                amip_cases=cfg.amip_cases, observation_root=observation_root,
                                land_support_dir=land_support_dir)
        col = np.full(len(dates), np.nan)
        col[mid_rows] = mon["amip"] - mon["era5"]
        rows[(var, "AMIP - ERA5 (monthly mean)")] = col
        for s in model:
            daily = rows[(var, f"{s} - ERA5 (daily)")]
            col = np.full(len(dates), np.nan)
            col[mid_rows] = [np.nanmean(daily[month == m]) for m in COMPAT_MONTHS]
            rows[(var, f"{s} - ERA5 (monthly mean)")] = col
    out = pd.DataFrame({f"{v}: {k}": a for (v, k), a in rows.items()})
    out.insert(0, "date", dates.strftime("%m-%d"))
    return out


# ---------------------------------------------------------------------------
# Symmetric reference test: the 2012 study's reference (AMIP climatology, ERA5 threshold) on the coupled runs
# ---------------------------------------------------------------------------
REFERENCE_CONSTRUCTIONS = {
    "own": "own climate and threshold (this study)",
    "ERA5 margin": "own climate, ERA5 threshold height",
    "amip": "AMIP climatology, ERA5 threshold (2012 study, main)",
    "none": "ERA5 climatology and threshold (2012 study, sensitivity)",
}


def _overlap_years(cfg, obs) -> list:
    have = set(int(y) for y in obs.year.values)
    return [y for y in range(cfg.compat_years[0], cfg.compat_years[1] + 1) if y != cfg.target_year and y in have]


def reference_drift_by_lead(cfg, compat: pd.DataFrame) -> pd.DataFrame:
    """May-1 drift D (each source minus ERA5, overlap years, ``history_compatibility.csv``) against the AMIP bias B
    the 2012 study removes, by lead week (lead day 1 = 1 May) and on the 2012 onset phase of the definition
    (``bridge_event_onset`` + ``bridge_onset_days`` - 1): ``excess`` = D - B is the drift an AMIP reference leaves in
    the coupled runs' anomalies (negative: it removes more than they carry)."""
    rows = []
    lead = np.arange(1, len(compat) + 1)
    eo = bridge_event_onset(cfg)
    i0 = _mmdd_index(cfg, eo) if eo else None
    for var in ("TREFHT", "Z500"):
        bcol = f"{var}: AMIP - ERA5 (monthly clim)"
        if bcol not in compat:
            continue
        B = compat[bcol].to_numpy(float)
        for s in cfg.sources:
            D = compat[f"{var}: {s} - ERA5 (daily)"].to_numpy(float)
            sets = [(f"wk {w}", (lead - 1) // 7 + 1 == w) for w in range(1, int(np.ceil(lead.size / 7)) + 1)]
            if i0 is not None:
                sel = np.zeros(lead.size, bool)
                sel[i0:i0 + cfg.bridge_onset_days] = True
                sets.append((f"2012 onset phase ({eo}, lead {i0 + 1}-{i0 + cfg.bridge_onset_days})", sel))
            for name, sel in sets:
                rows.append(dict(variable=var, source=s, window=name, lead_first=int(lead[sel].min()),
                                 lead_last=int(lead[sel].max()), D=np.nanmean(D[sel]), B=np.nanmean(B[sel]),
                                 excess=np.nanmean(D[sel] - B[sel])))
    return pd.DataFrame(rows)


def reference_events(cfg, obs, an: dict, compat: pd.DataFrame, years=None) -> pd.DataFrame:
    """Events of every source re-scored with each construction (``REFERENCE_CONSTRUCTIONS``) over ``years`` (default
    every start year; the AMIP bias B, an overlap-year climatology, is applied as the model's mean bias), whole season
    (every run of at least ``min_event_days`` days), against ERA5's own (ERA5 climatology and threshold): mean HWN
    (events) and HWF (event days) per member-season and their ratios to ERA5. ``amip``: model minus (ERA5
    climatology + AMIP - ERA5), the anomaly the 2012 study forms; ``none``: model minus the ERA5 climatology; both
    against ERA5's threshold."""
    years = [int(y) for y in obs.year.values] if years is None else list(years)
    iy = [int(np.flatnonzero(obs.year.values == y)[0]) for y in years]
    md = cfg.min_event_days
    B = compat["TREFHT: AMIP - ERA5 (monthly clim)"].to_numpy(float)
    o_a, o_t = an["obs"]["TREFHT"][iy], an["thr_obs"][iy]
    era = dict(HWN=run_onsets(o_a, o_t, md).sum(-1).mean(), HWF=_event_days(o_a, o_t, md).sum(-1).mean())
    rows = [dict(group="ERA5", construction="own", **era, HWN_ratio=1.0, HWF_ratio=1.0)]
    for s in cfg.sources:
        thr_obs = an[(s, "thr_obs")][iy][:, None, :]
        cons = {"own": (an[s]["TREFHT"][iy], an[(s, "thr_model")][iy][:, None, :]),
                "ERA5 margin": (an[s]["TREFHT"][iy], thr_obs),
                "amip": (an[(s, "obsclim")][iy] - B, thr_obs),
                "none": (an[(s, "obsclim")][iy], thr_obs)}
        for c, (a, t) in cons.items():
            n = run_onsets(a, t, md).sum(-1).mean()
            f = _event_days(a, t, md).sum(-1).mean()
            rows.append(dict(group=s, construction=c, HWN=n, HWF=f, HWN_ratio=n / era["HWN"], HWF_ratio=f / era["HWF"]))
    return pd.DataFrame(rows)


def reference_decomposition(cfg, obs, ref: xr.Dataset, compat: pd.DataFrame, tab: pd.DataFrame,
                            fits: pd.DataFrame, ridge: str = "ridge_eddy") -> pd.DataFrame:
    """The 2012 study's bridge 2 on the coupled runs, on the 2012 onset window of the definition: ensemble-mean
    onset-phase T2m error against ERA5 = a x (ridge error) / 10 + b x (pre-onset EF error) / 0.1 + residual (a, b:
    pooled ``within`` fit of that window), with the T2m anomaly under three references. ``own`` (lead-dependent
    model climatology, drift removed), ``amip`` (own + D - B: the AMIP bias removed instead of the drift) and
    ``none`` (own + D). The ridge and EF parts stay on the own reference (in the 2012 study they do not change
    between ``amip`` and ``none``). Rows: 2012 per source and pooled, and the mean of the other overlap years."""
    eo = bridge_event_onset(cfg)
    if eo is None:
        return pd.DataFrame()
    coef = fits[(fits.group == "pooled") & (fits.spec == "within") & (fits.windows == "2012 onset window")
                & (fits.ridge_index == ridge)].iloc[0]
    i0, L = _mmdd_index(cfg, eo), cfg.bridge_onset_days
    Bw = float(np.nanmean(compat["TREFHT: AMIP - ERA5 (monthly clim)"].to_numpy(float)[i0:i0 + L]))
    rc = f"{ridge}_onset"
    w = tab[tab.onset == eo]
    years = _overlap_years(cfg, obs)
    rows = []
    for y in [cfg.target_year] + years:
        e = w[(w.group == "ERA5") & (w.year == y)]
        if e.empty:
            continue
        e = e.iloc[0]
        for g in list(cfg.sources) + ["pooled"]:
            m = w[(w.group.isin(cfg.sources) if g == "pooled" else w.group == g) & (w.year == y)]
            if m.empty:
                continue
            srcs = cfg.sources if g == "pooled" else [g]
            Dw = float(np.mean([np.nanmean(ref["drift_TREFHT"].sel(source=s, year=y).values[i0:i0 + L]) for s in srcs]))
            err_own = m.T_onset.mean() - e.T_onset
            dR, dEF = m[rc].mean() - e[rc], m.EF_pre.mean() - e.EF_pre
            rp, ep = coef.a * dR / 10.0, coef.b * dEF / 0.1
            for refname, shift in (("own", 0.0), ("amip", Dw - Bw), ("none", Dw)):
                err = err_own + shift
                rows.append(dict(year=y, group=g, reference=refname, D=Dw, B=Bw, error=err, ridge_error=dR,
                                 EF_error=dEF, ridge_part=rp, EF_part=ep, residual=err - rp - ep,
                                 ridge_share=rp / err if err else np.nan))
    out = pd.DataFrame(rows)
    other = (out[out.year != cfg.target_year].groupby(["group", "reference"], sort=False).mean(numeric_only=True)
             .reset_index().assign(year=-1))
    other["ridge_share"] = np.nan                     # a share of a mean error near zero means nothing
    out = pd.concat([out[out.year == cfg.target_year], other], ignore_index=True)
    out.insert(0, "years", np.where(out.year == cfg.target_year, str(cfg.target_year),
                                    f"{years[0]}-{years[-1]} without {cfg.target_year}, mean"))
    return out.drop(columns="year")


def plot_reference_test(cfg, drift: pd.DataFrame, dec: pd.DataFrame, labels: dict, *, hind_leads=None, title=None,
                        figsize=None):
    """(a) Definition-temperature drift of each source and the AMIP bias by lead week, the 2012 study's onset leads
    shaded (``hind_leads``: first, last lead day); (b) the coupled 2012 onset-phase error split into ridge part,
    EF part and residual under the three references (pooled sources), with the overlap-year mean as open markers."""
    fig, axes = _panel_grid(1, 2, figsize=figsize, sharex=False, dates=False, aspect=0.6)
    ax = axes[0, 0]
    t = drift[(drift.variable == "TREFHT") & drift.window.str.startswith("wk ")]
    wk = None
    for s in cfg.sources:
        r = t[t.source == s]
        wk = r.window.str[3:].astype(int).to_numpy()
        ax.plot(wk, r.D, "o-", color=COLORS[s], lw=_lw(2.0), ms=9 * _lw(1.0), mec="k", mew=_lw(0.8), zorder=3)
    b = t[t.source == cfg.sources[0]]
    ax.plot(wk, b.B, "D:", color="0.15", mfc="w", lw=_lw(2.5), ms=9 * _lw(1.0), mew=_lw(1.6), zorder=4)
    if hind_leads is not None:
        ax.axvspan((hind_leads[0] - 1) / 7 + 0.5, (hind_leads[1] - 1) / 7 + 1.5, color="#f2c14e", alpha=0.3, zorder=0)
    ax.set_xticks(wk)
    ax.set_xticklabels([f"wk {w}" if w % 2 else "" for w in wk])
    _style_panel(ax, cfg, f"(a) {temperature_name(cfg)}: model minus ERA5", "K", zero=True, dates=False,
                 xlabel="lead week (1 May starts)")
    ax = axes[0, 1]
    d = dec[dec.group == "pooled"]
    refs = ["own", "amip", "none"]
    parts = [("error", "k", "o"), ("ridge_part", "#7b3294", "s"), ("EF_part", "#4d9221", "^"),
             ("residual", "#e08214", "D")]
    x = np.arange(len(refs))
    for k, (col, c, mk) in enumerate(parts):
        off = (k - 1.5) * 0.17
        for target, mfc in ((True, c), (False, "w")):
            r = d[(d.years == str(cfg.target_year)) == target].set_index("reference").reindex(refs)
            ax.plot(x + off, r[col], mk, color=c, mfc=mfc, mec=c, ms=12 * _lw(1.0), mew=_lw(1.8), zorder=3)
    ax.set_xticks(x)
    ax.set_xticklabels(["own\n(drift removed)", "amip\n(AMIP bias removed)", "none\n(nothing removed)"])
    _style_panel(ax, cfg, "(b) Coupled 2012 onset-phase error, pooled", "K", zero=True, dates=False,
                 xlabel="T2m reference")
    handles = [_line(COLORS[s], f"{labels[s]} drift") for s in cfg.sources]
    handles.append(_line("0.15", "E3SM AMIP bias (2012 reference)", ls=":", lw=2.5))
    if hind_leads is not None:
        handles.append(_patch("#f2c14e", "2012 study onset leads", alpha=0.3))
    handles += [_marker(mk, c, n, ms=11) for (col, c, mk), n in
                zip(parts, ("error", "ridge part", "EF part", "residual"))]
    handles.append(_marker("o", "0.3", "overlap-year mean", mfc="w", ms=11))
    _shared_legend(fig, handles, title)
    return fig


# ---------------------------------------------------------------------------
# Workflow: cached products
# ---------------------------------------------------------------------------
def _definition_stamp(cfg) -> str:
    return "" if cfg.heatwave_definition == "CTM90" else f"|{cfg.heatwave_definition}"


def _input_stamp(cfg) -> str:
    """Identity of the regional series (``history_series_*.nc``) read with ``cfg``."""
    return cfg.stamp(*_INPUT_KEYS) + "|history_v1" + _definition_stamp(cfg)


class HeatwaveHistory:
    """Cached products of ``jupyter/s2s_heatwave_history`` (``history_*`` files in its data directory)."""

    def __init__(self, settings: HeatwaveHistorySettings, *, force_compute: bool = False, force_inputs: bool = False,
                 force_products=None):
        """``force_compute`` recomputes the products named in ``force_products`` (method names, e.g. ``("aspects",)``;
        None: every product), ``force_inputs`` re-reads the inputs and recomputes every product. Each product is
        forced at most once per instance, later calls read what that call saved."""
        self.cfg = settings
        self.force_products = None if force_products is None else set(force_products)
        unknown = (self.force_products or set()) - {n for n in dir(type(self)) if not n.startswith("_")}
        if unknown:
            raise ValueError(f"unknown force_products {sorted(unknown)}")
        self._forced = set()
        p = settings.paths
        sub = definition_subdirs(settings.heatwave_definition)
        self.data_dir, self.figure_dir = workflow_output_dirs(p.workflow_name, *sub,
                                                              output_root=p.diagnostic_output_root)
        print(f"[DEFINITION] {DEFINITION_LABELS[settings.heatwave_definition]}")
        self.force, self.force_inputs = force_compute or force_inputs, force_inputs
        self.input_stamp = _input_stamp(settings)
        self.stamp = settings.stamp(*_ANALYSIS_KEYS) + "|history_v1" + _definition_stamp(settings)
        print(f"[DATA] {self.data_dir}\n[FIGURE] {self.figure_dir}")

    def _force(self, name: str, key: str | None = None) -> bool:
        """Whether to recompute product ``name`` (cache file ``key``, default ``name``) in this call."""
        key = key or name
        if key in self._forced or not self.force:
            return False
        if self.force_inputs or self.force_products is None or name in self.force_products:
            self._forced.add(key)
            return True
        return False

    # inputs ------------------------------------------------------------------
    def model(self) -> dict:
        if not hasattr(self, "_model"):
            p = self.cfg.paths
            self._model = {s: add_ef(cached_dataset(self.data_dir / f"history_series_{s}.nc",
                                                    lambda s=s: read_model(self.cfg, s, p.land_support_dir),
                                                    self.input_stamp, force=self.force_inputs))
                           for s in self.cfg.sources}
        return self._model

    def obs(self) -> xr.Dataset:
        if not hasattr(self, "_obs"):
            p = self.cfg.paths
            self._obs = add_ef(cached_dataset(self.data_dir / "history_series_obs.nc",
                                              lambda: read_observations(self.cfg, p.observation_root, p.land_support_dir),
                                              self.input_stamp, force=self.force_inputs))
        return self._obs

    # products ----------------------------------------------------------------
    def reference(self) -> xr.Dataset:
        if not hasattr(self, "_ref"):
            self._ref = cached_dataset(self.data_dir / "history_reference.nc",
                                       lambda: build_reference(self.cfg, self.model(), self.obs()), self.stamp,
                                       force=self._force("reference"))
        return self._ref

    def anomalies(self) -> dict:
        if not hasattr(self, "_an"):
            self._an = anomalies(self.cfg, self.model(), self.obs(), self.reference())
        return self._an

    def anomalies_eddy(self) -> dict:
        """``anomalies`` with the map-box mean and eddy-ridge Z500 (``add_eddy_anomalies``; reads ``domain``)."""
        if not hasattr(self, "_an_eddy"):
            self._an_eddy = add_eddy_anomalies(self.cfg, self.anomalies(), self.domain())
        return self._an_eddy

    @property
    def event_stamp(self) -> str:
        """Stamp of the event products (events, representation, composites): they carry the eddy ridge."""
        gap = int(getattr(self.cfg, "onset_gap_merge", 0))   # 0 (CTX90) keeps the stamps of the saved products
        return self.stamp + self.cfg.stamp("map_box") + "|eddy1|ref2" + (f"|gap{gap}" if gap else "")

    @property
    def product_stamp(self) -> str:
        """Stamp of the products built from the event table with the primary threshold reference only."""
        return self.event_stamp + f"|thr={PRIMARY_THRESHOLD}"

    def coverage(self) -> pd.DataFrame:
        rows = []
        for s, ds in self.model().items():
            for v in ds.data_vars:
                ok = np.isfinite(ds[v].values).any(-1)
                rows.append(dict(source=s, variable=v, members_with_data=int(ok.sum()),
                                 years_with_data=int(ok.any(1).sum()), members_per_year=f"{ok.sum(1).min()}-{ok.sum(1).max()}"))
        return pd.DataFrame(rows)

    def events(self) -> pd.DataFrame:
        """Every regional event (``event_table``) with ``event_mean_anomaly`` (``add_event_mean``) and the onset
        flags (``add_onset_flags``)."""
        ev = cached_table(self.data_dir / "history_events.csv",
                          lambda: event_table(self.cfg, self.model(), self.obs(), self.anomalies_eddy()),
                          self.event_stamp,
                          force=self._force("events"))
        return add_onset_flags(self.cfg, add_event_mean(self.cfg, ev, self.anomalies()), self.anomalies())

    def events_gap(self, gap_days: int = 1) -> pd.DataFrame:
        """The event table with cool spells of at most ``gap_days`` bridged (the onset robustness variant):
        ``history_events_gap<gap_days>.csv``, with the same derived columns as ``events``."""
        import dataclasses
        cfg = dataclasses.replace(self.cfg, onset_gap_merge=int(gap_days))
        ev = cached_table(self.data_dir / f"history_events_gap{int(gap_days)}.csv",
                          lambda: event_table(cfg, self.model(), self.obs(), self.anomalies_eddy()),
                          self.stamp + self.cfg.stamp("map_box") + f"|eddy1|ref2|gap{int(gap_days)}",
                          force=self._force("events_gap"))
        return add_onset_flags(cfg, add_event_mean(cfg, ev, self.anomalies()), self.anomalies())

    def onset_variants(self) -> dict:
        """{variant: events} of the onset robustness check (``onset_variant_events``)."""
        return onset_variant_events(self.cfg, self.events(), self.events_gap(1))

    @property
    def onset_stamp(self) -> str:
        """Stamp of the products built on the onset sample."""
        return self.product_stamp + self.cfg.stamp("onset_isolation_days", "onset_sample") + "|onset1"

    def onset_robustness(self, metrics, name: str) -> pd.DataFrame:
        """``onset_robustness`` of ``metrics`` (``REP_METRICS`` columns): ``history_onset_robustness_<name>.csv``."""
        f = f"history_onset_robustness_{name}.csv"
        return cached_table(self.data_dir / f,
                            lambda: onset_robustness(self.cfg, self.onset_variants(), self.series(), metrics),
                            self.onset_stamp + "|" + ",".join(metrics), force=self._force("onset_robustness", f))

    def events_obs_height(self) -> pd.DataFrame:
        """Model events on the own climatology plus ERA5's threshold height (``obs_height``, notebook 01's threshold
        comparison only; ``history_events_obs_height.csv``), kept apart so the main event table is unchanged."""
        ev = cached_table(self.data_dir / "history_events_obs_height.csv",
                          lambda: event_table(self.cfg, self.model(), self.obs(), self.anomalies_eddy(),
                                              modes=("obs_height",), include_era5=False),
                          self.event_stamp + "|obsheight1", force=self._force("events_obs_height"))
        return add_event_mean(self.cfg, ev, self.anomalies())

    def series(self) -> pd.DataFrame:
        return series_table(self.cfg, self.model(), self.obs())

    def representation(self, years=None) -> pd.DataFrame:
        name = "history_representation.csv" if years is None else "history_representation_subset.csv"
        stamp = self.product_stamp + (f"|years={list(years)}" if years is not None else "")
        return cached_table(self.data_dir / name,
                            lambda: representation_summary(self.events(), self.series(), self.cfg, years), stamp,
                            force=self._force("representation", name))

    def aspects(self) -> pd.DataFrame:
        """The five aspects per season (``heatwave_aspects``)."""
        return cached_table(self.data_dir / "history_aspects.csv",
                            lambda: heatwave_aspects(self.cfg, self.events(), self.series(), self.anomalies()),
                            self.product_stamp + "|aspects1", force=self._force("aspects"))

    def aspect(self, name: str) -> pd.DataFrame:
        """Summary of one aspect (``ASPECTS`` key, e.g. ``"HWN"``) against ERA5: ``history_aspect_<name>.csv``."""
        if name not in ASPECTS:
            raise ValueError(f"unknown aspect {name!r}; one of {list(ASPECTS)}")
        f = f"history_aspect_{name}.csv"
        return cached_table(self.data_dir / f, lambda: aspect_summary(self.aspects(), self.cfg, aspects=(name,)),
                            self.product_stamp + "|aspects1", force=self._force("aspect", f))

    def event_metric(self, name: str) -> pd.DataFrame:
        """Summary of one event metric (``EVENT_METRICS`` key, e.g. ``"onset_warming"``) against ERA5:
        ``history_metric_<name>.csv``."""
        if name not in EVENT_METRICS:
            raise ValueError(f"unknown event metric {name!r}; one of {list(EVENT_METRICS)}")
        f, cols = f"history_metric_{name}.csv", [c for c, _ in EVENT_METRICS[name][1]]
        if name in ONSET_EVENT_METRICS:                                    # Part 2: the onset sample
            return cached_table(self.data_dir / f,
                                lambda: representation_summary(onset_sample(self.events(), self.cfg), self.series(),
                                                               self.cfg, metrics=cols),
                                self.onset_stamp, force=self._force("event_metric", f))
        return cached_table(self.data_dir / f,
                            lambda: representation_summary(self.events(), self.series(), self.cfg, metrics=cols),
                            self.product_stamp, force=self._force("event_metric", f))

    def onset_pf(self) -> pd.DataFrame:
        """``phase_fluxes`` of the onset sample (``onset_sample``)."""
        pf = self.phase_fluxes()
        keys = ["group", "threshold", "year", "member", "onset_index"]
        return pf.merge(onset_sample(self.events(), self.cfg)[keys], on=keys)

    def phase_fluxes(self) -> pd.DataFrame:
        """ERA5 and model-threshold member events with the pre / onset / post fluxes (``phase_fluxes``)."""
        return cached_table(self.data_dir / "history_events_phase_fluxes.csv",
                            lambda: phase_fluxes(self.cfg, self.events(), self.model(), self.obs(), self.anomalies()),
                            self.event_stamp + "|phase1", force=self._force("phase_fluxes"))

    def calendar_matched(self) -> tuple[pd.DataFrame, pd.DataFrame]:
        """Model against ERA5 events, as they are and reweighted to ERA5's onset calendar, and the onset-bin
        distributions (``calendar_matched_summary``, ``onset_distribution``), on the onset sample."""
        pf = self.onset_pf()
        summ = cached_table(self.data_dir / "history_calendar_matched.csv",
                            lambda: calendar_matched_summary(self.cfg, pf), self.onset_stamp + "|calmatch1",
                            force=self._force("calendar_matched"))
        return summ, onset_distribution(self.cfg, pf)

    def composites(self) -> xr.Dataset:
        """``composites`` of the onset sample (``onset_sample``): ``history_composites.nc``."""
        return cached_dataset(self.data_dir / "history_composites.nc",
                              lambda: composites(self.cfg, onset_sample(self.events(), self.cfg),
                                                 self.anomalies_eddy()),
                              self.onset_stamp, force=self._force("composites"))

    def soil_composites(self) -> tuple[xr.Dataset, pd.DataFrame]:
        """``soil_composites`` (history_soil_composites.nc, history_soil_preonset.csv): 0-100 cm (root-zone proxy)
        and 0-10 cm soil water around the onset, full and common samples, of the onset sample."""
        from util.heatwave_member_fields import MemberFields
        mf = MemberFields(self)
        stamp = self.onset_stamp + mf.land_stamp + "|soil1"
        if not hasattr(self, "_soil"):
            build = lambda: soil_composites(self.cfg, onset_sample(self.events(), self.cfg),
                                            soil_series(self.model(), self.obs(), mf.land()))
            force = self._force("soil_composites")
            path, tpath = self.data_dir / "history_soil_composites.nc", self.data_dir / "history_soil_preonset.csv"
            box = {}
            ds = cached_dataset(path, lambda: box.setdefault("r", build())[0], stamp, force=force)
            tab = cached_table(tpath, lambda: (box["r"] if "r" in box else build())[1], stamp,
                               force=force or "r" in box)
            self._soil = (ds, tab)
        return self._soil

    def soil_summary(self) -> pd.DataFrame:
        return soil_summary(self.cfg, self.soil_composites()[1])

    def probability_skill(self) -> pd.DataFrame:
        return cached_table(self.data_dir / "history_probability_skill.csv",
                            lambda: probability_skill(self.cfg, self.model(), self.obs(), self.anomalies()),
                            self.stamp + f"|thr={PRIMARY_THRESHOLD}", force=self._force("probability_skill"))

    def activity_skill(self) -> pd.DataFrame:
        """Skill across aggregation levels (``activity_skill``)."""
        return cached_table(self.data_dir / "history_activity_skill.csv",
                            lambda: activity_skill(self.cfg, self.model(), self.anomalies()),
                            self.stamp + f"|activity1|thr={PRIMARY_THRESHOLD}",
                            force=self._force("activity_skill"))

    # method and seasonal verification target (util/heatwave_method.py) ---------
    @property
    def method_stamp(self) -> str:
        return (self.stamp + self.cfg.stamp("method_years", "method_percentiles", "method_min_days", "method_definitions")
                + "|method1")

    def detection_examples(self, member: int = 0) -> pd.DataFrame:
        """The detection step by step on the ERA5 ``method_years`` and on ``member`` of every source in the target
        year (``heatwave_method.detection_examples``): ``history_method_detection.csv``."""
        from util import heatwave_method as M
        return cached_table(self.data_dir / "history_method_detection.csv",
                            lambda: M.detection_examples(self.cfg, self.model(), self.obs(), self.reference(),
                                                         self.cfg.method_years, member),
                            self.method_stamp + f"|member={member}", force=self._force("detection_examples"))

    def definition_temperature(self, definition: str) -> tuple[dict, np.ndarray]:
        """Raw daily temperature of a heat wave definition, ({source: (year, member, day)}, (year, day)): this
        instance's series, else that definition's series cache when current, else a temperature-only cache
        (``history_tseries_<definition>_*.nc`` here)."""
        from dataclasses import replace
        cfg, p = self.cfg, self.cfg.paths
        if definition == cfg.heatwave_definition:
            return {s: d["TREFHT"].values for s, d in self.model().items()}, self.obs()["TREFHT"].values
        cd = replace(cfg, heatwave_definition=definition)
        full_dir, _ = workflow_output_dirs(p.workflow_name, *definition_subdirs(definition),
                                           output_root=p.diagnostic_output_root)
        ct = replace(cd, variables=("TREFHT",))

        def read(name, build):
            f = Path(full_dir) / f"history_series_{name}.nc"
            if f.exists() and not self.force_inputs:
                with xr.open_dataset(f) as ds:
                    if ds.attrs.get("stamp") == _input_stamp(cd):
                        print(f"[READ] {f} (TREFHT)")
                        return ds["TREFHT"].values
            return cached_dataset(self.data_dir / f"history_tseries_{definition}_{name}.nc", build, _input_stamp(ct),
                                  force=self.force_inputs)["TREFHT"].values

        model = {s: read(s, lambda s=s: read_model(ct, s, p.land_support_dir)) for s in cfg.sources}
        return model, read("obs", lambda: read_observations(ct, p.observation_root, p.land_support_dir))

    def criteria_seasons(self) -> pd.DataFrame:
        """HWN and HWF per season under the main event rules and each one-at-a-time change
        (``heatwave_method.criteria_seasons``): ``history_method_criteria_seasons.csv``."""
        from util import heatwave_method as M

        def build():
            defs = dict.fromkeys(v["definition"] for v in M.criteria_variants(self.cfg))
            return M.criteria_seasons(self.cfg, {d: self.definition_temperature(d) for d in defs})

        return cached_table(self.data_dir / "history_method_criteria_seasons.csv", build, self.method_stamp,
                            force=self._force("criteria_seasons"))

    def criteria_summary(self) -> pd.DataFrame:
        """Seasonal statistics, their skill and the target year under each rule (``heatwave_method.criteria_summary``):
        ``history_method_criteria.csv``."""
        from util import heatwave_method as M
        return cached_table(self.data_dir / "history_method_criteria.csv",
                            lambda: M.criteria_summary(self.cfg, self.criteria_seasons()), self.method_stamp,
                            force=self._force("criteria_summary"))

    def threshold_choice(self) -> pd.DataFrame:
        """The five aspects on the three threshold references (``heatwave_method.threshold_choice``), the basis of the
        decision in notebook 01: ``history_method_threshold_choice.csv``."""
        from util import heatwave_method as M
        return cached_table(self.data_dir / "history_method_threshold_choice.csv",
                            lambda: M.threshold_choice(self.cfg, pd.concat([self.events(), self.events_obs_height()],
                                                                           ignore_index=True),
                                                       self.series(), self.anomalies()),
                            self.event_stamp + "|aspects1|thrchoice2", force=self._force("threshold_choice"))

    def seasonal_rank(self) -> pd.DataFrame:
        """Every year's ensemble HWN / HWF against ERA5 (``heatwave_method.seasonal_rank``, from the aspects):
        ``history_seasonal_rank.csv``."""
        from util import heatwave_method as M
        return cached_table(self.data_dir / "history_seasonal_rank.csv",
                            lambda: M.seasonal_rank(self.cfg, self.aspects()), self.event_stamp + "|aspects1|seasonal1",
                            force=self._force("seasonal_rank"))

    def seasonal_skill(self) -> pd.DataFrame:
        """Skill of the ensemble HWN / HWF over the years (``heatwave_method.seasonal_skill``, from the aspects):
        ``history_seasonal_skill.csv``."""
        from util import heatwave_method as M
        return cached_table(self.data_dir / "history_seasonal_skill.csv",
                            lambda: M.seasonal_skill(self.cfg, self.aspects()), self.event_stamp + "|aspects1|seasonal1",
                            force=self._force("seasonal_skill"))

    def event_skill(self) -> pd.DataFrame:
        return cached_table(self.data_dir / "history_event_skill.csv",
                            lambda: event_skill(self.cfg, self.model(), self.events(), self.anomalies()), self.stamp,
                            force=self._force("event_skill"))

    def onset_forecast(self) -> pd.DataFrame:
        """``onset_forecast`` (history_onset_forecast.csv): every member at every observed onset, +-W windows."""
        return cached_table(self.data_dir / "history_onset_forecast.csv",
                            lambda: onset_forecast(self.cfg, self.model(), self.events(), self.anomalies()),
                            self.event_stamp + self.cfg.stamp("onset_windows") + "|onsetfc1",
                            force=self._force("onset_forecast"))

    def _grid_inputs(self) -> tuple[dict, xr.Dataset, np.ndarray]:
        """Gridded model temperature, ERA5 / ERA5-Land inputs and the region index (``history_grid_*.nc``)."""
        if not hasattr(self, "_grid_in"):
            from util import heatwave_grid_skill as G
            model = self._model_grids()
            obs = self._obs_grid()
            self._grid_in = model, obs, G.region_grid(obs.lat.values, obs.lon.values)
        return self._grid_in

    def _model_grids(self) -> dict:
        """Gridded daily model temperature of the map box per source (``history_grid_T_<source>.nc``)."""
        if not hasattr(self, "_grid_model"):
            from util import heatwave_grid_skill as G
            cfg = self.cfg
            istamp = self.input_stamp + cfg.stamp("map_box") + G._INPUT_VERSION
            self._grid_model = {s: cached_dataset(self.data_dir / f"history_grid_T_{s}.nc",
                                                  lambda s=s: G.read_model_grid(cfg, s), istamp,
                                                  force=self.force_inputs) for s in cfg.sources}
        return self._grid_model

    def _obs_grid(self) -> xr.Dataset:
        """ERA5 / ERA5-Land gridded inputs of the map box alone (``history_grid_obs.nc``), without the model grids."""
        if not hasattr(self, "_grid_obs"):
            from util import heatwave_grid_skill as G
            cfg, p = self.cfg, self.cfg.paths
            istamp = self.input_stamp + cfg.stamp("map_box") + G._INPUT_VERSION
            self._grid_obs = cached_dataset(self.data_dir / "history_grid_obs.nc",
                                            lambda: G.read_obs_grid(cfg, p.observation_root), istamp,
                                            force=self.force_inputs)
        return self._grid_obs

    def event_maps(self, year: int | None = None) -> xr.Dataset:
        """Tmax anomaly and local exceedance of ERA5 and every source at the peak day of every counted ERA5 event of
        ``year`` (default the target year; ``heatwave_method.event_peak_maps``): ``history_method_event_maps.nc``
        (other years ``history_method_event_maps_<year>.nc``)."""
        from util import heatwave_method as M
        year = int(self.cfg.target_year if year is None else year)
        name = "history_method_event_maps" + ("" if year == int(self.cfg.target_year) else f"_{year}") + ".nc"
        return cached_dataset(self.data_dir / name,
                              lambda: M.event_peak_maps(self.cfg, self.events(), self._obs_grid(),
                                                        self.local_reference(), self._model_grids(), year),
                              self.local_stamp + self.event_stamp + f"|evmaps2|{year}",
                              force=self._force("event_maps", name))

    def event_composites(self) -> xr.Dataset:
        """Peak-day Tmax anomaly and local exceedance composited over each system's own heat waves
        (``heatwave_method.event_composite_maps``): ``history_method_event_composites.nc``."""
        from util import heatwave_method as M
        return cached_dataset(self.data_dir / "history_method_event_composites.nc",
                              lambda: M.event_composite_maps(self.cfg, self.events(), self._obs_grid(),
                                                             self.local_reference(), self._model_grids()),
                              self.local_stamp + self.event_stamp + "|evcomp2", force=self._force("event_composites"))

    def hot_day_composites(self) -> xr.Dataset:
        """Tmax anomaly and local exceedance composited over each system's central-U.S. hot days
        (``heatwave_method.hot_day_composite_maps``): ``history_method_hot_day_composites.nc``."""
        from util import heatwave_method as M
        return cached_dataset(self.data_dir / "history_method_hot_day_composites.nc",
                              lambda: M.hot_day_composite_maps(self.cfg, self.anomalies(), self._obs_grid(),
                                                               self.local_reference(), self._model_grids()),
                              self.local_stamp + "|hdcomp1", force=self._force("hot_day_composites"))

    def grid_coupling(self) -> xr.Dataset:
        """ERA5 and model (member and member-mean) land-atmosphere coupling per cell, June-July
        (``util.heatwave_grid_skill.grid_coupling``); the model fluxes (``history_grid_flux_<source>.nc``) are read
        only to rebuild it."""
        from util import heatwave_grid_skill as G
        cfg = self.cfg
        istamp = self.input_stamp + cfg.stamp("map_box") + G._INPUT_VERSION + f"|{'-'.join(G.COUPLING_SEASON)}"

        def build():
            model, obs, regions = self._grid_inputs()
            flux = {s: cached_dataset(self.data_dir / f"history_grid_flux_{s}.nc",
                                      lambda s=s: G.read_model_flux_grid(cfg, s), istamp, force=self.force_inputs)
                    for s in cfg.sources}
            return G.grid_coupling(cfg, obs, model, flux, regions)

        return cached_dataset(self.data_dir / "history_grid_coupling.nc", build,
                              self.stamp + cfg.stamp("map_box") + G._GRID_VERSION + f"|{'-'.join(G.COUPLING_SEASON)}",
                              force=self._force("grid_coupling"))

    def grid_skill(self) -> xr.Dataset:
        """Per-cell June-July skill over the CONUS climate regions (``util.heatwave_grid_skill.grid_skill``)."""
        from util import heatwave_grid_skill as G

        def build():
            model, obs, regions = self._grid_inputs()
            return G.grid_skill(self.cfg, model, obs, regions, self.local_reference())

        return cached_dataset(self.data_dir / "history_grid_skill.nc", build,
                              self.stamp + self.cfg.stamp("map_box") + G._GRID_VERSION, force=self._force("grid_skill"))

    # local (grid-point) heat waves ---------------------------------------------
    @property
    def local_stamp(self) -> str:
        from util import heatwave_local as L
        return self.stamp + self.cfg.stamp("map_box") + L._VERSION

    def central_grid(self) -> np.ndarray:
        """The central-US land mask (``region``) on the map grid: the cells of the regional mean."""
        _, obs, _ = self._grid_inputs()
        return region_masks([self.cfg.region], obs.lat.values, obs.lon.values,
                            land_support_dir=self.cfg.paths.land_support_dir).isel(region=0).values

    def local_reference(self) -> xr.Dataset:
        """Per-cell LOYO climatology and threshold of ERA5 and every source (``heatwave_local.local_reference``),
        shared by the local heat waves and ``grid_skill``: ``history_local_reference.nc``."""
        from util import heatwave_local as L
        if not hasattr(self, "_local_ref"):
            def build():
                model, obs, regions = self._grid_inputs()
                return L.local_reference(self.cfg, model, obs, regions, self.central_grid())
            self._local_ref = cached_dataset(self.data_dir / "history_local_reference.nc", build, self.local_stamp,
                                             force=self._force("local_reference"))
        return self._local_ref

    def local(self) -> dict:
        """Local heat waves per group, ERA5 and every source with its own threshold (``heatwave_local.local_group``):
        ``history_local_<group>.nc``."""
        from util import heatwave_local as L
        if not hasattr(self, "_local"):
            ref = self.local_reference()
            out = {}
            for g in ("ERA5",) + tuple(self.cfg.sources):
                def build(g=g):
                    model, obs, _ = self._grid_inputs()
                    t, c, h, members = L.group_inputs(model, obs, ref, g)
                    print(f"[COMPUTE] {g}: local heat waves on {t.shape[-1]} cells", flush=True)
                    return L.local_group(self.cfg, t, c, h, obs.year.values, members)
                out[g] = cached_dataset(self.data_dir / f"history_local_{g}.nc", build, self.local_stamp,
                                        force=self._force("local", g))
            self._local = out
        return self._local

    def local_coverage(self) -> pd.DataFrame:
        """Daily central-US heat-wave and onset coverage per season (``heatwave_local.coverage_table``):
        ``history_local_coverage.csv``."""
        from util import heatwave_local as L
        return cached_table(self.data_dir / "history_local_coverage.csv",
                            lambda: L.coverage_table(self.cfg, self.local(), self.local_reference()),
                            self.local_stamp, force=self._force("local_coverage"))

    def local_indices(self) -> pd.DataFrame:
        """Central-US seasonal local indices per season (``heatwave_local.central_indices``):
        ``history_local_indices.csv``."""
        from util import heatwave_local as L
        return cached_table(self.data_dir / "history_local_indices.csv",
                            lambda: L.central_indices(self.cfg, self.local(), self.local_reference(),
                                                      self.local_coverage()),
                            self.local_stamp, force=self._force("local_indices"))

    def local_seasons(self) -> pd.DataFrame:
        """The regional aspects (ERA5; model threshold) joined with the central-US local indices, per season."""
        asp = self.aspects()
        asp = asp[(asp.group == "ERA5") | (asp.threshold == "model")]
        return asp.merge(self.local_indices(), on=["group", "threshold", "year", "member"], how="left")

    def local_seasonal_skill(self) -> pd.DataFrame:
        """Skill of the central-US local indices with the regional HWN / HWF beside them
        (``heatwave_method.seasonal_skill``; ERA5 LOYO reference): ``history_local_seasonal_skill.csv``."""
        from util import heatwave_local as L
        from util import heatwave_method as M
        stats = ("HWF", "HWN") + tuple(L.CENTRAL_INDICES)
        return cached_table(self.data_dir / "history_local_seasonal_skill.csv",
                            lambda: M.seasonal_skill(self.cfg, self.local_seasons(), stats),
                            self.local_stamp + self.event_stamp + "|aspects1|seasonal1",
                            force=self._force("local_seasonal_skill"))

    def local_seasonal_rank(self) -> pd.DataFrame:
        """Every year's ensemble central-US local indices against ERA5 (``heatwave_method.seasonal_rank``):
        ``history_local_seasonal_rank.csv``."""
        from util import heatwave_local as L
        from util import heatwave_method as M
        return cached_table(self.data_dir / "history_local_seasonal_rank.csv",
                            lambda: M.seasonal_rank(self.cfg, self.local_seasons(), tuple(L.CENTRAL_INDICES)),
                            self.local_stamp + self.event_stamp + "|aspects1|seasonal1",
                            force=self._force("local_seasonal_rank"))

    def local_cell_skill(self) -> xr.Dataset:
        """Per-cell skill of the local HWF / HWN (``heatwave_local.cell_skill``): ``history_local_cell_skill.nc``."""
        from util import heatwave_local as L
        return cached_dataset(self.data_dir / "history_local_cell_skill.nc",
                              lambda: L.cell_skill(self.cfg, self.local()), self.local_stamp,
                              force=self._force("local_cell_skill"))

    def local_climatology(self) -> xr.Dataset:
        """``heatwave_local.climatology`` (history_local_climatology.nc)."""
        from util import heatwave_local as L
        return cached_dataset(self.data_dir / "history_local_climatology.nc", lambda: L.climatology(self.local()),
                              self.local_stamp + "|clim1", force=self._force("local_climatology"))

    def local_coverage_composite(self) -> xr.Dataset:
        """``heatwave_local.coverage_composite`` (history_local_coverage_composite.nc)."""
        from util import heatwave_local as L
        return cached_dataset(self.data_dir / "history_local_coverage_composite.nc",
                              lambda: L.coverage_composite(self.cfg, self.local_coverage(), self.events()),
                              self.local_stamp + self.event_stamp + "|covcomp1",
                              force=self._force("local_coverage_composite"))

    def local_lags(self) -> xr.Dataset:
        """Local onset lag and participation of every cell for every regional event (``heatwave_local.onset_lags``):
        ``history_local_lags.nc``."""
        from util import heatwave_local as L
        return cached_dataset(self.data_dir / "history_local_lags.nc",
                              lambda: L.onset_lags(self.cfg, self.local(), self.events()),
                              self.local_stamp + self.event_stamp + self.cfg.stamp("local_lag_window"),
                              force=self._force("local_lags"))

    def onset_evolution(self) -> xr.Dataset:
        """The spatial evolution of every regional event around its onset (``heatwave_local.onset_evolution``:
        overlap-rule lags, onset-aligned area, track, timing and maps): ``history_onset_evolution.nc``. Holds every
        event; select the onset sample with ``heatwave_local.evolution_select``."""
        from util import heatwave_local as L
        if not hasattr(self, "_evolution"):
            def build():
                model, obs, _ = self._grid_inputs()
                ref = self.local_reference()
                return L.onset_evolution(self.cfg, self.local(), ref, self.events(),
                                         lambda g: L.group_inputs(model, obs, ref, g))
            self._evolution = cached_dataset(self.data_dir / "history_onset_evolution.nc", build,
                                             self.local_stamp + self.event_stamp + self.cfg.stamp("composite_lags")
                                             + L._EVOLUTION_VERSION, force=self._force("onset_evolution"))
        return self._evolution

    # bridge ------------------------------------------------------------------
    def domain(self) -> dict:
        """Map-box mean Z500 per source and ERA5 (``history_z500dom_*.nc``)."""
        if not hasattr(self, "_dom"):
            stamp = self.input_stamp + self.cfg.stamp("map_box")
            p = self.cfg.paths
            out = {s: cached_dataset(self.data_dir / f"history_z500dom_{s}.nc",
                                     lambda s=s: read_domain_z500(self.cfg, s).to_dataset(), stamp,
                                     force=self.force_inputs).Z500_dom for s in self.cfg.sources}
            out["ERA5"] = cached_dataset(self.data_dir / "history_z500dom_obs.nc",
                                         lambda: read_domain_z500(self.cfg, None, p.observation_root).to_dataset(),
                                         stamp, force=self.force_inputs).Z500_dom
            self._dom = out
        return self._dom

    def bridge_table(self) -> pd.DataFrame:
        stamp = self.stamp + self.cfg.stamp(*_BRIDGE_KEYS) + "|bridge1"
        return cached_table(self.data_dir / "history_bridge_members.csv",
                            lambda: bridge_table(self.cfg, self.model(), self.obs(), self.anomalies(), self.domain()),
                            stamp, force=self._force("bridge_table"))

    def bridge_fits(self) -> pd.DataFrame:
        stamp = self.stamp + self.cfg.stamp(*_BRIDGE_KEYS) + "|bridge1"
        return cached_table(self.data_dir / "history_bridge_coefficients.csv",
                            lambda: bridge_fits(self.cfg, self.bridge_table()), stamp, force=self._force("bridge_fits"))

    def land(self) -> dict:
        """Land and surface-energy series (root-zone soil water, radiation; ``heatwave_member_fields``), cached."""
        from util.heatwave_member_fields import MemberFields
        return MemberFields(self).land()

    def absolute_climatology(self) -> pd.DataFrame:
        """``history_absolute_climatology.csv``: absolute EF, LH, SH and root-zone water (mean and SD across years) at
        selected dates (``heatwave_member_fields.absolute_climatology``)."""
        from util import heatwave_member_fields as MF
        mf = MF.MemberFields(self)
        return cached_table(self.data_dir / "history_absolute_climatology.csv",
                            lambda: MF.absolute_climatology(self.cfg, self.model(), self.obs(), mf.land()),
                            self.stamp + "|" + mf.land_stamp + "|absclim1", force=self._force("absolute_climatology"))

    def compatibility(self) -> pd.DataFrame:
        p = self.cfg.paths
        return cached_table(self.data_dir / "history_compatibility.csv",
                            lambda: compatibility(self.cfg, self.model(), self.obs(), observation_root=p.observation_root,
                                                  amip_root=p.amip_root, land_support_dir=p.land_support_dir),
                            self.stamp + self.cfg.stamp("compat_years", "amip_cases") + "|compat2", force=self._force("compatibility"))


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def lead_label(day: int) -> str:
    """Lead of forecast day ``day`` (1 = the start day) in weeks: week 1 is days 1-7 ("wk 1")."""
    from util.fcst_init_plotting import lead_label as _weeks
    return _weeks(day, 1)


def _date_ticks(ax, cfg, every=("05-01", "05-16", "06-01", "06-16", "07-01", "07-16", "07-31"), lead=True):
    """Calendar-date ticks; with ``lead`` a second, lighter row below them gives the lead week of the 1 May start
    (``lead_label``: days 1-7 are week 1). The lead row is drawn only where the date labels are shown (not on inner panels of
    shared axes): enable ``labelbottom`` before calling this."""
    fig = ax.get_figure(root=True)       # the whole figure, also for a block of a composed one
    width_pt = ax.get_position().width * fig.get_figwidth() * 72 * 0.85
    size_pt = ax.xaxis.get_ticklabels()[0].get_fontsize() if ax.xaxis.get_ticklabels() else plt.rcParams["xtick.labelsize"]
    if isinstance(size_pt, str):
        size_pt = 10.0
    if len(every) * 6.5 * 0.6 * float(size_pt) > width_pt:     # labels would collide: first of each month
        every = tuple(dict.fromkeys([d for d in every if d.endswith("-01")] + [every[-1]]))
    days = [_mmdd_index(cfg, d) + 1 for d in every]
    ax.set_xticks(days)
    ax.set_xticklabels([pd.Timestamp(f"{_REF_YEAR}-{d}").strftime("%-d %b") for d in every])
    if not lead or not ax.xaxis.get_tick_params().get("labelbottom", True):
        return
    from util.fcst_init_plotting import fs
    size = ax.xaxis.get_ticklabels()[0].get_fontsize() if ax.xaxis.get_ticklabels() else fs("tick")
    sec = ax.secondary_xaxis("bottom")
    sec.set_xticks(days, labels=[f"({lead_label(k)})" for k in days])
    sec.tick_params(length=0, pad=size * 1.25 + 4, labelsize=size * 0.9, labelcolor="0.4")
    sec.spines["bottom"].set_visible(False)
    ax.set_xlabel(" ", fontsize=size * 0.9, labelpad=size * 0.6)    # holds the lead-week row's space in the layout


TEMPERATURE_NAMES = {"CTX90": "Tmax", "CTM90": "daily-mean T2m", "CTN90": "Tmin"}
DRIFT_VARIABLES = {"TREFHT": None, "Z500": "ridge-box Z500 (m)", "EF": "evaporative fraction",
                   "PRECT": "precipitation (mm/day)", "SOILWATER_10CM": "0-10 cm soil water (kg m-2)"}


def temperature_name(cfg) -> str:
    """Short name of the definition temperature (the ``TREFHT`` series of the products)."""
    return TEMPERATURE_NAMES[cfg.heatwave_definition]


_HALF_MONTHS = ("05-01", "05-16", "06-01", "06-16", "07-01", "07-16", "07-31")
PANEL_ASPECT = 1 / 3    # panel box height / width of the reference figures (1:3)
PANEL_WIDTH = 8.0       # panel box width (inches), independent of the font size


def _lw(width: float) -> float:
    """Line width that grows with the base font size (``width`` at 18 pt)."""
    from util import fcst_init_plotting as P
    return width * P.FONT_SIZE / 18.0


def _panel_grid(nrow: int, ncol: int, *, figsize=None, sharex=True, sharey=False, aspect=None, panel_width=None,
                dates=True, legend=True, width_ratios=None, height_ratios=None):
    """Figure and axes for ``nrow`` x ``ncol`` panels of ``panel_width`` (default ``PANEL_WIDTH``) x ``aspect``
    (height / width, default ``PANEL_ASPECT``), constrained layout: the style of every heat-wave figure. The figure is
    the panels plus room for the text at the current font size, so ``FONTZ`` changes the text, not the panels.
    ``dates``: the x axis carries the date and lead-day rows (else one x label); ``legend``: room for one shared
    legend row below (``_shared_legend``); ``width_ratios`` / ``height_ratios`` share the same total size."""
    from util.fcst_init_plotting import fs
    pt = 1 / 72
    pw = PANEL_WIDTH if panel_width is None else panel_width
    ph = pw * (PANEL_ASPECT if aspect is None else aspect)
    left = (fs("tick") * 3.2 + fs("label") * 1.6) * pt           # y tick labels and unit label
    title = fs("title") * 1.7 * pt                                # panel title
    bottom = fs("tick") * (3.4 if dates else 1.4) * pt + (0 if dates else fs("label") * 1.8 * pt)
    leg = fs("legend") * 2.4 * pt + 0.15 if legend else 0.0     # one legend row with its box
    width = ncol * (pw + left) + 0.25 * (ncol - 1) + 0.2
    height = nrow * (ph + title) + 0.12 * (nrow - 1) + bottom + leg + 0.15
    kw = {}
    if width_ratios is not None:
        kw["width_ratios"] = width_ratios
    if height_ratios is not None:
        kw["height_ratios"] = height_ratios
    if _HOSTS:                     # drawing one block of a composed figure (``compose_figure``)
        host = _HOSTS[-1]
        axes = host.fig.subplots(nrow, ncol, sharex=sharex, sharey=sharey, squeeze=False, gridspec_kw=kw or None)
        return host.fig, axes
    fig, axes = plt.subplots(nrow, ncol, figsize=figsize or (width, height), sharex=sharex, sharey=sharey, squeeze=False,
                             layout="constrained", gridspec_kw=kw or None)
    fig.get_layout_engine().set(w_pad=0.06, h_pad=0.06, wspace=0.03, hspace=0.02)
    return fig, axes


def _panel_title(title: str) -> str:
    """A panel title as drawn: in a block of a composed figure (``compose_figure``) its leading letter "(x)"
    continues the letters of the blocks above; elsewhere unchanged. Every panel title passes here once."""
    if _HOSTS and len(title) > 2 and title[0] == "(" and title[2] == ")" and title[1].isalpha():
        host = _HOSTS[-1]
        k = ord(title[1]) - 97
        host.n = max(host.n, k + 1)
        return f"({chr(97 + host.offset + k)}){title[3:]}"
    return title


def _host_subplots(nrow: int, ncol: int, **kw):
    """(figure, axes) of a block of a composed figure, or None outside ``compose_figure``: for figure builders that
    do not use ``_panel_grid`` (the map grids)."""
    if not _HOSTS:
        return None
    host = _HOSTS[-1]
    return host.fig, host.fig.subplots(nrow, ncol, squeeze=False, **kw)


class _Host:
    """One block of a composed figure: the subfigure it draws into, the letter offset of its panels, the highest
    panel letter it used and the legend entries it asked for."""

    def __init__(self, fig, offset: int):
        self.fig, self.offset, self.n, self.handles = fig, offset, 0, []


_HOSTS: list = []


def _legend_room() -> float:
    """Height (inches) that ``_panel_grid`` adds for one legend row with its box."""
    from util.fcst_init_plotting import fs
    return fs("legend") * 2.4 / 72 + 0.15


def compose_figure(blocks, *, title=None):
    """Stack existing heat-wave figures into one: ``blocks`` are callables without arguments that each draw one
    figure with the shared helpers (``_panel_grid``, ``_style_panel``, ``_shared_legend``), for example
    ``lambda: plot_onset_skill(cfg, skill, per_event, labels)``. Each block keeps its panels and their size; its
    panel letters continue those of the blocks above it, and the legend entries of all blocks (repeated labels once)
    form one shared legend at the bottom. The blocks are drawn twice: once alone for their size, once in place."""
    sizes = []
    for draw in blocks:
        f = draw()
        sizes.append(f.get_size_inches())
        plt.close(f)
    room = _legend_room()
    heights = [h - room for _, h in sizes]
    fig = plt.figure(figsize=(max(w for w, _ in sizes), sum(heights) + 3 * room), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.06, h_pad=0.06, wspace=0.03, hspace=0.02)
    subs = fig.subfigures(len(blocks), 1, height_ratios=heights, squeeze=False)[:, 0]
    offset, handles, seen = 0, [], set()
    for sub, draw in zip(subs, blocks):
        host = _Host(sub, offset)
        _HOSTS.append(host)
        try:
            draw()
        finally:
            _HOSTS.pop()
        offset += host.n
        for h in host.handles:
            if h.get_label() not in seen:
                seen.add(h.get_label())
                handles.append(h)
    _shared_legend(fig, handles, title)
    return fig


def _style_panel(ax, cfg, title: str, ylabel: str = "", *, zero=False, dates=True, xlabel: str = "", grid="both"):
    """Common look of every heat-wave panel (fonts from ``fcst_init_plotting.set_font_size``): left-aligned title,
    closed box, light grid; date and lead-day rows when ``dates``, else ``xlabel``."""
    from util.fcst_init_plotting import fs
    if zero:
        ax.axhline(0, color="0.55", lw=_lw(1.0), zorder=1)
    ax.set_title(_panel_title(title), fontsize=fs("title"), loc="left")
    if ylabel:
        ax.set_ylabel(ylabel, fontsize=fs("label"))
    if grid:
        ax.grid(alpha=0.3, lw=_lw(0.6), axis=grid)
    ax.tick_params(labelsize=fs("tick"), width=_lw(0.8), length=_lw(4))
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(_lw(0.8))
    if dates:
        _date_ticks(ax, cfg, every=_HALF_MONTHS)
    elif xlabel:
        ax.set_xlabel(xlabel, fontsize=fs("label"))


def _shared_legend(fig, handles, title=None, ncol=None):
    """One boxed legend for all panels below them (the rule for every figure with a shared legend); an overall
    title only when ``title`` is given (none by default)."""
    from util.fcst_init_plotting import LEGEND_BOX, fs
    if _HOSTS and fig is _HOSTS[-1].fig:     # a block of a composed figure: one legend for all blocks
        _HOSTS[-1].handles.extend(handles)
        return None
    if title:
        fig.suptitle(title, fontsize=fs("suptitle"))
    import re
    if ncol is None:
        entry_in = [(len(re.sub(r"\$[^$]*\$", "x", h.get_label())) * 0.6 + 4.4) * fs("legend") / 72
                    for h in handles]                                  # text + handle + gap, inches
        rows = max(1, int(np.ceil(sum(entry_in) / (0.95 * fig.get_figwidth()))))   # as few rows as fit
        ncol = int(np.ceil(len(handles) / rows))
    renderer = fig.canvas.get_renderer()
    while True:                                                        # fewer columns until the drawn legend fits
        leg = fig.legend(handles=handles, loc="outside lower center", ncol=ncol, fontsize=fs("legend"),
                         handlelength=2.2, columnspacing=1.6, **LEGEND_BOX)
        if ncol == 1 or leg.get_window_extent(renderer).width <= 0.97 * fig.get_figwidth() * fig.dpi:
            return leg
        leg.remove()
        ncol -= 1


def _patch(color, label, **kw):
    from matplotlib.patches import Patch
    return Patch(facecolor=color, label=label, **kw)


def _marker(marker, color, label, *, mfc=None, ms=10, mew=1.6):
    from matplotlib.lines import Line2D
    return Line2D([], [], ls="none", marker=marker, color=color, mfc=mfc or color, mec=color if mfc != "white" else color,
                  ms=ms * _lw(1.0), mew=_lw(mew), label=label)


def _line(color, label, **kw):
    from matplotlib.lines import Line2D
    return Line2D([], [], color=color, lw=_lw(kw.pop("lw", 2.2)), label=label, **kw)


def plot_reference_threshold(cfg, ref: xr.Dataset, labels: dict, *, title=None, figsize=None):
    """(a) Calendar-day climatology (solid) and percentile (dashed) of the definition temperature, target-year row
    (built without that year); (b) percentile minus climatology, the width of the upper tail each threshold sits on."""
    r = ref.sel(year=cfg.target_year)
    day = ref.day.values
    tname = temperature_name(cfg)
    fig, axes = _panel_grid(1, 2, figsize=figsize)
    axes = axes[0]
    groups = [("ERA5", "0.15", r.obs_clim_TREFHT, r.obs_thr_TREFHT)]
    groups += [(s, COLORS[s], r.model_clim_TREFHT.sel(source=s), r.model_thr_TREFHT.sel(source=s))
               for s in ref.source.values]
    for g, c, clim, thr in groups:
        axes[0].plot(day, clim, "-", color=c, lw=_lw(2.2))
        axes[0].plot(day, thr, "--", color=c, lw=_lw(1.6))
        axes[1].plot(day, thr - clim, "-", color=c, lw=_lw(2.2))
    _style_panel(axes[0], cfg, f"(a) {tname}: climatology and {cfg.percentile:.0%} threshold", "K")
    _style_panel(axes[1], cfg, "(b) Threshold minus climatology", "K")
    handles = [_line("0.15", "ERA5")] + [_line(COLORS[s], labels[s]) for s in ref.source.values]
    handles += [_line("0.4", "climatology"), _line("0.4", f"{cfg.percentile:.0%} threshold", ls="--", lw=1.6)]
    _shared_legend(fig, handles, title)
    return fig


def plot_reference_drift(cfg, ref: xr.Dataset, labels: dict, *, title=None, figsize=None, variables=None):
    """Drift (model climatology minus ERA5's) by calendar day (= lead day) of each variable, target-year row."""
    r = ref.sel(year=cfg.target_year)
    day = ref.day.values
    names = {"TREFHT": (temperature_name(cfg), "K"), "Z500": ("Ridge-box Z500", "m"),
             "EF": ("Evaporative fraction", ""), "PRECT": ("Precipitation", "mm day$^{-1}$"),
             "SOILWATER_10CM": ("0-10 cm soil water", "kg m$^{-2}$"),
             "ROOTSM": (f"0-{cfg.rootzone_depth_cm:g} cm soil water (vs ERA5-Land)", "kg m$^{-2}$")}
    variables = [v for v in (variables or names) if f"drift_{v}" in r]
    ncol = 3 if len(variables) > 4 and PANEL_ASPECT >= 0.5 else 2      # flat panels: two wide columns
    nrow = int(np.ceil(len(variables) / ncol))
    fig, axes = _panel_grid(nrow, ncol, figsize=figsize)
    spare = list(range(len(variables), nrow * ncol))
    for k in spare:
        if k - ncol >= 0:
            axes.flat[k - ncol].tick_params(labelbottom=True)   # the panel above an empty one keeps its dates
    for k, v in enumerate(variables):
        ax = axes.flat[k]
        for s in ref.source.values:
            ax.plot(day, r[f"drift_{v}"].sel(source=s), color=COLORS[s], lw=_lw(2.2))
        _style_panel(ax, cfg, f"({chr(97 + k)}) {names[v][0]}", names[v][1], zero=True)
    handles = [_line(COLORS[s], f"{labels[s]} - ERA5") for s in ref.source.values]
    for k in spare:
        axes.flat[k].axis("off")
    _shared_legend(fig, handles, title)
    return fig


def plot_reference_compatibility(cfg, compat: pd.DataFrame, labels: dict, *, title=None, figsize=None):
    """May-1 drift (daily lines, compatibility years) against the AMIP bias the 2012 study removes (dotted: monthly
    climatologies interpolated to the day), with the like-for-like monthly means of both (markers on the 15th: filled
    circles the sources, open diamonds AMIP), one stacked panel per variable of ``history_compatibility.csv``.
    Alternate months are shaded so each marker reads against its month."""
    variables = list(dict.fromkeys(c.split(":")[0] for c in compat.columns if ":" in c))
    days = np.array([_mmdd_index(cfg, d) + 1 for d in compat.date])
    fig, axes = _panel_grid(len(variables), 1, figsize=figsize, sharex=True, panel_width=14, aspect=0.25)
    names = {"TREFHT": (temperature_name(cfg), "K"), "Z500": ("Ridge-box Z500", "m")}
    amip_drawn = monthly_drawn = False
    ms = 13 * _lw(1.0)
    month_start = [_mmdd_index(cfg, f"{m:02d}-01") + 1 for m in (5, 6, 7)] + [cfg.n_days + 1]
    for k, v in enumerate(variables):
        ax = axes[k, 0]
        for a, b in zip(month_start[::2], month_start[1::2]):
            ax.axvspan(a - 0.5, b - 0.5, color="0.95", zorder=0)
        for s in cfg.sources:
            col = f"{v}: {s} - ERA5 (daily)"
            if col in compat:
                ax.plot(days, compat[col], color=COLORS[s], lw=_lw(1.6), alpha=0.9, zorder=2)
        col = f"{v}: AMIP - ERA5 (monthly clim)"
        if col in compat:
            ax.plot(days, compat[col], ":", color="0.15", lw=_lw(3.0), zorder=3)
            amip_drawn = True
        for s in cfg.sources:
            mc = f"{v}: {s} - ERA5 (monthly mean)"
            if mc in compat:
                ok = compat[mc].notna().to_numpy()
                ax.plot(days[ok], compat[mc][ok], "o", color=COLORS[s], ms=ms, mec="k", mew=_lw(1.0), zorder=5)
                monthly_drawn = True
        mcol = f"{v}: AMIP - ERA5 (monthly mean)"
        if mcol in compat:
            ok = compat[mcol].notna().to_numpy()
            ax.plot(days[ok], compat[mcol][ok], "D", color="w", ms=ms * 0.95, mec="0.1", mew=_lw(2.0), zorder=6)
        name, unit = names.get(v, (v, ""))
        if col not in compat:
            name += " (no AMIP counterpart)"
        _style_panel(ax, cfg, f"({chr(97 + k)}) {name}: model minus ERA5", unit, zero=True)
        ax.set_xlim(days.min() - 1, days.max() + 1)
    handles = [_line(COLORS[s], f"{labels[s]} (1 May)") for s in cfg.sources]
    if amip_drawn:
        handles.append(_line("0.15", "E3SM AMIP (2012 reference)", ls=":", lw=3.0))
    if monthly_drawn:
        handles += [_marker("o", "0.6", "monthly mean, 1 May", ms=13, mew=1.0),
                    _marker("D", "0.1", "monthly mean, AMIP", mfc="white", ms=12, mew=2.0)]
    _shared_legend(fig, handles, title)
    return fig


def plot_absolute_climatology(cfg, absclim: pd.DataFrame, labels: dict, *, title=None, figsize=None):
    """Absolute EF, LH, SH and root-zone soil water, 2 x 2: mean (line and markers) and +-1 SD across years (shading;
    model: member-years) at the selected dates, ERA5 / ERA5-Land and each source; one legend for all panels. Text
    sizes follow ``fcst_init_plotting.set_font_size``."""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    panels = {"EF": ("(a) Evaporative fraction", ""), "LHFLX": ("(b) Latent heat flux", "W m$^{-2}$"),
              "SHFLX": ("(c) Sensible heat flux", "W m$^{-2}$"),
              "ROOTSM": (f"(d) Root-zone soil water, 0-{cfg.rootzone_depth_cm:g} cm", "kg m$^{-2}$")}
    variables = [v for v in panels if v in set(absclim.variable)]
    groups = ["ERA5", *cfg.sources]
    ncol = 2
    nrow = int(np.ceil(len(variables) / ncol))
    fig, axes = _panel_grid(nrow, ncol, figsize=figsize)
    for k, v in enumerate(variables):
        ax = axes.flat[k]
        for g in groups:
            r = absclim[(absclim.variable == v) & (absclim.group == g)]
            if r.empty:
                continue
            x = np.array([_mmdd_index(cfg, d) + 1 for d in r.date])
            m, sd = r["mean"].to_numpy(), r.interannual_sd.to_numpy()
            c = "0.15" if g == "ERA5" else COLORS[g]
            ax.fill_between(x, m - sd, m + sd, color=c, alpha=0.12 if g == "ERA5" else 0.16, lw=0)
            ax.plot(x, m, "-o", color=c, lw=_lw(2.2), ms=_lw(6), zorder=3)
        name, unit = panels[v]
        _style_panel(ax, cfg, name, unit)
    for k in range(len(variables), nrow * ncol):
        axes.flat[k].set_visible(False)
    handles = [Line2D([], [], color="0.15", marker="o", lw=_lw(2.2), ms=_lw(6), label="ERA5")]
    handles += [Line2D([], [], color=COLORS[s], marker="o", lw=_lw(2.2), ms=_lw(6), label=labels[s]) for s in cfg.sources]
    handles += [Patch(color="0.5", alpha=0.25, label="$\\pm$1 SD across years")]
    _shared_legend(fig, handles, title)
    return fig


_GROUPS_LABEL = "each dataset on its own-climate threshold (leave one year out)"
_GROUPS_LABEL_BOTH = "filled: own-climate threshold, open: ERA5 threshold on raw model temperature"


def _group_errorbars(ax, cfg, rows: pd.DataFrame, labels: dict, *, value="value", lo="lo", hi="hi", skip_era5=False):
    """Estimate and interval for ERA5 and each source on its own-climate threshold; ERA5-threshold rows (notebook
    01's comparison), when present, open."""
    present = set(rows.threshold[rows.group != "ERA5"])
    both = bool(present - {PRIMARY_THRESHOLD})
    groups = model_groups(cfg, [m for m in THRESHOLD_MODES if m in present] if both else None)
    for k, (g, mode) in enumerate(groups):
        r = rows[(rows.group == g) & (rows.threshold == mode)]
        if r.empty or (skip_era5 and g == "ERA5") or not np.isfinite(r[value].iloc[0]):
            continue
        r, c = r.iloc[0], COLORS[g]
        ax.errorbar(k, r[value], yerr=[[r[value] - r[lo]], [r[hi] - r[value]]], fmt="o", ms=14 * _lw(1.0), color=c, capsize=10,
                    mfc=c if mode == "model" or g == "ERA5" else "white", mew=_lw(2.6), elinewidth=_lw(2.6),
                    capthick=_lw(2.6),
                    marker="s" if mode == "obs_height" and g != "ERA5" else "o")
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels(["ERA5"] + [labels[g] + (f"\n{THRESHOLD_SHORT[m]}" if both else "")
                                   for g, m in groups[1:]], fontsize="small")
    ax.grid(axis="y", alpha=0.3)


def plot_event_metric(cfg, summ: pd.DataFrame, events: pd.DataFrame, info12: dict, labels: dict, metric: str, *,
                      title: str, figsize=None):
    """One event metric (``EVENT_METRICS``), one column per variant. Top: statistic and year-cluster 5-95 % interval
    for ERA5 and each source on its own-climate threshold; star: the observed target-year event.
    Bottom: model against ERA5 (ratio or difference) with its interval from the same resampled years."""
    cols = EVENT_METRICS[metric][1]
    fig, axes = plt.subplots(2, len(cols), figsize=figsize or (6.5 * len(cols), 9.5), squeeze=False)
    e12 = events[(events.group == "ERA5") & (events.year == cfg.target_year) & (events.onset == info12.get("onset"))]
    for c, (col, lab) in enumerate(cols):
        rows = summ[summ.metric == col]
        ax = axes[0, c]
        _group_errorbars(ax, cfg, rows, labels)
        if not e12.empty and col in e12 and np.isfinite(e12[col].iloc[0]):
            ax.plot(0, float(e12[col].iloc[0]), "*", ms=16, color="gold", mec="k", zorder=5,
                    label=f"ERA5 {cfg.target_year}")
            ax.legend(frameon=False)
        ax.axhline(0, color="0.7", lw=0.8)
        ax.set_title(lab)
        ax = axes[1, c]
        ratio = (rows["compare"] == "ratio").any()
        _group_errorbars(ax, cfg, rows, labels, value="vs_era5", lo="vs_lo", hi="vs_hi", skip_era5=True)
        ax.axhline(1 if ratio else 0, color="k", lw=1)
        ax.set_title("model / ERA5 (ratio)" if ratio else "model - ERA5 (difference)")
    fig.suptitle(title)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    return fig


ASPECT_PANELS = {"HWN": ("HWN: number of events", "events"), "HWF": ("HWF: heat-wave days", "days"),
                 "HWD": ("HWD: longest event", "days"), "HWM": ("HWM: mean event anomaly", "K"),
                 "HWA": ("HWA: hottest-day anomaly", "K")}


ASPECT_SHORT = {"HWN": "HWN: events", "HWF": "HWF: heat-wave days", "HWD": "HWD: longest event",
                "HWM": "HWM: mean anomaly", "HWA": "HWA: peak anomaly"}


def _box_colors(color) -> tuple:
    """(fill, edge) of a box: the colour lightened for the fill, darkened for edge and whiskers."""
    from matplotlib.colors import to_rgb
    c = np.array(to_rgb(color))
    return tuple(c + (1 - c) * 0.35), tuple(c * 0.55)


def _member_box(ax, x, v, color, width, *, zorder=3, whis=(0, 100)):
    """Box (25-75 %), capped whiskers (percentiles ``whis``, default min-max) and black median of the values ``v``
    at ``x``."""
    from matplotlib.patches import Rectangle
    q0, q25, q50, q75, q100 = np.percentile(v, [whis[0], 25, 50, 75, whis[1]])
    fc, ec = _box_colors(color)
    lw = _lw(1.6)
    ax.vlines(x, q0, q25, color=ec, lw=lw, zorder=zorder - 1)
    ax.vlines(x, q75, q100, color=ec, lw=lw, zorder=zorder - 1)
    ax.hlines([q0, q100], x - width * 0.3, x + width * 0.3, color=ec, lw=lw, zorder=zorder - 1)
    ax.add_patch(Rectangle((x - width / 2, q25), width, q75 - q25, facecolor=fc,
                           edgecolor=ec, lw=_lw(1.2), zorder=zorder))
    ax.hlines(q50, x - width / 2, x + width / 2, color="k", lw=_lw(2.4), zorder=zorder + 1)


def _errorbar(ax, x, v, lo, hi, color, *, marker="o", mfc=None):
    """Estimate with its interval in the error-bar style of every heat-wave figure (large marker, thick capped
    whiskers)."""
    ax.errorbar(x, v, yerr=[[v - lo], [hi - v]], fmt=marker, ms=14 * _lw(1.0), color=color, mfc=mfc or color,
                capsize=10 * _lw(1.0), mew=_lw(2.6), elinewidth=_lw(2.6), capthick=_lw(2.6), zorder=4)


def _bar(ax, x, v, lo, hi, color, w):
    """Bar of ``v`` with its capped ``lo``-``hi`` interval, filled and edged in shades of ``color``."""
    fc, ec = _box_colors(color)
    ax.bar(x, v, w, color=fc, edgecolor=ec, lw=_lw(1.6), zorder=2)
    ax.errorbar(x, v, yerr=[[v - lo], [hi - v]], fmt="none", ecolor=ec, capsize=8 * _lw(1.0),
                elinewidth=_lw(2.4), capthick=_lw(2.4), zorder=3)


def _pct_panel(ax, cfg, rows: dict, keys, tick_labels, groups_text, title):
    """Model minus ERA5 in % of ERA5 (``vs_era5`` - 1) with its interval, a pair of bars per key (``rows``:
    key -> source -> summary row), each labelled; ``groups_text``: [(first index, last index, header or callable of
    the values)], separated by dotted lines."""
    from util.fcst_init_plotting import fs
    w = 0.3
    off = {s: (k - (len(cfg.sources) - 1) / 2) * (w + 0.04) for k, s in enumerate(cfg.sources)}
    ext, vals = [], {}
    for x, k in enumerate(keys):
        for s in cfg.sources:
            r = rows.get(k, {}).get(s)
            if r is None:
                continue
            v, lo, hi = (100 * (r[c] - 1) for c in ("vs_era5", "vs_lo", "vs_hi"))
            _bar(ax, x + off[s], v, lo, hi, COLORS[s], w)
            up = v >= 0
            ax.text(x + off[s], (hi if up else lo) + (2.5 if up else -2.5), f"{v:+.0f} %", ha="center",
                    va="bottom" if up else "top", fontsize=fs("tick") * 0.85, color=_box_colors(COLORS[s])[1])
            ext += [hi, lo]
            vals.setdefault(x, []).append(v)
    ax.axhline(0, color="k", lw=_lw(1.0), zorder=1)
    _style_panel(ax, cfg, title, "%", dates=False, grid="y")
    ax.set_xlim(-0.5, len(keys) - 0.5)
    ax.set_xticks(range(len(keys)), tick_labels, fontsize=fs("tick"))
    lo_, hi_ = (min(min(ext), 0), max(max(ext), 0)) if ext else (-50, 50)
    pad = 0.12 * (hi_ - lo_)
    ax.set_ylim(lo_ - pad, hi_ + 2.4 * pad)
    for i0, i1, t in groups_text:
        if i0 > 0:
            ax.axvline(i0 - 0.5, color="0.5", lw=_lw(1.0), ls=":", zorder=1)
        v = [u for x in range(i0, i1 + 1) for u in vals.get(x, [])]
        text = t(v) if callable(t) else t
        ax.text((i0 + i1) / 2, 0.97, text, transform=ax.get_xaxis_transform(), ha="center", va="top",
                fontsize=fs("label") * 0.95, color="0.2", fontweight="bold")


TEMPERATURE_PANELS = {   # notebook 11: key -> (events column, short title, unit, tick label)
    "duration": ("days", "duration", "days", "duration"),
    "event_mean_t2m": ("event_mean_anomaly", "event-mean anomaly", "K", "event-mean\nanomaly"),
    "peak_t2m": ("peak_anomaly", "peak anomaly", "K", "peak\nanomaly"),
    "onset_phase_t2m": ("onset_phase_anomaly", "onset-phase anomaly", "K", "onset-phase\nanomaly"),
    "onset_warming": ("onset_warming", "warming across onset", "K", "warming\nacross onset"),
    "exceedance": ("accumulated_exceedance", "cumulative exceedance", "K day", "cumulative\nexceedance")}


def plot_event_temperature(cfg, summ: pd.DataFrame, events: pd.DataFrame, info12: dict, labels: dict, *,
                           title=None, figsize=None):
    """Notebook 11 in one figure. Top row (a)-(f): every event of ERA5 and of each source (own-climate threshold)
    as a box plot (25-75 %, whiskers 5-95 %, black bar the median, white circle the mean; dashed: ERA5's median;
    gold star: the observed target-year event). Bottom (g): model minus ERA5 in % of ERA5 for each metric's summary
    statistic (duration: mean, the others: median), with its year-cluster 5-95 % interval."""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    from util.fcst_init_plotting import fs
    keys = list(TEMPERATURE_PANELS)
    groups = ["ERA5"] + list(cfg.sources)
    pt = 1 / 72
    left = (fs("tick") * 3.2 + fs("label") * 1.6) * pt
    pw, ph = 3.1, 3.6
    width = len(keys) * (pw + left) + 0.25 * (len(keys) - 1) + 0.2
    height = 1.8 * (ph + fs("title") * 1.7 * pt) + fs("tick") * 3.2 * pt + fs("legend") * 2.4 * pt + 0.8
    fig = plt.figure(figsize=figsize or (width, height), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.06, h_pad=0.08, wspace=0.04, hspace=0.06)
    ax_d = fig.subplot_mosaic([keys, ["pct"] * len(keys)], height_ratios=(1.0, 0.8))
    e12 = events[(events.group == "ERA5") & (events.year == cfg.target_year) & (events.onset == info12.get("onset"))]
    rows = {}
    for i, k in enumerate(keys):
        col, short, unit, _ = TEMPERATURE_PANELS[k]
        ax = ax_d[k]
        for j, g in enumerate(groups):
            mode = "observed" if g == "ERA5" else PRIMARY_THRESHOLD
            v = events.loc[(events.group == g) & (events.threshold == mode), col].dropna().values
            if not v.size:
                continue
            _member_box(ax, j, v, COLORS[g] if g != "ERA5" else "0.45", 0.6, whis=(5, 95))
            ax.plot(j, v.mean(), "o", mfc="white", mec="k", mew=_lw(1.6), ms=10 * _lw(1.0), zorder=6)
            if g == "ERA5":
                ax.axhline(np.median(v), color="k", ls="--", lw=_lw(1.2), zorder=1)
            r = summ[(summ.metric == col) & (summ.group == g) & (summ.threshold == mode)]
            if g != "ERA5" and not r.empty:
                rows.setdefault(k, {})[g] = r.iloc[0]
        if not e12.empty and np.isfinite(e12[col].iloc[0]):
            ax.plot(0, float(e12[col].iloc[0]), "*", ms=20 * _lw(1.0), mfc="gold", mec="k", mew=_lw(1.2), zorder=7)
        _style_panel(ax, cfg, f"({chr(97 + i)}) {short}", unit, dates=False, grid="y")
        ax.set_xlim(-0.6, len(groups) - 0.4)
        ax.set_xticks([])
    rng = lambda v: f"{min(v):+.0f} to {max(v):+.0f} %" if v else ""
    ax = ax_d["pct"]
    _pct_panel(ax, cfg, rows, keys, [TEMPERATURE_PANELS[k][3] for k in keys],
               [(0, 0, lambda v: f"duration: {rng(v)}"), (1, 4, lambda v: f"temperature anomalies: {rng(v)}"),
                (5, 5, lambda v: f"accumulated: {rng(v)}")],
               f"({chr(97 + len(keys))}) Model minus ERA5, % of ERA5 (duration: mean; others: median; "
               "whiskers: 5-95 % interval)")
    ax.set_xlabel(" ", fontsize=fs("label"), labelpad=fs("label") * 0.3)   # room between the panels and the legend
    handles = [Patch(facecolor=_box_colors(COLORS[g] if g != "ERA5" else "0.45")[0],
                     edgecolor=_box_colors(COLORS[g] if g != "ERA5" else "0.45")[1], lw=_lw(1.6),
                     label="ERA5" if g == "ERA5" else labels.get(g, g)) for g in groups]
    handles += [Patch(facecolor="white", edgecolor="0.3", lw=_lw(1.4), label="events 25-75 %, whiskers 5-95 %"),
                Line2D([], [], color="k", lw=_lw(2.4), label="median"),
                _marker("o", "k", "mean", mfc="white", ms=10, mew=1.6),
                _line("k", "ERA5 median", ls="--", lw=1.2),
                Line2D([], [], ls="none", marker="*", ms=16 * _lw(1.0), mfc="gold", mec="k", mew=_lw(1.2),
                       label=f"ERA5 {cfg.target_year} ({info12.get('onset', '')} event)")]
    _shared_legend(fig, handles, title)
    return fig


def plot_aspects(cfg, summ: pd.DataFrame, asp: pd.DataFrame, labels: dict, *, title=None, figsize=None):
    """The five aspects on the own-climate threshold (``summ``: every aspect's ``aspect_summary`` rows). Top row
    (a)-(c), occurrence: bars of the mean over June-July seasons with its year-cluster 5-95 % interval, ERA5 and each
    source (about half the seasons have no event, so a box of the seasons would sit on 0); grey band and dashed line:
    ERA5's interval and mean. (d)-(e), intensity: box plots of the seasons with an event (``asp``: per-season aspects;
    box 25-75 %, whiskers 5-95 %, black bar the median, white circle the mean); dashed: ERA5's median. Bottom (f): each source minus ERA5 in % of
    ERA5 (ratio - 1) with its interval, occurrence aspects (HWN, HWF, HWD) beside intensity aspects (HWM, HWA,
    labelled)."""
    from util.fcst_init_plotting import fs
    keys = list(ASPECT_PANELS)
    groups = ["ERA5"] + list(cfg.sources)
    pt = 1 / 72
    left = (fs("tick") * 3.2 + fs("label") * 1.6) * pt
    pw, ph = 3.6, 3.6
    width = len(keys) * (pw + left) + 0.25 * (len(keys) - 1) + 0.2
    height = 1.8 * (ph + fs("title") * 1.7 * pt) + fs("tick") * 1.6 * pt + fs("legend") * 2.4 * pt + 0.6
    fig = plt.figure(figsize=figsize or (width, height), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.06, h_pad=0.08, wspace=0.04, hspace=0.06)
    mosaic = [keys, ["ratio"] * len(keys)]
    ax_d = fig.subplot_mosaic(mosaic, height_ratios=(1.0, 0.8))

    def row(k, g):
        r = summ[(summ.aspect == k) & (summ.group == g) &
                 (summ.threshold == ("observed" if g == "ERA5" else PRIMARY_THRESHOLD))]
        return None if r.empty else r.iloc[0]

    bar = _bar

    intensity = ("HWM", "HWA")
    for i, k in enumerate(keys):
        ax = ax_d[k]
        e = row(k, "ERA5")
        if k in intensity:
            for j, g in enumerate(groups):
                d = asp[(asp.group == g) & (asp.threshold == ("observed" if g == "ERA5" else PRIMARY_THRESHOLD))]
                v = d[k].dropna().values
                if not v.size:
                    continue
                _member_box(ax, j, v, COLORS[g] if g != "ERA5" else "0.45", 0.6, whis=(5, 95))
                ax.plot(j, v.mean(), "o", mfc="white", mec="k", mew=_lw(1.6), ms=10 * _lw(1.0), zorder=6)
                if g == "ERA5":
                    ax.axhline(np.median(v), color="k", ls="--", lw=_lw(1.2), zorder=1)
            _style_panel(ax, cfg, f"({chr(97 + i)}) {ASPECT_SHORT[k]}", ASPECT_PANELS[k][1], dates=False, grid="y")
            ax.set_xlim(-0.6, len(groups) - 0.4)
            ax.set_xticks([])
            continue
        if e is not None:
            ax.axhspan(e.lo, e.hi, color="0.9", lw=0, zorder=0)
            ax.axhline(e.value, color="k", ls="--", lw=_lw(1.2), zorder=1)
        for j, g in enumerate(groups):
            r = row(k, g)
            if r is not None:
                bar(ax, j, r.value, r.lo, r.hi, COLORS[g] if g != "ERA5" else "0.45", 0.7)
        unit = ASPECT_PANELS[k][1]
        _style_panel(ax, cfg, f"({chr(97 + i)}) {ASPECT_SHORT[k]}", unit, dates=False, grid="y")
        ax.set_xlim(-0.6, len(groups) - 0.4)
        ax.set_ylim(bottom=0)
        ax.set_xticks([])
    ax = ax_d["ratio"]
    w = 0.3
    off = {s: (k - (len(cfg.sources) - 1) / 2) * (w + 0.04) for k, s in enumerate(cfg.sources)}
    tops, excess = [], []
    for x, k in enumerate(keys):
        for s in cfg.sources:
            r = row(k, s)
            if r is None:
                continue
            v, lo, hi = (100 * (r[c] - 1) for c in ("vs_era5", "vs_lo", "vs_hi"))
            bar(ax, x + off[s], v, lo, hi, COLORS[s], w)
            up = v >= 0
            ax.text(x + off[s], (hi if up else lo) + (2.5 if up else -2.5), f"{v:+.0f} %", ha="center",
                    va="bottom" if up else "top", fontsize=fs("tick") * 0.85, color=_box_colors(COLORS[s])[1],
                    fontweight="bold" if k in intensity else None)
            tops += [hi, lo]
            if k in intensity:
                excess.append(v)
    ax.axhline(0, color="k", lw=_lw(1.0), zorder=1)
    ax.axvline(2.5, color="0.5", lw=_lw(1.0), ls=":", zorder=1)
    _style_panel(ax, cfg, "(f) Model minus ERA5, % of ERA5 (bar: estimate; whiskers: 5-95 % interval)", "%",
                 dates=False, grid="y")
    ax.set_xlim(-0.5, len(keys) - 0.5)
    ax.set_xticks(range(len(keys)), [ASPECT_PANELS[k][0].replace(": ", "\n") for k in keys], fontsize=fs("tick"))
    span = max(abs(min(tops)), max(tops)) + 14
    ax.set_ylim(-span, span + 8)
    for x0, x1, t in ((-0.5, 2.5, "occurrence: within the ERA5 uncertainty"), (2.5, 4.5, f"intensity: {min(excess):.0f}-{max(excess):.0f} % too warm" if excess else "intensity")):
        ax.text((x0 + x1) / 2, 0.97, t, transform=ax.get_xaxis_transform(), ha="center", va="top",
                fontsize=fs("label") * 0.95, color="0.2", fontweight="bold")
    from matplotlib.patches import Patch
    handles = [Patch(facecolor=_box_colors(COLORS[g] if g != "ERA5" else "0.45")[0],
                     edgecolor=_box_colors(COLORS[g] if g != "ERA5" else "0.45")[1], lw=_lw(1.6),
                     label="ERA5" if g == "ERA5" else labels.get(g, g)) for g in groups]
    handles.append(Patch(facecolor="0.9", edgecolor="k", ls="--", lw=_lw(1.2), label="(a)-(c) ERA5 mean and 5-95 % interval"))
    handles.append(Patch(facecolor="white", edgecolor="0.3", lw=_lw(1.4), label="(d)-(e) seasons 25-75 %, whiskers 5-95 %"))
    handles.append(_marker("o", "k", "(d)-(e) mean", mfc="white", ms=10, mew=1.6))
    ax.set_xlabel(" ", fontsize=fs("label"), labelpad=fs("label") * 0.3)   # room between the panels and the legend
    _shared_legend(fig, handles, title)
    return fig


def plot_aspect_years(cfg, asp: pd.DataFrame, labels: dict, *, title=None, figsize=None):
    """Every year's five aspects: ERA5 (white diamond) and, side by side, the 10 members of each source on its
    own-climate threshold (box 25-75 %, capped whiskers min-max, black bar the median; HWM and HWA over the members
    with an event, ERA5 none in a year without one). Dashed: each group's mean over the seasons; gold band: the
    target year."""
    from matplotlib.lines import Line2D

    from util.fcst_init_plotting import fs
    years = np.arange(int(cfg.years[0]), int(cfg.years[1]) + 1)
    keys = list(ASPECT_PANELS)
    width = 0.8 / len(cfg.sources)
    off = {s: (k - (len(cfg.sources) - 1) / 2) * width for k, s in enumerate(cfg.sources)}
    fig, axes = _panel_grid(len(keys), 1, figsize=figsize, sharex=True, panel_width=16.0, aspect=0.17, dates=False)
    era5 = asp[(asp.group == "ERA5")].set_index("year")
    for i, k in enumerate(keys):
        ax = axes[i, 0]
        ax.axvspan(cfg.target_year - 0.5, cfg.target_year + 0.5, color="gold", alpha=0.25, lw=0, zorder=0)
        for s in cfg.sources:
            d = asp[(asp.group == s) & (asp.threshold == PRIMARY_THRESHOLD)]
            for y in years:
                v = d.loc[d.year == y, k].dropna().values
                if v.size:
                    _member_box(ax, y + off[s], v, COLORS[s], width * 0.8)
            ax.axhline(d[k].mean(), color=COLORS[s], ls="--", lw=_lw(1.4), zorder=1)
        e = era5[k].reindex(years)
        ax.plot(years, e.values, "D", mfc="white", mec="k", mew=_lw(1.6), ms=8 * _lw(1.0), zorder=6, ls="none")
        ax.axhline(float(np.nanmean(e.values)), color="k", ls="--", lw=_lw(1.4), zorder=1)
        lab, unit = ASPECT_PANELS[k]
        _style_panel(ax, cfg, f"({chr(97 + i)}) {lab}", unit, dates=False, grid="y")
        if unit != "K":
            ax.set_ylim(bottom=0)
    ax = axes[-1, 0]
    ax.set_xlim(years[0] - 0.7, years[-1] + 0.7)
    ax.set_xticks(years[::2] if years[0] % 2 == 0 else years[1::2])
    handles = [_marker("D", "k", "ERA5", mfc="white", ms=8, mew=1.6)]
    for s in cfg.sources:
        fc, ec = _box_colors(COLORS[s])
        handles.append(_patch(fc, f"{labels.get(s, s)}, members 25-75 %", edgecolor=ec, lw=_lw(1.2)))
    handles += [Line2D([], [], color="k", lw=_lw(2.4), label="member median"),
                Line2D([], [], color="0.3", lw=_lw(1.6), marker="_", ms=12 * _lw(1.0), mew=_lw(1.6),
                       label="member range (min-max)"),
                _line("0.35", "mean over the seasons", ls="--", lw=1.4),
                _patch((1.0, 0.84, 0.0, 0.25), f"{cfg.target_year}")]
    ax.set_xlabel(" ", fontsize=fs("label"), labelpad=fs("label") * 0.3)   # room between the panels and the legend
    _shared_legend(fig, handles, title)
    return fig


PHASE_PANELS = (("EF_{}_raw", "EF, absolute"), ("EF_{}", "EF anomaly"), ("SHFLX_{}", "sensible heat anomaly (W/m2)"),
                ("LHFLX_{}", "latent heat anomaly (W/m2)"), ("ridge_eddy_{}", "eddy ridge (m)"),
                ("zdom_{}", "CONUS-mean Z500 (m)"))


def plot_phase_fluxes(cfg, summ: pd.DataFrame, labels: dict, *, weighting: str = "matched", title=None, figsize=None):
    """Median over events of each quantity before (``pre``), during (``onset``) and after (``post``) the onset:
    ERA5 (black) and each source's model-threshold events reweighted to ERA5's onset calendar; the bar is the
    5-95 % interval of the model-minus-ERA5 difference added to ERA5's median (resampled start years). The ridge
    panels have two phases (week before, onset to peak)."""
    fig, axes = _panel_grid(2, 3, figsize=figsize, sharex=False, dates=False, aspect=0.75, panel_width=5.0)
    names = {"pre": "week\nbefore", "onset": "onset\nweek", "post": "week after\nthe end", "phase": "onset to\npeak"}
    width = 0.22
    for i, (ax, (key, lab)) in enumerate(zip(axes.flat, PHASE_PANELS)):
        phases = ("pre", "phase") if key.startswith(("ridge", "zdom")) else PHASES
        for x, ph in enumerate(phases):
            d = summ[(summ.metric == key.format(ph)) & (summ.weighting == weighting)]
            if d.empty:
                continue
            ax.plot(x - width, float(d.era5.iloc[0]), "o", ms=11 * _lw(1.0), color="k", zorder=4)
            for k, s in enumerate(cfg.sources):
                r = d[d.source == s]
                if r.empty:
                    continue
                r = r.iloc[0]
                ax.errorbar(x + width * k, r.model, yerr=[[max(r.vs_era5 - r.vs_lo, 0)], [max(r.vs_hi - r.vs_era5, 0)]],
                            fmt="o", ms=11 * _lw(1.0), mec="k", mew=_lw(0.8), color=COLORS[s], capsize=4 * _lw(1.0),
                            elinewidth=_lw(2.0), capthick=_lw(2.0), zorder=4)
        ax.set_xticks(range(len(phases)), [names[p] for p in phases])
        ax.set_xlim(-0.6, len(phases) - 0.4)
        _style_panel(ax, cfg, f"({chr(97 + i)}) {lab}", zero=not key.endswith("_raw"), dates=False, grid="y")
    handles = [_marker("o", "k", "ERA5", ms=11)] + [_marker("o", COLORS[s], f"{labels[s]} (5-95 %)", ms=11)
                                                    for s in cfg.sources]
    _shared_legend(fig, handles, title)
    return fig


COMP_LABELS = {"TREFHT": ("T2m", "K"), "PRECT": ("Rain", "mm/day"), "SOILWATER_10CM": ("0-10 cm soil water", "kg/m²"),
               "EF": ("Evaporative fraction", ""), "SHFLX": ("Sensible heat flux", "W/m²"),
               "Z500": ("Ridge-box Z500", "m"), "Z500_eddy": ("Eddy ridge (box − CONUS mean)", "m"),
               "Z500_dom": ("CONUS-mean Z500", "m")}


def plot_composites(cfg, comp: xr.Dataset, labels: dict, *, threshold: str = PRIMARY_THRESHOLD, n_events=None,
                    title=None, figsize=None):
    """Onset-aligned mean anomalies (own climatology; year-cluster 5-95 % shading) of every ``COMPOSITE_VARS``:
    ERA5 events and the member events of each source with ``threshold``. ``n_events``: {group: events} for the
    legend."""
    groups = ["ERA5|observed"] + [f"{s}|{threshold}" for s in cfg.sources]
    fig, axes = _panel_grid(2, 4, figsize=figsize, sharex=True, panel_width=5.0, aspect=0.7, dates=False)
    lag = comp.lag.values
    for i, (ax, v) in enumerate(zip(axes.flat, comp.variable.values)):
        for g in groups:
            src = g.split("|")[0]
            c = comp.composite.sel(group=g, variable=v)
            ax.fill_between(lag, c.sel(stat="lo"), c.sel(stat="hi"), color=COLORS[src], alpha=0.15, lw=0)
            ax.plot(lag, c.sel(stat="mean"), color=COLORS[src], lw=_lw(2.6))
        ax.axvline(0, color="0.45", ls="--", lw=_lw(1.2))
        name, unit = COMP_LABELS.get(str(v), (str(v), ""))
        _style_panel(ax, cfg, f"({chr(97 + i)}) {name}", unit, zero=True, dates=False,
                     xlabel="days from the regional onset" if i >= 4 else "")
    handles = []
    for g in groups:
        src = g.split("|")[0]
        lab = "ERA5" if src == "ERA5" else labels.get(src, src)
        if n_events is not None and src in n_events:
            n = n_events[src]
            lab += f" ({n} events)" if src == "ERA5" else f" ({n / cfg.members:.1f} events per member)"
        handles.append(_line(COLORS[src], lab, lw=2.6))
    handles.append(_line("0.45", "regional onset", ls="--", lw=1.2))
    _shared_legend(fig, handles, title)
    return fig


def plot_2012(cfg, an: dict, labels: dict, info12: dict, *, title=None, figsize=None):
    """The target year: ERA5 and member anomalies (each against its own climatology) of the definition temperature
    and the ridge-box Z500, with each one's threshold height; shading: the observed event."""
    i = cfg.target_year - cfg.years[0]
    day = np.arange(1, cfg.n_days + 1)
    ns = len(cfg.sources)
    fig, axes = _panel_grid(2, ns, figsize=figsize, sharex=True, aspect=0.45, panel_width=8.0)
    tname = temperature_name(cfg)
    for k, s in enumerate(cfg.sources):
        for row, v in enumerate(("TREFHT", "Z500")):
            ax = axes[row, k]
            for m in range(an[s][v].shape[1]):
                ax.plot(day, an[s][v][i, m], color=COLORS[s], lw=_lw(0.8), alpha=0.45)
            ax.plot(day, np.nanmean(an[s][v][i], 0), color=COLORS[s], lw=_lw(2.8))
            ax.plot(day, an["obs"][v][i], "k-", lw=_lw(2.4))
            if v == "TREFHT":
                ax.plot(day, an[(s, "thr_model")][i], "--", color=COLORS[s], lw=_lw(1.6))
                ax.plot(day, an["thr_obs"][i], "k--", lw=_lw(1.6))
            if info12:
                ax.axvspan(_mmdd_index(cfg, info12["onset"]) + 1, _mmdd_index(cfg, info12["end"]) + 1, color="gold",
                           alpha=0.25, lw=0)
            what = f"{tname} anomaly" if v == "TREFHT" else "ridge-box Z500 anomaly"
            _style_panel(ax, cfg, f"({chr(97 + row * ns + k)}) {labels[s]}: {what}", "K" if v == "TREFHT" else "m",
                         zero=True, dates=row == 1)
    handles = [_line("k", "ERA5", lw=2.4)]
    for s in cfg.sources:
        handles += [_line(COLORS[s], f"{labels[s]} ensemble mean", lw=2.8),
                    _line(COLORS[s], f"{labels[s]} members", lw=0.8, alpha=0.6)]
    handles += [_line("0.3", "threshold height (each its own)", ls="--", lw=1.6), _patch("gold", "observed event", alpha=0.25)]
    _shared_legend(fig, handles, title)
    return fig


__all__ = ["HeatwaveHistory", "build_reference", "loyo_mean", "loyo_quantile", "event_table", "representation_summary",
           "composites", "probability_skill", "event_skill", "event_skill_summary", "placement_2012", "implication",
           "compatibility", "add_land_drift", "plot_reference_threshold", "plot_reference_drift",
           "plot_reference_compatibility", "plot_absolute_climatology", "temperature_name", "plot_event_metric", "plot_aspects", "plot_aspect_years", "plot_event_temperature", "plot_composites", "plot_onset_skill",
           "plot_activity_skill", "plot_2012", "add_event_mean", "SOIL_VARS", "SOIL_LABELS", "soil_series",
           "soil_common_years", "soil_composites", "soil_summary", "plot_soil_composites", "run_onsets", "onset_forecast",
           "onset_forecast_summary", "plot_onset_forecast", "add_onset_flags", "onset_sample", "target_event", "ONSET_VARIANTS",
           "onset_variant_events", "onset_robustness", "compose_figure"]


# ---------------------------------------------------------------------------
# Bridge to the 2012 F20TR hindcasts (notebook 25 here; hind_heatwave_2012 notebook 15)
# ---------------------------------------------------------------------------
# The coupled and the F20TR hindcasts share the EAM v3 / ELM physics (METHODS.md here), so the within-model relation
# between the onset temperature, the ridge and the pre-onset evaporative fraction is estimated here from many
# member-years on fixed calendar windows (no event selection, as the fixed-date design of the 2012 study) and
# applied to the 2012 factorial there. Skill and drift are not transferred.
_BRIDGE_KEYS = ("map_box", "bridge_onsets", "bridge_target", "bridge_onset_days", "bridge_event_onset",
                "heatwave_definition")
BRIDGE_TERMS = {"ridge": "K per 10 m of ridge anomaly", "EF": "K per 0.1 of pre-onset evaporative fraction"}
RIDGE_INDEX_NAMES = {"ridge_eddy": "eddy ridge (ridge box - CONUS mean)", "ridge": "ridge-box Z500 (CONUS mean kept)"}


def _read_member_domain(job):
    """Cos-lat mean Z500 over ``box`` (all points) of one member file: (n_days,) or None (a pool task)."""
    path, box, n_days = job
    if not Path(path).is_file():
        return None
    with xr.open_dataset(path, decode_times=False) as ds:
        da = ds["Z500"].sel(lat=slice(*box["lat"]), lon=slice(*box["lon"]))
        v, lat = da.values[:n_days].astype("float64"), da.lat.values
    s = _area_mean(v, np.broadcast_to(np.cos(np.deg2rad(lat))[:, None], v.shape[1:]))
    return s if s.size == n_days else None


def read_domain_z500(cfg: HeatwaveHistorySettings, source: str | None, observation_root=None) -> xr.DataArray:
    """Map-box (``map_box``) mean Z500: (year, member, day) for a hindcast source, (year, day) for ERA5 (None)."""
    years = np.arange(cfg.years[0], cfg.years[1] + 1)
    box = cfg.map_box
    if source is None:
        rows = []
        for y in years:
            days = pd.date_range(f"{y}-{cfg.init_month:02d}-01", periods=cfg.n_days, freq="D")
            with xr.open_dataset(Path(observation_root) / _ERA5_DAILY.format(name="Z500", year=int(y))) as ds:
                da = _normalize(ds["Z500"])
                da = da.assign_coords(time=da.time.dt.floor("D")).reindex(time=days.values)
                da = _convert(da.sel(lat=slice(*box["lat"]), lon=slice(*box["lon"])).load(), "Z500")
            v = da.values.astype("float64")
            rows.append(_area_mean(v, np.broadcast_to(np.cos(np.deg2rad(da.lat.values))[:, None], v.shape[1:])))
        return xr.DataArray(np.stack(rows), dims=("year", "day"),
                            coords=dict(year=years, day=np.arange(1, cfg.n_days + 1)), name="Z500_dom")
    members = np.arange(cfg.members)
    jobs = [(_member_paths(cfg, source, int(y), int(m))["Z500"], box, cfg.n_days) for y in years for m in members]
    print(f"[READ] {source}: map-box Z500 of {len(jobs)} members ({cfg.workers} workers)", flush=True)
    res = _parallel_map(_read_member_domain, jobs, cfg.workers)
    a = np.full((years.size, members.size, cfg.n_days), np.nan)
    for k, r in enumerate(res):
        if r is not None:
            a[divmod(k, members.size)] = r
    return xr.DataArray(a, dims=("year", "member", "day"),
                        coords=dict(year=years, member=members, day=np.arange(1, cfg.n_days + 1)), name="Z500_dom")


def bridge_event_onset(cfg) -> str | None:
    """The detected 2012 onset of the active heat wave definition (``bridge_event_onset``), or None."""
    return dict(cfg.bridge_event_onset).get(cfg.heatwave_definition)


def bridge_extra(cfg) -> set:
    """The extra 2012 windows (the fixed calendar onset and the definition's detected onset): fitted alone, kept out
    of the regular set because they overlap their neighbours."""
    return {cfg.bridge_target} | ({bridge_event_onset(cfg)} if bridge_event_onset(cfg) else set())


def bridge_regular(cfg, tab: pd.DataFrame) -> pd.DataFrame:
    """Rows of ``bridge_table`` on the regular windows only."""
    first, last, step = cfg.bridge_onsets
    days = set(pd.date_range(f"{_REF_YEAR}-{first}", f"{_REF_YEAR}-{last}", freq=f"{step}D").strftime("%m-%d"))
    return tab[tab.onset.isin(days)]


def bridge_onsets(cfg) -> list[str]:
    first, last, step = cfg.bridge_onsets
    days = pd.date_range(f"{_REF_YEAR}-{first}", f"{_REF_YEAR}-{last}", freq=f"{step}D")
    return sorted(set(days.strftime("%m-%d")) | bridge_extra(cfg))


def bridge_table(cfg, model: dict, obs: xr.Dataset, an: dict, dom: dict) -> pd.DataFrame:
    """One row per (group, year, member, onset day): on fixed calendar windows (onset phase = the onset day and
    ``bridge_onset_days`` - 1 after; pre-onset week = the ``pre_onset_days`` before; antecedent = the
    ``antecedent_days`` before), anomalies against each one's leave-one-year-out climatology: T2m (onset phase,
    pre-onset), ridge-box Z500 (onset, pre-onset), map-box Z500 and the eddy ridge (box minus map box), EF, sensible
    heat and soil water (pre-onset), antecedent rain (sum); and the absolute pre-onset EF."""
    h, L, P, A = cfg.half_window, cfg.bridge_onset_days, cfg.pre_onset_days, cfg.antecedent_days
    groups = {"ERA5": (an["obs"], obs, dom["ERA5"].values[:, None, :])}
    for s in model:
        groups[s] = (an[s], model[s], dom[s].values)
    rows = []
    for g, (a, raw, d) in groups.items():
        d_anom = d - loyo_mean(d, h)[:, None, :]
        exp = (lambda x: x[:, None, :]) if g == "ERA5" else (lambda x: x)

        def wmean(x, i0, i1):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)       # all-NaN windows (missing land output)
                return np.nanmean(x[..., i0:i1], -1)
        for mmdd in bridge_onsets(cfg):
            i = _mmdd_index(cfg, mmdd)
            cols = {"T_onset": wmean(exp(a["TREFHT"]), i, i + L), "T_pre": wmean(exp(a["TREFHT"]), i - P, i),
                    "ridge_onset": wmean(exp(a["Z500"]), i, i + L), "ridge_pre": wmean(exp(a["Z500"]), i - P, i),
                    "zdom_onset": wmean(d_anom, i, i + L), "zdom_pre": wmean(d_anom, i - P, i),
                    "EF_pre": wmean(exp(a["EF"]), i - P, i), "SHFLX_pre": wmean(exp(a["SHFLX"]), i - P, i),
                    "SM_pre": wmean(exp(a["SOILWATER_10CM"]), i - P, i),
                    "rain_ante": wmean(exp(a["PRECT"]), i - A, i) * A,
                    "EF_pre_abs": wmean(exp(raw["EF"].values), i - P, i)}
            cols["ridge_eddy_onset"] = cols["ridge_onset"] - cols["zdom_onset"]
            cols["ridge_eddy_pre"] = cols["ridge_pre"] - cols["zdom_pre"]
            ny, nm = cols["T_onset"].shape
            yy, mm = np.meshgrid(obs.year.values, np.arange(nm), indexing="ij")
            frame = pd.DataFrame({"group": g, "year": yy.ravel(), "member": mm.ravel() if g != "ERA5" else -1,
                                  "onset": mmdd, "target": mmdd == cfg.bridge_target,
                                  **{k: v.ravel() for k, v in cols.items()}})
            rows.append(frame)
    return pd.concat(rows, ignore_index=True).dropna(subset=["T_onset", "ridge_onset", "EF_pre"])


def _demean(g: pd.DataFrame, by, cols) -> pd.DataFrame:
    return g[cols] - g.groupby(by)[cols].transform("mean")


def _ols_boot(X: np.ndarray, y: np.ndarray, clusters: np.ndarray, n_boot: int, seed: int):
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    idx = {c: np.flatnonzero(clusters == c) for c in np.unique(clusters)}
    keys = np.array(list(idx))
    rng = np.random.default_rng(seed)
    bs = np.empty((n_boot, X.shape[1]))
    for k in range(n_boot):
        rows = np.concatenate([idx[c] for c in rng.choice(keys, keys.size)])
        bs[k] = np.linalg.lstsq(X[rows], y[rows], rcond=None)[0]
    return beta, bs


def fit_onset_sensitivity(tab: pd.DataFrame, *, spec: str, ridge: str, by_group, cluster: str, y: str = "T_onset",
                          ef: str = "EF_pre", n_boot: int = 1000, seed: int = 0, ridge_col=None) -> dict:
    """T2m(onset phase) = a * ridge / 10 m + b * EF / 0.1 after removing the means of ``by_group`` (the fixed
    effects: year x window x source for ``within``, window x source for ``total``); 5-95 % intervals resampling
    ``cluster``. Returns a, b (K per 10 m, K per 0.1 EF), their intervals, standardized coefficients, r of the fit, n."""
    rc = ridge_col or f"{ridge}_onset"
    g = tab.dropna(subset=[y, rc, ef])
    if spec == "within":
        g = g[g.groupby(by_group)[y].transform("size") >= 3]
    d = _demean(g, by_group, [y, rc, ef])
    X = np.column_stack([d[rc].values / 10.0, d[ef].values / 0.1])
    Y = d[y].values
    beta, bs = _ols_boot(X, Y, g[cluster].values, n_boot, seed)
    sx, sy = X.std(0), Y.std()
    fit = X @ beta
    return dict(n=len(g), a=beta[0], a_lo=np.quantile(bs[:, 0], 0.05), a_hi=np.quantile(bs[:, 0], 0.95),
                b=beta[1], b_lo=np.quantile(bs[:, 1], 0.05), b_hi=np.quantile(bs[:, 1], 0.95),
                std_a=beta[0] * sx[0] / sy, std_b=beta[1] * sx[1] / sy,
                r_fit=float(np.corrcoef(fit, Y)[0, 1]), r_ridge_ef=float(np.corrcoef(X[:, 0], X[:, 1])[0, 1]))


def bridge_fits(cfg, tab: pd.DataFrame) -> pd.DataFrame:
    """Onset sensitivity per group (each source, the sources pooled, ERA5), specification (``within``: member
    departures from the year-and-window ensemble mean, the analogue of the within-configuration-and-start member
    departures of the 2012 study; ``total``: window fixed effects only, comparable with ERA5), window set (all
    fixed windows, the 2012 calendar window alone, the 2012 onset window of the definition (`bridge_event_onset`)
    alone, each window) and ridge index (box, eddy)."""
    rows = []
    groups = [(s, tab[tab.group == s]) for s in cfg.sources] + [("pooled", tab[tab.group.isin(cfg.sources)]),
                                                                ("ERA5", tab[tab.group == "ERA5"])]
    eo = bridge_event_onset(cfg)
    sets = [("all", None), ("2012 window", cfg.bridge_target)] + (
        [("2012 onset window", eo)] if eo else []) + [(f"onset {d}", d) for d in bridge_onsets(cfg)
                                                       if d not in bridge_extra(cfg)]
    for name, g in groups:
        for spec in ("within", "total"):
            if name == "ERA5" and spec == "within":
                continue
            by = ["group", "year", "onset"] if spec == "within" else ["group", "onset"]
            for wname, w in sets:
                # all: the regular windows (the 2012 windows are extra, they overlap their neighbours)
                sub = bridge_regular(cfg, g) if w is None else g[g.onset == w]
                for ridge in ("ridge", "ridge_eddy"):
                    if len(sub) < 20:
                        continue
                    r = fit_onset_sensitivity(sub, spec=spec, ridge=ridge, by_group=by, cluster="year",
                                              n_boot=cfg.n_boot, seed=zlib_seed(name, spec, wname, ridge))
                    rows.append(dict(group=name, spec=spec, windows=wname, ridge_index=ridge, **r))
    return pd.DataFrame(rows)


def _fe_fit(d: pd.DataFrame, ridge: str, fe: list):
    """OLS T_onset ~ fixed effects (one intercept per ``fe`` group) + a ridge/10 + b EF_pre/0.1: (a, b, intercepts)."""
    key = d[fe].astype(str).agg("|".join, axis=1)
    cats = sorted(key.unique())
    D = np.column_stack([(key == c).astype(float).values for c in cats])
    X = np.column_stack([d[ridge].values / 10.0, d.EF_pre.values / 0.1, D])
    beta, *_ = np.linalg.lstsq(X, d.T_onset.values, rcond=None)
    return beta[0], beta[1], dict(zip(cats, beta[2:]))


def crossvalidated_relations(cfg, tab: pd.DataFrame, ridge: str = "ridge_eddy_onset", dry_q: float = 0.1) -> tuple:
    """Out-of-sample test of the conditional relation T(onset phase) = window intercept + a ridge + b EF(pre-onset)
    on the fixed windows of ``bridge_table`` (the 2012 extra window left out). For each held-out year: the slopes
    fitted on the other years by each source, by the pooled members and by ERA5 itself; ERA5's held-out rows are
    predicted with each set of slopes and ERA5's own (training) window intercepts, so only the conditional response
    differs. Returns (per-row held-out predictions, summary): RMSE and mean residual of ERA5 overall, in ERA5's dry
    tail (pre-onset EF anomaly <= its ``dry_q`` quantile) and in the target year, with year-resampled intervals of
    the difference from ERA5's own slopes; and the model's support of that tail (fraction of member rows in it)."""
    t = bridge_regular(cfg, tab).dropna(subset=["T_onset", ridge, "EF_pre"])
    era = t[t.group == "ERA5"]
    dry = float(era.EF_pre.quantile(dry_q))
    rows = []
    for y in sorted(era.year.unique()):
        tr = t[t.year != y]
        e_tr, e_te = tr[tr.group == "ERA5"], era[era.year == y]
        a_e, b_e, ic_e = _fe_fit(e_tr, ridge, ["onset"])
        sets = {"ERA5": (a_e, b_e)}
        for s in cfg.sources:
            a_s, b_s, _ = _fe_fit(tr[tr.group == s], ridge, ["onset"])
            sets[s] = (a_s, b_s)
        a_p, b_p, _ = _fe_fit(tr[tr.group.isin(cfg.sources)], ridge, ["group", "onset"])
        sets["pooled"] = (a_p, b_p)
        for name, (a, b) in sets.items():
            pred = np.array([ic_e[o] for o in e_te.onset]) + a * e_te[ridge].values / 10.0 + b * e_te.EF_pre.values / 0.1
            rows.append(e_te[["year", "onset", "T_onset", "EF_pre", ridge]].assign(slopes=name, a=a, b=b, fitted=pred,
                                                                                residual=e_te.T_onset.values - pred))
    cv = pd.concat(rows, ignore_index=True)
    cv["dry_tail"] = cv.EF_pre <= dry
    by = _boot_years(cv.year, cfg.n_boot)
    out = []
    ref = cv[cv.slopes == "ERA5"].set_index(["year", "onset"]).residual
    for name, d in cv.groupby("slopes", sort=False):
        d = d.set_index(["year", "onset"])
        for subset, mask in (("all", np.ones(len(d), bool)), ("dry tail", d.dry_tail.values),
                             (str(cfg.target_year), d.index.get_level_values(0) == cfg.target_year)):
            r, r0 = d.residual[mask], ref.reindex(d.index)[mask]
            yrs = np.asarray(d.index.get_level_values(0))[mask]
            rmse = lambda x: float(np.sqrt(np.mean(x ** 2))) if len(x) else np.nan

            def boot(fn):
                vals = []
                for ys in by:
                    idx = np.concatenate([np.nonzero(yrs == yy)[0] for yy in ys]) if len(yrs) else np.array([], int)
                    vals.append(fn(r.values[idx]) - fn(r0.values[idx]) if idx.size else np.nan)
                return np.nanquantile(vals, [0.05, 0.95]) if np.isfinite(vals).any() else (np.nan, np.nan)
            row = dict(slopes=name, subset=subset, n=int(len(r)), a=float(d.a.mean()), b=float(d.b.mean()),
                       rmse=rmse(r.values), mean_residual=float(r.mean()) if len(r) else np.nan,
                       rmse_minus_era5=rmse(r.values) - rmse(r0.values),
                       mean_minus_era5=float(r.mean() - r0.mean()) if len(r) else np.nan)
            if subset != str(cfg.target_year) and name != "ERA5":
                row["rmse_diff_lo"], row["rmse_diff_hi"] = boot(rmse)
                row["mean_diff_lo"], row["mean_diff_hi"] = boot(np.mean)
            out.append(row)
    summ = pd.DataFrame(out)
    m = t[t.group.isin(cfg.sources)]
    support = pd.DataFrame([dict(group=g, dry_threshold=dry, frac_in_dry_tail=float((d.EF_pre <= dry).mean()),
                                 n=len(d)) for g, d in [("ERA5", era)] + [(s, m[m.group == s]) for s in cfg.sources]])
    return cv, summ, support


def zlib_seed(*keys) -> int:
    return zlib.crc32("|".join(map(str, keys)).encode())


def ef_dependence(cfg, tab: pd.DataFrame, fits: pd.DataFrame, n_bins: int = 6) -> pd.DataFrame:
    """Nonlinearity of the EF term. (1) ``within`` slope b in terciles of the absolute pre-onset EF (sources
    pooled, all windows, eddy ridge). (2) The T2m residual after the ridge term (``total`` fit) binned by absolute
    pre-onset EF, models and ERA5: does warming depend on how dry the land is, and where the 2012 values fall."""
    rows = []
    reg = bridge_regular(cfg, tab)
    m = reg[reg.group.isin(cfg.sources)]
    q = m.EF_pre_abs.quantile([0, 1 / 3, 2 / 3, 1]).values
    for k, (lo, hi) in enumerate(zip(q[:-1], q[1:])):
        sub = m[(m.EF_pre_abs >= lo) & (m.EF_pre_abs <= hi)]
        r = fit_onset_sensitivity(sub, spec="within", ridge="ridge_eddy", by_group=["group", "year", "onset"],
                                  cluster="year", n_boot=cfg.n_boot, seed=zlib_seed("tercile", k))
        rows.append(dict(kind="tercile slope", group="pooled", bin=k, EF_lo=lo, EF_hi=hi,
                         EF_mid=float(sub.EF_pre_abs.mean()), **r))
    for name, g in [("pooled", m), ("ERA5", reg[reg.group == "ERA5"])]:
        f = fits[(fits.group == name) & (fits.spec == "total") & (fits.windows == "all")
                 & (fits.ridge_index == "ridge_eddy")].iloc[0]
        d = g.copy()
        d["T_res"] = d.T_onset - d.groupby(["group", "onset"]).T_onset.transform("mean") - f.a * (
            d.ridge_eddy_onset - d.groupby(["group", "onset"]).ridge_eddy_onset.transform("mean")) / 10.0
        edges = np.quantile(m.EF_pre_abs.dropna(), np.linspace(0, 1, n_bins + 1))
        d["bin"] = np.clip(np.searchsorted(edges, d.EF_pre_abs, side="right") - 1, 0, n_bins - 1)
        for b, gb in d.groupby("bin"):
            ys = gb.year.values
            mean, lo_, hi_, _ = cluster_stat(gb.T_res.values, ys, np.mean, n_boot=cfg.n_boot, seed=int(b))
            rows.append(dict(kind="binned residual", group=name, bin=int(b), EF_lo=edges[b], EF_hi=edges[b + 1],
                             EF_mid=float(gb.EF_pre_abs.mean()), T_res=mean, T_lo=lo_, T_hi=hi_, n=len(gb)))
    return pd.DataFrame(rows)


def plot_bridge_coefficients(fits: pd.DataFrame, labels: dict, *, title: str, ridge_index: str = "ridge_eddy"):
    """a (ridge) and b (EF) by group and specification, all windows (filled) and the 2012 window (open); right:
    b of every fixed window (within, sources pooled) against the onset day."""
    f = fits[fits.ridge_index == ridge_index]
    fig, axes = plt.subplots(1, 3, figsize=(17, 4.8))
    order = [(g, s) for g in ("BruteForce", "JRA55_FOSIRL", "pooled") for s in ("within", "total")] + [("ERA5", "total")]
    rname = RIDGE_INDEX_NAMES.get(ridge_index, ridge_index)
    for ax, term, lab in ((axes[0], "a", f"a: K per 10 m of {rname}"), (axes[1], "b", f"b: {BRIDGE_TERMS['EF']}\n(fit with the {rname})")):
        for i, (g, s) in enumerate(order):
            col = COLORS.get(g, "0.4")
            for wname, mk, off in (("all", "o", -0.12), ("2012 window", "D", 0.12)):
                r = f[(f.group == g) & (f.spec == s) & (f.windows == wname)]
                if len(r):
                    r = r.iloc[0]
                    ax.errorbar(i + off, r[term], yerr=[[r[term] - r[f"{term}_lo"]], [r[f"{term}_hi"] - r[term]]],
                                fmt=mk, color=col, mfc=col if wname == "all" else "white", ms=7, capsize=3)
        ax.axhline(0, color="0.6", lw=0.8)
        ax.set_xticks(range(len(order)), [f"{labels.get(g, g)}\n{s}" for g, s in order], fontsize="small")
        ax.set_title(lab, fontsize="medium")
    ax = axes[2]
    w = f[(f.group == "pooled") & (f.spec == "within") & f.windows.str.startswith("onset")].copy()
    w["day"] = pd.to_datetime(f"{_REF_YEAR}-" + w.windows.str[6:])
    w = w.sort_values("day")
    ax.fill_between(w.day, w.b_lo, w.b_hi, color="0.85")
    ax.plot(w.day, w.b, "o-", color="k")
    t = f[(f.group == "pooled") & (f.spec == "within") & (f.windows == "2012 window")]
    if len(t):
        ax.plot(pd.Timestamp(f"{_REF_YEAR}-06-27"), t.b.iloc[0], "D", color="r", ms=8, label="2012 window (27 Jun)")
        ax.legend(frameon=False, fontsize="small")
    ax.axhline(0, color="0.6", lw=0.8)
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
    ax.set_title("b by onset day (within, sources pooled; 5-95 %)", fontsize="medium")
    fig.text(0.5, 0.005, "filled: all fixed windows; open diamond: the 2012 calendar window; bars: 5-95 % "
             "(start years resampled)", ha="center", fontsize="small")
    fig.suptitle(title)
    fig.tight_layout(rect=(0, 0.03, 1, 0.95))
    return fig


def plot_ef_dependence(dep: pd.DataFrame, labels: dict, *, title: str, marks: dict | None = None):
    """Binned T2m residual (after the ridge) against the absolute pre-onset EF, models and ERA5; optional vertical
    marks (e.g. the 2012 ERA5 and F20TR values)."""
    fig, ax = plt.subplots(figsize=(8, 5))
    for g, col in (("pooled", COLORS["BruteForce"]), ("ERA5", "k")):
        d = dep[(dep.kind == "binned residual") & (dep.group == g)]
        ax.errorbar(d.EF_mid, d.T_res, yerr=[d.T_res - d.T_lo, d.T_hi - d.T_res], fmt="o-", color=col, capsize=3,
                    label="coupled S2S (sources pooled)" if g == "pooled" else "ERA5")
    for name, (x, col) in (marks or {}).items():
        ax.axvline(x, color=col, ls="--", lw=1)
        ax.text(x, ax.get_ylim()[1], name, rotation=90, va="top", ha="right", fontsize="x-small", color=col)
    ax.axhline(0, color="0.6", lw=0.8)
    ax.set_xlabel("pre-onset evaporative fraction (absolute)")
    ax.set_ylabel("onset-phase T2m anomaly after the ridge term (K)")
    ax.legend(frameon=False, fontsize="small")
    ax.set_title(title, fontsize="medium")
    return fig
