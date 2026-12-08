"""ENSO preconditioning and U.S. seasonal precipitation study: data access and raw diagnostics.

Scope: the FOSIR (JRA55_FOSIRL) and Reanalysis (BruteForce) hindcasts, May and Nov starts. The
configuration is in ``diagnostic/configs/enso_study``; data roots are always passed in by the caller.

Conventions
-----------
* ``lead`` counts months from 0: lead 0 is the month that contains the start date (1 May -> May).
  ESP-Lab caches count from 1 (``L = 1`` is the start month); match the two by valid month.
* Every model array carries ``valid_year`` and ``valid_month`` along ``lead``. Model calendars are
  noleap and observations are not, so model and observations are matched by (year, month), never by
  timestamp.
* The month of a record comes from the file's metadata, not from its time stamp: EAM/ELM use the
  lower ``time_bnds``, MPAS-O uses ``xtime_startMonthly`` (its stamps are irregular).
* Values here are raw (unit conversion and sign only). Anomalies and drift correction belong to a
  later, cross-validated step.
* The ocean initial state is one file per start, shared by all members: it is a per-start predictor.

Helpers from ``rtenso_case`` are reused for subsetting, cos-latitude weights and the native MPAS
cell area.
"""

from __future__ import annotations

import calendar
import glob
import os
import time
from pathlib import Path

import numpy as np
import xarray as xr
import yaml

from . import rtenso_case as rc

TIME_CODER = xr.coders.CFDatetimeCoder(use_cftime=True)
CONFIG_DIR = Path(__file__).resolve().parents[1] / "configs" / "enso_study"


def load_config(name, config_dir=CONFIG_DIR):
    """One YAML file of the study configuration (``experiments``, ``variables``, ``regions``, ``pilot``)."""
    with open(Path(config_dir) / f"{name}.yaml") as fh:
        return yaml.safe_load(fh)


# -----------------------------------------------------------------------------
# Calendar and lead bookkeeping (pure functions)
# -----------------------------------------------------------------------------
def valid_month(init_year, init_month, lead):
    """(year, month) verified by ``lead`` (0 = the start month)."""
    m = init_month - 1 + lead
    return init_year + m // 12, m % 12 + 1


def season_leads(init_month, months=(12, 1, 2)):
    """Leads of the first occurrence of the consecutive ``months`` at lead >= 0.

    With the default DJF: May start -> (7, 8, 9), Nov -> (1, 2, 3), Dec -> (0, 1, 2).
    """
    months = tuple(int(m) for m in months)
    for a, b in zip(months, months[1:]):
        if b != a % 12 + 1:
            raise ValueError(f"season months must be consecutive: {months}")
    first = (months[0] - init_month) % 12
    return tuple(first + i for i in range(len(months)))


def days_in_month(year, month, cal):
    """Days in a month for a CF calendar."""
    cal = (cal or "standard").lower()
    if cal in ("noleap", "365_day"):
        return calendar.monthrange(2001, month)[1]
    if cal in ("all_leap", "366_day"):
        return calendar.monthrange(2000, month)[1]
    if cal in ("standard", "gregorian", "proleptic_gregorian"):
        return calendar.monthrange(year, month)[1]
    raise ValueError(f"unsupported calendar {cal!r}")


def months_from_bounds(ds, time_name="time"):
    """(year, month) of each record from the lower time bound (EAM/ELM)."""
    bname = ds[time_name].attrs.get("bounds")
    if not bname or bname not in ds:
        raise ValueError("no time bounds")
    lower = ds[bname].values[:, 0]
    return [(int(t.year), int(t.month)) for t in lower]


def months_from_xtime(ds, name="xtime_startMonthly"):
    """(year, month) of each record from MPAS ``xtime_startMonthly`` strings ("YYYY-MM-DD_hh:mm:ss")."""
    raw = ds[name].values
    out = []
    for rec in raw:
        s = rec.decode() if isinstance(rec, bytes) else (b"".join(rec).decode() if rec.dtype.kind == "S" else str(rec))
        s = s.strip()
        out.append((int(s[0:4]), int(s[5:7])))
    return out


def check_consecutive(months, init_year, init_month, nlead):
    """Problems (list of str) if ``months`` do not run from the start month for ``nlead`` months."""
    expected = [valid_month(init_year, init_month, lead) for lead in range(nlead)]
    if len(months) < nlead:
        return [f"{len(months)} records, expected {nlead}"]
    bad = [(i, got, exp) for i, (got, exp) in enumerate(zip(months[:nlead], expected)) if got != exp]
    return [f"record {i}: {got}, expected {exp}" for i, got, exp in bad[:3]]


# -----------------------------------------------------------------------------
# Hindcast files
# -----------------------------------------------------------------------------
def case_prefix(experiments, strategy):
    return f"{experiments['model_prefix']}_{experiments['strategies'][strategy]['case_tag']}"


def hindcast_file(hindcast_root, experiments, strategy, init_year, init_month, member, field, variables):
    """The one time-series file of a member and field; raises if missing or ambiguous."""
    info = variables[field]
    pattern = Path(hindcast_root) / experiments["hindcast_layout"].format(
        case=case_prefix(experiments, strategy), yyyymm=f"{init_year}{init_month:02d}", member=member,
        realm=info["realm"], var=info["file_var"])
    matches = sorted(glob.glob(str(pattern)))
    if len(matches) != 1:
        raise FileNotFoundError(f"{len(matches)} files match {pattern}")
    return Path(matches[0])


def open_hindcast_member(hindcast_root, experiments, variables, strategy, init_year, init_month, member, field):
    """One member's raw monthly field as (lead, lat, lon) in study units, and a QC record.

    The QC record holds the source file, its modification time, units in and out, calendar, the
    record count and any problem with the month sequence. Raises when the months are wrong.
    """
    info = variables[field]
    nlead = experiments["strategies"][strategy]["nlead"]
    path = hindcast_file(hindcast_root, experiments, strategy, init_year, init_month, member, field, variables)
    with xr.open_dataset(path, decode_times=TIME_CODER) as ds:
        months = months_from_xtime(ds) if "xtime_startMonthly" in ds else months_from_bounds(ds)
        problems = check_consecutive(months, init_year, init_month, nlead)
        if problems:
            raise ValueError(f"{path}: month sequence: {problems}")
        da = ds[info["file_var"]].isel(time=slice(0, nlead)).load()
        units_in = da.attrs.get("units", "")
        cal = ds["time"].attrs.get("calendar") or ds["time"].encoding.get("calendar", "")
        map_file = ds.attrs.get("map_file", "")
    if units_in != info["units_in"]:
        raise ValueError(f"{path}: units {units_in!r}, expected {info['units_in']!r}")
    if info.get("per_native_cell"):
        da = da / rc.mpas_cell_area(map_file).values
    out = info["sign"] * (da * info["scale"] + info["offset"])
    out = out.rename(time="lead")
    out = out.drop_vars([c for c in out.coords if c not in ("lat", "lon")])
    out = out.assign_coords(lead=np.arange(nlead),
                            valid_year=("lead", [m[0] for m in months[:nlead]]),
                            valid_month=("lead", [m[1] for m in months[:nlead]]))
    out.attrs = {"units": info["units_out"], "field": field}
    qc = {"kind": "model", "strategy": strategy, "init": f"{init_year}-{init_month:02d}", "member": f"EN{member:02d}",
          "field": field, "path": str(path), "mtime": time.strftime("%Y-%m-%d %H:%M", time.localtime(os.path.getmtime(path))),
          "units_in": units_in, "units_out": info["units_out"],
          "conversion": f"{info['sign']} * (x * {info['scale']} + {info['offset']})" + (" / native cell area" if info.get("per_native_cell") else ""),
          "calendar": cal, "nrecords_used": nlead, "month_check": "ok",
          "first_valid": "%04d-%02d" % months[0], "last_valid": "%04d-%02d" % months[nlead - 1],
          "nan_cells_lead0": int(out.isel(lead=0).isnull().sum())}
    return out, qc


# -----------------------------------------------------------------------------
# Observations
# -----------------------------------------------------------------------------
def open_obs_months(obs_root, experiments, name, months):
    """Observed field at the listed (year, month) pairs as (time, lat, lon), and a QC record.

    Records are selected by the month of the lower time bound when the file has bounds, else by the
    month of the stamp (the archive stamps mid-month).
    """
    cfg = experiments["observations"][name]
    years = sorted({y for y, _ in months})
    arrays, found, paths, cal = [], [], [], ""
    for year in years:
        path = Path(obs_root) / cfg["layout"].format(year=year)
        if not path.is_file():
            raise FileNotFoundError(path)
        with xr.open_dataset(path, decode_times=TIME_CODER) as ds:
            try:
                ym = months_from_bounds(ds)
            except ValueError:
                ym = [(int(t.year), int(t.month)) for t in ds["time"].values]
            if ds[cfg["var"]].attrs.get("units", "") != cfg["units"]:
                raise ValueError(f"{path}: units {ds[cfg['var']].attrs.get('units')!r}, expected {cfg['units']!r}")
            cal = ds["time"].attrs.get("calendar") or ds["time"].encoding.get("calendar", "")
            idx = [i for i, m in enumerate(ym) if m in months]
            if idx:
                arrays.append(ds[cfg["var"]].isel(time=idx).load())
                found.extend(ym[i] for i in idx)
        paths.append(str(path))
    missing = [m for m in months if m not in found]
    if missing:
        raise ValueError(f"{name}: months not in {cfg['product']}: {missing}")
    da = xr.concat(arrays, "time").isel(time=[found.index(m) for m in months])
    da = da.drop_vars([c for c in da.coords if c not in ("lat", "lon")])
    da = da.assign_coords(time=np.arange(len(months)), valid_year=("time", [m[0] for m in months]),
                          valid_month=("time", [m[1] for m in months]))
    da.attrs.update(units=cfg["units"], product=cfg["product"])
    qc = {"kind": "obs", "field": name, "product": cfg["product"], "path": ";".join(paths), "units_in": cfg["units"],
          "calendar": cal, "nrecords_used": len(months), "month_check": "ok",
          "first_valid": "%04d-%02d" % months[0], "last_valid": "%04d-%02d" % months[-1],
          "mtime": time.strftime("%Y-%m-%d %H:%M", time.localtime(max(os.path.getmtime(p) for p in paths)))}
    return da, qc


# -----------------------------------------------------------------------------
# Area averages and regions
# -----------------------------------------------------------------------------
def masked_mean(da, mask=None, lonlat=None):
    """cos(lat)-weighted mean over valid cells of ``mask`` (and ``lonlat`` box), plus QC numbers.

    Returns (mean, info) with the number of cells in the region, the number missing (NaN at any
    remaining time), and the weight sum of the cells used.
    """
    if lonlat is not None:
        da = rc.region_subset(da, list(lonlat))
        mask = None if mask is None else rc.region_subset(mask, list(lonlat))
    region = xr.ones_like(da.isel({d: 0 for d in da.dims if d not in ("lat", "lon")}), dtype=bool)
    region = region.drop_vars([c for c in region.coords if c not in ("lat", "lon")])
    if mask is not None:
        mask = mask.drop_vars([c for c in mask.coords if c not in ("lat", "lon")])
        region = region & mask.reindex_like(region).fillna(False).astype(bool)
    w = rc.area_weights(da["lat"]) * region
    valid = da.notnull()
    mean = (da.where(region) * w).sum(("lat", "lon")) / (w * valid).sum(("lat", "lon"))
    nan_any = (~valid).any([d for d in da.dims if d not in ("lat", "lon")]) if da.ndim > 2 else ~valid
    info = {"n_cells": int(region.sum()), "n_missing": int((nan_any & region).sum()),
            "weight_sum": float(w.sum())}
    return mean, info


def us_region_masks(lat, lon, regions, shapefile=None):
    """Boolean (region, lat, lon) masks: a cell belongs to a region when its centre lies in one of
    the region's states. Adds "CONUS", the union of all regions."""
    from shapely import contains_xy
    from shapely.ops import unary_union
    import cartopy.io.shapereader as shpreader

    shapefile = shapefile or shpreader.natural_earth(resolution="10m", category="cultural",
                                                     name="admin_1_states_provinces_lakes")
    states = {r.attributes["postal"]: r.geometry for r in shpreader.Reader(shapefile).records()
              if r.attributes.get("adm0_a3") == "USA"}
    lon2d, lat2d = np.meshgrid(np.where(lon > 180, lon - 360, lon), lat)
    masks, names = [], []
    for name, postals in regions.items():
        missing = [p for p in postals if p not in states]
        if missing:
            raise ValueError(f"{name}: unknown states {missing}")
        geom = unary_union([states[p] for p in postals])
        masks.append(contains_xy(geom, lon2d, lat2d))
        names.append(name)
    masks.append(np.any(masks, axis=0))
    names.append("CONUS")
    return xr.DataArray(np.array(masks), coords={"region": names, "lat": lat, "lon": lon},
                        dims=("region", "lat", "lon"))


def season_total(rate_mm_day, years, months, cal):
    """Season total (mm) from monthly mean rates (mm/day) along the first dimension, with the
    month lengths of ``cal``."""
    days = xr.DataArray([days_in_month(y, m, cal) for y, m in zip(years, months)], dims=rate_mm_day.dims[0])
    return (rate_mm_day * days).sum(rate_mm_day.dims[0], skipna=False)


# -----------------------------------------------------------------------------
# Ocean initial state (MPAS-O restart, native grid)
# -----------------------------------------------------------------------------
def column_integral(temp, thickness, max_level, depth):
    """Integral of ``temp`` from the surface to ``depth`` (m) in each column, and the thickness
    integrated (equal to ``depth`` where the column is deep enough).

    temp, thickness: (cell, level); max_level: number of active levels per cell (MPAS maxLevelCell).
    The layer that contains ``depth`` counts in part.
    """
    nlev = thickness.shape[1]
    active = np.arange(nlev)[None, :] < np.asarray(max_level)[:, None]
    h = np.where(active, thickness, 0.0)
    top = np.cumsum(h, axis=1) - h
    with np.errstate(invalid="ignore", divide="ignore"):
        frac = np.where(h > 0, np.clip((depth - top) / np.where(h > 0, h, 1.0), 0.0, 1.0), 0.0)
    dz = h * frac
    return (np.where(active, temp, 0.0) * dz).sum(axis=1), dz.sum(axis=1)


def ic_ocean_state(path, lonlat, depths):
    """Box-mean upper-ocean heat content (J m-2) and mean temperature (degC) of an MPAS-O restart.

    Heat content is rho0 * cp * integral of T (degC) dz, with the restart's own config_density0 and
    config_specific_heat_sea_water; cells are weighted by areaCell. Returns (dict, QC record).
    """
    import netCDF4

    lon0, lon1, lat0, lat1 = lonlat
    with netCDF4.Dataset(path) as ds:
        lat = np.rad2deg(ds["latCell"][:].data)
        lon = np.rad2deg(ds["lonCell"][:].data) % 360.0
        inbox = (lat >= lat0) & (lat <= lat1) & ((lon >= lon0) & (lon <= lon1) if lon0 <= lon1 else ((lon >= lon0) | (lon <= lon1)))
        idx = np.flatnonzero(inbox)
        area = ds["areaCell"][idx].data
        maxlev = ds["maxLevelCell"][idx].data
        thick = ds["layerThickness"][0, idx, :].data
        temp = ds["temperature"][0, idx, :].data
        units = ds["temperature"].getncattr("units") if "units" in ds["temperature"].ncattrs() else ""
        rho0 = float(ds.getncattr("config_density0"))
        cp = float(ds.getncattr("config_specific_heat_sea_water"))
    if units not in ("C", "degC", "deg_C"):
        raise ValueError(f"{path}: temperature units {units!r}")
    out, shallow = {}, {}
    for depth in depths:
        tint, dz = column_integral(temp, thick, maxlev, depth)
        deep = dz >= depth - 1e-6
        shallow[depth] = int((~deep).sum())
        w = area * deep
        out[f"ohc_0_{int(depth)}m"] = float(rho0 * cp * (tint * w).sum() / w.sum())
        out[f"tmean_0_{int(depth)}m"] = float((tint / np.where(dz > 0, dz, 1.0) * w).sum() / w.sum())
    qc = {"kind": "ic", "field": "ocean_state", "path": str(path),
          "mtime": time.strftime("%Y-%m-%d %H:%M", time.localtime(os.path.getmtime(path))),
          "units_in": units, "units_out": "J/m2, degC", "n_cells": int(idx.size),
          "shallow_cells": ";".join(f"{int(d)}m:{n}" for d, n in shallow.items()),
          "rho0": rho0, "cp": cp, "conversion": "rho0*cp*sum(T*dz), area-weighted"}
    return out, qc
