"""ENSO preconditioning and U.S. seasonal precipitation study: data access and raw diagnostics.

Scope: the FOSIR (JRA55_FOSIRL) and Reanalysis (BruteForce) hindcasts, May and Nov starts. The
configuration is in ``diagnostic/configs``; data roots are always passed in by the caller.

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
import pandas as pd
import xarray as xr
import yaml

from . import rtenso_case as rc

TIME_CODER = xr.coders.CFDatetimeCoder(use_cftime=True)
CONFIG_DIR = Path(__file__).resolve().parents[1] / "configs"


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


def natural_earth_states(shapefile=None):
    """{postal: shapely geometry} of the U.S. states in Natural Earth 10m admin-1 (lakes removed),
    and the shapefile path."""
    import cartopy.io.shapereader as shpreader

    shapefile = shapefile or shpreader.natural_earth(resolution="10m", category="cultural",
                                                     name="admin_1_states_provinces_lakes")
    states = {r.attributes["postal"]: r.geometry for r in shpreader.Reader(shapefile).records()
              if r.attributes.get("adm0_a3") == "USA"}
    return states, str(shapefile)


def check_region_membership(regions, conus):
    """Problems (list of str) with the state lists of ``regions`` (regions.yaml us_regions)."""
    problems = []
    listed = [s for cfg in regions.values() for s in cfg["states"]]
    dup = sorted({s for s in listed if listed.count(s) > 1})
    if dup:
        problems.append(f"states in more than one region: {dup}")
    bad = sorted(set(listed) & set(conus["excluded"]))
    if bad:
        problems.append(f"excluded states listed: {bad}")
    if len(set(listed)) != 48:
        problems.append(f"{len(set(listed))} distinct states, expected the 48 contiguous states")
    return problems


def _equal_area(geom):
    """Geometry in cylindrical equal-area coordinates (lon in radians, sin(lat)): planar area there
    times R^2 is the area on the sphere."""
    import shapely

    return shapely.transform(geom, lambda c: np.column_stack([np.deg2rad(c[:, 0]), np.sin(np.deg2rad(c[:, 1]))]))


def overlap_area(geom, lat, lon, radius=6371000.0):
    """Area (m2) of each 1x1 cell (centres ``lat``, ``lon`` in 0-360) inside ``geom`` (lon/lat
    degrees, -180..180), and the cell areas, on a sphere of ``radius``."""
    import shapely

    lat = np.asarray(lat, float)
    lon = np.asarray(lon, float)
    dlat, dlon = abs(lat[1] - lat[0]), abs(lon[1] - lon[0])
    lone = np.where(lon > 180.0, lon - 360.0, lon)
    s0, s1 = np.sin(np.deg2rad(lat - dlat / 2)), np.sin(np.deg2rad(lat + dlat / 2))
    cell = np.outer(s1 - s0, np.full(lon.size, np.deg2rad(dlon))) * radius**2
    area = np.zeros((lat.size, lon.size))
    x0, y0, x1, y1 = geom.bounds
    jj = np.flatnonzero((lone + dlon / 2 > x0) & (lone - dlon / 2 < x1))
    ii = np.flatnonzero((lat + dlat / 2 > y0) & (lat - dlat / 2 < y1))
    if ii.size and jj.size:
        ea = _equal_area(geom)
        shapely.prepare(ea)
        I, J = np.meshgrid(ii, jj, indexing="ij")
        boxes = shapely.box(np.deg2rad(lone[J] - dlon / 2), s0[I], np.deg2rad(lone[J] + dlon / 2), s1[I])
        area[I, J] = shapely.area(shapely.intersection(ea, boxes)) * radius**2
    return area, cell


def us_region_weights(lat, lon, regions, conus, shapefile=None, radius=6371000.0):
    """Fractional-overlap weights of the U.S. climate regions and CONUS on a regular grid.

    Returns a Dataset: ``weight`` (region, lat, lon), the area (m2) of each cell inside the region;
    ``fraction`` = weight / cell area; ``cell_area``. CONUS is computed from the union of the 48
    states directly. Raises if the state lists are inconsistent or name a state the shapefile lacks.
    """
    from shapely.ops import unary_union

    problems = check_region_membership(regions, conus)
    if problems:
        raise ValueError("; ".join(problems))
    states, path = natural_earth_states(shapefile)
    missing = sorted({s for cfg in regions.values() for s in cfg["states"]} - set(states))
    if missing:
        raise ValueError(f"states not in {path}: {missing}")
    names, weights, cell = [], [], None
    for name, cfg in regions.items():
        w, cell = overlap_area(unary_union([states[s] for s in cfg["states"]]), lat, lon, radius)
        names.append(name)
        weights.append(w)
    all48 = sorted({s for cfg in regions.values() for s in cfg["states"]})
    w, cell = overlap_area(unary_union([states[s] for s in all48]), lat, lon, radius)
    names.append("CONUS")
    weights.append(w)
    weight = np.array(weights)
    coords = {"region": names, "lat": np.asarray(lat), "lon": np.asarray(lon)}
    ds = xr.Dataset({"weight": (("region", "lat", "lon"), weight, {"units": "m2", "long_name": "cell area inside the region"}),
                     "fraction": (("region", "lat", "lon"), weight / cell[None], {"units": "1"}),
                     "cell_area": (("lat", "lon"), cell, {"units": "m2"})}, coords=coords)
    ds["code"] = ("region", [regions[n]["code"] for n in names[:-1]] + [conus["code"]])
    ds.attrs.update(shapefile=path, earth_radius_m=radius, method="fractional polygon overlap on the sphere")
    return ds


def region_mean(da, weight):
    """Area-weighted mean of ``da`` over ``weight`` (lat, lon; m2), using only cells with data.

    Returns (mean, info): info has the number of cells with weight, how many of them are missing
    (NaN at any time), and the fraction of the region's weight with data everywhere.
    """
    w = weight.drop_vars([c for c in weight.coords if c not in ("lat", "lon")])
    valid = da.notnull()
    mean = (da.fillna(0.0) * w).sum(("lat", "lon")) / (w * valid).sum(("lat", "lon"))
    other = [d for d in da.dims if d not in ("lat", "lon")]
    ok = valid.all(other) if other else valid
    inside = w > 0
    info = {"n_cells": int(inside.sum()), "n_missing": int((inside & ~ok).sum()),
            "weight_fraction_with_data": float((w * ok).sum() / w.sum())}
    return mean, info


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


def _in_box(lat, lon, lonlat):
    lon0, lon1, lat0, lat1 = lonlat
    inlon = (lon >= lon0) & (lon <= lon1) if lon0 <= lon1 else (lon >= lon0) | (lon <= lon1)
    return (lat >= lat0) & (lat <= lat1) & inlon


def ic_ocean_states(path, boxes, depths):
    """Box-mean upper-ocean heat content (J m-2) and mean temperature (degC) of an MPAS-O restart,
    for each box in ``boxes`` ({name: [lon0, lon1, lat0, lat1]}). The file is read once.

    Heat content is rho0 * cp * integral of T (degC) dz from the surface, with the restart's own
    config_density0 and config_specific_heat_sea_water; cells are weighted by areaCell. Columns
    shallower than a depth are left out of that depth's mean (counted in the QC record).
    Returns ({box: {quantity: value}}, QC record).
    """
    import netCDF4

    with netCDF4.Dataset(path) as ds:
        lat = np.rad2deg(ds["latCell"][:].data)
        lon = np.rad2deg(ds["lonCell"][:].data) % 360.0
        member = {name: _in_box(lat, lon, box) for name, box in boxes.items()}
        idx = np.flatnonzero(np.any(list(member.values()), axis=0))
        area = ds["areaCell"][idx].data
        maxlev = ds["maxLevelCell"][idx].data
        thick = ds["layerThickness"][0, idx, :].data
        temp = ds["temperature"][0, idx, :].data
        units = ds["temperature"].getncattr("units") if "units" in ds["temperature"].ncattrs() else ""
        rho0 = float(ds.getncattr("config_density0"))
        cp = float(ds.getncattr("config_specific_heat_sea_water"))
    if units not in ("C", "degC", "deg_C"):
        raise ValueError(f"{path}: temperature units {units!r}")
    integrals = {depth: column_integral(temp, thick, maxlev, depth) for depth in depths}
    out, shallow, ncells = {}, {}, {}
    for name in boxes:
        sel = member[name][idx]
        ncells[name] = int(sel.sum())
        res = {}
        for depth, (tint, dz) in integrals.items():
            deep = sel & (dz >= depth - 1e-6)
            shallow[(name, depth)] = int((sel & ~deep).sum())
            w = area * deep
            res[f"ohc_0_{int(depth)}m"] = float(rho0 * cp * (tint * w).sum() / w.sum())
            res[f"tmean_0_{int(depth)}m"] = float((tint / np.where(dz > 0, dz, 1.0) * w).sum() / w.sum())
        out[name] = res
    qc = {"kind": "ic", "field": "ocean_state", "path": str(path),
          "mtime": time.strftime("%Y-%m-%d %H:%M", time.localtime(os.path.getmtime(path))),
          "units_in": units, "units_out": "J/m2, degC",
          "n_cells": ";".join(f"{n}:{c}" for n, c in ncells.items()),
          "shallow_cells": ";".join(f"{n}@{int(d)}m:{c}" for (n, d), c in shallow.items()),
          "rho0": rho0, "cp": cp, "conversion": "rho0*cp*sum(T*dz), area-weighted"}
    return out, qc


def ic_ocean_state(path, lonlat, depths):
    """``ic_ocean_states`` for one box: (dict of quantities, QC record with that box's counts)."""
    out, qc = ic_ocean_states(path, {"box": lonlat}, depths)
    qc["n_cells"] = int(qc["n_cells"].split(":")[1])
    qc["shallow_cells"] = ";".join(x.replace("box@", "") for x in qc["shallow_cells"].split(";"))
    return out["box"], qc


def md(df):
    """Markdown table of a DataFrame or Series (no tabulate dependency); a non-default index becomes columns."""
    if isinstance(df, pd.Series):
        df = df.to_frame()
    df = df.reset_index() if not isinstance(df.index, pd.RangeIndex) else df
    cols = [" ".join(map(str, c)).strip() if isinstance(c, tuple) else str(c) for c in df.columns]
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    lines += ["| " + " | ".join(str(v) for v in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join(lines)


def isotherm_depth(temp, zmid, n_valid, iso=20.0, outcrop_value=np.nan):
    """Depth (m) of the ``iso`` isotherm in each column: linear interpolation in depth between the layer centres
    that bracket the first downward crossing (T >= iso above, T < iso below).

    temp, zmid: (column, level) in degC and m (positive down); n_valid: number of valid levels per column. Columns
    that never cool below ``iso`` within their valid levels are NaN. Columns whose top level is already below
    ``iso`` (the isotherm has surfaced) get ``outcrop_value`` (default NaN; 0 counts a surfaced thermocline).
    Returns (depth (column,), n_outcrop, n_no_crossing).
    """
    t = np.asarray(temp, float)
    z = np.asarray(zmid, float)
    nlev = t.shape[1]
    valid = np.arange(nlev)[None, :] < np.asarray(n_valid)[:, None]
    t = np.where(valid & np.isfinite(t), t, np.nan)
    above = t >= iso
    below = (t < iso) & ~np.isnan(t)
    cross = above[:, :-1] & below[:, 1:]
    has = cross.any(axis=1)
    k = np.argmax(cross, axis=1)
    rows = np.arange(t.shape[0])
    t0, t1, z0, z1 = t[rows, k], t[rows, k + 1], z[rows, k], z[rows, k + 1]
    with np.errstate(invalid="ignore", divide="ignore"):
        d = z0 + (t0 - iso) / (t0 - t1) * (z1 - z0)
    outcrop = below[:, 0]
    d = np.where(has & ~outcrop, d, np.nan)
    d = np.where(outcrop, outcrop_value, d)
    return d, int(outcrop.sum()), int((~has & ~outcrop).sum())
