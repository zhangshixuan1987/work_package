#!/usr/bin/env python
"""20 degC isotherm depth (D20): observed (EN4.2.2 analyses) by month and each system's initial state (MPAS-O restart
at the start date) for every hindcast start. configs/definitions.yaml predictors.D20_sensitivity.

    python extract_d20.py --obs-root OBS --ic-root IC --output-dir OUT [--workers 16]

D20 per column: util/enso_study.isotherm_depth (linear interpolation between layer centres at the first downward
crossing of 20 degC; columns where the isotherm has surfaced count as 0 m, columns that never cool below
20 degC (shallow coastal cells) are left out and counted). Box values: area-weighted
means of the column D20 (EN4: cos(lat); MPAS: areaCell). Equatorial profile: mean over 2S-2N in 1-degree longitude
bins, 120E-80W. EN4 temperature is potential temperature in K (converted to degC); MPAS restart depths are layer
centres from the cumulative layerThickness below the surface.

Outputs in OUT:
  d20_obs_monthly.nc  d20 (time, box) and d20_eq (time, lon), EN4, every month on disk
  d20_ic.nc           d20 (strategy, init_month, init_year, box) and d20_eq (..., lon), restarts of every start
                      (May/Nov both systems 1980-2018; Feb/Aug Reanalysis, the 16 selected years; NaN elsewhere)
  qc_checks.csv, qc_summary.md
"""
from __future__ import annotations

import argparse
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # diagnostic/
from util import enso_study as es  # noqa: E402

BOXES = ["EqPac_W", "EqPac_h", "EqPac_E"]
EQ_LON = np.arange(120.5, 280.0, 1.0)     # bin centres, 1-degree bins 120-280E
EQ_LAT = 2.0
ISO = 20.0


def in_box(lat, lon, b):
    lon0, lon1, lat0, lat1 = b
    return (lat >= lat0) & (lat <= lat1) & (lon >= lon0) & (lon <= lon1)


def reduce(d, w, lat, lon, boxes):
    """Box means and the equatorial longitude profile of column values ``d`` with weights ``w``."""
    ok = np.isfinite(d)
    out = {}
    for name, b in boxes.items():
        sel = in_box(lat, lon, b) & ok
        out[name] = float((d[sel] * w[sel]).sum() / w[sel].sum()) if sel.any() else np.nan
    eq = np.full(len(EQ_LON), np.nan)
    band = (np.abs(lat) <= EQ_LAT) & ok
    k = np.floor(lon - 120.0).astype(int)
    for i in range(len(EQ_LON)):
        sel = band & (k == i)
        if sel.any():
            eq[i] = (d[sel] * w[sel]).sum() / w[sel].sum()
    return out, eq


def en4_month(task):
    path, boxes = task
    with xr.open_dataset(path) as ds:
        t = ds.temperature.isel(time=0).sel(lat=slice(-5.5, 5.5), lon=slice(119.5, 280.5)).load()
        z = ds.depth.values.astype(float)
        when = pd.Timestamp(ds.time.values[0])
    lat2, lon2 = np.meshgrid(t.lat.values, t.lon.values, indexing="ij")
    tc = t.values.reshape(len(z), -1).T - 273.15                      # (column, level) degC
    nval = np.isfinite(tc).cumprod(axis=1).sum(axis=1)                # contiguous valid levels from the top
    d, nout, nnone = es.isotherm_depth(tc, np.broadcast_to(z, tc.shape), nval, ISO, outcrop_value=0.0)
    ocean = nval > 0
    lat, lon = lat2.ravel(), lon2.ravel()
    vals, eq = reduce(d, np.cos(np.deg2rad(lat)) * ocean, lat, lon, boxes)
    return (when.year, when.month), vals, eq, {"outcrop": nout, "no_crossing": nnone - int((~ocean).sum())}


def restart(task):
    path, key, boxes = task
    import netCDF4
    with netCDF4.Dataset(path) as ds:
        lat = np.rad2deg(ds["latCell"][:].data)
        lon = np.rad2deg(ds["lonCell"][:].data) % 360.0
        idx = np.flatnonzero((np.abs(lat) <= 5.0) & (lon >= 120.0) & (lon <= 280.0))
        area = ds["areaCell"][idx].data
        maxlev = ds["maxLevelCell"][idx].data
        h = ds["layerThickness"][0, idx, :].data
        temp = ds["temperature"][0, idx, :].data
    nlev = h.shape[1]
    active = np.arange(nlev)[None, :] < maxlev[:, None]
    h = np.where(active, h, 0.0)
    zmid = np.cumsum(h, axis=1) - 0.5 * h
    d, nout, nnone = es.isotherm_depth(temp, zmid, maxlev, ISO, outcrop_value=0.0)
    vals, eq = reduce(d, area, lat[idx], lon[idx], boxes)
    return key, vals, eq, {"outcrop": nout, "no_crossing": nnone}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--obs-root", required=True)
    p.add_argument("--ic-root", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--workers", type=int, default=8)
    args = p.parse_args()
    t0 = time.time()
    exp, reg = es.load_config("experiments"), es.load_config("regions")
    boxes = {b: reg["boxes"][b] for b in BOXES}
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    checks = []

    # observed
    files = sorted(Path(args.obs_root, "ENv4.2.2", "raw_data").glob("[0-9][0-9][0-9][0-9]/EN.4.2.2.f.analysis.g10.*.nc"))
    with ProcessPoolExecutor(args.workers) as pool:
        res = list(pool.map(en4_month, [(f, boxes) for f in files], chunksize=4))
    res.sort(key=lambda r: r[0])
    times = pd.to_datetime([f"{y}-{m:02d}-15" for (y, m), *_ in res])
    obs = xr.Dataset({"d20": (("time", "box"), np.array([[r[1][b] for b in BOXES] for r in res]), {"units": "m"}),
                      "d20_eq": (("time", "lon"), np.array([r[2] for r in res]), {"units": "m",
                                                                                     "long_name": "D20, mean over 2S-2N"})},
                     coords={"time": times, "box": BOXES, "lon": EQ_LON,
                             "year": ("time", [r[0][0] for r in res]), "month": ("time", [r[0][1] for r in res])},
                     attrs={"source": "EN4.2.2 analyses (g10), potential temperature", "isotherm_degC": ISO,
                            "obs_root": args.obs_root, "created": time.strftime("%Y-%m-%d %H:%M")})
    obs.to_netcdf(out / "d20_obs_monthly.nc")
    nmiss = int(np.isnan(obs.d20.values).sum())
    checks.append({"check": "EN4 D20 box means complete", "status": "PASS" if nmiss == 0 else "FAIL",
                   "detail": f"{len(res)} months {res[0][0]}-{res[-1][0]}, {nmiss} missing"})
    gap = pd.period_range(times[0], times[-1], freq="M").size - len(times)
    checks.append({"check": "EN4 months contiguous", "status": "PASS" if gap == 0 else "FAIL", "detail": f"{gap} gaps"})
    worst = max(r[3]["outcrop"] for r in res)
    checks.append({"check": "EN4 surfaced-isotherm columns counted as 0 m (max per month, 5S-5N 120E-80W)", "status": "INFO", "detail": str(worst)})

    # initial states
    strategies = list(exp["strategies"])
    years = list(range(1980, 2019))
    months = [2, 5, 8, 11]
    tasks = []
    for s in strategies:
        sc = exp["strategies"][s]
        yrs = range(sc["years"][0], sc["years"][1] + 1)
        starts = [(m, y) for m in sc["init_months"] for y in yrs]
        if s in exp.get("extra_starts", {}):
            ex = exp["extra_starts"][s]
            starts += [(m, y) for m in ex["init_months"] for y in ex["years"]]
        for m, y in starts:
            date = f"{y}-{m:02d}-01"
            tasks.append((Path(args.ic_root) / exp["ic_layout"]["ocean"].format(ic_set=sc["ic_set"], date=date),
                          (s, m, y), boxes))
    d20 = np.full((len(strategies), len(months), len(years), len(BOXES)), np.nan)
    eq = np.full((len(strategies), len(months), len(years), len(EQ_LON)), np.nan)
    nocross = []
    with ProcessPoolExecutor(args.workers) as pool:
        for (s, m, y), vals, prof, q in pool.map(restart, tasks, chunksize=1):
            nocross.append(q["no_crossing"])
            i = (strategies.index(s), months.index(m), years.index(y))
            d20[i] = [vals[b] for b in BOXES]
            eq[i] = prof
    ic = xr.Dataset({"d20": (("strategy", "init_month", "init_year", "box"), d20, {"units": "m"}),
                     "d20_eq": (("strategy", "init_month", "init_year", "lon"), eq,
                                {"units": "m", "long_name": "D20, mean over 2S-2N"})},
                    coords={"strategy": strategies, "init_month": months, "init_year": years, "box": BOXES, "lon": EQ_LON},
                    attrs={"source": "MPAS-O restart at 00Z of the start date (experiments.yaml ic_layout)",
                           "isotherm_degC": ISO, "ic_root": args.ic_root, "created": time.strftime("%Y-%m-%d %H:%M")})
    ic.to_netcdf(out / "d20_ic.nc")
    n = int(np.isfinite(d20[..., 0]).sum())
    checks.append({"check": "restart D20 for every start", "status": "PASS" if n == len(tasks) else "FAIL",
                   "detail": f"{n}/{len(tasks)} starts"})
    checks.append({"check": "restart columns never below 20 degC within the column (5S-5N 120E-80W; shallow coastal)",
                   "status": "INFO", "detail": f"{min(nocross)}-{max(nocross)} per start, left out"})
    cdf = pd.DataFrame(checks)
    cdf.to_csv(out / "qc_checks.csv", index=False)
    lines = ["# D20 extraction QC", "", f"{time.time() - t0:.0f} s", ""] + [f"- {r.status} {r.check}: {r.detail}"
                                                                          for r in cdf.itertuples()]
    (out / "qc_summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return int((cdf.status == "FAIL").any())


if __name__ == "__main__":
    sys.exit(main())
