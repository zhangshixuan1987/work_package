#!/usr/bin/env python
"""ENSO study: raw hindcast surface wind stress (TAUX, TAUY) and the ERA5 counterpart.

    python extract_stress.py --hindcast-root ROOT --obs-root OBS --output-dir OUT [--workers 12] [--years ...]

Every start of the strategies in configs/enso_study/stress.yaml. Model EAM TAUX/TAUY (stress on the
atmosphere) are converted to the stress on the ocean (variables.yaml, sign -1), the ERA5 convention.
Raw values only.

ERA5 (experiments.yaml): the monthly file, months from its time bounds (1979-02 to 2019-01); later
required months are monthly means of the 6-hourly archive, used only when the month is complete
(4 records per day). Missing months stay missing (decision 6); they are reported, not filled.

Outputs in OUT:
  stress_raw.nc  taux/tauy box means (strategy, init_month, init_year, member, lead, box) and the
                 equatorial TAUX profile (..., lead, lon); valid_year/valid_month
  stress_obs.nc  ERA5 box means and profile by month (obs_time), with the source of each month
  ocean_mask.nc  the ocean mask used for both
  qc_checks.csv, qc_sources.csv, qc_summary.md
"""

from __future__ import annotations

import argparse
import calendar
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # diagnostic/
from util import enso_study as es  # noqa: E402


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--hindcast-root", required=True)
    p.add_argument("--obs-root", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--config", default="stress")
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--years", type=int, nargs="*")
    return p.parse_args(argv)


def check(rows, name, ok, detail="", **keys):
    rows.append({"check": name, "status": "PASS" if ok else "FAIL", "detail": detail, **keys})


def reduce_field(da, ocean, boxes, cfg):
    """Box means (..., box) and the equatorial profile (..., lon) of a (time-like, lat, lon) field."""
    means, nmiss = [], 0
    for b in boxes.values():
        m, info = es.masked_mean(da, mask=ocean, lonlat=b)
        means.append(m)
        nmiss += info["n_missing"]
    box = xr.concat(means, "box").assign_coords(box=list(boxes))
    lat0, lat1 = cfg["profile_lat"]
    lon0, lon1 = cfg["profile_lon"]
    band = da.sel(lat=slice(lat0, lat1), lon=slice(lon0, lon1))
    oc = ocean.sel(lat=slice(lat0, lat1), lon=slice(lon0, lon1))
    w = np.cos(np.deg2rad(band["lat"])) * oc
    prof = (band.where(oc) * w).sum("lat") / (w * band.notnull()).sum("lat")
    return box, prof, nmiss


def process_start(task):
    (args, exp, var, reg, cfg, ocean, strategy, init_month, year) = task
    sc = exp["strategies"][strategy]
    nmem, nlead = sc["members"], sc["nlead"]
    boxes = {b: reg["boxes"][b] for b in cfg["boxes"]}
    ids = dict(strategy=strategy, init=f"{year}-{init_month:02d}")
    checks, sources = [], []
    nlon = len(ocean.sel(lon=slice(*cfg["profile_lon"]))["lon"])
    out = {f: (np.full((nmem, nlead, len(boxes)), np.nan), np.full((nmem, nlead, nlon), np.nan)) for f in cfg["fields"]}
    nread = 0
    for member in range(nmem):
        mid = dict(ids, member=f"EN{member:02d}")
        for f in cfg["fields"]:
            try:
                da, q = es.open_hindcast_member(args.hindcast_root, exp, var, strategy, year, init_month, member, f)
            except (FileNotFoundError, ValueError) as err:
                check(checks, "member file readable", False, str(err)[:300], field=f, **mid)
                continue
            sources.append(dict(q, **mid))
            box, prof, nmiss = reduce_field(da, ocean, boxes, cfg)
            if nmiss:
                check(checks, "no missing ocean cells", False, f"{nmiss}", field=f, **mid)
            if float(abs(box).max()) > 0.5:
                check(checks, "|box-mean stress| < 0.5 N/m2", False, f"{float(abs(box).max()):.3f}", field=f, **mid)
            out[f][0][member] = box.transpose("lead", "box").values
            out[f][1][member] = prof.transpose("lead", "lon").values
            nread += 1
    check(checks, "all member files read", nread == nmem * len(cfg["fields"]), f"{nread}/{nmem * len(cfg['fields'])}", **ids)
    return dict(strategy=strategy, init_month=init_month, year=year, out=out, checks=checks, sources=sources)


# -----------------------------------------------------------------------------
# ERA5
# -----------------------------------------------------------------------------
def era5_months(obs_root, cfg_obs, months, checks, sources):
    """ERA5 field at the listed months as (time, lat, lon) and the source of each month."""
    path = Path(obs_root) / cfg_obs["layout"]
    with xr.open_dataset(path, decode_times=es.TIME_CODER) as ds:
        if ds[cfg_obs["var"]].attrs.get("units") != cfg_obs["units"]:
            raise ValueError(f"{path}: units {ds[cfg_obs['var']].attrs.get('units')!r}")
        ym = es.months_from_bounds(ds)
        have = {m: i for i, m in enumerate(ym)}
        idx = [have[m] for m in months if m in have]
        mon = ds[cfg_obs["var"]].isel(time=idx).load()
    sources.append({"kind": "obs", "field": cfg_obs["var"], "product": cfg_obs["product"], "path": str(path),
                    "first_valid": "%04d-%02d" % ym[0], "last_valid": "%04d-%02d" % ym[-1]})
    got = {m: mon.isel(time=k) for k, m in enumerate([m for m in months if m in have])}
    src = {m: "monthly" for m in got}
    rest = [m for m in months if m not in have]
    for y in sorted({m[0] for m in rest}):
        f6 = Path(obs_root) / cfg_obs["layout_6hourly"].format(year=y)
        if not f6.is_file():
            continue
        with xr.open_dataset(f6, decode_times=es.TIME_CODER) as d:
            if d[cfg_obs["var"]].attrs.get("units") != "N m**-2":
                raise ValueError(f"{f6}: units {d[cfg_obs['var']].attrs.get('units')!r}")
            t = d["time"].values
            for m in [m for m in rest if m[0] == y]:
                sel = [i for i, x in enumerate(t) if (x.year, x.month) == m]
                if len(sel) == 4 * calendar.monthrange(*m)[1]:
                    got[m] = d[cfg_obs["var"]].isel(time=sel).mean("time").load()
                    src[m] = "6hourly-mean"
                else:
                    check(checks, "ERA5 6-hourly month complete", False, f"{len(sel)} records", init="%04d-%02d" % m)
        sources.append({"kind": "obs", "field": cfg_obs["var"], "product": cfg_obs["product"] + " 6-hourly", "path": str(f6)})
    missing = [m for m in months if m not in got]
    check(checks, f"ERA5 {cfg_obs['var']} months available", not missing,
          f"{len(months) - len(missing)}/{len(months)} ({sum(v == '6hourly-mean' for v in src.values())} from 6-hourly)"
          + (f"; missing {missing[:5]}..." if missing else ""))
    got = {m: g.drop_vars([c for c in g.coords if c not in ("lat", "lon")]) for m, g in got.items()}
    template = next(iter(got.values()))
    arr = xr.concat([got[m] if m in got else xr.full_like(template, np.nan) for m in months], "time")
    arr = arr.drop_vars([c for c in arr.coords if c not in ("lat", "lon")])
    return arr, [src.get(m, "missing") for m in months]


def main(argv=None):
    args = parse_args(argv)
    exp, var, reg, cfg = (es.load_config(n) for n in ("experiments", "variables", "regions", args.config))
    strategies = cfg["strategies"]
    s0 = exp["strategies"][strategies[0]]
    for s in strategies[1:]:
        for k in ("init_months", "years", "members", "nlead"):
            if exp["strategies"][s][k] != s0[k]:
                raise ValueError(f"strategies differ in {k}")
    init_months, nmem, nlead = s0["init_months"], s0["members"], s0["nlead"]
    years = args.years or list(range(s0["years"][0], s0["years"][1] + 1))
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    checks, sources = [], []

    lf, q = es.open_hindcast_member(args.hindcast_root, exp, var, strategies[0], years[0], init_months[0], 0, "LANDFRAC")
    if float(abs(lf - lf.isel(lead=0)).max()) > 0:
        raise ValueError("LANDFRAC varies in time")
    ocean = (lf.isel(lead=0) < cfg["land_fraction_max"]).drop_vars(["lead", "valid_year", "valid_month"], errors="ignore")
    sources.append(dict(q, member="EN00"))
    xr.Dataset({"ocean": ocean.astype("int8"), "landfrac": lf.isel(lead=0, drop=True)},
               attrs={"source": q["path"], "rule": f"LANDFRAC < {cfg['land_fraction_max']}"}).to_netcdf(out / "ocean_mask.nc")
    boxes = {b: reg["boxes"][b] for b in cfg["boxes"]}
    for b, lonlat in boxes.items():
        n = int(es.rc.region_subset(ocean, list(lonlat)).sum())
        check(checks, "ocean cells per box", n > 0, f"{n} cells", box=b)

    tasks = [(args, exp, var, reg, cfg, ocean, s, m, y) for s in strategies for m in init_months for y in years]
    lon = ocean.sel(lon=slice(*cfg["profile_lon"]))["lon"].values
    shape = (len(strategies), len(init_months), len(years), nmem, nlead)
    arrs = {f: (np.full(shape + (len(boxes),), np.nan), np.full(shape + (len(lon),), np.nan)) for f in cfg["fields"]}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for k, r in enumerate(pool.map(process_start, tasks, chunksize=1)):
            idx = (strategies.index(r["strategy"]), init_months.index(r["init_month"]), years.index(r["year"]))
            for f in cfg["fields"]:
                arrs[f][0][idx], arrs[f][1][idx] = r["out"][f]
            checks += r["checks"]
            sources += r["sources"]
            if (k + 1) % 20 == 0 or k + 1 == len(tasks):
                print(f"{k + 1}/{len(tasks)} starts ({time.time() - t0:.0f} s)", flush=True)

    vy = np.array([[[es.valid_month(y, m, l)[0] for l in range(nlead)] for y in years] for m in init_months])
    vm = np.array([[[es.valid_month(y, m, l)[1] for l in range(nlead)] for y in years] for m in init_months])
    dims = ("strategy", "init_month", "init_year", "member", "lead")
    coords = {"strategy": strategies, "init_month": init_months, "init_year": years,
              "member": [f"EN{m:02d}" for m in range(nmem)], "lead": np.arange(nlead), "box": list(boxes), "lon": lon,
              "valid_year": (("init_month", "init_year", "lead"), vy), "valid_month": (("init_month", "init_year", "lead"), vm)}
    prov = {"processing_level": "raw values (no anomalies, no drift correction)",
            "convention": "stress on the ocean (ERA5/CMOR); EAM TAUX/TAUY multiplied by -1",
            "boxes": str(boxes), "profile": f"cos(lat)-weighted ocean mean over lat {cfg['profile_lat']}",
            "hindcast_root": args.hindcast_root, "obs_root": args.obs_root, "created": time.strftime("%Y-%m-%d %H:%M")}
    dv = {}
    for f in cfg["fields"]:
        dv[f"{f.lower()}_box"] = (dims + ("box",), arrs[f][0], {"units": "N m-2"})
        if f == "TAUX":
            dv["taux_eq_profile"] = (dims + ("lon",), arrs[f][1], {"units": "N m-2"})
    xr.Dataset(dv, coords=coords, attrs=prov).to_netcdf(out / "stress_raw.nc")

    # ERA5 for every month a start verifies
    first = (min(years), min(init_months))
    last = max(es.valid_month(y, m, nlead - 1) for y in years for m in init_months)
    months = [(y, m) for y in range(first[0], last[0] + 1) for m in range(1, 13) if first <= (y, m) <= last]
    ov = {}
    for f in cfg["fields"]:
        da, src = era5_months(args.obs_root, exp["observations"][f], months, checks, sources)
        box, prof, nmiss = reduce_field(da, ocean, boxes, cfg)
        check(checks, f"ERA5 {f}: no missing ocean cells in available months", nmiss == 0 or "missing" in src, f"{nmiss}")
        ov[f"{f.lower()}_box"] = (("obs_time", "box"), box.transpose("time", "box").values, {"units": "N m-2"})
        if f == "TAUX":
            ov["taux_eq_profile"] = (("obs_time", "lon"), prof.transpose("time", "lon").values, {"units": "N m-2"})
            ov["source_month"] = (("obs_time",), np.array(src))
    xr.Dataset(ov, coords={"obs_year": ("obs_time", [m[0] for m in months]), "obs_month": ("obs_time", [m[1] for m in months]),
                           "box": list(boxes), "lon": lon},
               attrs=dict(prov, product="ERA5 metss/mntss (mean turbulent surface stress)")).to_netcdf(out / "stress_obs.nc")

    # Whole-array checks
    tb = arrs["TAUX"][0]
    for s, strategy in enumerate(strategies):
        miss = int(np.isnan(tb[s]).any(axis=(-1, -2)).sum())
        check(checks, "TAUX complete (start x member)", miss == 0, f"{miss} member series missing", strategy=strategy)
        w = np.nanmean(tb[s, ..., list(boxes).index("EqPac_W")])
        check(checks, "sign: mean EqPac_W TAUX < 0 (easterly stress on the ocean)", w < 0, f"{w:.4f} N m-2", strategy=strategy)
    ow = float(np.nanmean(ov["taux_box"][1][:, list(boxes).index("EqPac_W")]))
    check(checks, "sign: ERA5 mean EqPac_W TAUX < 0", ow < 0, f"{ow:.4f} N m-2")

    cdf = pd.DataFrame(checks)
    cdf.to_csv(out / "qc_checks.csv", index=False)
    pd.DataFrame(sources).to_csv(out / "qc_sources.csv", index=False)
    nfail = int((cdf.status == "FAIL").sum())
    lines = ["# ENSO study stress extraction QC", "",
             f"- Strategies {strategies}, starts {init_months}, years {years[0]}-{years[-1]} ({len(years)}), {nmem} members, {nlead} leads",
             f"- Files read: {len(sources)}; checks: {len(cdf)}, failed: {nfail}; {time.time() - t0:.0f} s", "",
             "Per-member checks are recorded only when they fail; whole-array checks always.", ""]
    lines += [f"- {r.status} {r.check}: {r.detail} " + " ".join(str(r.get(k)) for k in ("strategy", "init", "member", "field", "box")
                                                              if k in cdf and pd.notna(r.get(k))) for _, r in cdf.iterrows()]
    (out / "qc_summary.md").write_text("\n".join(lines) + "\n")
    print(f"{len(cdf)} checks, {nfail} failed; {time.time() - t0:.0f} s; outputs in {out}")


if __name__ == "__main__":
    sys.exit(main())
