#!/usr/bin/env python
"""ENSO study: raw Nino3.4, first-winter U.S. precipitation and initial ocean state for every start.

Every start of the strategies in configs/enso_study/raw.yaml (experiments.yaml: FOSIR and Reanalysis,
May/Nov 1980-2018, EN00-EN09, 24 months) plus the observed counterparts. Raw values only: no
anomalies, no drift correction, no skill.

    python extract_raw.py --hindcast-root /global/cfs/cdirs/e3sm/S2S2D/post_process \\
        --ic-root /global/cfs/cdirs/e3sm/zhan391/v3.LR.S2D.ENSINT \\
        --obs-root /global/cfs/cdirs/e3sm/zhan391/data \\
        --index-cache-root /global/cfs/cdirs/e3sm/S2S2D/s2d_diag \\
        --output-dir /global/cfs/cdirs/e3sm/www/zhan391/E3SMv3_S2D/enso_study/data/raw [--workers 16] [--years 1997 1998]

Outputs in --output-dir:
  nino34_raw.nc          nino34 (strategy, init_month, init_year, member, lead), valid_year/valid_month
  first_winter_precip.nc precip_total (strategy, init_month, init_year, member, region), mm per DJF
  ic_ocean_state.nc      ohc/tmean 0-300 and 0-700 m (strategy, init_month, init_year, box)
  obs_reference.nc       observed Nino3.4 by month, DJF precipitation by winter, EN4 OHC700 the month
                         before each start (box means)
  qc_sources.csv, qc_checks.csv, qc_summary.md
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

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # diagnostic/
from util import enso_study as es  # noqa: E402


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--hindcast-root", required=True)
    p.add_argument("--ic-root", required=True)
    p.add_argument("--obs-root", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--index-cache-root", help="s2d_diag root: cross-check Nino3.4 against ESP-Lab's raw caches")
    p.add_argument("--config", default="raw")
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--years", type=int, nargs="*", help="subset of start years (default: the configured range)")
    return p.parse_args(argv)


def check(rows, name, ok, detail="", **keys):
    rows.append({"check": name, "status": "PASS" if ok else "FAIL", "detail": detail, **keys})


# -----------------------------------------------------------------------------
# One start: all members of one strategy, init month and year
# -----------------------------------------------------------------------------
def process_start(task):
    (args, exp, var, reg, cfg, weights, strategy, init_month, year) = task
    scfg = exp["strategies"][strategy]
    nlead, nmem = scfg["nlead"], scfg["members"]
    winter = es.season_leads(init_month, cfg["winter_months"])
    ids = dict(strategy=strategy, init=f"{year}-{init_month:02d}")
    checks, sources = [], []
    nino = np.full((nmem, nlead), np.nan)
    precip = np.full((nmem, weights.sizes["region"]), np.nan)
    errors = []
    for member in range(nmem):
        mid = dict(ids, member=f"EN{member:02d}")
        try:
            ts, q1 = es.open_hindcast_member(args.hindcast_root, exp, var, strategy, year, init_month, member, "TS")
            lf, q2 = es.open_hindcast_member(args.hindcast_root, exp, var, strategy, year, init_month, member, "LANDFRAC")
            pr, q3 = es.open_hindcast_member(args.hindcast_root, exp, var, strategy, year, init_month, member, "PRECT")
        except (FileNotFoundError, ValueError) as err:
            errors.append(dict(mid, error=str(err)))
            check(checks, "member files readable", False, str(err)[:300], **mid)
            continue
        sources += [dict(q, **mid) for q in (q1, q2, q3)]
        if q3["calendar"] != "noleap":
            check(checks, "model calendar is noleap", False, q3["calendar"], **mid)
        n34, info = es.masked_mean(ts, mask=lf.isel(lead=0) < cfg["land_fraction_max"], lonlat=reg["boxes"]["Nino3.4"])
        if info["n_missing"]:
            check(checks, "Nino3.4 box has no missing cells", False, f"{info['n_missing']} NaN", **mid)
        if not bool(((n34 > 15) & (n34 < 35)).all()):
            check(checks, "Nino3.4 within 15-35 degC", False, f"{float(n34.min()):.2f}..{float(n34.max()):.2f}", **mid)
        nino[member] = n34.values
        w = pr.isel(lead=list(winter))
        tot = es.season_total(w, w["valid_year"].values.tolist(), w["valid_month"].values.tolist(), q3["calendar"])
        for k, r in enumerate(weights["region"].values):
            v, info = es.region_mean(tot, weights["weight"].sel(region=r, drop=True))
            if info["n_missing"]:
                check(checks, "region has no missing cells", False, f"{info['n_missing']} NaN", region=str(r), **mid)
            precip[member, k] = float(v)
    check(checks, "all members read", not errors, f"{nmem - len(errors)}/{nmem}", **ids)

    date = f"{year}-{init_month:02d}-01"
    path = Path(args.ic_root) / exp["ic_layout"]["ocean"].format(ic_set=scfg["ic_set"], date=date)
    boxes = {b: reg["boxes"][b] for b in cfg["ic_boxes"]}
    try:
        ic, q = es.ic_ocean_states(path, boxes, cfg["ic_depths"])
        sources.append(dict(q, **ids))
    except (FileNotFoundError, OSError, ValueError) as err:
        ic = None
        check(checks, "IC file readable", False, str(err)[:300], **ids)
    return dict(strategy=strategy, init_month=init_month, year=year, nino=nino, precip=precip, ic=ic,
                checks=checks, sources=sources)


# -----------------------------------------------------------------------------
# Observations
# -----------------------------------------------------------------------------
def observations(args, exp, reg, cfg, weights, years, init_months, nlead, checks, sources):
    first = min(years)
    last_month = max(es.valid_month(y, m, nlead - 1) for y in years for m in init_months)
    months = [(y, m) for y in range(first, last_month[0] + 1) for m in range(1, 13) if (y, m) <= last_month]
    sst, q = es.open_obs_months(args.obs_root, exp, "SST", months)
    sources.append(q)
    n34, info = es.masked_mean(sst - 273.15, lonlat=reg["boxes"]["Nino3.4"])
    check(checks, "observed Nino3.4 box has no missing cells", info["n_missing"] == 0, f"{info['n_cells']} cells")
    nino_obs = xr.DataArray(n34.values, dims="obs_time",
                            coords={"obs_year": ("obs_time", [m[0] for m in months]),
                                    "obs_month": ("obs_time", [m[1] for m in months])},
                            attrs={"units": "degC", "long_name": "observed Nino3.4 SST (HadISST 1.1), raw"})

    # DJF totals for every winter some start verifies (labelled by the year of the December).
    wyears = sorted({es.valid_month(y, m, es.season_leads(m, cfg["winter_months"])[0])[0]
                     for y in years for m in init_months})
    pr_obs = np.full((len(wyears), weights.sizes["region"]), np.nan)
    for i, wy in enumerate(wyears):
        wm = [(wy if mo >= cfg["winter_months"][0] else wy + 1, mo) for mo in cfg["winter_months"]]
        gp, q = es.open_obs_months(args.obs_root, exp, "PRECT", wm)
        sources.append(dict(q, init=f"DJF {wy}/{wy + 1}"))
        tot = es.season_total(gp, [m[0] for m in wm], [m[1] for m in wm], q["calendar"])
        for k, r in enumerate(weights["region"].values):
            v, info = es.region_mean(tot, weights["weight"].sel(region=r, drop=True))
            if info["n_missing"]:
                check(checks, "observed region has no missing cells", False, f"{info['n_missing']} NaN",
                      region=str(r), init=f"DJF {wy}")
            pr_obs[i, k] = float(v)
    precip_obs = xr.DataArray(pr_obs, dims=("winter_year", "region"),
                              coords={"winter_year": wyears, "region": weights["region"].values},
                              attrs={"units": "mm", "long_name": "GPCP v2.3 DJF total (winter_year = year of December)"})

    # EN4 OHC700 in each IC box, the month before each start.
    prev = {(y, m): ((y, m - 1) if m > 1 else (y - 1, 12)) for y in years for m in init_months}
    pm = sorted(set(prev.values()))
    oh, q = es.open_obs_months(args.obs_root, exp, cfg["obs_ic_field"], pm)
    sources.append(q)
    en4 = np.full((len(init_months), len(years), len(cfg["ic_boxes"])), np.nan)
    for b, box in enumerate(cfg["ic_boxes"]):
        mean, info = es.masked_mean(oh, lonlat=reg["boxes"][box])
        vals = dict(zip(pm, mean.values))
        for i, m in enumerate(init_months):
            for j, y in enumerate(years):
                en4[i, j, b] = vals[prev[(y, m)]]
    en4_da = xr.DataArray(en4, dims=("init_month", "init_year", "box"),
                          coords={"init_month": init_months, "init_year": years, "box": cfg["ic_boxes"]},
                          attrs={"units": "J m-2", "long_name": "EN4.2.2 OHC700, month before the start, box mean",
                                 "comment": "units as in the archive; compare interannual variations, not absolute values"})
    return xr.Dataset({"nino34_obs": nino_obs, "precip_total_obs": precip_obs, "en4_ohc700_prev_month": en4_da})


def cross_check(root, exp, strategies, init_months, years, nino, checks):
    for s, strategy in enumerate(strategies):
        tag = exp["strategies"][strategy]["esp_lab_cache_tag"]
        for i, init in enumerate(init_months):
            path = Path(root) / exp["esp_lab_nino34_cache"].format(tag=tag, init_month=init)
            with xr.open_dataset(path, decode_times=es.TIME_CODER) as ds:
                diffs, n = [], 0
                for j, year in enumerate(years):
                    y = f"{year}{init:02d}0100"
                    for m in range(nino.shape[3]):
                        c = ds["sst"].sel(Y=y, M=f"EN{m:02d}").values
                        t = ds["time"].sel(Y=y).values
                        cache = {(v.year, v.month): x for v, x in zip(t, c)}
                        ours = {es.valid_month(year, init, lead): nino[s, i, j, m, lead] for lead in range(nino.shape[4])}
                        common = [k for k in ours if k in cache]
                        n += len(common)
                        diffs.append(max(abs(cache[k] - ours[k]) for k in common))
            check(checks, "Nino3.4 matches ESP-Lab cache (by valid month)", np.nanmax(diffs) < 0.02,
                  f"{n} member-months, max |diff| {np.nanmax(diffs):.4f} degC", strategy=strategy, init=f"init{init:02d}")


# -----------------------------------------------------------------------------
def main(argv=None):
    args = parse_args(argv)
    exp, var, reg, cfg = (es.load_config(n) for n in ("experiments", "variables", "regions", args.config))
    strategies = cfg["strategies"]
    s0 = exp["strategies"][strategies[0]]
    for s in strategies[1:]:
        for k in ("init_months", "years", "members", "nlead"):
            if exp["strategies"][s][k] != s0[k]:
                raise ValueError(f"strategies differ in {k}")
    init_months = s0["init_months"]
    years = args.years or list(range(s0["years"][0], s0["years"][1] + 1))
    nmem, nlead = s0["members"], s0["nlead"]
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    grid = es.rc.model_grid()
    weights = es.us_region_weights(grid["lat"].values, grid["lon"].values, reg["us_regions"], reg["conus"])
    weights.attrs.update(membership_status=reg["us_regions_source"]["membership_status"])
    weights.to_netcdf(out / "us_region_weights.nc")
    tasks = [(args, exp, var, reg, cfg, weights, s, m, y) for s in strategies for m in init_months for y in years]
    shape = (len(strategies), len(init_months), len(years))
    nino = np.full(shape + (nmem, nlead), np.nan)
    precip = np.full(shape + (nmem, weights.sizes["region"]), np.nan)
    qn = [f"{q}_0_{int(d)}m" for q in ("ohc", "tmean") for d in cfg["ic_depths"]]
    ic = np.full(shape + (len(cfg["ic_boxes"]), len(qn)), np.nan)
    checks, sources = [], []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for k, r in enumerate(pool.map(process_start, tasks, chunksize=1)):
            idx = (strategies.index(r["strategy"]), init_months.index(r["init_month"]), years.index(r["year"]))
            nino[idx], precip[idx] = r["nino"], r["precip"]
            if r["ic"] is not None:
                ic[idx] = [[r["ic"][b][q] for q in qn] for b in cfg["ic_boxes"]]
            checks += r["checks"]
            sources += r["sources"]
            if (k + 1) % 10 == 0 or k + 1 == len(tasks):
                print(f"{k + 1}/{len(tasks)} starts ({time.time() - t0:.0f} s)", flush=True)

    obs = observations(args, exp, reg, cfg, weights, years, init_months, nlead, checks, sources)
    if args.index_cache_root:
        cross_check(args.index_cache_root, exp, strategies, init_months, years, nino, checks)

    vy = np.array([[[es.valid_month(y, m, l)[0] for l in range(nlead)] for y in years] for m in init_months])
    vm = np.array([[[es.valid_month(y, m, l)[1] for l in range(nlead)] for y in years] for m in init_months])
    base = {"strategy": strategies, "init_month": init_months, "init_year": years,
            "member": [f"EN{m:02d}" for m in range(nmem)]}
    prov = {"processing_level": "raw values (no anomalies, no drift correction)",
            "source": "configs/enso_study (experiments, variables, regions, %s)" % args.config,
            "hindcast_root": args.hindcast_root, "obs_root": args.obs_root, "created": time.strftime("%Y-%m-%d %H:%M")}
    xr.Dataset({"nino34": (("strategy", "init_month", "init_year", "member", "lead"), nino,
                           {"units": "degC", "long_name": "Nino3.4 SST, raw",
                            "comment": "model TS where land fraction (lead 0) < %s; lead 0 = start month" % cfg["land_fraction_max"]})},
               coords=dict(base, lead=np.arange(nlead), valid_year=(("init_month", "init_year", "lead"), vy),
                           valid_month=(("init_month", "init_year", "lead"), vm)),
               attrs=prov).to_netcdf(out / "nino34_raw.nc")
    wl = np.array([es.season_leads(m, cfg["winter_months"]) for m in init_months])
    wy = np.array([[es.valid_month(y, m, wl[i][0])[0] for y in years] for i, m in enumerate(init_months)])
    xr.Dataset({"precip_total": (("strategy", "init_month", "init_year", "member", "region"), precip,
                                 {"units": "mm", "long_name": "first-winter (DJF) precipitation total, raw"}),
                "winter_leads": (("init_month", "season_month"), wl),
                "winter_year": (("init_month", "init_year"), wy, {"long_name": "year of the December"}),
                "region_weight": weights["weight"], "region_code": weights["code"]},
               coords=dict(base, region=weights["region"].values, season_month=cfg["winter_months"]),
               attrs=dict(prov, regions="NOAA/NCEI U.S. climate regions, fractional-overlap area weights (us_region_weights.nc); CONUS from the union of the 48 states; state membership: " + reg["us_regions_source"]["membership_status"])
               ).to_netcdf(out / "first_winter_precip.nc")
    ds = xr.Dataset(coords={"strategy": strategies, "init_month": init_months, "init_year": years, "box": cfg["ic_boxes"]},
                    attrs=dict(prov, source_ic="MPAS-O restart at 00Z of the start date; shared by all members",
                               boxes=str({b: reg["boxes"][b] for b in cfg["ic_boxes"]})))
    for k, q in enumerate(qn):
        ds[q] = (("strategy", "init_month", "init_year", "box"), ic[..., k], {"units": "J/m2" if q.startswith("ohc") else "degC"})
    ds.to_netcdf(out / "ic_ocean_state.nc")
    obs.attrs.update(prov)
    obs.to_netcdf(out / "obs_reference.nc")

    # Completeness checks over the whole array.
    for s, strategy in enumerate(strategies):
        for i, m in enumerate(init_months):
            nmiss = int(np.isnan(nino[s, i]).any(axis=-1).sum())
            check(checks, "Nino3.4 complete (start x member)", nmiss == 0, f"{nmiss} member series missing",
                  strategy=strategy, init=f"init{m:02d}")
            check(checks, "IC state complete", not np.isnan(ic[s, i]).any(),
                  f"{int(np.isnan(ic[s, i]).any(axis=(-1, -2)).sum())} starts missing", strategy=strategy, init=f"init{m:02d}")

    pd.DataFrame(sources).to_csv(out / "qc_sources.csv", index=False)
    cdf = pd.DataFrame(checks)
    cdf.to_csv(out / "qc_checks.csv", index=False)
    nfail = int((cdf.status == "FAIL").sum())
    lines = [f"# ENSO study raw extraction QC", "",
             f"- Strategies {strategies}, starts {init_months}, years {years[0]}-{years[-1]}, {nmem} members, {nlead} leads",
             f"- Files read: {len(sources)}; checks recorded: {len(cdf)}, failed: {nfail}; {time.time() - t0:.0f} s", "",
             "Per-member checks are recorded only when they fail; whole-array checks always.", ""]
    for _, r in cdf[(cdf.status == "FAIL") | cdf.check.str.contains("complete|matches|observed")].iterrows():
        lines.append(f"- {r.status} {r.check}: {r.detail} " + " ".join(str(r.get(k)) for k in ("strategy", "init", "member", "region")
                                                                         if k in r and pd.notna(r.get(k))))
    (out / "qc_summary.md").write_text("\n".join(lines) + "\n")
    print(f"{len(cdf)} checks, {nfail} failed; {time.time() - t0:.0f} s; outputs in {out}")
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
