#!/usr/bin/env python
"""ENSO study: free-running E3SMv3 LR large ensemble (25 members), raw monthly indices 1980-2019.

    python extract_le.py --le-root ROOT --weights REGION_WEIGHTS --ocean-mask MASK --output-dir OUT [--workers 8]

ROOT: the LE post-processing root (experiments.yaml free_running, layout_atm; the cmip_ts names
carry wrong defaults, members are identified by folder). REGION_WEIGHTS: us_region_weights.nc of the
raw archive; MASK: ocean_mask.nc of extract_stress.py (same 180x360 grid). Raw values only.

  le_raw.nc  nino34 (member, time) degC: ts over ocean in the Nino3.4 box
             tauu_box (member, time, box) N m-2: CMOR tauu (stress on the surface, ERA5 convention)
             precip_djf (member, winter_year, region) mm: DJF total, winter_year = year of December
  qc_checks.csv, qc_summary.md
Months from the lower time bound; calendar from the files (noleap).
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

YEARS = (1980, 2019)  # five-year files 1980-84 ... 2015-19
FIELDS = {"ts": "K", "tauu": "Pa", "pr": "kg m-2 s-1"}
BOXES = ["Nino3.4", "Nino4", "EqPac_W"]


def open_member_field(root, layout, member, var):
    arrays, months, cal = [], [], ""
    for y0 in range(YEARS[0], YEARS[1] + 1, 5):
        path = Path(root) / layout.format(member=member, var=var, y0=y0, y1=y0 + 4)
        with xr.open_dataset(path, decode_times=es.TIME_CODER) as ds:
            if ds[var].attrs.get("units") != FIELDS[var]:
                raise ValueError(f"{path}: units {ds[var].attrs.get('units')!r}, expected {FIELDS[var]!r}")
            months += es.months_from_bounds(ds)
            cal = ds["time"].encoding.get("calendar", "")
            arrays.append(ds[var].load())
    da = xr.concat(arrays, "time")
    da = da.drop_vars([c for c in da.coords if c not in ("lat", "lon")])
    expected = [(y, m) for y in range(YEARS[0], YEARS[1] + 1) for m in range(1, 13)]
    if months != expected:
        raise ValueError(f"{member} {var}: months not consecutive {YEARS}")
    return da.assign_coords(time=np.arange(len(months))), months, cal


def process_member(task):
    root, layout, member, reg, weights, ocean = task
    checks = []
    ts, months, cal = open_member_field(root, layout, member, "ts")
    n34, info = es.masked_mean(ts - 273.15, mask=ocean, lonlat=reg["boxes"]["Nino3.4"])
    checks.append({"check": "Nino3.4 no missing cells", "status": "PASS" if info["n_missing"] == 0 else "FAIL",
                   "detail": f"{info['n_cells']} cells", "member": member})
    tu, m2, _ = open_member_field(root, layout, member, "tauu")
    tb = xr.concat([es.masked_mean(tu, mask=ocean, lonlat=reg["boxes"][b])[0] for b in BOXES], "box")
    pr, m3, _ = open_member_field(root, layout, member, "pr")
    if not (months == m2 == m3):
        raise ValueError(f"{member}: field months differ")
    pr = pr * 86400.0  # mm/day
    winters = list(range(YEARS[0], YEARS[1]))
    pdjf = np.full((len(winters), weights.sizes["region"]), np.nan)
    for i, wy in enumerate(winters):
        wm = [(wy, 12), (wy + 1, 1), (wy + 1, 2)]
        idx = [months.index(m) for m in wm]
        tot = es.season_total(pr.isel(time=idx), [m[0] for m in wm], [m[1] for m in wm], cal)
        for k, r in enumerate(weights["region"].values):
            v, rinfo = es.region_mean(tot, weights["weight"].sel(region=r, drop=True))
            if rinfo["n_missing"]:
                checks.append({"check": "region no missing cells", "status": "FAIL", "detail": f"{rinfo['n_missing']}",
                               "member": member, "region": str(r)})
            pdjf[i, k] = float(v)
    ok = bool(((n34 > 15) & (n34 < 35)).all()) and float(abs(tb).max()) < 0.5
    checks.append({"check": "ranges (Nino3.4 15-35 degC, |tauu box| < 0.5 N m-2)", "status": "PASS" if ok else "FAIL",
                   "detail": f"Nino3.4 {float(n34.min()):.2f}..{float(n34.max()):.2f}", "member": member})
    return dict(member=member, n34=n34.values, tb=tb.transpose("time", "box").values, pdjf=pdjf, cal=cal,
                months=months, checks=checks)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--le-root", required=True)
    p.add_argument("--weights", required=True)
    p.add_argument("--ocean-mask", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--workers", type=int, default=8)
    args = p.parse_args(argv)
    exp, reg = es.load_config("experiments"), es.load_config("regions")
    fr = exp["free_running"]
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    weights = xr.open_dataset(args.weights).load()
    ocean = xr.open_dataset(args.ocean_mask)["ocean"].astype(bool).load()
    members = fr["members"]
    tasks = [(args.le_root, fr["layout_atm"], m, reg, weights, ocean) for m in members]
    res, checks = {}, []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for k, r in enumerate(pool.map(process_member, tasks)):
            res[r["member"]] = r
            checks += r["checks"]
            print(f"{k + 1}/{len(members)} members ({time.time() - t0:.0f} s)", flush=True)
    months = res[members[0]]["months"]
    winters = list(range(YEARS[0], YEARS[1]))
    ds = xr.Dataset(
        {"nino34": (("member", "time"), np.array([res[m]["n34"] for m in members]), {"units": "degC"}),
         "tauu_box": (("member", "time", "box"), np.array([res[m]["tb"] for m in members]),
                      {"units": "N m-2", "convention": "CMOR tauu: stress on the surface (ERA5 convention)"}),
         "precip_djf": (("member", "winter_year", "region"), np.array([res[m]["pdjf"] for m in members]),
                        {"units": "mm", "long_name": "DJF total, winter_year = year of December"})},
        coords={"member": members, "time": np.arange(len(months)), "year": ("time", [m[0] for m in months]),
                "month": ("time", [m[1] for m in months]), "box": BOXES, "winter_year": winters,
                "region": weights["region"].values},
        attrs={"processing_level": "raw values", "source": f"{args.le_root} ({fr['case']}, cmip_ts monthly)",
               "forcing": "historical to 2014, SSP2-4.5 from 2015 (investigator-confirmed; configs/enso_study/forcing.yaml)",
               "ocean_mask": args.ocean_mask, "region_weights": args.weights, "calendar": res[members[0]]["cal"],
               "created": time.strftime("%Y-%m-%d %H:%M")})
    ds.to_netcdf(out / "le_raw.nc")
    cdf = pd.DataFrame(checks)
    cdf.to_csv(out / "qc_checks.csv", index=False)
    nfail = int((cdf.status == "FAIL").sum())
    lines = ["# LE extraction QC", "", f"- {len(members)} members, {YEARS[0]}-{YEARS[1]}; checks {len(cdf)}, failed {nfail}; "
             f"{time.time() - t0:.0f} s", ""] + [f"- {r.status} {r.check}: {r.detail} {r.member}" for r in cdf.itertuples()]
    (out / "qc_summary.md").write_text("\n".join(lines) + "\n")
    print(f"{len(cdf)} checks, {nfail} failed; outputs in {out}")


if __name__ == "__main__":
    sys.exit(main())
