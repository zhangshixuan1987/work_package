#!/usr/bin/env python
"""Raw XRO box means of the free-running large ensemble (LE), 25 members, 1850-2049.

    python extract_xro_le.py --le-root ROOT --map-dir MAPS --ocean-mask MASK --output-dir OUT [--workers 8]

ROOT: LE post-processing root (experiments.yaml free_running). MAPS: directory holding the remap file
named in the ocean files' map_file attribute (an LCRC path; only the file name is used). MASK:
ocean_mask.nc of extract_stress.py (model LANDFRAC < 0.5, the rule rtenso_case applies to observed SST).

Boxes are those of util/xro_case.py (SST_BOXES, WWV_BOX), averaged with rtenso_case.box_mean
(cos-lat weights, missing cells skipped):
  SST boxes  CMOR ts over ocean cells, degC
  WWV        MPAS oceanHeatContentSfcTo700m / native cell area (rtenso_case.mpas_cell_area), GJ m-2.
             The MPAS level sits ~273 K x rho0 cp 700 m above EN4 (le_feedbacks.py); only anomalies are used.
Box means of raw fields equal box means of anomalies because the masks do not change in time.

  le_xro_boxes.nc   box (member, time, box) raw values, months from the time bounds / xtime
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

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # diagnostic/
from util import enso_study as es  # noqa: E402
from util import rtenso_case as rc  # noqa: E402
from util import xro_case as xc  # noqa: E402

YEARS = (1850, 2049)
OHC_VAR = "timeMonthly_avg_oceanHeatContentSfcTo700m"
BOXES = list(xc.SST_BOXES) + ["WWV"]


def expected_months():
    return [(y, m) for y in range(YEARS[0], YEARS[1] + 1) for m in range(1, 13)]


def member_boxes(task):
    root, fr, member, ocean, map_dir = task
    checks, cols = [], {}
    months, arrays = [], []
    for y0 in range(YEARS[0], YEARS[1] + 1, 5):
        path = Path(root) / fr["layout_atm"].format(member=member, var="ts", y0=y0, y1=y0 + 4)
        with xr.open_dataset(path, decode_times=es.TIME_CODER) as ds:
            if ds["ts"].attrs.get("units") != "K":
                raise ValueError(f"{path}: units {ds['ts'].attrs.get('units')!r}")
            months += es.months_from_bounds(ds)
            da = ds["ts"].load()
        da = da.drop_vars([c for c in da.coords if c not in ("lat", "lon")]).where(ocean) - 273.15
        arrays.append(xr.Dataset({b: rc.box_mean(da, box) for b, box in xc.SST_BOXES.items()}))
    if months != expected_months():
        raise ValueError(f"{member} ts: months not consecutive {YEARS}")
    sst = xr.concat(arrays, "time")
    ohc, omonths, maps = [], [], set()
    for y0 in range(YEARS[0], YEARS[1] + 1, 5):
        path = Path(root) / fr["layout_ocn"].format(member=member, var=OHC_VAR, y0=y0, y1=y0 + 4)
        with xr.open_dataset(path, decode_times=False) as ds:
            if ds[OHC_VAR].attrs.get("units") != "J":
                raise ValueError(f"{path}: units {ds[OHC_VAR].attrs.get('units')!r}")
            omonths += es.months_from_xtime(ds)
            maps.add(Path(ds.attrs["map_file"]).name)
            da = ds[OHC_VAR].load()
        if len(maps) != 1:
            raise ValueError(f"{member}: several map files {maps}")
        map_file = Path(map_dir) / next(iter(maps))
        da = da.drop_vars([c for c in da.coords if c not in ("lat", "lon")])
        ohc.append(rc.box_mean(da / rc.mpas_cell_area(str(map_file)).values * 1e-9, xc.WWV_BOX))
    if omonths != expected_months():
        raise ValueError(f"{member} OHC700: months not consecutive {YEARS}")
    wwv = xr.concat(ohc, "time")
    out = np.column_stack([sst[b].values for b in xc.SST_BOXES] + [wwv.values])
    # QC: the box combination of xro_case.state_vector on one full month equals the box means used here
    k = 12 * (1997 - YEARS[0]) + 11  # Dec 1997
    path = Path(root) / fr["layout_atm"].format(member=member, var="ts", y0=1995, y1=1999)
    with xr.open_dataset(path, decode_times=es.TIME_CODER) as ds:
        f = ds["ts"].isel(time=k - 12 * (1995 - YEARS[0])).load()
    f = f.drop_vars([c for c in f.coords if c not in ("lat", "lon")]).where(ocean) - 273.15
    sv = xc.state_vector(f, f)  # WWV slot unused here
    d = abs(float(sv["Nino34"]) - out[k, BOXES.index("Nino34")]) + abs(float(sv["IOD"]) - (out[k, BOXES.index("IODw")] - out[k, BOXES.index("IODe")]))
    checks.append(dict(member=member, check="box means equal xro_case.state_vector (Dec 1997 Nino34, IOD)",
                       status="PASS" if d < 1e-6 else "FAIL", detail=f"|diff| {d:.2e}"))
    nmiss = int(np.isnan(out).sum())
    checks.append(dict(member=member, check="no missing box values 1850-2049", status="PASS" if nmiss == 0 else "FAIL",
                       detail=f"{nmiss} missing"))
    ok = 15 < np.nanmin(out[:, 0]) and np.nanmax(out[:, 0]) < 35
    checks.append(dict(member=member, check="Nino34 raw 15-35 degC", status="PASS" if ok else "FAIL",
                       detail=f"{np.nanmin(out[:, 0]):.2f}..{np.nanmax(out[:, 0]):.2f}; WWV raw "
                              f"{np.nanmin(out[:, -1]):.2f}..{np.nanmax(out[:, -1]):.2f} GJ m-2; map {map_file}"))
    return dict(member=member, boxes=out, checks=checks)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ("--le-root", "--map-dir", "--ocean-mask", "--output-dir"):
        p.add_argument(a, required=True)
    p.add_argument("--workers", type=int, default=8)
    args = p.parse_args(argv)
    fr = es.load_config("experiments")["free_running"]
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    ocean = xr.open_dataset(args.ocean_mask)["ocean"].astype(bool).load()
    members = fr["members"]
    res, checks = {}, []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for k, r in enumerate(pool.map(member_boxes, [(args.le_root, fr, m, ocean, args.map_dir) for m in members])):
            res[r["member"]] = r
            checks += r["checks"]
            print(f"{k + 1}/{len(members)} members ({time.time() - t0:.0f} s)", flush=True)
    months = expected_months()
    ds = xr.Dataset(
        {"box": (("member", "time", "box_name"), np.array([res[m]["boxes"] for m in members]),
                 {"long_name": "raw box mean", "units": "degC (SST boxes), GJ m-2 (WWV)"})},
        coords={"member": members, "time": np.arange(len(months)), "year": ("time", [m[0] for m in months]),
                "month": ("time", [m[1] for m in months]), "box_name": BOXES},
        attrs={"processing_level": "raw box means", "boxes": str({**xc.SST_BOXES, "WWV": xc.WWV_BOX}),
               "source": f"{args.le_root} ({fr['case']}): cmip_ts ts; MPAS {OHC_VAR}",
               "ocean_mask": args.ocean_mask, "map_dir": args.map_dir,
               "forcing": "historical to 2014, SSP2-4.5 from 2015 (configs/enso_study/forcing.yaml)",
               "calendar": "noleap", "created": time.strftime("%Y-%m-%d %H:%M")})
    ds.to_netcdf(out / "le_xro_boxes.nc")
    cdf = pd.DataFrame(checks)
    cdf.to_csv(out / "qc_checks.csv", index=False)
    nfail = int((cdf.status != "PASS").sum())
    lines = ["# LE XRO box extraction QC", "", f"- {len(members)} members, {YEARS[0]}-{YEARS[1]}; checks {len(cdf)}, "
             f"not passed {nfail}; {time.time() - t0:.0f} s", ""] + \
            [f"- {r['status']} {r['check']}: {r['detail']} ({r['member']})" for _, r in cdf.iterrows()]
    (out / "qc_summary.md").write_text("\n".join(lines) + "\n")
    print(f"{len(cdf)} checks, {nfail} not passed; outputs in {out}")


if __name__ == "__main__":
    sys.exit(main())
