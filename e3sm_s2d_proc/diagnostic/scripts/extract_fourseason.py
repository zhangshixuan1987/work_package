#!/usr/bin/env python
"""Raw Nino3.4 and initial ocean state for the four-season sample (Experiment C): Reanalysis (BruteForce) starts
in Feb/May/Aug/Nov of the 16 selected years (experiments.yaml extra_starts; configs/cv.yaml four_season).

    python extract_fourseason.py --hindcast-root /global/cfs/cdirs/e3sm/S2S2D/post_process \\
        --ic-root /global/cfs/cdirs/e3sm/zhan391/v3.LR.S2D.ENSINT --obs-root /global/cfs/cdirs/e3sm/zhan391/data \\
        --raw-dir RAW --output-dir OUT [--workers 16]

Reads every member exactly as extract_raw.py does (its process_start). The May/Nov starts are read again and
checked against RAW/nino34_raw.nc and RAW/ic_ocean_state.nc (must be identical). Raw values only.

Outputs in OUT:
  nino34_raw.nc       nino34 (init_month, init_year, member, lead), valid_year/valid_month
  ic_ocean_state.nc   ohc/tmean 0-300 and 0-700 m (init_month, init_year, box), the restart at the start date
  obs_predictors.nc   en4_ohc700_prev_month (init_month, init_year, box), HadISST Nino3.4 the month before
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
sys.path.insert(0, str(Path(__file__).resolve().parent))
from util import enso_study as es  # noqa: E402
from extract_raw import process_start, check  # noqa: E402


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--hindcast-root", required=True)
    p.add_argument("--ic-root", required=True)
    p.add_argument("--obs-root", required=True)
    p.add_argument("--raw-dir", required=True, help="extract_raw.py output (May/Nov consistency check)")
    p.add_argument("--output-dir", required=True)
    p.add_argument("--workers", type=int, default=8)
    args = p.parse_args(argv)
    exp, var, reg, cfg, cvc = (es.load_config(n) for n in ("experiments", "variables", "regions", "raw", "cv"))
    fs = cvc["four_season"]
    strategy, months = fs["strategy"], fs["init_months"]
    years = exp["extra_starts"][strategy]["years"]
    scfg = exp["strategies"][strategy]
    nmem, nlead = scfg["members"], scfg["nlead"]
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    grid = es.rc.model_grid()
    weights = es.us_region_weights(grid["lat"].values, grid["lon"].values, reg["us_regions"], reg["conus"])
    tasks = [(args, exp, var, reg, cfg, weights, strategy, m, y) for m in months for y in years]
    nino = np.full((len(months), len(years), nmem, nlead), np.nan)
    qn = [f"{q}_0_{int(d)}m" for q in ("ohc", "tmean") for d in cfg["ic_depths"]]
    ic = np.full((len(months), len(years), len(cfg["ic_boxes"]), len(qn)), np.nan)
    checks = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for k, r in enumerate(pool.map(process_start, tasks, chunksize=1)):
            i, j = months.index(r["init_month"]), years.index(r["year"])
            nino[i, j] = r["nino"]
            if r["ic"] is not None:
                ic[i, j] = [[r["ic"][b][q] for q in qn] for b in cfg["ic_boxes"]]
            checks += r["checks"]
            if (k + 1) % 8 == 0 or k + 1 == len(tasks):
                print(f"{k + 1}/{len(tasks)} starts ({time.time() - t0:.0f} s)", flush=True)

    # Observed predictors the month before each start: EN4 OHC700 box means and HadISST Nino3.4
    prev = {(y, m): ((y, m - 1) if m > 1 else (y - 1, 12)) for y in years for m in months}
    pm = sorted(set(prev.values()))
    oh, _ = es.open_obs_months(args.obs_root, exp, cfg["obs_ic_field"], pm)
    sst, _ = es.open_obs_months(args.obs_root, exp, "SST", pm)
    n34, _ = es.masked_mean(sst, lonlat=reg["boxes"]["Nino3.4"])
    n34 = dict(zip(pm, n34.values))
    en4 = np.full((len(months), len(years), len(cfg["ic_boxes"])), np.nan)
    for b, box in enumerate(cfg["ic_boxes"]):
        mean, _ = es.masked_mean(oh, lonlat=reg["boxes"][box])
        vals = dict(zip(pm, mean.values))
        for i, m in enumerate(months):
            for j, y in enumerate(years):
                en4[i, j, b] = vals[prev[(y, m)]]
    s0 = np.array([[n34[prev[(y, m)]] for y in years] for m in months])

    prov = {"processing_level": "raw values (no anomalies, no drift correction)", "strategy": strategy,
            "source": "configs (experiments extra_starts, cv four_season, raw); reader: extract_raw.process_start",
            "hindcast_root": args.hindcast_root, "obs_root": args.obs_root, "created": time.strftime("%Y-%m-%d %H:%M")}
    vy = np.array([[[es.valid_month(y, m, l)[0] for l in range(nlead)] for y in years] for m in months])
    vm = np.array([[[es.valid_month(y, m, l)[1] for l in range(nlead)] for y in years] for m in months])
    base = {"init_month": months, "init_year": years}
    xr.Dataset({"nino34": (("init_month", "init_year", "member", "lead"), nino,
                           {"units": "degC", "long_name": "Nino3.4 SST, raw",
                            "comment": "model TS where land fraction (lead 0) < %s; lead 0 = start month" % cfg["land_fraction_max"]})},
               coords=dict(base, member=[f"EN{k:02d}" for k in range(nmem)], lead=np.arange(nlead),
                           valid_year=(("init_month", "init_year", "lead"), vy),
                           valid_month=(("init_month", "init_year", "lead"), vm)),
               attrs=prov).to_netcdf(out / "nino34_raw.nc")
    ds = xr.Dataset(coords=dict(base, box=cfg["ic_boxes"]),
                    attrs=dict(prov, source_ic="MPAS-O restart at 00Z of the start date; shared by all members"))
    for k, q in enumerate(qn):
        ds[q] = (("init_month", "init_year", "box"), ic[..., k], {"units": "J/m2" if q.startswith("ohc") else "degC"})
    ds.to_netcdf(out / "ic_ocean_state.nc")
    xr.Dataset({"en4_ohc700_prev_month": (("init_month", "init_year", "box"), en4,
                                          {"units": "J m-2", "long_name": "EN4.2.2 OHC700, month before the start"}),
                "nino34_prev_month": (("init_month", "init_year"), s0,
                                      {"units": "K", "long_name": "HadISST 1.1 Nino3.4, month before the start"})},
               coords=dict(base, box=cfg["ic_boxes"]), attrs=prov).to_netcdf(out / "obs_predictors.nc")

    # Checks: completeness, and May/Nov identical to the 39-year extraction
    check(checks, "Nino3.4 complete (start x member)", not np.isnan(nino).any(),
          f"{int(np.isnan(nino).any(axis=-1).sum())} member series missing")
    check(checks, "IC state complete", not np.isnan(ic).any(), f"{int(np.isnan(ic).any(axis=(-1, -2)).sum())} starts missing")
    raw = xr.open_dataset(Path(args.raw_dir) / "nino34_raw.nc").nino34.sel(strategy=strategy)
    rawic = xr.open_dataset(Path(args.raw_dir) / "ic_ocean_state.nc").sel(strategy=strategy)
    for m in (5, 11):
        i = months.index(m)
        d = float(np.nanmax(abs(nino[i] - raw.sel(init_month=m, init_year=years).values)))
        check(checks, f"Nino3.4 init {m:02d} matches nino34_raw.nc", d < 1e-6, f"max |diff| {d:.1e} degC")
        d = float(np.nanmax(abs(ic[i, :, :, qn.index("tmean_0_700m")]
                                - rawic.tmean_0_700m.sel(init_month=m, init_year=years).values)))
        check(checks, f"IC tmean_0_700m init {m:02d} matches ic_ocean_state.nc", d < 1e-6, f"max |diff| {d:.1e} degC")
    obs = xr.open_dataset(Path(args.raw_dir) / "obs_reference.nc")
    d = float(np.nanmax(abs(en4[[months.index(5), months.index(11)]]
                            - obs.en4_ohc700_prev_month.sel(init_month=[5, 11], init_year=years).values)))
    check(checks, "EN4 OHC700 May/Nov matches obs_reference.nc", d / 1e9 < 1e-6, f"max |diff| {d:.1e} J m-2")
    cdf = pd.DataFrame(checks)
    cdf.to_csv(out / "qc_checks.csv", index=False)
    nfail = int((cdf.status == "FAIL").sum())
    lines = ["# Four-season raw extraction QC", "",
             f"- {strategy}, starts {months}, years {', '.join(map(str, years))}, {nmem} members, {nlead} leads",
             f"- Checks recorded: {len(cdf)}, failed: {nfail}; {time.time() - t0:.0f} s", ""]
    lines += [f"- {r.status} {r.check}: {r.detail}" for r in cdf.itertuples()
              if r.status == "FAIL" or "complete" in r.check or "matches" in r.check]
    (out / "qc_summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return int(nfail > 0)


if __name__ == "__main__":
    sys.exit(main())
