#!/usr/bin/env python
"""Raw XRO box means of the hindcasts: every strategy, start, member and lead.

    python extract_xro_hc.py --hindcast-root ROOT --ocean-mask MASK --output-dir OUT [--workers 16]

ROOT: hindcast post-processing root (experiments.yaml hindcast_layout). MASK: ocean_mask.nc of
extract_stress.py (model LANDFRAC < 0.5). Starts: FOSIR and Reanalysis May and November 1980-2018
(the study starts), plus the Reanalysis (BruteForce) February and August starts on disk (16 years each,
1980-2015), which give the early leads in every season. Missing starts are listed in QC, not skipped
silently.

Boxes and averaging as extract_xro_le.py: util/xro_case.SST_BOXES on TS over ocean cells (degC) and
WWV_BOX on OHC700 (enso_study.open_hindcast_member: J per native cell / native cell area; here GJ m-2).

  hc_xro_boxes.nc  box (strategy, init_month, init_year, member, lead, box_name); NaN where no start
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

STRATEGIES = ["FOSIR", "Reanalysis"]
INIT_MONTHS = [2, 5, 8, 11]
EXTRA = {"Reanalysis": [2, 8]}          # starts outside the study's May/Nov design, used for XRO only
YEARS = (1980, 2018)
NMEM = 10
NLEAD = 24
BOXES = list(xc.SST_BOXES) + ["WWV"]


def start_exists(root, exp, strategy, year, month):
    case = es.case_prefix(exp, strategy)
    return (Path(root) / f"{case}_{year}{month:02d}0100").is_dir()


def process(task):
    root, exp, var, strategy, year, month, member, ocean = task
    ts, qc1 = es.open_hindcast_member(root, exp, var, strategy, year, month, member, "TS")
    ts = ts.where(ocean)
    ohc, qc2 = es.open_hindcast_member(root, exp, var, strategy, year, month, member, "OHC700")
    out = np.column_stack([rc.box_mean(ts, box).values for box in xc.SST_BOXES.values()]
                          + [rc.box_mean(ohc * 1e-9, xc.WWV_BOX).values])
    return dict(key=(strategy, month, year, member), boxes=out, path_ts=qc1["path"], path_ohc=qc2["path"])


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ("--hindcast-root", "--ocean-mask", "--output-dir"):
        p.add_argument(a, required=True)
    p.add_argument("--workers", type=int, default=16)
    args = p.parse_args(argv)
    exp, var = es.load_config("experiments"), es.load_config("variables")
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    ocean = xr.open_dataset(args.ocean_mask)["ocean"].astype(bool).load()
    checks, tasks = [], []
    years = list(range(YEARS[0], YEARS[1] + 1))
    for s in STRATEGIES:
        for mth in INIT_MONTHS:
            study = mth in exp["strategies"][s]["init_months"]
            if not study and mth not in EXTRA.get(s, []):
                continue
            have = [y for y in years if start_exists(args.hindcast_root, exp, s, y, mth)]
            miss = [y for y in years if y not in have]
            checks.append(dict(check=f"{s} init {mth:02d} starts on disk", status="PASS" if (not study or not miss) else "MISSING",
                               detail=f"{len(have)} starts" + (f"; absent {miss}" if study and miss else
                                                               (f": {have}" if not study else ""))))
            tasks += [(args.hindcast_root, exp, var, s, y, mth, m, ocean) for y in have for m in range(NMEM)]
    box = np.full((len(STRATEGIES), len(INIT_MONTHS), len(years), NMEM, NLEAD, len(BOXES)), np.nan)
    failed = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = [pool.submit(process, t) for t in tasks]
        for k, f in enumerate(futs):
            t = tasks[k]
            try:
                r = f.result()
            except Exception as e:  # noqa: BLE001 - every failure is recorded, none silently skipped
                failed.append(f"{t[3]} {t[4]}-{t[5]:02d} EN{t[6]:02d}: {e}")
                continue
            s, mth, y, m = r["key"]
            box[STRATEGIES.index(s), INIT_MONTHS.index(mth), years.index(y), m] = r["boxes"]
            if (k + 1) % 200 == 0:
                print(f"{k + 1}/{len(tasks)} members ({time.time() - t0:.0f} s)", flush=True)
    checks.append(dict(check="member files read", status="PASS" if not failed else "FAIL",
                       detail=f"{len(tasks) - len(failed)}/{len(tasks)}" + ("; " + " | ".join(failed[:10]) if failed else "")))
    have = np.isfinite(box[..., 0, 0])
    nmiss_inside = int((np.isnan(box) & have[..., None, None]).sum())
    checks.append(dict(check="no missing values inside read members", status="PASS" if nmiss_inside == 0 else "FAIL",
                       detail=f"{nmiss_inside} missing"))
    n34 = box[..., 0][np.isfinite(box[..., 0])]
    ok = n34.size > 0 and n34.min() > 15 and n34.max() < 35
    checks.append(dict(check="Nino34 raw 15-35 degC", status="PASS" if ok else "FAIL",
                       detail=f"{n34.min():.2f}..{n34.max():.2f}" if n34.size else "no values read"))
    ds = xr.Dataset(
        {"box": (("strategy", "init_month", "init_year", "member", "lead", "box_name"), box,
                 {"long_name": "raw box mean", "units": "degC (SST boxes), GJ m-2 (WWV)"})},
        coords={"strategy": STRATEGIES, "init_month": INIT_MONTHS, "init_year": years, "member": np.arange(NMEM),
                "lead": np.arange(NLEAD), "box_name": BOXES},
        attrs={"processing_level": "raw box means", "lead": "lead 0 = start month",
               "boxes": str({**xc.SST_BOXES, "WWV": xc.WWV_BOX}), "hindcast_root": args.hindcast_root,
               "ocean_mask": args.ocean_mask,
               "starts": "FOSIR, Reanalysis May/Nov 1980-2018; Reanalysis Feb/Aug as on disk (XRO only)",
               "created": time.strftime("%Y-%m-%d %H:%M")})
    ds.to_netcdf(out / "hc_xro_boxes.nc")
    cdf = pd.DataFrame(checks)
    cdf.to_csv(out / "qc_checks.csv", index=False)
    nbad = int((cdf.status != "PASS").sum())
    lines = ["# Hindcast XRO box extraction QC", "", f"- {len(tasks)} member runs; checks {len(cdf)}, not passed {nbad}; "
             f"{time.time() - t0:.0f} s", ""] + [f"- {r['status']} {r['check']}: {r['detail']}" for _, r in cdf.iterrows()]
    (out / "qc_summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    sys.exit(main())
