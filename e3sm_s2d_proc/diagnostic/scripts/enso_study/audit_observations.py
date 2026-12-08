#!/usr/bin/env python
"""Audit observation coverage and metadata against the months the hindcasts verify.

    python audit_observations.py --obs-root ROOT --valid-times FILE --output-dir DIR

FILE: a netCDF with ``valid_year`` and ``valid_month`` read from the hindcast files (nino34_raw.nc
of the extraction); the required months are their union. For each product in experiments.yaml
``observations``: variable attributes, calendar, months present (from the lower time bound when the
file has bounds), required months missing. ERA5 TAUX/TAUY: required months missing from the
monthly file are looked up in the 6-hourly archive (complete = 4 records per day), and the two are
compared where they overlap. Nothing is downloaded or filled.
"""

from __future__ import annotations

import argparse
import calendar
import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # diagnostic/
from util import enso_study as es  # noqa: E402


def months_of(ds):
    try:
        return es.months_from_bounds(ds)
    except ValueError:
        return [(int(t.year), int(t.month)) for t in ds["time"].values]


def fmt(ms):
    if not ms:
        return "none"
    return f"{ms[0][0]}-{ms[0][1]:02d} .. {ms[-1][0]}-{ms[-1][1]:02d} ({len(ms)})"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--obs-root", required=True)
    p.add_argument("--valid-times", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--compare-year", type=int, default=2018)
    args = p.parse_args(argv)
    exp = es.load_config("experiments")
    with xr.open_dataset(args.valid_times) as v:
        need = sorted({(int(y), int(m)) for y, m in zip(v["valid_year"].values.ravel(), v["valid_month"].values.ravel())})
    rows, lines = [], ["# Observation coverage and metadata audit", "",
                       f"Required months (union of hindcast valid months from `{args.valid_times}`): {fmt(need)}", ""]
    for name, cfg in exp["observations"].items():
        pattern = cfg["layout"].replace("{year}", "*")
        files = sorted(glob.glob(str(Path(args.obs_root) / pattern)))
        have, attrs, cal = [], {}, ""
        for f in files:
            with xr.open_dataset(f, decode_times=es.TIME_CODER) as ds:
                have += months_of(ds)
                if not attrs:
                    attrs = {k: str(x) for k, x in ds[cfg["var"]].attrs.items()}
                    cal = ds["time"].encoding.get("calendar", ds["time"].attrs.get("calendar", ""))
        have = sorted(set(have))
        miss = [m for m in need if m not in set(have)]
        row = {"product": name, "source": cfg["product"], "files": len(files), "pattern": pattern, "months": fmt(have),
               "calendar": cal, "units_attr": attrs.get("units", ""), "units_expected": cfg["units"],
               "long_name": attrs.get("long_name", ""), "required_missing": fmt(miss)}
        if "layout_6hourly" in cfg and miss:
            got, short = [], []
            for y in sorted({m[0] for m in miss}):
                f6 = Path(args.obs_root) / cfg["layout_6hourly"].format(year=y)
                if not f6.is_file():
                    continue
                with xr.open_dataset(f6, decode_times=es.TIME_CODER) as d:
                    t = d["time"].values
                    a6 = {k: str(x) for k, x in d[cfg["var"]].attrs.items()}
                    for m in [m for m in miss if m[0] == y]:
                        n = sum(1 for x in t if (x.year, x.month) == m)
                        (got if n == 4 * calendar.monthrange(*m)[1] else short).append(m)
            row.update(sixhourly_attrs="; ".join(f"{k}={x}" for k, x in a6.items()),
                       sixhourly_complete_for_missing=fmt(got),
                       still_missing=fmt([m for m in miss if m not in set(got)]))
            # monthly means of the 6-hourly file against the monthly file, one overlap year
            f6 = Path(args.obs_root) / cfg["layout_6hourly"].format(year=args.compare_year)
            mfile = files[0]
            with xr.open_dataset(f6, decode_times=es.TIME_CODER) as d, xr.open_dataset(mfile, decode_times=es.TIME_CODER) as mo:
                m6 = d[cfg["var"]].groupby("time.month").mean()
                idx = [i for i, ym in enumerate(months_of(mo)) if ym[0] == args.compare_year]
                mm = mo[cfg["var"]].isel(time=idx)
                box = dict(lat=slice(-5, 5), lon=slice(160, 250))
                diff_box = float(abs(m6.sel(**box).mean(("lat", "lon")).values - mm.sel(**box).mean(("lat", "lon")).values).max())
                diff = (m6.values - mm.values)
                row.update(compare_year=args.compare_year, max_abs_diff_eqpac_boxmean=f"{diff_box:.2e}",
                           rms_diff_global=f"{np.sqrt(np.nanmean(diff**2)):.3e}",
                           rms_diff_60S_60N=f"{np.sqrt(np.nanmean(diff[:, 30:150] ** 2)):.3e}")
        rows.append(row)
        lines += [f"## {name} ({cfg['product']})", ""] + [f"- {k}: {x}" for k, x in row.items() if k not in ("product",)] + [""]
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out / "obs_audit.csv", index=False)
    (out / "obs_audit.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    sys.exit(main())
