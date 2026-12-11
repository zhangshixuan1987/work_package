#!/usr/bin/env python
"""Observed DJF U.S. precipitation response to ENSO across precipitation products.

    python obs_teleconnection_check.py --obs-root OBS --raw-dir RAW --output-dir OUT [--n-boot 1000]

Checks the observed teleconnection (GPCP v2.3 in le_comparison.py) against other products in the
reference archive, each regionally averaged on its own grid with fractional-overlap weights
(util.enso_study.us_region_weights; same regions as the study):

  GPCP v2.3   GPCPv2.3/1x1/monthly/PRECT.monthly.{year}.nc       mm/day, 1979-
  GPCP v3.3   GPCPv3.3/1x1/monthly/PRECT.monthly.198301-202512.nc mm/day, 1983-
  CMAP        CMAP/precip.mon.mean.nc (2.5 deg, north to south)   mm/day, 1979-2022
  ERA5        ERA5/1x1/monthly/ERA5.en00.PRECT.197901-201812.nc   mm/day, 1979-02 to 2019-01 (by time bounds)

CMAP and GPCP share gauge data over land; ERA5 precipitation is a reanalysis forecast field.
DJF totals use the days of each month (standard calendar). Anomalies: DJF total minus the mean over
the base winters. Regression on HadISST DJF Nino3.4 (obs_reference.nc of the raw archive).
Periods: each product's own 1981/82-2017/18 (GPCP v3.3 from 1983/84) and the common 1983/84-2017/18.

  obs_teleconnection.csv, obs_teleconnection_report.md, region_weights_<product>.nc
"""

from __future__ import annotations

import argparse
import calendar
import glob
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # diagnostic/
from util import enso_study as es  # noqa: E402

PRODUCTS = {
    "GPCP v2.3": dict(files="GPCPv2.3/1x1/monthly/PRECT.monthly.*.nc", var="PRECT", units="mm/day", first=1979),
    "GPCP v3.3": dict(files="GPCPv3.3/1x1/monthly/PRECT.monthly.198301-202512.nc", var="PRECT", units="mm/day", first=1983),
    "CMAP": dict(files="CMAP/precip.mon.mean.nc", var="precip", units="mm/day", first=1979),
    "ERA5": dict(files="ERA5/1x1/monthly/ERA5.en00.PRECT.197901-201812.nc", var="PRECT", units="mm day~S~-1", first=1979),
}
WINTERS = (1981, 2017)
COMMON = (1983, 2017)


def monthly(obs_root, cfg):
    """(month index (year, month) -> 2-D field) for the product, months from bounds or stamps."""
    arrays, months = [], []
    for f in sorted(glob.glob(str(Path(obs_root) / cfg["files"]))):
        with xr.open_dataset(f, decode_times=es.TIME_CODER) as ds:
            u = ds[cfg["var"]].attrs.get("units")
            if u != cfg["units"]:
                raise ValueError(f"{f}: units {u!r}, expected {cfg['units']!r}")
            try:
                ym = es.months_from_bounds(ds)
            except ValueError:
                ym = [(int(t.year), int(t.month)) for t in ds["time"].values]
            da = ds[cfg["var"]].load()
        da = da.drop_vars([c for c in da.coords if c not in ("lat", "lon")]).sortby("lat")
        arrays.append(da)
        months += ym
    da = xr.concat(arrays, "time")
    return da.assign_coords(time=np.arange(len(months))), months


def djf_totals(da, months, weights, winters):
    idx = {m: i for i, m in enumerate(months)}
    rows = {}
    for wy in winters:
        wm = [(wy, 12), (wy + 1, 1), (wy + 1, 2)]
        if not all(m in idx for m in wm):
            continue
        tot = sum(da.isel(time=idx[m]) * calendar.monthrange(*m)[1] for m in wm)
        vals = {}
        for r in weights["region"].values:
            v, info = es.region_mean(tot, weights["weight"].sel(region=r, drop=True))
            if info["n_missing"]:
                raise ValueError(f"DJF {wy}: {info['n_missing']} missing cells in {r}")
            vals[str(r)] = float(v)
        rows[wy] = vals
    return pd.DataFrame.from_dict(rows, orient="index")


def regress(x, y):
    x, y = x - x.mean(), y - y.mean()
    return float((x * y).sum() / (x * x).sum()), float((x * y).sum() / np.sqrt((x * x).sum() * (y * y).sum()))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--obs-root", required=True)
    p.add_argument("--raw-dir", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--n-boot", type=int, default=1000)
    args = p.parse_args(argv)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    reg = es.load_config("regions")
    ob = xr.open_dataset(Path(args.raw_dir) / "obs_reference.nc")
    n = pd.Series(ob["nino34_obs"].values, index=pd.MultiIndex.from_arrays([ob["obs_year"].values, ob["obs_month"].values]))
    n34 = {}
    for wy in range(WINTERS[0], WINTERS[1] + 1):
        k = [(wy, 12), (wy + 1, 1), (wy + 1, 2)]
        n34[wy] = float(np.mean([n[x] for x in k]))
    n34 = pd.Series(n34)
    n34 = n34 - n34.loc[1983:2010].mean()  # anomaly; the regression is unaffected by the offset

    rows, totals = [], {}
    rng = np.random.default_rng(0)
    for name, cfg in PRODUCTS.items():
        da, months = monthly(args.obs_root, cfg)
        w = es.us_region_weights(da["lat"].values, da["lon"].values, reg["us_regions"], reg["conus"])
        w.to_netcdf(out / f"region_weights_{name.replace(' ', '_').replace('.', '')}.nc")
        t = djf_totals(da, months, w, range(max(WINTERS[0], cfg["first"]), WINTERS[1] + 1))
        totals[name] = t
        for period, (a, b) in (("own", (max(WINTERS[0], cfg["first"]), WINTERS[1])), ("common", COMMON)):
            sub = t.loc[a:b]
            x = n34.loc[sub.index].values
            draws = [rng.integers(0, len(x), len(x)) for _ in range(args.n_boot)]
            for r in sub.columns:
                y = sub[r].values - sub[r].values.mean()
                bs, cc = regress(x, y)
                bb = [regress(x[i], y[i])[0] for i in draws]
                rows.append(dict(product=name, period=f"{a}/{a + 1}-{b}/{b + 1}", period_kind=period, region=r,
                                 n_winters=len(x), slope_mm_per_degC=bs, slope_p05=np.percentile(bb, 5),
                                 slope_p95=np.percentile(bb, 95), corr=cc, mean_djf_mm=float(sub[r].mean())))
        print(f"{name}: {len(t)} winters ({time.time() - t0:.0f} s)", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(out / "obs_teleconnection.csv", index=False)

    # agreement of the DJF series between products (common winters)
    common = sorted(set.intersection(*[set(t.loc[COMMON[0]:COMMON[1]].index) for t in totals.values()]))
    agree = []
    for r in totals["GPCP v2.3"].columns:
        ref = totals["GPCP v2.3"].loc[common, r]
        agree.append({"region": r, **{f"r vs GPCP v2.3: {k}": f"{np.corrcoef(ref, t.loc[common, r])[0, 1]:.2f}"
                                      for k, t in totals.items() if k != "GPCP v2.3"}})
    c = df[df.period_kind == "common"]
    tab = c.pivot_table(index="region", columns="product", values="slope_mm_per_degC").round(1)
    cor = c.pivot_table(index="region", columns="product", values="corr").round(2)
    ci = c.assign(s=[f"{a:+.1f} ({b:+.1f}, {d:+.1f})" for a, b, d in zip(c.slope_mm_per_degC, c.slope_p05, c.slope_p95)]
                  ).pivot(index="region", columns="product", values="s")

    def md(d):
        d = d.reset_index()
        cols = [str(x) for x in d.columns]
        return "\n".join(["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)] +
                         ["| " + " | ".join(str(v) for v in r) + " |" for r in d.itertuples(index=False)])
    rep = ["# Observed DJF precipitation response to ENSO: product comparison", "",
           f"Regression of DJF regional totals on HadISST DJF Nino3.4; common winters {COMMON[0]}/{COMMON[0] + 1}-"
           f"{COMMON[1]}/{COMMON[1] + 1} ({len(common)} winters). 5-95% intervals from {args.n_boot} resamples of winters. "
           "Each product is averaged on its own grid with fractional-overlap weights.", "",
           "## Slope (mm per degC), 5-95%", "", md(ci), "", "## Correlation", "", md(cor), "",
           "## Year-to-year agreement of the DJF regional totals with GPCP v2.3 (correlation, common winters)", "",
           md(pd.DataFrame(agree).set_index("region")), ""]
    (out / "obs_teleconnection_report.md").write_text("\n".join(rep) + "\n")
    print("\n".join(rep))
    _ = tab
    print(f"done ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    sys.exit(main())
