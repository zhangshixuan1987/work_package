#!/usr/bin/env python
"""The 1999 regime: initial-condition part vs model part (notebook 40 §19).

Two questions, both on study data already on disk (no new extraction):

1. Does the free-running LE reproduce the observed change across 1999? For each LE member and for observations:
   mean(1999-2018) - mean(1980-1998) and the 1980-2018 linear trend of Nino-3.4 SST (HadISST), 0-700 m mean
   temperature in EqPac_W / EqPac_E / EqPac_h and the W - E difference (EN4), and Nino-4 zonal stress (ERA5, from 1980-05 as extracted for the hindcasts);
   the rank of the observed value among the members. Raw monthly values (shift and trend need no anomalies).
2. Does the ocean initial state follow it? Restart D20 (extract_d20.py: box means and the 2S-2N longitude
   profile) of FOSIR and Reanalysis against EN4 D20 of the month before the start, and Reanalysis - FOSIR (which
   does not depend on EN4): shift across 1999, its t value (Welch) and the best single break year (1985-2013,
   least squares), per start month (May, Nov; 39 years).

3. With --obs-root: the equatorial (2S-2N) temperature section of the first forecast month (ocean_evolution.nc
   t_eq, lead 0, ensemble mean, 35 levels to ~470 m) for both systems against EN4.2.2 (month before the start,
   interpolated to the model layer depths), and Reanalysis - FOSIR: shift across 1999 by longitude and depth, Welch t
   of Reanalysis - FOSIR, and layer/region means. Tests whether the CFSR discontinuity reaches below the thermocline.

Outputs (--output-dir): le_shift.csv, ic_d20_shift.csv, ic_d20_profile_shift.csv, [ic_t_section_shift.nc,
ic_t_layer_shift.csv], qc_checks.csv, regime_report.md.
"""
import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from util import enso_study as es  # noqa: E402

RHO_CP_700 = 1026.0 * 3996.0 * 700.0
BREAK = 1999
YEARS = (1980, 2018)


def shift(x, yr):
    x = np.asarray(x, float)
    a = (yr >= BREAK) & (yr <= YEARS[1])
    b = (yr >= YEARS[0]) & (yr < BREAK)
    return np.nanmean(x[..., a], -1) - np.nanmean(x[..., b], -1)


def trend(x, yr):
    s = (yr >= YEARS[0]) & (yr <= YEARS[1])
    x = np.asarray(x, float)[..., s]
    return np.polyfit(yr[s].astype(float), x.T, 1)[0] * 10.0


def step_test(x, yrs):
    ok = np.isfinite(x)
    x, y = x[ok], yrs[ok]
    a = y >= BREAK
    d = x[a].mean() - x[~a].mean()
    se = np.sqrt(x[a].var(ddof=1) / a.sum() + x[~a].var(ddof=1) / (~a).sum())

    def sse(b):
        lo, hi = x[y < b], x[y >= b]
        return ((lo - lo.mean()) ** 2).sum() + ((hi - hi.mean()) ** 2).sum()
    best = min(range(1985, 2014), key=sse)
    return d, d / se, best, int(ok.sum())


LAYERS = [(0, 50), (50, 150), (150, 250), (250, 350), (350, 480)]
REGIONS = {"W 130-160E": (130, 160), "C 160E-150W": (160, 210), "E 150-90W": (210, 270)}


def en4_eq_section(path, lon_bins, zm):
    """EN4 2S-2N cos-weighted temperature (degC) in 1-degree longitude bins, interpolated to depths zm."""
    with xr.open_dataset(path) as ds:
        t = ds.temperature.isel(time=0).sel(lat=slice(-2.0, 2.0), lon=slice(119.5, 280.5)).load()
        z = ds.depth.values.astype(float)
    w = np.cos(np.deg2rad(t.lat.values))[None, :, None]
    v = t.values - 273.15                                            # (depth, lat, lon)
    ok = np.isfinite(v)
    prof = np.where(ok, v, 0).__mul__(w).sum(1) / np.where(ok, w, 0).sum(1)     # (depth, lon)
    lon = t.lon.values
    out = np.full((len(lon_bins), len(zm)), np.nan)
    for i, lb in enumerate(lon_bins):
        sel = np.floor(lon) == np.floor(lb)
        if not sel.any():
            continue
        col = np.nanmean(prof[:, sel], axis=1)
        good = np.isfinite(col)
        if good.sum() > 1:
            out[i] = np.interp(zm, z[good], col[good], right=np.nan)
    return out


def t_section(data, obs_root, yrs, checks):
    ev = xr.open_dataset(data / "ocean_evolution" / "ocean_evolution.nc")
    lon = ev.lon.values
    zm = ev.z_eq.sel(lead=0).mean(("strategy", "init_month", "init_year", "lon")).values
    en4_dir = obs_root / "ENv4.2.2" / "raw_data"
    a = yrs >= BREAK
    secs, rows = {}, []
    for m in (5, 11):
        R = ev.t_eq.sel(strategy="Reanalysis", init_month=m, lead=0).transpose("init_year", "lon", "level").values
        F = ev.t_eq.sel(strategy="FOSIR", init_month=m, lead=0).transpose("init_year", "lon", "level").values
        O = np.full_like(R, np.nan)
        nfound = 0
        for k, y in enumerate(yrs):
            pm = pd.Timestamp(int(y), m, 1) - pd.DateOffset(months=1)
            f = en4_dir / f"{pm.year}" / f"EN.4.2.2.f.analysis.g10.{pm.year}{pm.month:02d}.nc"
            if f.exists():
                O[k] = en4_eq_section(f, lon, zm)
                nfound += 1
        checks.append(dict(check=f"EN4 3-D files for the month before every start (month {m})",
                           status="PASS" if nfound == len(yrs) else "FAIL", detail=f"{nfound}/{len(yrs)}"))
        for name, x in [("EN4", O), ("Reanalysis - EN4", R - O), ("FOSIR - EN4", F - O), ("Reanalysis - FOSIR", R - F),
                        ("Reanalysis", R), ("FOSIR", F)]:
            d = np.nanmean(x[a], 0) - np.nanmean(x[~a], 0)
            se = np.sqrt(np.nanvar(x[a], 0, ddof=1) / a.sum() + np.nanvar(x[~a], 0, ddof=1) / (~a).sum())
            secs[(m, name)] = (d, d / se)
            for rn, (l0, l1) in REGIONS.items():
                ls = (lon >= l0) & (lon < l1)
                for z0, z1 in LAYERS:
                    zs = (zm >= z0) & (zm < z1)
                    xx = np.nanmean(x[:, ls][:, :, zs], axis=(1, 2))
                    dd, tv, best, n = step_test(xx, yrs)
                    rows.append(dict(init_month=m, series=name, region=rn, layer=f"{z0}-{z1} m", shift_degC=dd, t=tv,
                                     best_break=best, n=n))
        clim = np.nanmean(O[~a], 0)
        secs[(m, "EN4 1980-1998 mean")] = (clim, np.full_like(clim, np.nan))
    names = list(dict.fromkeys(k[1] for k in secs))
    shp = (2, len(names), len(lon), len(zm))
    sh, tt = np.full(shp, np.nan), np.full(shp, np.nan)
    for (m, n), (d, t_) in secs.items():
        sh[(0 if m == 5 else 1), names.index(n)] = d
        tt[(0 if m == 5 else 1), names.index(n)] = t_
    ds = xr.Dataset(dict(shift=(("init_month", "series", "lon", "depth"), sh,
                                {"units": "degC", "long_name": "mean(1999-2018) - mean(1980-1998); for 'EN4 1980-1998 mean' the mean itself"}),
                         t=(("init_month", "series", "lon", "depth"), tt, {"long_name": "Welch t of the shift"})),
                    coords=dict(init_month=[5, 11], series=names, lon=lon, depth=zm))
    ds.attrs["source"] = "ocean_evolution.nc t_eq lead 0 (first forecast month, ensemble mean, 2S-2N); EN4.2.2 g10 analyses"
    return ds, pd.DataFrame(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data-dir", required=True, help="study data root (holds le/, le_feedbacks/, d20/, stress/, realtime_raw/)")
    p.add_argument("--output-dir", required=True)
    p.add_argument("--obs-root", help="reference data root (holds ENv4.2.2/raw_data); enables the temperature section")
    a = p.parse_args()
    t0 = time.time()
    data, out = Path(a.data_dir), Path(a.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    checks = []

    # ---- 1. LE vs observations ----
    le = xr.open_dataset(data / "le" / "le_raw.nc")
    lf = xr.open_dataset(data / "le_feedbacks" / "le_feedback_series.nc")
    ob = xr.open_dataset(data / "realtime_raw" / "obs_monthly.nc")
    so = xr.open_dataset(data / "stress" / "stress_obs.nc")
    ly, oy, sy = le.year.values, ob.obs_year.values, so.obs_year.values
    for name, ds_, yv in [("LE", le, ly), ("obs SST/EN4", ob, oy), ("obs stress", so, sy)]:
        mv = ds_["month"].values if "month" in ds_ else ds_["obs_month"].values
        s = (yv >= YEARS[0]) & (yv <= YEARS[1])
        k = yv[s] * 12 + mv[s] - 1
        first = int(k.min())
        complete = np.array_equal(np.sort(k), np.arange(first, YEARS[1] * 12 + 12))
        checks.append(dict(check=f"{name}: no gaps to {YEARS[1]}-12", status="PASS" if complete else "FAIL",
                           detail=f"{s.sum()} months from {first // 12}-{first % 12 + 1:02d}"))
    lt = {b: lf.t700.sel(ohc_box=b).values for b in ("EqPac_W", "EqPac_E", "EqPac_h")}
    ot = {b: ob.en4_ohc700.sel(box=b).values / RHO_CP_700 for b in ("EqPac_W", "EqPac_E", "EqPac_h")}
    VARS = [
        ("Nino-3.4 SST", "degC", le.nino34.values, ly, ob.nino34_hadisst.values, oy),
        ("T0-700 EqPac_W", "degC", lt["EqPac_W"], ly, ot["EqPac_W"], oy),
        ("T0-700 EqPac_E", "degC", lt["EqPac_E"], ly, ot["EqPac_E"], oy),
        ("T0-700 EqPac_h", "degC", lt["EqPac_h"], ly, ot["EqPac_h"], oy),
        ("T0-700 W - E", "degC", lt["EqPac_W"] - lt["EqPac_E"], ly, ot["EqPac_W"] - ot["EqPac_E"], oy),
        ("Nino-4 taux", "1e-2 N m-2", le.tauu_box.sel(box="Nino4").values * 100, ly,
         so.taux_box.sel(box="Nino4").values * 100, sy),
    ]
    rows = []
    for name, unit, m, my, o, oyy in VARS:
        for stat, f in [("shift after-before 1999", shift), ("trend per decade 1980-2018", trend)]:
            mv, ov = np.asarray(f(m, my)), float(f(o, oyy))
            rows.append(dict(var=name, unit=unit, stat=stat, obs=ov, le_mean=mv.mean(), le_min=mv.min(),
                             le_max=mv.max(), le_sd=mv.std(ddof=1), obs_rank=(mv < ov).mean(), n_members=mv.size))
    les = pd.DataFrame(rows)
    les.to_csv(out / "le_shift.csv", index=False)

    # ---- 2. restart D20 ----
    ic = xr.open_dataset(data / "d20" / "d20_ic.nc")
    od = xr.open_dataset(data / "d20" / "d20_obs_monthly.nc")
    t = pd.to_datetime(od.time.values)
    yrs = ic.init_year.values

    def obs_prev(m, var):
        idx = []
        for y in yrs:
            pm = pd.Timestamp(int(y), m, 1) - pd.DateOffset(months=1)
            i = np.where((t.year == pm.year) & (t.month == pm.month))[0]
            idx.append(i[0] if len(i) else -1)
        arr = od[var].values[np.array(idx)].astype(float)
        arr[np.array(idx) < 0] = np.nan
        return arr

    rows, prow = [], []
    for m in (5, 11):
        R = ic.d20.sel(strategy="Reanalysis", init_month=m).values
        F = ic.d20.sel(strategy="FOSIR", init_month=m).values
        o = obs_prev(m, "d20")
        checks.append(dict(check=f"EN4 D20 for every start (month {m})", status="PASS" if np.isfinite(o).all() else "FAIL",
                           detail=f"{int(np.isfinite(o).all(axis=1).sum())}/{len(yrs)} years"))
        for j, b in enumerate(ic.box.values):
            for name, x in [("EN4", o[:, j]), ("Reanalysis - EN4", R[:, j] - o[:, j]),
                            ("FOSIR - EN4", F[:, j] - o[:, j]), ("Reanalysis - FOSIR", R[:, j] - F[:, j])]:
                d, tv, best, n = step_test(x, yrs)
                rows.append(dict(init_month=m, box=str(b), series=name, shift_m=d, t=tv, best_break=best, n=n))
        Rp = ic.d20_eq.sel(strategy="Reanalysis", init_month=m).values
        Fp = ic.d20_eq.sel(strategy="FOSIR", init_month=m).values
        op = obs_prev(m, "d20_eq")
        for name, x in [("EN4", op), ("Reanalysis - EN4", Rp - op), ("FOSIR - EN4", Fp - op),
                        ("Reanalysis - FOSIR", Rp - Fp)]:
            s = shift(x.T, yrs)
            prow.append(pd.DataFrame(dict(init_month=m, series=name, lon=ic.lon.values, shift_m=s)))
    ics = pd.DataFrame(rows)
    ics.to_csv(out / "ic_d20_shift.csv", index=False)
    pd.concat(prow).to_csv(out / "ic_d20_profile_shift.csv", index=False)

    lay = None
    if a.obs_root:
        sec, lay = t_section(data, Path(a.obs_root), yrs, checks)
        sec.to_netcdf(out / "ic_t_section_shift.nc")
        lay.to_csv(out / "ic_t_layer_shift.csv", index=False)

    qc = pd.DataFrame(checks)
    qc.to_csv(out / "qc_checks.csv", index=False)
    L = ["# The 1999 regime: initial conditions vs model (notebook 40 §19)", "", "## QC", ""]
    L += [f"- {r.status} {r.check}: {r.detail}" for r in qc.itertuples()]
    L += ["", "## LE vs observations", "", es.md(les.round(3)), "", "## Restart D20 shift across 1999", "",
          es.md(ics.round(2)), ""]
    if lay is not None:
        L += ["## Temperature shift across 1999 by layer and region (first forecast month; degC)", "",
              es.md(lay.round(3)), ""]
    L += [f"_runtime {time.time() - t0:.0f} s_"]
    (out / "regime_report.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
