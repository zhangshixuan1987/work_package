#!/usr/bin/env python
"""Why is free-running ENSO too strong with a weak wind coupling? Heat-flux (thermal damping) and
thermocline feedbacks of the large ensemble (LE) vs observations.

    python le_feedbacks.py --le-root ROOT --obs-root OBS --map-dir MAPS --ocean-mask MASK \\
        --le-dir LE --raw-dir RAW --stress-dir STRESS --output-dir OUT [--workers 8]

ROOT: LE post-processing root (experiments.yaml free_running). OBS: the reference archive.
MAPS: directory holding the remap file named in the LE ocean files' map_file attribute (the
attribute carries an LCRC path; only its file name is used). MASK: ocean_mask.nc of
extract_stress.py. LE / RAW / STRESS: outputs of extract_le.py, extract_raw.py, extract_stress.py
(Nino4 stress and Nino3.4 SST are reused from there).

Statistics follow le_comparison.py: member by member, 1981-01 to 2018-12, anomalies from each
series' own 1981-2010 monthly climatology, no detrending; the observed value is placed in the
member distribution.

A. Thermal damping over Nino3 (ocean cells): regression of the surface heat-flux anomaly (W m-2,
   positive into the ocean) on the Nino3 SST anomaly, all months. Negative = damping.
   LE: CMOR rsds-rsus (SW), rlds-rlus (LW), -hfls (LH), -hfss (SH).
   Obs: ERA5 en00 FSNS, -FLNS, -LHFLX, -SHFLX (monthly file, months from time_bnds) on HadISST
   Nino3 SST; ERA5 en01-en10 give an observational spread.
B. Thermocline links from 0-700 m heat content, as a mean temperature T700 = OHC700 / (rho0 cp 700 m)
   (rho0 = 1026 kg m-3, cp = 3996 J kg-1 K-1, the EN4 archive constants):
   B1 zonal tilt response: (T700 EqPac_E - T700 EqPac_W) anomaly on Nino4 stress anomaly
   B2 thermocline-SST link: Nino3 SST anomaly on EqPac_E T700 anomaly
   B3 recharge: correlation of EqPac_h T700 with Nino3.4 SST k months later, k = 0..12
   LE: MPAS oceanHeatContentSfcTo700m (J per native cell) / native cell area (rtenso_case.mpas_cell_area).
   Obs: EN4.2.2 OHC700 (J m-2), ERA5 Nino4 stress, HadISST.

  le_feedback_series.nc  raw box-mean monthly series per member, and observed
  feedbacks.csv          per member and observed: every statistic
  qc_checks.csv, feedback_report.md
"""

from __future__ import annotations

import argparse
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # diagnostic/
sys.path.insert(0, str(Path(__file__).resolve().parent))
from util import enso_study as es  # noqa: E402
from util import rtenso_case as rc  # noqa: E402
from le_comparison import BASE, PERIOD, md, monthly_anom, slope, summarize  # noqa: E402

YEARS = (1980, 2019)
RHO_CP = 1026.0 * 3996.0
DEPTH = 700.0
SCALE = 100.0  # stress in 1e-2 N m-2
FLUX_LE = {"SW": (("rsds", 1.0), ("rsus", -1.0)), "LW": (("rlds", 1.0), ("rlus", -1.0)),
           "LH": (("hfls", -1.0),), "SH": (("hfss", -1.0),)}
FLUX_ERA5 = {"SW": ("FSNS", 1.0), "LW": ("FLNS", -1.0), "LH": ("LHFLX", -1.0), "SH": ("SHFLX", -1.0)}
ERA5_LAYOUT = "ERA5/1x1/monthly/ERA5.{ens}.{var}.197901-201812.nc"
ERA5_UNITS = "W m~S~-2~N~"
OHC_VAR = "timeMonthly_avg_oceanHeatContentSfcTo700m"
OHC_BOXES = ["EqPac_W", "EqPac_E", "EqPac_h"]
COMPONENTS = ["SW", "LW", "LH", "SH", "net"]
LAGS = range(13)


def expected_months():
    return [(y, m) for y in range(YEARS[0], YEARS[1] + 1) for m in range(1, 13)]


def le_atm(root, layout, member, var, units="W m-2"):
    arrays, months = [], []
    for y0 in range(YEARS[0], YEARS[1] + 1, 5):
        path = Path(root) / layout.format(member=member, var=var, y0=y0, y1=y0 + 4)
        with xr.open_dataset(path, decode_times=es.TIME_CODER) as ds:
            if ds[var].attrs.get("units") != units:
                raise ValueError(f"{path}: units {ds[var].attrs.get('units')!r}, expected {units!r}")
            months += es.months_from_bounds(ds)
            arrays.append(ds[var].load())
    if months != expected_months():
        raise ValueError(f"{member} {var}: months not consecutive {YEARS}")
    da = xr.concat(arrays, "time")
    return da.drop_vars([c for c in da.coords if c not in ("lat", "lon")]).assign_coords(time=np.arange(len(months)))


def le_ohc(root, layout, member, map_dir):
    """(time, lat, lon) OHC700 in J m-2, or (None, list of missing files)."""
    paths = [Path(root) / layout.format(member=member, var=OHC_VAR, y0=y0, y1=y0 + 4)
             for y0 in range(YEARS[0], YEARS[1] + 1, 5)]
    missing = [p.name for p in paths if not p.is_file()]
    if missing:
        return None, missing, ""
    arrays, months, mapname = [], [], set()
    for path in paths:
        with xr.open_dataset(path, decode_times=False) as ds:
            if ds[OHC_VAR].attrs.get("units") != "J":
                raise ValueError(f"{path}: units {ds[OHC_VAR].attrs.get('units')!r}, expected 'J'")
            months += es.months_from_xtime(ds)
            mapname.add(Path(ds.attrs["map_file"]).name)
            arrays.append(ds[OHC_VAR].load())
    if months != expected_months():
        raise ValueError(f"{member} OHC700: months not consecutive {YEARS}")
    if len(mapname) != 1:
        raise ValueError(f"{member} OHC700: several map files {mapname}")
    map_file = Path(map_dir) / mapname.pop()
    if not map_file.is_file():
        raise FileNotFoundError(map_file)
    da = xr.concat(arrays, "time")
    da = da.drop_vars([c for c in da.coords if c not in ("lat", "lon")]).assign_coords(time=np.arange(len(months)))
    return da / rc.mpas_cell_area(str(map_file)).values, [], str(map_file)


def process_member(task):
    root, fr, member, boxes, ocean, map_dir = task
    checks = []
    n3 = boxes["Nino3"]
    ts = le_atm(root, fr["layout_atm"], member, "ts", units="K")
    sst, info = es.masked_mean(ts - 273.15, mask=ocean, lonlat=n3)
    checks.append(dict(member=member, check="Nino3 SST no missing cells", status="PASS" if info["n_missing"] == 0 else "FAIL",
                       detail=f"{info['n_cells']} cells"))
    flux = {}
    for comp, terms in FLUX_LE.items():
        tot = None
        for var, sign in terms:
            x = sign * es.masked_mean(le_atm(root, fr["layout_atm"], member, var), mask=ocean, lonlat=n3)[0]
            tot = x if tot is None else tot + x
        flux[comp] = tot.values
    flux["net"] = sum(flux[c] for c in ("SW", "LW", "LH", "SH"))
    ohc, missing, map_file = le_ohc(root, fr["layout_ocn"], member, map_dir)
    t700 = np.full((len(expected_months()), len(OHC_BOXES)), np.nan)
    if ohc is None:
        checks.append(dict(member=member, check="OHC700 files 1980-2019 present", status="MISSING",
                           detail=f"{len(missing)} files missing: {', '.join(missing)}"))
    else:
        for k, b in enumerate(OHC_BOXES):
            v, inf = es.masked_mean(ohc, mask=ocean, lonlat=boxes[b])
            t700[:, k] = v.values / (RHO_CP * DEPTH)
            checks.append(dict(member=member, check=f"OHC700 {b} cells", status="PASS",
                               detail=f"{inf['n_cells']} mask cells, {inf['n_missing']} NaN in the model (excluded)"))
        checks.append(dict(member=member, check="OHC700 map file", status="PASS", detail=map_file))
    # The MPAS OHC700 level is ~273 K above EN4 (inferred: heat content referenced to 0 K, not checked in
    # the MPAS source); a constant offset leaves anomalies unchanged, so the range is tested in kelvin.
    ok = bool(np.nanmin(t700) > 278.15) and bool(np.nanmax(t700) < 303.15) if ohc is not None else True
    ok = ok and 100 < float(np.mean(flux["SW"])) < 300 and float(np.mean(flux["LH"])) < 0
    checks.append(dict(member=member, check="ranges (T700 278-303, i.e. 5-30 degC + 273.15; Nino3 mean SW 100-300, LH < 0 W m-2)",
                       status="PASS" if ok else "FAIL",
                       detail=f"SW {np.mean(flux['SW']):.0f}, LW {np.mean(flux['LW']):.0f}, LH {np.mean(flux['LH']):.0f}, "
                              f"SH {np.mean(flux['SH']):.0f}; T700 {np.nanmin(t700):.1f}..{np.nanmax(t700):.1f}"))
    return dict(member=member, sst=sst.values, flux=np.array([flux[c] for c in COMPONENTS]).T, t700=t700, checks=checks)


def era5_flux(obs_root, ens, months, ocean, box):
    """ERA5 net flux components (positive into the ocean) over the box, (time, component)."""
    out = {}
    for comp, (var, sign) in FLUX_ERA5.items():
        path = Path(obs_root) / ERA5_LAYOUT.format(ens=ens, var=var)
        with xr.open_dataset(path, decode_times=es.TIME_CODER) as ds:
            if ds[var].attrs.get("units") != ERA5_UNITS:
                raise ValueError(f"{path}: units {ds[var].attrs.get('units')!r}")
            ym = es.months_from_bounds(ds)
            missing = [m for m in months if m not in ym]
            if missing:
                raise ValueError(f"{path}: months missing {missing[:5]}")
            da = ds[var].isel(time=[ym.index(m) for m in months]).load()
        da = da.drop_vars([c for c in da.coords if c not in ("lat", "lon")])
        out[comp] = sign * es.masked_mean(da, mask=ocean, lonlat=box)[0].values
    out["net"] = sum(out[c] for c in ("SW", "LW", "LH", "SH"))
    return np.array([out[c] for c in COMPONENTS]).T


def lagcorr(h, n):
    return [float(np.corrcoef(h.values[: len(h) - k], n.values[k:])[0, 1]) for k in LAGS]


def statistics(sst3, flux, t700, tau4, n34, yr, mo):
    """All statistics for one series set (member or observed). flux (time, comp); t700 (time, box) or None."""
    s = monthly_anom(sst3, yr, mo)
    row = {"nino3_sd": float(s.std(ddof=1))}
    for k, c in enumerate(COMPONENTS):
        b, r = slope(s.values, monthly_anom(flux[:, k], yr, mo).values)
        row[f"alpha_{c}"], row[f"r_{c}"] = b, r
        row[f"mean_{c}"] = float(np.mean(flux[(yr >= PERIOD[0]) & (yr <= PERIOD[1]), k]))
    if t700 is None or not np.isfinite(t700).all():
        return row
    tw, te, th = (monthly_anom(t700[:, k], yr, mo) for k in range(3))
    tau = monthly_anom(tau4, yr, mo)
    b, r = slope(tau.values * SCALE, (te - tw).values)
    row.update(tilt_per_tau=b, r_tilt_tau=r)
    b, r = slope(te.values, s.values)
    row.update(sst_per_t700E=b, r_sst_t700E=r)
    n = monthly_anom(n34, yr, mo)
    lc = lagcorr(th, n)
    row.update({f"lag{k}": v for k, v in zip(LAGS, lc)})
    row.update(recharge_max_corr=max(lc), recharge_max_lag=int(np.argmax(lc)), t700E_sd=float(te.std(ddof=1)),
               tilt_sd=float((te - tw).std(ddof=1)))
    return row


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ("--le-root", "--obs-root", "--map-dir", "--ocean-mask", "--le-dir", "--raw-dir", "--stress-dir", "--output-dir"):
        p.add_argument(a, required=True)
    p.add_argument("--workers", type=int, default=8)
    args = p.parse_args(argv)
    exp, reg = es.load_config("experiments"), es.load_config("regions")
    fr, boxes = exp["free_running"], reg["boxes"]
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    ocean = xr.open_dataset(args.ocean_mask)["ocean"].astype(bool).load()
    le = xr.open_dataset(Path(args.le_dir) / "le_raw.nc").load()
    members = [str(m) for m in le["member"].values]
    if members != fr["members"]:
        raise ValueError("le_raw.nc members differ from experiments.yaml")
    yr, mo = le["year"].values, le["month"].values
    if list(zip(yr.tolist(), mo.tolist())) != expected_months():
        raise ValueError("le_raw.nc months differ")

    tasks = [(args.le_root, fr, m, boxes, ocean, args.map_dir) for m in members]
    res, checks = {}, []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for k, r in enumerate(pool.map(process_member, tasks)):
            res[r["member"]] = r
            checks += r["checks"]
            print(f"{k + 1}/{len(members)} members ({time.time() - t0:.0f} s)", flush=True)

    # Observations, 1980-2018 (ERA5 monthly file ends 2019-01)
    om = [(y, m) for y in range(YEARS[0], PERIOD[1] + 1) for m in range(1, 13)]
    oy, omo = np.array([m[0] for m in om]), np.array([m[1] for m in om])
    sst_o, q = es.open_obs_months(args.obs_root, exp, "SST", om)
    sst_o, info = es.masked_mean(sst_o - 273.15, mask=ocean, lonlat=boxes["Nino3"])
    checks.append(dict(member="obs", check="HadISST Nino3 no missing cells", status="PASS" if info["n_missing"] == 0 else "FAIL",
                       detail=f"{info['n_cells']} cells; {q['path'].split(';')[0]} ..."))
    ohc_o, q2 = es.open_obs_months(args.obs_root, exp, "OHC700", om)
    t700_o = np.full((len(om), len(OHC_BOXES)), np.nan)
    for k, b in enumerate(OHC_BOXES):
        v, inf = es.masked_mean(ohc_o, mask=ocean, lonlat=boxes[b])
        t700_o[:, k] = v.values / (RHO_CP * DEPTH)
        checks.append(dict(member="obs", check=f"EN4 OHC700 {b} cells", status="PASS",
                           detail=f"{inf['n_cells']} mask cells, {inf['n_missing']} NaN in EN4 (excluded)"))
    so = xr.open_dataset(Path(args.stress_dir) / "stress_obs.nc").load()
    tau_o = pd.Series(so["taux_box"].sel(box="Nino4").values,
                      index=list(zip(so["obs_year"].values.tolist(), so["obs_month"].values.tolist())))
    tau_o = tau_o.reindex(om).values
    obr = xr.open_dataset(Path(args.raw_dir) / "obs_reference.nc").load()
    n34_o = pd.Series(obr["nino34_obs"].values, index=list(zip(obr["obs_year"].values.tolist(),
                                                               obr["obs_month"].values.tolist()))).reindex(om).values
    # The 1980 months are outside PERIOD and the base; only 1981-2018 enter the statistics.
    inper = oy >= PERIOD[0]
    for name, arr in (("ERA5 Nino4 TAUX", tau_o), ("HadISST Nino3.4", n34_o)):
        nmiss = int(np.isnan(arr[inper]).sum())
        checks.append(dict(member="obs", check=f"{name} 1981-2018 complete", status="PASS" if nmiss == 0 else "FAIL",
                           detail=f"{nmiss} missing months"))
    eras = [f"en{k:02d}" for k in range(11)]
    flux_o = {e: era5_flux(args.obs_root, e, om, ocean, boxes["Nino3"]) for e in eras}
    sgn = flux_o["en00"].mean(0)
    checks.append(dict(member="obs", check="ERA5 Nino3 mean signs (SW > 0, LW < 0, LH < 0, SH < 0; into the ocean)",
                       status="PASS" if sgn[0] > 0 and sgn[1] < 0 and sgn[2] < 0 and sgn[3] < 0 else "FAIL",
                       detail=", ".join(f"{c} {v:.1f}" for c, v in zip(COMPONENTS, sgn))))

    # Series file
    ds = xr.Dataset(
        {"nino3_sst": (("member", "time"), np.array([res[m]["sst"] for m in members]), {"units": "degC"}),
         "flux_nino3": (("member", "time", "component"), np.array([res[m]["flux"] for m in members]),
                        {"units": "W m-2", "convention": "positive into the ocean"}),
         "t700": (("member", "time", "ohc_box"), np.array([res[m]["t700"] for m in members]),
                  {"units": "K-equivalent", "long_name": "OHC700 / (rho0 cp 700 m)", "rho0_cp": RHO_CP,
                   "note": "level ~273 above EN4 degC (MPAS heat content apparently referenced to 0 K, inferred "
                           "from the level, not from the MPAS source); only anomalies are used"}),
         "obs_nino3_sst": (("obs_time",), sst_o.values, {"units": "degC", "product": "HadISST1.1"}),
         "obs_flux_nino3": (("era5_member", "obs_time", "component"), np.array([flux_o[e] for e in eras]),
                            {"units": "W m-2", "convention": "positive into the ocean", "product": "ERA5 monthly"}),
         "obs_t700": (("obs_time", "ohc_box"), t700_o, {"units": "degC", "product": "EN4.2.2"})},
        coords={"member": members, "time": np.arange(len(yr)), "year": ("time", yr), "month": ("time", mo),
                "component": COMPONENTS, "ohc_box": OHC_BOXES, "era5_member": eras, "obs_time": np.arange(len(om)),
                "obs_year": ("obs_time", oy), "obs_month": ("obs_time", omo)},
        attrs={"processing_level": "raw box means", "boxes": str({b: boxes[b] for b in ["Nino3"] + OHC_BOXES}),
               "ocean_mask": args.ocean_mask, "le_root": args.le_root, "obs_root": args.obs_root,
               "created": time.strftime("%Y-%m-%d %H:%M")})
    ds.to_netcdf(out / "le_feedback_series.nc")

    # Statistics
    rows = []
    for m in members:
        r = res[m]
        st = statistics(r["sst"], r["flux"], r["t700"], le["tauu_box"].sel(member=m, box="Nino4").values,
                        le["nino34"].sel(member=m).values, yr, mo)
        rows.append(dict(source="LE", member=m, **st))
    for e in eras:
        st = statistics(sst_o.values, flux_o[e], t700_o if e == "en00" else None, tau_o, n34_o, oy, omo)
        rows.append(dict(source="obs" if e == "en00" else "obs ERA5 EDA", member=e, **st))
    fb = pd.DataFrame(rows)
    fb.to_csv(out / "feedbacks.csv", index=False)
    cdf = pd.DataFrame(checks)
    cdf.to_csv(out / "qc_checks.csv", index=False)

    # Report
    L, o, eda = fb[fb.source == "LE"], fb[fb.source == "obs"].iloc[0], fb[fb.source == "obs ERA5 EDA"]
    Lo = L.dropna(subset=["tilt_per_tau"])
    no_ohc = [m for m in members if not np.isfinite(res[m]["t700"]).all()]
    a_rows = []
    for c in COMPONENTS:
        d = summarize(L[f"alpha_{c}"], o[f"alpha_{c}"], "{:+.1f}")
        d["ERA5 en01-en10 range"] = f"{eda[f'alpha_{c}'].min():+.1f} to {eda[f'alpha_{c}'].max():+.1f}"
        d["LE mean flux"] = f"{L[f'mean_{c}'].median():+.0f}"
        d["ERA5 mean flux"] = f"{o[f'mean_{c}']:+.0f}"
        a_rows.append(dict(component=c, **d))
    b_rows = []
    for k, lab, f in [("nino3_sd", "Nino3 SST sd (degC)", "{:.2f}"),
                      ("t700E_sd", "EqPac_E T700 sd (degC)", "{:.3f}"), ("tilt_sd", "E-W T700 sd (degC)", "{:.3f}"),
                      ("tilt_per_tau", "B1 E-W T700 per Nino4 stress (degC per 1e-2 N m-2)", "{:+.3f}"),
                      ("r_tilt_tau", "B1 correlation", "{:+.2f}"),
                      ("sst_per_t700E", "B2 Nino3 SST per EqPac_E T700 (degC/degC)", "{:+.2f}"),
                      ("r_sst_t700E", "B2 correlation", "{:+.2f}"),
                      ("recharge_max_corr", "B3 max corr EqPac_h T700 -> Nino3.4", "{:+.2f}"),
                      ("recharge_max_lag", "B3 lag of max (months)", "{:.0f}")]:
        src = Lo if k not in ("nino3_sd",) else L
        b_rows.append(dict(statistic=lab, **summarize(src[k], o[k], f)))
    lag_rows = [dict(lag=k, observed=f"{o[f'lag{k}']:+.2f}", **{"LE median": f"{Lo[f'lag{k}'].median():+.2f}",
                     "LE 5-95%": f"{np.percentile(Lo[f'lag{k}'], 5):+.2f} to {np.percentile(Lo[f'lag{k}'], 95):+.2f}"})
                for k in LAGS]
    nfail = int((cdf.status == "FAIL").sum())
    rep = ["# Large ensemble: heat-flux and thermocline feedbacks vs observations", "",
           f"Monthly anomalies {PERIOD[0]}-{PERIOD[1]} from each series' own {BASE[0]}-{BASE[1]} monthly climatology, "
           "no detrending; member by member, observed value placed in the member distribution. Fluxes positive into "
           "the ocean, Nino3 ocean cells. Obs: ERA5 en00 fluxes on HadISST SST; ERA5 en01-en10 as observational spread; "
           "EN4.2.2 OHC700, ERA5 Nino4 stress, HadISST Nino3.4.", "",
           f"QC: {len(cdf)} checks, {nfail} failed. OHC700 1980-2019 missing for {len(no_ohc)} members "
           f"({', '.join(no_ohc) or 'none'}): section B uses {len(Lo)} members.", "",
           "Mean T700 (LE median minus 273.15 / EN4, degC): " + ", ".join(
               f"{b} {np.nanmedian(ds['t700'].sel(ohc_box=b).mean('time')) - 273.15:.1f} / {float(np.mean(t700_o[:, k])):.1f}"
               for k, b in enumerate(OHC_BOXES))
           + ". The LE heat content sits ~273 K above EN4 (inferred reference of 0 K, not confirmed in the MPAS "
             "source); all section B statistics use anomalies, which a constant offset does not change.", "",
           "## A. Thermal damping alpha (W m-2 per degC Nino3 SST anomaly)", "", md(pd.DataFrame(a_rows)), "",
           "## B. Thermocline feedback (T700 = OHC700 / rho0 cp 700 m)", "", md(pd.DataFrame(b_rows)), "",
           "B3 lag correlation of EqPac_h T700 with Nino3.4 SST k months later:", "", md(pd.DataFrame(lag_rows)), ""]
    (out / "feedback_report.md").write_text("\n".join(rep) + "\n")
    print("\n".join(rep))
    print(f"done ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    sys.exit(main())
