#!/usr/bin/env python
"""Free-running large ensemble (LE) vs observations vs hindcasts: ENSO statistics, Bjerknes coupling
and DJF U.S. precipitation teleconnections.

    python le_comparison.py --le-dir LE --raw-dir RAW --stress-dir STRESS --stress-analysis-dir SA \\
        --skill-dir SKILL --output-dir OUT

LE members are not year-matched forecasts (decision 4): every statistic is computed member by member
and the observed value is placed in the member distribution. Descriptive anomalies: each member's
(and the observations') own 1981-2010 monthly climatology; no detrending. Period: 1981-01 to
2018-12 (monthly statistics) and DJF 1981/82-2017/18 (37 winters).

Hindcast teleconnection: CV anomalies (primary folds) of first-winter regional precipitation
regressed on the same member's DJF Nino3.4 CV anomaly (mean of the winter leads), all starts and
members pooled, per strategy and start month.

  enso_stats.csv      per member and observed: mean, sd, phase locking, skewness, lag-12 autocorrelation,
                      DJF event counts
  coupling_le.csv     Nino4 tauu anomaly per degC Nino3.4 anomaly, per member and observed (ERA5/HadISST)
  teleconnection.csv  DJF precipitation regression (mm per degC) and correlation by region: GPCP/HadISST,
                      LE members, hindcasts
  le_report.md
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

PERIOD = (1981, 2018)
BASE = (1981, 2010)
WINTERS = (1981, 2017)
EVENT = 0.5  # degC, DJF Nino3.4 anomaly threshold for El Nino / La Nina winters
SCALE = 100.0  # stress in 1e-2 N m-2


def monthly_anom(x, year, month):
    """Anomaly of a 1-D monthly series against its own BASE monthly climatology; restricted to PERIOD."""
    s = pd.Series(np.asarray(x, float), index=pd.MultiIndex.from_arrays([np.asarray(year), np.asarray(month)]))
    base = s[(s.index.get_level_values(0) >= BASE[0]) & (s.index.get_level_values(0) <= BASE[1])]
    clim = base.groupby(level=1).mean()
    a = s - clim.reindex(s.index.get_level_values(1)).values
    keep = (a.index.get_level_values(0) >= PERIOD[0]) & (a.index.get_level_values(0) <= PERIOD[1])
    return a[keep]


def djf(a):
    """DJF means of a monthly anomaly series, indexed by the year of December (WINTERS)."""
    out = {}
    for wy in range(WINTERS[0], WINTERS[1] + 1):
        k = [(wy, 12), (wy + 1, 1), (wy + 1, 2)]
        if all(x in a.index for x in k):
            out[wy] = float(np.mean([a[x] for x in k]))
    return pd.Series(out)


def enso_stats(a):
    v = a.values
    sd_m = a.groupby(level=1).std(ddof=1)
    d = djf(a)
    v0 = v - v.mean()
    return {"sd": float(v.std(ddof=1)), "sd_max_month": int(sd_m.idxmax()), "sd_min_month": int(sd_m.idxmin()),
            "phase_lock_ratio": float(sd_m.max() / sd_m.min()), "skewness": float((v0**3).mean() / v0.std() ** 3),
            "acf_lag12": float(np.corrcoef(v[:-12], v[12:])[0, 1]),
            "n_el_nino_djf": int((d >= EVENT).sum()), "n_la_nina_djf": int((d <= -EVENT).sum()), "n_winters": len(d)}


def slope(x, y):
    x, y = np.asarray(x, float).ravel(), np.asarray(y, float).ravel()
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok] - x[ok].mean(), y[ok] - y[ok].mean()
    return float((x * y).sum() / (x * x).sum()), float((x * y).sum() / np.sqrt((x * x).sum() * (y * y).sum()))


def md(df):
    cols = [str(c) for c in df.columns]
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    lines += ["| " + " | ".join(str(v) for v in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join(lines)


def summarize(le_vals, obs_val, fmt="{:.2f}"):
    v = np.asarray(le_vals, float)
    lo, med, hi = np.percentile(v, [5, 50, 95])
    rank = float((v < obs_val).mean() * 100)
    return {"observed": fmt.format(obs_val), "LE median": fmt.format(med), "LE 5-95%": f"{fmt.format(lo)} to {fmt.format(hi)}",
            "obs percentile in LE": f"{rank:.0f}"}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ("--le-dir", "--raw-dir", "--stress-dir", "--stress-analysis-dir", "--skill-dir", "--output-dir"):
        p.add_argument(a, required=True)
    args = p.parse_args(argv)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    le = xr.open_dataset(Path(args.le_dir) / "le_raw.nc").load()
    obr = xr.open_dataset(Path(args.raw_dir) / "obs_reference.nc").load()
    so = xr.open_dataset(Path(args.stress_dir) / "stress_obs.nc").load()
    yr, mo = le["year"].values, le["month"].values

    # Observed monthly series (HadISST Nino3.4, ERA5 Nino4 stress)
    obs_n = monthly_anom(obr["nino34_obs"].values, obr["obs_year"].values, obr["obs_month"].values)
    obs_t = monthly_anom(so["taux_box"].sel(box="Nino4").values, so["obs_year"].values, so["obs_month"].values)
    if len(obs_n) != 12 * (PERIOD[1] - PERIOD[0] + 1) or len(obs_t) != len(obs_n):
        raise ValueError("observed series do not cover the period")
    raw_obs_mean = float(pd.Series(obr["nino34_obs"].values, index=obr["obs_year"].values).loc[PERIOD[0]:PERIOD[1]].mean())

    # A. ENSO statistics
    rows = [dict(source="HadISST", member="obs", mean_degC=raw_obs_mean, **enso_stats(obs_n))]
    le_n = {}
    for m in le["member"].values:
        x = le["nino34"].sel(member=m).values
        a = monthly_anom(x, yr, mo)
        le_n[str(m)] = a
        mean = float(x[(yr >= PERIOD[0]) & (yr <= PERIOD[1])].mean())
        rows.append(dict(source="LE", member=str(m), mean_degC=mean, **enso_stats(a)))
    st = pd.DataFrame(rows)
    st.to_csv(out / "enso_stats.csv", index=False)

    # B. Coupling
    rows = []
    b_obs, r_obs = slope(obs_n.values, obs_t.values)
    rows.append(dict(source="ERA5/HadISST", member="obs", slope=b_obs * SCALE, corr=r_obs))
    for m in le["member"].values:
        t = monthly_anom(le["tauu_box"].sel(member=m, box="Nino4").values, yr, mo)
        b, r = slope(le_n[str(m)].values, t.values)
        rows.append(dict(source="LE", member=str(m), slope=b * SCALE, corr=r))
    cp = pd.DataFrame(rows)
    cp.to_csv(out / "coupling_le.csv", index=False)
    hc = pd.read_csv(Path(args.stress_analysis_dir) / "coupling.csv")

    # C. Teleconnections
    obs_djf_n = djf(obs_n)
    pw = obr["precip_total_obs"]
    regions = [str(r) for r in pw["region"].values]
    rows = []
    for r in regions:
        po = pw.sel(region=r).to_series()
        po = po.loc[WINTERS[0]:WINTERS[1]]
        pa = po - po.loc[BASE[0]:BASE[1] - 1].mean()
        b, c = slope(obs_djf_n.reindex(pa.index).values, pa.values)
        rows.append(dict(region=r, source="GPCP/HadISST", member="obs", slope_mm_per_degC=b, corr=c))
        for m in le["member"].values:
            pl = le["precip_djf"].sel(member=m, region=r).to_series().loc[WINTERS[0]:WINTERS[1]]
            pla = pl - pl.loc[BASE[0]:BASE[1] - 1].mean()
            nd = djf(le_n[str(m)])
            b, c = slope(nd.reindex(pla.index).values, pla.values)
            rows.append(dict(region=r, source="LE", member=str(m), slope_mm_per_degC=b, corr=c))
    cvn = xr.open_dataset(Path(args.skill_dir) / "cv_nino34_primary.nc").load()
    cvp = xr.open_dataset(Path(args.skill_dir) / "cv_precip_primary.nc").load()
    rawp = xr.open_dataset(Path(args.raw_dir) / "first_winter_precip.nc")
    for s in cvp["strategy"].values:
        for mth in cvp["init_month"].values:
            wl = rawp["winter_leads"].sel(init_month=mth).values.tolist()
            nd = cvn["nino34_anom"].sel(strategy=s, init_month=mth, lead=wl).mean("lead")  # (init_year, member)
            for r in regions:
                pa = cvp["precip_anom"].sel(strategy=s, init_month=mth, region=r)
                b, c = slope(nd.transpose("init_year", "member").values, pa.transpose("init_year", "member").values)
                rows.append(dict(region=r, source=f"hindcast {s}", member=f"init {int(mth):02d}", slope_mm_per_degC=b, corr=c))
    tc = pd.DataFrame(rows)
    tc.to_csv(out / "teleconnection.csv", index=False)

    # Report
    o = st[st.source == "HadISST"].iloc[0]
    L = st[st.source == "LE"]
    sm = []
    for k, f in [("mean_degC", "{:.2f}"), ("sd", "{:.2f}"), ("phase_lock_ratio", "{:.2f}"), ("skewness", "{:.2f}"),
                 ("acf_lag12", "{:.2f}"), ("n_el_nino_djf", "{:.0f}"), ("n_la_nina_djf", "{:.0f}")]:
        sm.append(dict(statistic=k, **summarize(L[k], o[k], f)))
    peak = L.sd_max_month.value_counts().sort_index()
    co = cp[cp.source == "LE"]
    csum = summarize(co.slope, cp[cp.source != "LE"].slope.iloc[0])
    hrow = "; ".join(f"{r.init_month:02d} {r.window}: FOSIR {r.FOSIR.split()[0]}, Reanalysis {r.Reanalysis.split()[0]}"
                     for r in hc.itertuples() if r.window != "leads 0-2")
    trows = []
    for r in regions:
        t = tc[tc.region == r]
        ob = t[t.source == "GPCP/HadISST"].iloc[0]
        lt = t[t.source == "LE"]
        row = {"region": r, "obs slope": f"{ob.slope_mm_per_degC:+.1f}", "obs r": f"{ob["corr"]:+.2f}",
               "LE slope median (5-95%)": f"{lt.slope_mm_per_degC.median():+.1f} ({np.percentile(lt.slope_mm_per_degC, 5):+.1f}, "
                                          f"{np.percentile(lt.slope_mm_per_degC, 95):+.1f})",
               "LE r median": f"{lt["corr"].median():+.2f}"}
        for s in ("FOSIR", "Reanalysis"):
            h = t[t.source == f"hindcast {s}"]
            row[f"{s} slope (May/Nov)"] = "/".join(f"{v:+.1f}" for v in h.slope_mm_per_degC)
            row[f"{s} r (May/Nov)"] = "/".join(f"{v:+.2f}" for v in h["corr"])
        trows.append(row)
    rep = ["# Free-running large ensemble vs observations vs hindcasts", "",
           f"25 LE members (historical to 2014, SSP2-4.5 after). Monthly statistics {PERIOD[0]}-{PERIOD[1]}, DJF winters "
           f"{WINTERS[0]}/{WINTERS[0] + 1}-{WINTERS[1]}/{WINTERS[1] + 1}; anomalies from each series' own {BASE[0]}-{BASE[1]} "
           "monthly climatology, no detrending. LE members are not year-matched; the observed value is placed in the "
           f"member distribution. El Nino / La Nina winter: DJF Nino3.4 anomaly >= +{EVENT} / <= -{EVENT} degC.", "",
           "## A. Nino3.4 statistics", "", md(pd.DataFrame(sm)), "",
           f"Month of maximum Nino3.4 sd: observed {int(o.sd_max_month)}; LE members: "
           + ", ".join(f"{int(k)}: {int(v)}" for k, v in peak.items()) + ".", "",
           "## B. Bjerknes coupling: Nino4 stress anomaly per degC Nino3.4 anomaly (1e-2 N m-2 / degC), all months", "",
           md(pd.DataFrame([dict(statistic="slope", **csum)])), "",
           f"Hindcasts (stress_analysis coupling.csv, CV anomalies, members pooled): {hrow}.", "",
           "## C. DJF precipitation teleconnection: regression on DJF Nino3.4 (mm per degC) and correlation", "",
           "Hindcasts: first-winter CV anomalies of each member on its own DJF Nino3.4 CV anomaly; May / Nov starts.", "",
           md(pd.DataFrame(trows)), ""]
    (out / "le_report.md").write_text("\n".join(rep) + "\n")
    print("\n".join(rep))
    print(f"done ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    sys.exit(main())
