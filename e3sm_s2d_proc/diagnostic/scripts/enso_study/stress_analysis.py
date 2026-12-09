#!/usr/bin/env python
"""Hindcast zonal wind stress vs ERA5: drift, Bjerknes coupling and CV skill (FOSIR vs Reanalysis).

    python stress_analysis.py --stress-dir STRESS --raw-dir RAW --skill-dir SKILL --cv-dir CV \\
        --output-dir OUT [--n-boot 1000]

STRESS: extract_stress.py outputs; RAW: extract_raw.py outputs (raw Nino3.4, observed Nino3.4);
SKILL: cv_skill.py outputs (cv_nino34_primary.nc); CV: cv_primary_membership.csv (folds read, not
rebuilt). Stress is on the ocean (ERA5 convention): negative = easterly.

  stress_drift.csv     mean drift of box-mean TAUX (ens mean - ERA5) by strategy, start month, lead, box;
                       FOSIR-Reanalysis difference; across-start correlation of the Nino4 TAUX drift
                       difference with the Nino3.4 SST drift difference
  stress_profile_drift.nc  equatorial TAUX drift (strategy, init_month, lead, lon)
  coupling.csv         Bjerknes coupling: regression slope of the Nino4 TAUX CV anomaly on the Nino3.4
                       CV anomaly (model members pooled; ERA5 vs HadISST at the same valid months), by lead window
  skill_taux.csv       ACC of the ensemble-mean Nino4/EqPac_W TAUX CV anomaly vs ERA5, by lead
  cv_taux_primary.nc   the CV anomalies
  stress_report.md
Intervals: 5-95% from resampling start years (--n-boot).
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # diagnostic/
from util import enso_cv as cv  # noqa: E402

STRATS = ["FOSIR", "Reanalysis"]
WINDOWS = {"leads 0-2": (0, 2), "leads 3-11": (3, 11), "leads 12-23": (12, 23)}
SCALE = 100.0  # report stress in 10^-2 N m-2


def corr(a, b, dim="init_year"):
    a, b = a - a.mean(dim), b - b.mean(dim)
    return (a * b).sum(dim) / np.sqrt((a**2).sum(dim) * (b**2).sum(dim))


def acc(f, o):
    return cv.acc(f, o)


def boot(fn, n, ny, seed=0):
    rng = np.random.default_rng(seed)
    d = xr.concat([fn(rng.integers(0, ny, ny)) for _ in range(n)], "draw")
    return d.quantile(0.05, "draw").drop_vars("quantile"), d.quantile(0.95, "draw").drop_vars("quantile")


def slope(x, y):
    """Least-squares slope of y on x over all elements (NaN ignored)."""
    x, y = np.asarray(x, float).ravel(), np.asarray(y, float).ravel()
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok] - x[ok].mean(), y[ok] - y[ok].mean()
    return float((x * y).sum() / (x * x).sum())


def md(df):
    cols = [" ".join(map(str, c)).strip() if isinstance(c, tuple) else str(c) for c in df.columns]
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    lines += ["| " + " | ".join(str(v) for v in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join(lines)


def ci(v, lo, hi, fmt="{:+.2f}"):
    return f"{fmt.format(v)} ({fmt.format(lo)}, {fmt.format(hi)})"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ("--stress-dir", "--raw-dir", "--skill-dir", "--cv-dir", "--output-dir"):
        p.add_argument(a, required=True)
    p.add_argument("--n-boot", type=int, default=1000)
    args = p.parse_args(argv)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    st = xr.open_dataset(Path(args.stress_dir) / "stress_raw.nc").load()
    so = xr.open_dataset(Path(args.stress_dir) / "stress_obs.nc").load()
    n34 = xr.open_dataset(Path(args.raw_dir) / "nino34_raw.nc").load()
    obr = xr.open_dataset(Path(args.raw_dir) / "obs_reference.nc").load()
    cvn = xr.open_dataset(Path(args.skill_dir) / "cv_nino34_primary.nc").load()
    table = pd.read_csv(Path(args.cv_dir) / "cv_primary_membership.csv")
    years = st["init_year"].values
    ny, nb = len(years), args.n_boot
    im, yl, leads = st["init_month"].values.tolist(), years.tolist(), st["lead"].values.tolist()
    if list(st["strategy"].values) != STRATS or not np.array_equal(n34["init_year"].values, years):
        raise ValueError("stress and Nino3.4 archives do not match")

    # Observations at each start's valid months
    def by_start(da):
        return cv.obs_by_start(da.assign_coords(obs_year=so["obs_year"], obs_month=so["obs_month"]), im, yl, leads)
    tx_obs = by_start(so["taux_box"])  # (init_month, init_year, lead, box)
    prof_obs = by_start(so["taux_eq_profile"])
    sst_obs = cv.obs_by_start(obr["nino34_obs"].assign_coords(obs_year=obr["obs_year"], obs_month=obr["obs_month"]),
                              im, yl, leads)
    if int(tx_obs.isnull().sum()):
        raise ValueError(f"ERA5 TAUX missing at {int(tx_obs.isnull().sum())} start-lead-box points")

    # 1. Drift
    tx = st["taux_box"]
    drift = tx.mean("member") - tx_obs  # (strategy, init_month, init_year, lead, box)
    sst_drift = n34["nino34"].mean("member") - sst_obs
    dd_tx = drift.sel(strategy="FOSIR") - drift.sel(strategy="Reanalysis")
    dd_sst = sst_drift.sel(strategy="FOSIR") - sst_drift.sel(strategy="Reanalysis")
    r = corr(dd_tx, dd_sst)
    lo, hi = boot(lambda i: corr(dd_tx.isel(init_year=i), dd_sst.isel(init_year=i)), nb, ny)
    dmean = drift.mean("init_year") * SCALE
    df = xr.Dataset({"drift": dmean}).to_dataframe().reset_index().pivot_table(
        index=["init_month", "lead", "box"], columns="strategy", values="drift")
    df.columns = [f"drift_{c}" for c in df.columns]
    df["diff_F_minus_R"] = df["drift_FOSIR"] - df["drift_Reanalysis"]
    df["sst_drift_diff_degC"] = dd_sst.mean("init_year").to_series().reindex(df.index.droplevel("box")).values
    rr = xr.Dataset({"r_taux_diff_vs_sst_diff": r, "r_p05": lo, "r_p95": hi}).to_dataframe()
    df = df.join(rr[["r_taux_diff_vs_sst_diff", "r_p05", "r_p95"]])
    df.attrs = {}
    df.reset_index().to_csv(out / "stress_drift.csv", index=False)
    pd_ = (st["taux_eq_profile"].mean("member") - prof_obs).mean("init_year") * SCALE
    xr.Dataset({"taux_drift": pd_.assign_attrs(units="1e-2 N m-2"),
                "taux_obs_clim": (prof_obs.mean("init_year") * SCALE).assign_attrs(units="1e-2 N m-2")}
               ).to_netcdf(out / "stress_profile_drift.nc")

    # 2. CV anomalies of TAUX (same folds) and skill
    ma, oa, _ = cv.cv_anomalies(tx, tx_obs, table)
    xr.Dataset({"taux_anom": ma, "taux_obs_anom": oa}, attrs={"units": "N m-2", "folds": "primary"}).to_netcdf(
        out / "cv_taux_primary.nc")
    em = ma.mean("member")
    a = acc(em, oa)
    alo, ahi = boot(lambda i: acc(em.isel(init_year=i), oa.isel(init_year=i)), nb, ny)
    dlo, dhi = boot(lambda i: (lambda x: x.sel(strategy="FOSIR") - x.sel(strategy="Reanalysis"))(
        acc(em.isel(init_year=i), oa.isel(init_year=i))), nb, ny)
    sk = xr.Dataset({"acc": a, "p05": alo, "p95": ahi}).to_dataframe().reset_index()
    dk = xr.Dataset({"diff_F_minus_R": a.sel(strategy="FOSIR") - a.sel(strategy="Reanalysis"),
                     "diff_p05": dlo, "diff_p95": dhi}).to_dataframe().reset_index()
    sk = sk.merge(dk, on=["init_month", "lead", "box"], how="left")
    sk.loc[sk.strategy != "FOSIR", ["diff_F_minus_R", "diff_p05", "diff_p95"]] = np.nan
    sk.to_csv(out / "skill_taux.csv", index=False)

    # 3. Bjerknes coupling: Nino4 TAUX anomaly per degC Nino3.4 anomaly (CV anomalies)
    tm = ma.sel(box="Nino4", drop=True)  # members
    to = oa.sel(box="Nino4", drop=True).sel(strategy="FOSIR", drop=True)
    sm, so_ = cvn["nino34_anom"], cvn["nino34_obs_anom"].sel(strategy="FOSIR", drop=True)
    rows = []
    rng = np.random.default_rng(1)
    draws = [rng.integers(0, ny, ny) for _ in range(nb)]
    for m in im:
        for w, (l0, l1) in WINDOWS.items():
            sel = dict(init_month=m, lead=slice(l0, l1))
            res = {"init_month": m, "window": w}
            for s in STRATS + ["ERA5/HadISST"]:
                if s == "ERA5/HadISST":
                    x, y = so_.sel(**sel), to.sel(**sel)
                else:
                    x, y = sm.sel(strategy=s, **sel), tm.sel(strategy=s, **sel)
                b = np.array([slope(x.isel(init_year=i).values, y.isel(init_year=i).values) for i in draws]) * SCALE
                res[s] = ci(slope(x.values, y.values) * SCALE, *np.percentile(b, [5, 95]))
            rows.append(res)
    cp = pd.DataFrame(rows)
    cp.to_csv(out / "coupling.csv", index=False)

    # Report
    L = [0, 1, 3, 6, 9, 12, 18]
    d = df.reset_index()
    d = d[(d.box == "Nino4") & d.lead.isin(L)]
    t = d[["init_month", "lead", "drift_FOSIR", "drift_Reanalysis", "diff_F_minus_R", "sst_drift_diff_degC"]].round(2)
    t["corr(dTAUX, dSST) across starts"] = [ci(a_, b_, c_) for a_, b_, c_ in zip(d.r_taux_diff_vs_sst_diff, d.r_p05, d.r_p95)]
    s4 = sk[(sk.box == "Nino4") & sk.lead.isin(L)]
    ts = s4.pivot_table(index=["init_month", "lead"], columns="strategy", values="acc").round(2)
    f = s4[s4.strategy == "FOSIR"].set_index(["init_month", "lead"]).reindex(ts.index)
    ts["F-R (5-95%)"] = [ci(a_, b_, c_) for a_, b_, c_ in zip(f.diff_F_minus_R, f.diff_p05, f.diff_p95)]
    clim = (tx_obs.mean(("init_year",)) * SCALE).sel(box="Nino4").mean("lead")
    rep = ["# Hindcast zonal wind stress vs ERA5 (FOSIR vs Reanalysis)", "",
           "Stress on the ocean (ERA5 convention; negative = easterly), in 1e-2 N m-2. Drift = ensemble mean minus ERA5 "
           "at the same valid month. CV anomalies use the primary folds. "
           f"Intervals: 5-95%, {nb} resamples of start years. ERA5 Nino4 mean over the verified months: "
           f"{', '.join(f'{int(m)}: {float(v):.2f}' for m, v in zip(clim.init_month.values, clim.values))} (by start month).", "",
           "## 1. Nino4 TAUX drift and its link to the Nino3.4 SST drift", "",
           "`sst_drift_diff_degC` is the FOSIR-Reanalysis Nino3.4 drift difference (degC). A negative TAUX difference = "
           "stronger easterlies in FOSIR. The correlation is across start years, same lead.", "",
           md(t), "", "## 2. Bjerknes coupling: Nino4 TAUX anomaly per degC of Nino3.4 anomaly (1e-2 N m-2 / degC)", "",
           "Model: CV anomalies of each member, pooled over starts and the leads of the window. "
           "Observed: ERA5 Nino4 vs HadISST Nino3.4 CV anomalies at the same valid months.", "",
           md(cp), "", "## 3. CV skill of Nino4 TAUX (ACC of the ensemble mean vs ERA5)", "", md(ts.reset_index()), ""]
    (out / "stress_report.md").write_text("\n".join(rep) + "\n")
    print("\n".join(rep))
    print(f"done ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    sys.exit(main())
