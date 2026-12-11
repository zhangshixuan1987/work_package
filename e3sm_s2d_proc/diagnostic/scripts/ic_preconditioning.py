#!/usr/bin/env python
"""Does the initial ocean state explain Nino3.4 drift and skill? (FOSIR vs Reanalysis)

    python ic_preconditioning.py --raw-dir RAW --skill-dir SKILL --output-dir OUT [--n-boot 1000]

RAW: extract_raw.py outputs (ic_ocean_state.nc, nino34_raw.nc, obs_reference.nc); SKILL: cv_skill.py
outputs (cv_nino34_primary.nc). Diagnostic, not a forecast: nothing here is used to correct forecasts.

Reference for the initial state: EN4.2.2 OHC700 of the month before the start, as a 0-700 m mean
temperature T = OHC700 / (rho0 cp 700 m) with the model's rho0 = 1026 kg m-3, cp = 3996 J kg-1 K-1
(EN4's own constants may differ by ~1%, i.e. ~0.1 degC). Descriptive anomalies use the fixed
1981-2010 baseline per strategy and start month (decision 4).

Outputs (per box, strategy, start month; per lead where relevant):
  ic_bias.csv        initial 0-300/0-700 m mean T: model, EN4, model - EN4 (mean, sd over starts)
  ic_fidelity.csv    corr / RMS difference of descriptive IC anomalies vs EN4 anomalies
  drift.csv          mean raw Nino3.4 drift (ens mean - obs) by lead; across-start correlation of the
                     drift with the start's own IC bias vs EN4 (within each strategy), and of the
                     FOSIR-Reanalysis drift difference with the IC difference
  preconditioning.csv  corr of IC anomalies (model and EN4) with observed and model Nino3.4 CV
                     anomalies at each lead; corr of CV forecast error with IC anomaly error
  ic_preconditioning_report.md
Intervals: 5-95% from resampling start years (both start months together), --n-boot draws.
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # diagnostic/
from util import enso_cv as cv  # noqa: E402

RHO_CP = 1026.0 * 3996.0
BASE = (1981, 2010)
STRATS = ["FOSIR", "Reanalysis"]


def corr(a, b, dim="init_year"):
    a, b = a - a.mean(dim), b - b.mean(dim)
    return (a * b).sum(dim) / np.sqrt((a**2).sum(dim) * (b**2).sum(dim))


def descriptive(x):
    return x - x.sel(init_year=slice(*BASE)).mean("init_year")


def boot_ci(fn, years, n, seed=0):
    """fn(index array over init_year) -> DataArray; returns (p05, p95) DataArrays."""
    rng = np.random.default_rng(seed)
    draws = xr.concat([fn(rng.integers(0, len(years), len(years))) for _ in range(n)], "draw")
    return draws.quantile(0.05, "draw").drop_vars("quantile"), draws.quantile(0.95, "draw").drop_vars("quantile")


def frame(**das):
    """Merge DataArrays with the same dims into one tidy DataFrame."""
    return xr.Dataset(das).to_dataframe().reset_index()


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--raw-dir", required=True)
    p.add_argument("--skill-dir", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--n-boot", type=int, default=1000)
    args = p.parse_args(argv)
    raw, out = Path(args.raw_dir), Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    ic = xr.open_dataset(raw / "ic_ocean_state.nc").load()
    obs = xr.open_dataset(raw / "obs_reference.nc").load()
    n34 = xr.open_dataset(raw / "nino34_raw.nc").load()
    cvn = xr.open_dataset(Path(args.skill_dir) / "cv_nino34_primary.nc").load()
    years = ic["init_year"].values
    nboot = args.n_boot

    en4 = obs["en4_ohc700_prev_month"] / (RHO_CP * 700.0)  # (init_month, init_year, box) degC
    t300, t700 = ic["tmean_0_300m"], ic["tmean_0_700m"]  # (strategy, init_month, init_year, box)

    # 1. Initial-state bias against EN4 (0-700 m)
    bias = t700 - en4
    ic_bias = frame(model_T0_700_mean=t700.mean("init_year"), en4_T0_700_mean=en4.mean("init_year"),
                    bias_mean=bias.mean("init_year"), bias_sd=bias.std("init_year", ddof=1),
                    model_T0_300_mean=t300.mean("init_year"))
    ic_bias.to_csv(out / "ic_bias.csv", index=False)

    # 2. Fidelity of interannual IC anomalies (descriptive, 1981-2010 baseline)
    a_mod, a_en4 = descriptive(t700), descriptive(en4)
    fid = corr(a_mod, a_en4)
    lo, hi = boot_ci(lambda i: corr(a_mod.isel(init_year=i), a_en4.isel(init_year=i)), years, nboot)
    ic_fid = frame(corr=fid, p05=lo, p95=hi, rms_diff=np.sqrt(((a_mod - a_en4) ** 2).mean("init_year")),
                   sd_model=a_mod.std("init_year", ddof=1), sd_en4=a_en4.std("init_year", ddof=1))
    ic_fid.to_csv(out / "ic_fidelity.csv", index=False)

    # 3. Drift: raw ensemble-mean Nino3.4 minus observed, by lead
    obs_n = obs["nino34_obs"].assign_coords(obs_year=obs["obs_year"], obs_month=obs["obs_month"])
    obs_s = cv.obs_by_start(obs_n, n34["init_month"].values.tolist(), years.tolist(), n34["lead"].values.tolist())
    drift = n34["nino34"].mean("member") - obs_s  # (strategy, init_month, init_year, lead)
    dd = drift.sel(strategy="FOSIR") - drift.sel(strategy="Reanalysis")
    di = t300.sel(strategy="FOSIR") - t300.sel(strategy="Reanalysis")
    r_within = corr(drift, bias)  # (strategy, init_month, lead, box)
    r_between = corr(dd, di)  # (init_month, lead, box)
    lo_w, hi_w = boot_ci(lambda i: corr(drift.isel(init_year=i), bias.isel(init_year=i)), years, nboot)
    lo_b, hi_b = boot_ci(lambda i: corr(dd.isel(init_year=i), di.isel(init_year=i)), years, nboot)
    dr = frame(drift_mean=drift.mean("init_year"), r_drift_vs_own_ic_bias=r_within, r_p05=lo_w, r_p95=hi_w)
    db = frame(drift_diff_fosir_minus_rean=dd.mean("init_year"), ic_T0_300_diff_mean=di.mean("init_year"),
               ic_T0_300_diff_sd=di.std("init_year", ddof=1), r_drift_diff_vs_ic_diff=r_between,
               r_diff_p05=lo_b, r_diff_p95=hi_b)
    dr.merge(db, on=["init_month", "lead", "box"], how="left").to_csv(out / "drift.csv", index=False)

    # 4. Preconditioning and error attribution (CV anomalies of Nino3.4, primary folds)
    fc = cvn["nino34_anom"].mean("member")  # (strategy, init_month, init_year, lead)
    ob = cvn["nino34_obs_anom"]
    err = fc - ob
    ic_err = a_mod - a_en4
    pieces = dict(r_ic_obsnino=corr(a_mod, ob), r_en4_obsnino=corr(a_en4, ob), r_ic_modelnino=corr(a_mod, fc),
                  r_err_vs_ic_err=corr(err, ic_err))
    ci = {}
    for k, (x, y) in dict(r_ic_obsnino=(a_mod, ob), r_ic_modelnino=(a_mod, fc), r_err_vs_ic_err=(err, ic_err)).items():
        ci[k + "_p05"], ci[k + "_p95"] = boot_ci(lambda i, x=x, y=y: corr(x.isel(init_year=i), y.isel(init_year=i)), years, nboot)
    pre = frame(**pieces, **ci)
    pre.to_csv(out / "preconditioning.csv", index=False)

    # Report
    L = [3, 6, 9, 12, 18]
    rep = ["# Initial ocean state and Nino3.4 drift/skill (FOSIR vs Reanalysis)", "",
           f"Raw archive `{raw}`; CV anomalies `{args.skill_dir}` (primary folds). EN4 0-700 m mean T from OHC700 with "
           "rho0 cp = 1026 x 3996 (model constants). Descriptive anomalies: 1981-2010 baseline. "
           f"Intervals: 5-95%, {nboot} resamples of start years. Correlations over 39 start years per start month.", "",
           "The two strategies differ only in the ocean and sea-ice restarts: the atmosphere (eam.i, all members), land, "
           "river and coupler initial files are identical (data compared for 1985-05, 1997-11, 2015-05 starts; only "
           "NCO history attributes differ). The FOSIR-Reanalysis differences are therefore caused by the ocean/sea-ice "
           "initial state. The forecast-error vs IC-error correlation (preconditioning.csv) equals the drift vs own-IC-"
           "bias correlation of section 3 up to the climatology, so it is not repeated here.", "",
           "## 1. Initial-state bias vs EN4 (0-700 m mean T, degC)", "",
           md(ic_bias.pivot_table(index=["box", "init_month"], columns="strategy", values=["bias_mean", "bias_sd"]).round(2)), "",
           "## 2. Interannual IC anomalies vs EN4 (0-700 m): correlation (5-95%)", "",
           md(pd.concat({k: fmt_ci(ic_fid[ic_fid.strategy == k], ["box", "init_month"], "corr").set_index(
               ["box", "init_month"])["value"] for k in STRATS}, axis=1)), "",
           "## 3. Drift (raw ens-mean Nino3.4 minus observed, degC) and its relation to the IC bias (EqPac_h)", ""]
    d = dr.merge(db, on=["init_month", "lead", "box"], how="left")
    d = d[(d.box == "EqPac_h") & d.lead.isin(L)]
    t = d.pivot_table(index=["init_month", "lead"], columns="strategy", values="drift_mean").round(2)
    t.columns = [f"drift {c}" for c in t.columns]
    for k in STRATS:
        t[f"corr(drift, own IC bias) {k}"] = fmt_ci(d[d.strategy == k], ["init_month", "lead"], "r_drift_vs_own_ic_bias",
                                                     "r_p05", "r_p95").set_index(["init_month", "lead"])["value"]
    t["corr(drift diff, IC diff)"] = fmt_ci(d[d.strategy == "FOSIR"], ["init_month", "lead"], "r_drift_diff_vs_ic_diff",
                                            "r_diff_p05", "r_diff_p95").set_index(["init_month", "lead"])["value"]
    rep += [md(t), "", "## 4. Preconditioning: EqPac_h IC anomaly vs CV Nino3.4 anomalies", ""]
    q = pre[(pre.box == "EqPac_h") & pre.lead.isin(L)]
    for k, title in (("r_ic_obsnino", "corr(IC anomaly, observed Nino3.4)"),
                     ("r_ic_modelnino", "corr(IC anomaly, model ens-mean Nino3.4)")):
        tt = pd.concat({s: fmt_ci(q[q.strategy == s], ["init_month", "lead"], k, k + "_p05", k + "_p95").set_index(
            ["init_month", "lead"])["value"] for s in STRATS}, axis=1)
        if k == "r_ic_obsnino":
            tt["EN4"] = q[q.strategy == "FOSIR"].set_index(["init_month", "lead"])["r_en4_obsnino"].round(2)
        rep += [f"### {title}", "", md(tt), ""]
    (out / "ic_preconditioning_report.md").write_text("\n".join(rep) + "\n")
    print("\n".join(rep))
    print(f"done ({time.time() - t0:.0f} s)")


def fmt_ci(df, index, col, lo="p05", hi="p95"):
    g = df.set_index(index)
    return pd.DataFrame({"value": [f"{a:+.2f} ({b:+.2f}, {c:+.2f})" for a, b, c in zip(g[col], g[lo], g[hi])]},
                        index=g.index).reset_index()


def md(df):
    df = df.reset_index() if not isinstance(df.index, pd.RangeIndex) else df
    cols = [" ".join(map(str, c)).strip() if isinstance(c, tuple) else str(c) for c in df.columns]
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    lines += ["| " + " | ".join(str(v) for v in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join(lines)


if __name__ == "__main__":
    sys.exit(main())
