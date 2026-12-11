#!/usr/bin/env python
"""Where does first-winter U.S. precipitation skill go: the ENSO forecast or the teleconnection?

    python precip_error_decomposition.py --raw-dir RAW --skill-dir SKILL --cv-dir CV --output-dir OUT [--n-boot 1000]

For every strategy, start month, region and fold y (primary folds, read from CV), two DJF
precipitation responses to DJF Nino3.4 are fitted on the fold's training starts only:
  beta_m  model: member precipitation on the same member's DJF Nino3.4, members pooled (raw values,
          centred on the training means)
  beta_o  observed: GPCP v2.3 DJF precipitation on HadISST DJF Nino3.4 of the training winters
The evaluated start y is then predicted from CV anomalies (cv_skill.py outputs):
  N_f  ensemble-mean DJF Nino3.4 forecast anomaly      N_o  observed DJF Nino3.4 anomaly
  actual  ensemble-mean precipitation anomaly (the real forecast)
  F1 = beta_m N_o   model teleconnection, perfect ENSO
  F2 = beta_o N_f   observed teleconnection, forecast ENSO
  F3 = beta_o N_o   observed teleconnection, perfect ENSO (ENSO-only skill ceiling)
  F4 = beta_m N_f   ENSO-explained part of the model forecast
and each is scored against the observed precipitation CV anomaly over the evaluated starts by its ACC
and its MSSS (1 - MSE / MSE of the zero-anomaly forecast). The ACC of a one-predictor forecast
depends only on the sign of the response; the MSSS also penalizes a response of the wrong size. DJF Nino3.4 = mean of the three winter leads. Diagnostic: F1-F3 use observed Nino3.4 and
are not forecasts.

  decomposition.csv (scores with 5-95% year-bootstrap intervals), betas.csv (per fold), report.md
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

KINDS = ["actual", "F1 model tele, perfect ENSO", "F2 obs tele, forecast ENSO", "F3 obs tele, perfect ENSO",
         "F4 model tele, forecast ENSO"]


def beta(x, y):
    x, y = np.asarray(x, float).ravel(), np.asarray(y, float).ravel()
    x, y = x - x.mean(), y - y.mean()
    return float((x * y).sum() / (x * x).sum())


def acc(f, o):
    return float((f * o).sum() / np.sqrt((f * f).sum() * (o * o).sum()))


def msss(f, o):
    """1 - MSE / MSE of the climatological (zero-anomaly) forecast."""
    return float(1.0 - ((f - o) ** 2).sum() / (o * o).sum())


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ("--raw-dir", "--skill-dir", "--cv-dir", "--output-dir"):
        p.add_argument(a, required=True)
    p.add_argument("--n-boot", type=int, default=1000)
    args = p.parse_args(argv)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    raw = Path(args.raw_dir)
    n34 = xr.open_dataset(raw / "nino34_raw.nc").load()
    prr = xr.open_dataset(raw / "first_winter_precip.nc").load()
    obr = xr.open_dataset(raw / "obs_reference.nc").load()
    cvn = xr.open_dataset(Path(args.skill_dir) / "cv_nino34_primary.nc").load()
    cvp = xr.open_dataset(Path(args.skill_dir) / "cv_precip_primary.nc").load()
    table = pd.read_csv(Path(args.cv_dir) / "cv_primary_membership.csv")
    years = n34["init_year"].values
    im = n34["init_month"].values.tolist()
    regions = [str(r) for r in prr["region"].values]
    obs_n = cv.obs_by_start(obr["nino34_obs"].assign_coords(obs_year=obr["obs_year"], obs_month=obr["obs_month"]),
                            im, years.tolist(), n34["lead"].values.tolist())
    wl = {m: prr["winter_leads"].sel(init_month=m).values.tolist() for m in im}
    n_raw_m = {m: n34["nino34"].sel(init_month=m, lead=wl[m]).mean("lead") for m in im}  # (strategy, init_year, member)
    n_raw_o = {m: obs_n.sel(init_month=m, lead=wl[m]).mean("lead") for m in im}  # (init_year)
    p_raw_o = xr.concat([obr["precip_total_obs"].sel(winter_year=int(prr["winter_year"].sel(init_month=m, init_year=y)))
                         .drop_vars("winter_year") for m in im for y in years], "k")
    p_raw_o = p_raw_o.assign_coords(k=pd.MultiIndex.from_product([im, years], names=["init_month", "init_year"])).unstack("k")

    rows, brows = [], []
    for s in [str(x) for x in n34["strategy"].values]:
        for m in im:
            nf = cvn["nino34_anom"].sel(strategy=s, init_month=m, lead=wl[m]).mean(("lead", "member"))  # (init_year)
            no = cvn["nino34_obs_anom"].sel(strategy=s, init_month=m, lead=wl[m]).mean("lead")
            for r in regions:
                pf = cvp["precip_anom"].sel(strategy=s, init_month=m, region=r).mean("member")
                po = cvp["precip_obs_anom"].sel(strategy=s, init_month=m, region=r)
                fc = {k: np.full(len(years), np.nan) for k in KINDS}
                for i, y in enumerate(years):
                    T = cv.training_years(table, int(y), s, int(m))
                    bm = beta(n_raw_m[m].sel(strategy=s, init_year=T).values,
                              prr["precip_total"].sel(strategy=s, init_month=m, region=r, init_year=T).values)
                    bo = beta(n_raw_o[m].sel(init_year=T).values, p_raw_o.sel(init_month=m, region=r, init_year=T).values)
                    brows.append(dict(strategy=s, init_month=m, region=r, fold_year=int(y), beta_model=bm, beta_obs=bo))
                    nfy, noy = float(nf.sel(init_year=y)), float(no.sel(init_year=y))
                    fc["actual"][i] = float(pf.sel(init_year=y))
                    fc[KINDS[1]][i], fc[KINDS[2]][i] = bm * noy, bo * nfy
                    fc[KINDS[3]][i], fc[KINDS[4]][i] = bo * noy, bm * nfy
                o = po.values
                rng = np.random.default_rng(0)
                draws = [rng.integers(0, len(years), len(years)) for _ in range(args.n_boot)]
                for k in KINDS:
                    b = [acc(fc[k][d], o[d]) for d in draws]
                    q = [msss(fc[k][d], o[d]) for d in draws]
                    rows.append(dict(strategy=s, init_month=m, region=r, forecast=k, acc=acc(fc[k], o),
                                     p05=np.percentile(b, 5), p95=np.percentile(b, 95), msss=msss(fc[k], o),
                                     msss_p05=np.percentile(q, 5), msss_p95=np.percentile(q, 95)))
    df = pd.DataFrame(rows)
    df.to_csv(out / "decomposition.csv", index=False)
    bt = pd.DataFrame(brows)
    bt.to_csv(out / "betas.csv", index=False)

    def md(d):
        cols = [str(x) for x in d.columns]
        return "\n".join(["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)] +
                         ["| " + " | ".join(str(v) for v in r) + " |" for r in d.itertuples(index=False)])
    rep = ["# First-winter precipitation skill: ENSO forecast vs teleconnection", "",
           "ACC and MSSS against the observed precipitation CV anomaly over the 39 evaluated starts (primary folds). Responses "
           "(betas) fitted on each fold's training starts only. F1 and F3 use the observed DJF Nino3.4 and are diagnostic, "
           f"not forecasts. 5-95% intervals: {args.n_boot} resamples of starts.", ""]
    order = ["CONUS", "Southeast", "South", "Southwest", "West", "Northwest", "NorthernRockiesPlains", "UpperMidwest",
             "OhioValley", "Northeast"]
    for score in ("acc", "msss"):
        for s in ("FOSIR", "Reanalysis"):
            for m in im:
                d = df[(df.strategy == s) & (df.init_month == m)].pivot(index="region", columns="forecast", values=score)
                d = d.reindex(order)[KINDS].round(2).reset_index()
                rep += [f"## {score.upper()}: {s}, {m:02d} starts", "", md(d), ""]
    b = bt.groupby(["strategy", "init_month", "region"])[["beta_model", "beta_obs"]].mean().round(1).reset_index()
    rep += ["## Mean fitted responses (mm per degC, average over folds)", "", md(b[b.region.isin(order[:6])]), ""]
    (out / "report.md").write_text("\n".join(rep) + "\n")
    print("\n".join(rep))
    print(f"done ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    sys.exit(main())
