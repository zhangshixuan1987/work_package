#!/usr/bin/env python
"""Is the time dependence of the hindcast Nino3.4 error a trend or a shift, and is it in the initial state?

    python error_shift.py --raw-dir RAW --output-dir OUT

RAW: extract_raw.py outputs (nino34_raw.nc, obs_reference.nc, ic_ocean_state.nc). Diagnostic only: nothing
here changes the cross-validated forecasts.

Motivation: with a training-fold linear trend removed (cv_skill.py --detrend-sensitivity), Reanalysis May->DJF
skill rises and the FOSIR advantage disappears (decisions.md, "Benchmarks").

1. Raw ensemble-mean error e(y) = model - observation for each strategy, start month and target (lead months
   0-23 and the seasonal windows 1-3, 7-9), by start year y. Least-squares fits, all with the observed
   anomaly of the target as a covariate (the error depends on the ENSO state):
     base   e = a + c o'
     trend  e = a + c o' + d (y - 1999)
     step   e = a + c o' + s [y >= Y],  Y = 1999 and the best Y in 1985-2013 (lowest residual sum of squares)
   AIC differences from the base model (lower = better). Year-to-year errors are correlated and the break
   year is searched, so the t values and AIC are indicative, not tests.
2. Initial ocean state: the shift at 1999 (mean of starts 1999-2018 minus 1980-1998, Welch t) of
   Reanalysis - FOSIR and of each strategy - EN4 (0-700 m; EN4 the month before the start), for the
   0-300 m and 0-700 m mean temperature, per box and start month; and of the upper-ocean structure proxies
   T0-300 - T0-700 and the E-W tilt of T0-300.

  error_shift.csv, ic_shift.csv, error_shift_report.md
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

BREAK = 1999
SEARCH = (1985, 2013)
WINDOWS = {"1-3": (1, 3), "7-9": (7, 9)}
RHO_CP_700 = 1026.0 * 3996.0 * 700.0


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--raw-dir", required=True)
    p.add_argument("--output-dir", required=True)
    return p.parse_args(argv)


def ols(y, cols):
    X = np.column_stack([np.ones(len(y))] + cols)
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ b
    n, k = X.shape
    rss = float((r**2).sum())
    cov = rss / (n - k) * np.linalg.inv(X.T @ X)
    return b, np.sqrt(np.diag(cov)), rss, n * np.log(rss / n) + 2 * k


def shift(d, years, at=BREAK):
    t = years >= at
    a, b = d[t], d[~t]
    diff = a.mean() - b.mean()
    se = np.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))
    return float(diff), float(diff / se)


def targets(x):
    parts = [x.assign_coords(lead=[str(int(v)) for v in x["lead"].values]).rename(lead="target")]
    parts += [x.sel(lead=slice(a, b)).mean("lead").expand_dims(target=[k]) for k, (a, b) in WINDOWS.items()]
    return xr.concat(parts, "target")


def main(argv=None):
    args = parse_args(argv)
    raw, out = Path(args.raw_dir), Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    n = xr.open_dataset(raw / "nino34_raw.nc")["nino34"].load()
    o = xr.open_dataset(raw / "obs_reference.nc").load()
    ic = xr.open_dataset(raw / "ic_ocean_state.nc").load()
    years = n["init_year"].values
    months = n["init_month"].values.tolist()
    obs = o["nino34_obs"].assign_coords(obs_year=o["obs_year"], obs_month=o["obs_month"])
    ob = cv.obs_by_start(obs, months, years.tolist(), n["lead"].values.tolist())
    for name, a in (("model", n), ("obs", ob)):
        if int(a.isnull().sum()):
            raise ValueError(f"{name} Nino3.4 has missing values")
    em = targets(n.mean("member").drop_vars([c for c in n.coords if c != "lead" and "lead" in n[c].dims]))
    ot = targets(ob.drop_vars([c for c in ob.coords if c != "lead" and "lead" in ob[c].dims]))
    yc = years - float(BREAK)

    rows = []
    for s in n["strategy"].values:
        for m in months:
            for t in em["target"].values:
                oo = ot.sel(init_month=m, target=t).values
                e = em.sel(strategy=s, init_month=m, target=t).values - oo
                oa = oo - oo.mean()
                b0, _, _, a0 = ols(e, [oa])
                bt, st, _, at = ols(e, [oa, yc])
                bs, ss, _, as_ = ols(e, [oa, (years >= BREAK).astype(float)])
                fits = {Y: ols(e, [oa, (years >= Y).astype(float)]) for Y in range(SEARCH[0], SEARCH[1] + 1)}
                best = min(fits, key=lambda Y: fits[Y][2])
                rows.append(dict(strategy=str(s), init_month=int(m), target=str(t),
                                 kind="season" if t in WINDOWS else "month", mean_error=float(e.mean()),
                                 enso_coef=float(b0[1]), trend_per_decade=float(bt[2] * 10), trend_t=float(bt[2] / st[2]),
                                 trend_daic=float(at - a0), step_1999=float(bs[2]), step_1999_t=float(bs[2] / ss[2]),
                                 step_1999_daic=float(as_ - a0), best_step_year=int(best),
                                 best_step=float(fits[best][0][2]), best_step_daic=float(fits[best][3] - a0)))
    es = pd.DataFrame(rows)
    es.to_csv(out / "error_shift.csv", index=False)

    en4 = o["en4_ohc700_prev_month"] / RHO_CP_700
    irows = []
    for box in ic["box"].values:
        for m in months:
            for var in ("tmean_0_300m", "tmean_0_700m"):
                x = ic[var].sel(box=box, init_month=m)
                d, t = shift((x.sel(strategy="Reanalysis") - x.sel(strategy="FOSIR")).values, years)
                irows.append(dict(quantity=f"{var} Reanalysis - FOSIR", box=str(box), init_month=int(m), shift=d, t=t))
                if var == "tmean_0_700m":
                    for s in ic["strategy"].values:
                        d, t = shift((x.sel(strategy=s) - en4.sel(box=box, init_month=m)).values, years)
                        irows.append(dict(quantity=f"{var} {s} - EN4", box=str(box), init_month=int(m), shift=d, t=t))
            for s in ic["strategy"].values:
                strat = (ic["tmean_0_300m"] - ic["tmean_0_700m"]).sel(box=box, init_month=m, strategy=s).values
                d, t = shift(strat, years)
                irows.append(dict(quantity=f"T0-300 - T0-700 {s}", box=str(box), init_month=int(m), shift=d, t=t))
    for m in months:
        for s in ic["strategy"].values:
            x = ic["tmean_0_300m"].sel(init_month=m, strategy=s)
            d, t = shift((x.sel(box="EqPac_E") - x.sel(box="EqPac_W")).values, years)
            irows.append(dict(quantity=f"E-W tilt T0-300 {s}", box="EqPac_E-EqPac_W", init_month=int(m), shift=d, t=t))
    ics = pd.DataFrame(irows)
    ics.to_csv(out / "ic_shift.csv", index=False)

    rep = ["# Hindcast Nino3.4 error: trend or shift?", "",
           f"Raw archive `{raw}`; created {time.strftime('%Y-%m-%d %H:%M')}. Raw ensemble-mean error, with the "
           f"observed target anomaly as covariate; step at {BREAK} and best step year in {SEARCH[0]}-{SEARCH[1]}. "
           "dAIC < 0: better than the model without time dependence. Correlated years and the searched break "
           "make t and dAIC indicative only.", ""]
    s = es[es.kind == "season"].copy()
    cols = ["strategy", "init_month", "target", "mean_error", "trend_per_decade", "trend_daic", "step_1999",
            "step_1999_t", "step_1999_daic", "best_step_year", "best_step"]
    rep += ["## Seasonal targets", "", md(s[cols].round(2)), ""]
    lead = es[(es.kind == "month") & es.target.isin(["0", "1", "3", "5", "7", "9", "12", "18", "23"])]
    tab = lead.pivot_table(index=["init_month", "target"], columns="strategy", values="step_1999").round(2)
    tt = lead.pivot_table(index=["init_month", "target"], columns="strategy", values="step_1999_t").round(1)
    tab.columns = [f"{c} step" for c in tab.columns]
    tt.columns = [f"{c} t" for c in tt.columns]
    tab = tab.join(tt).reset_index()
    tab["lead"] = tab.target.astype(int)
    tab = tab.sort_values(["init_month", "lead"]).drop(columns="lead")
    rep += [f"## Step at {BREAK} by lead (K)", "", md(tab), ""]
    rep += [f"## Initial ocean state: shift at {BREAK} (degC; t = Welch)", "", md(ics.round(2)), ""]
    (out / "error_shift_report.md").write_text("\n".join(rep) + "\n")
    print("\n".join(rep[:12]))


def md(df):
    cols = [str(c) for c in df.columns]
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    lines += ["| " + " | ".join(str(v) for v in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join(lines)


if __name__ == "__main__":
    sys.exit(main())
