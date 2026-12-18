#!/usr/bin/env python
"""Nino-3.4 ACC by lead under different lead-time climatologies (notebook 20, last section).

Anomaly of the ensemble-mean forecast = forecast - model climatology at the same start month and lead; observed
anomaly = observation at the verification month - observed climatology over the same training start years at the
same lead (so the observed reference is built exactly like the model's). The start year being scored is always
left out of both climatologies. Variants:

  1981-2010    training starts 1981-2010 (the WMO standard period)
  all          all other starts 1980-2018 (the study's leave-one-year-out reference)
  split1999    starts on the same side of 1999 as the scored year, model and observations alike
  split1999_model  model climatology split, observed climatology 1981-2010 (how much comes from the model drift
               alone)

Samples: FOSIR and Reanalysis May/Nov starts 1980-2018 (39 years); Reanalysis Feb/May/Aug/Nov in the 16 four-season
years. ACC over start years per lead (0-23) and for the 3-month equal-lead windows; 3-year block bootstrap (paired
over start years) of the differences split1999 - 1981-2010 and Reanalysis - FOSIR.

Outputs (--output-dir): acc.csv, acc_diff.csv, qc_checks.csv, acc_report.md.
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from util import enso_study as es  # noqa: E402

BREAK = 1999
WMO = (1981, 2010)
VARIANTS = ["1981-2010", "all", "split1999", "split1999_model"]
WINDOWS = [(1, 3), (4, 6), (7, 9), (10, 12), (13, 15), (16, 18), (19, 21)]


def train_mask(years, y, rule):
    other = years != y
    if rule == "1981-2010":
        return other & (years >= WMO[0]) & (years <= WMO[1])
    if rule == "all":
        return other
    if rule == "split":
        return other & ((years >= BREAK) == (y >= BREAK))
    raise ValueError(rule)


def anomalies(fc, ob, years, variant):
    """fc, ob: (year, lead). Returns forecast and observed anomalies (year, lead)."""
    rule_m = {"1981-2010": "1981-2010", "all": "all", "split1999": "split", "split1999_model": "split"}[variant]
    rule_o = {"1981-2010": "1981-2010", "all": "all", "split1999": "split", "split1999_model": "1981-2010"}[variant]
    fa, oa = np.full_like(fc, np.nan), np.full_like(ob, np.nan)
    for i, y in enumerate(years):
        tm, to = train_mask(years, y, rule_m), train_mask(years, y, rule_o)
        fa[i] = fc[i] - np.nanmean(fc[tm], 0)
        oa[i] = ob[i] - np.nanmean(ob[to], 0)
    return fa, oa


def acc(f, o):
    f = f - f.mean(0)
    o = o - o.mean(0)
    return (f * o).sum(0) / np.sqrt((f ** 2).sum(0) * (o ** 2).sum(0))


def window_series(x):
    """(year, lead) -> (year, window) 3-month means."""
    return np.stack([x[:, a:b + 1].mean(1) for a, b in WINDOWS], 1)


def block_index(n, rng, block=3):
    idx = []
    while len(idx) < n:
        s = rng.integers(0, n)
        idx += [(s + k) % n for k in range(block)]
    return np.array(idx[:n])


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data-dir", required=True, help="study data root (holds raw/, raw_fourseason/, realtime_raw/)")
    p.add_argument("--output-dir", required=True)
    p.add_argument("--n-boot", type=int, default=2000)
    p.add_argument("--seed", type=int, default=0)
    a = p.parse_args()
    t0 = time.time()
    data, out = Path(a.data_dir), Path(a.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    checks = []

    ob = xr.open_dataset(data / "realtime_raw" / "obs_monthly.nc")
    obs = pd.Series(ob.nino34_hadisst.values, index=pd.MultiIndex.from_arrays([ob.obs_year.values, ob.obs_month.values]))

    def obs_at(ds, m):
        vy = ds.valid_year.sel(init_month=m).values
        vm = ds.valid_month.sel(init_month=m).values
        return obs.reindex(pd.MultiIndex.from_arrays([vy.ravel(), vm.ravel()])).values.reshape(vy.shape)

    mn = xr.open_dataset(data / "raw" / "nino34_raw.nc")
    fs = xr.open_dataset(data / "raw_fourseason" / "nino34_raw.nc")
    cases = []  # (sample, system, init_month, years, fc(year, lead), ob(year, lead))
    for s in mn.strategy.values:
        for m in mn.init_month.values:
            cases.append(("may_nov", str(s), int(m), mn.init_year.values,
                          mn.nino34.sel(strategy=s, init_month=m).mean("member").values, obs_at(mn, m)))
    for m in fs.init_month.values:
        cases.append(("four_season", "Reanalysis", int(m), fs.init_year.values,
                      fs.nino34.sel(init_month=m).mean("member").values, obs_at(fs, m)))
    for c in cases:
        ok = np.isfinite(c[4]).all() and np.isfinite(c[5]).all()
        checks.append(dict(check=f"{c[0]} {c[1]} {c[2]}: forecasts and observations complete", status="PASS" if ok else "FAIL",
                           detail=f"{len(c[3])} years"))

    rows, store = [], {}
    for sample, sysn, m, yrs, fc, obv in cases:
        for v in VARIANTS:
            fa, oa = anomalies(fc, obv, yrs, v)
            store[(sample, sysn, m, v)] = (fa, oa, yrs)
            for kind, f, o, labels in [("lead", fa, oa, [str(k) for k in range(fc.shape[1])]),
                                       ("window", window_series(fa), window_series(oa), [f"{x}-{y}" for x, y in WINDOWS])]:
                r = acc(f, o)
                for lab, val in zip(labels, r):
                    rows.append(dict(sample=sample, system=sysn, init_month=m, variant=v, kind=kind, target=lab,
                                     acc=val, n_years=len(yrs)))
    accdf = pd.DataFrame(rows)
    accdf.to_csv(out / "acc.csv", index=False)

    # paired block bootstrap of differences
    drow = []

    def boot(pairs, n):
        """pairs: list of (f, o) arrays (year, target); returns acc difference p05/p95 of pair[0] - pair[1]."""
        res = []
        for _ in range(a.n_boot):
            ix = block_index(n, rng)
            res.append(acc(pairs[0][0][ix], pairs[0][1][ix]) - acc(pairs[1][0][ix], pairs[1][1][ix]))
        res = np.array(res)
        return np.nanpercentile(res, 5, 0), np.nanpercentile(res, 95, 0)

    for sample, sysn, m, yrs, fc, obv in cases:
        for kind, tf, labels in [("lead", lambda x: x, [str(k) for k in range(fc.shape[1])]),
                                 ("window", window_series, [f"{x}-{y}" for x, y in WINDOWS])]:
            for va, vb in [("split1999", "1981-2010"), ("split1999_model", "1981-2010"), ("all", "1981-2010")]:
                A = [tf(z) for z in store[(sample, sysn, m, va)][:2]]
                B = [tf(z) for z in store[(sample, sysn, m, vb)][:2]]
                d = acc(*A) - acc(*B)
                lo, hi = boot([A, B], len(yrs))
                for lab, dv, l, h in zip(labels, d, lo, hi):
                    drow.append(dict(sample=sample, comparison=f"{va} - {vb}", system=sysn, init_month=m, kind=kind,
                                     target=lab, diff=dv, p05=l, p95=h))
    for m in mn.init_month.values:
        for v in VARIANTS:
            for kind, tf, labels in [("lead", lambda x: x, [str(k) for k in range(24)]),
                                     ("window", window_series, [f"{x}-{y}" for x, y in WINDOWS])]:
                A = [tf(z) for z in store[("may_nov", "Reanalysis", int(m), v)][:2]]
                B = [tf(z) for z in store[("may_nov", "FOSIR", int(m), v)][:2]]
                d = acc(*A) - acc(*B)
                lo, hi = boot([A, B], len(mn.init_year))
                for lab, dv, l, h in zip(labels, d, lo, hi):
                    drow.append(dict(sample="may_nov", comparison=f"Reanalysis - FOSIR ({v})", system="both",
                                     init_month=int(m), kind=kind, target=lab, diff=dv, p05=l, p95=h))
    diff = pd.DataFrame(drow)
    diff.to_csv(out / "acc_diff.csv", index=False)

    qc = pd.DataFrame(checks)
    qc.to_csv(out / "qc_checks.csv", index=False)
    w = accdf.query("kind == 'window'").pivot_table(index=["sample", "system", "init_month", "target"], columns="variant",
                                                    values="acc").reset_index()
    rf = diff.query("kind == 'window' and comparison.str.startswith('Reanalysis')", engine="python").reset_index(drop=True)
    L = ["# Nino-3.4 ACC under different lead-time climatologies", "", "## QC", ""]
    L += [f"- {r.status} {r.check}: {r.detail}" for r in qc.itertuples()]
    L += ["", "## ACC, 3-month windows", "", es.md(w.round(2)), "", "## Reanalysis - FOSIR (5-95 %)", "",
          es.md(rf.drop(columns=["sample", "system", "kind"]).round(2)), "", f"_runtime {time.time() - t0:.0f} s_"]
    (out / "acc_report.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
