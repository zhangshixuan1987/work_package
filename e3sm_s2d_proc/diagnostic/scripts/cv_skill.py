#!/usr/bin/env python
"""Cross-validated anomalies, tercile probabilities and skill of the raw ENSO-study archive.

    python cv_skill.py --raw-dir RAW --cv-dir CV --output-dir OUT [--schemes primary loyo] [--n-boot 2000]

RAW: outputs of extract_raw.py; CV: cv_<scheme>_membership.csv of make_cv_folds.py (the folds are
read, never rebuilt). For every scheme:

  cv_nino34_<scheme>.nc   model/observed CV anomalies of Nino3.4 (strategy, init_month, init_year, [member,] lead)
  cv_precip_<scheme>.nc   CV anomalies of first-winter regional precipitation, tercile probabilities,
                          observed categories and the fold thresholds
  skill_nino34_<scheme>.csv  ACC, RMSE and ensemble spread of the ensemble mean, per strategy, start month and lead
  skill_precip_<scheme>.csv  ACC and RPSS per strategy, start month and region
  cv_skill_report.md

Uncertainty: the evaluated years are resampled with replacement (--n-boot draws; the same draws for
both strategies), giving 5-95% intervals of each score and of the FOSIR minus Reanalysis difference.
Adjacent years are not independent, so the intervals are optimistic.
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
from util import enso_study as es  # noqa: E402

STRATS = ("FOSIR", "Reanalysis")


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--raw-dir", required=True)
    p.add_argument("--cv-dir", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--schemes", nargs="+", default=["primary", "loyo"])
    p.add_argument("--n-boot", type=int, default=2000)
    return p.parse_args(argv)


def load(raw):
    n = xr.open_dataset(raw / "nino34_raw.nc")
    o = xr.open_dataset(raw / "obs_reference.nc")
    p = xr.open_dataset(raw / "first_winter_precip.nc")
    model_n = n["nino34"].load()
    leads = n["lead"].values.tolist()
    obs_n = o["nino34_obs"].assign_coords(obs_year=o["obs_year"], obs_month=o["obs_month"]).load()
    obs_n = cv.obs_by_start(obs_n, n["init_month"].values.tolist(), n["init_year"].values.tolist(), leads)
    model_p = p["precip_total"].load()
    wy = p["winter_year"]
    obs_p = xr.concat([xr.concat([o["precip_total_obs"].sel(winter_year=int(wy.sel(init_month=m, init_year=y)), drop=True)
                                  for y in p["init_year"].values], "init_year") for m in p["init_month"].values], "init_month")
    obs_p = obs_p.assign_coords(init_month=p["init_month"].values, init_year=p["init_year"].values).load()
    return model_n, obs_n, model_p, obs_p, wy


def interval(samples):
    return np.nanpercentile(samples, 5, axis=0), np.nanpercentile(samples, 95, axis=0)


def nino_skill(ma, oa, n_boot):
    years = ma["init_year"].values
    em = ma.mean("member")
    spread = ma.std("member", ddof=1)

    def scores(idx):
        f, o = em.isel(init_year=idx), oa.isel(init_year=idx)
        a = cv.acc(f, o)
        r = np.sqrt(((f - o) ** 2).mean("init_year"))
        return np.stack([a.values, r.values])  # (score, strategy, init_month, lead)

    full = scores(np.arange(len(years)))
    rng = np.random.default_rng(0)
    boot = np.array([scores(rng.integers(0, len(years), len(years))) for _ in range(n_boot)])
    lo, hi = interval(boot)
    i0, i1 = STRATS.index("FOSIR"), STRATS.index("Reanalysis")
    dlo, dhi = interval(boot[:, :, i0] - boot[:, :, i1])
    sp = np.sqrt((spread**2).mean("init_year")).values
    rows = []
    for k, name in enumerate(("acc", "rmse")):
        for si, s in enumerate(ma["strategy"].values):
            for mi, m in enumerate(ma["init_month"].values):
                for li, lead in enumerate(ma["lead"].values):
                    row = dict(score=name, strategy=str(s), init_month=int(m), lead=int(lead), value=full[k, si, mi, li],
                               p05=lo[k, si, mi, li], p95=hi[k, si, mi, li])
                    if s == "FOSIR":
                        row.update(diff_fosir_minus_reanalysis=full[k, i0, mi, li] - full[k, i1, mi, li],
                                   diff_p05=dlo[k, mi, li], diff_p95=dhi[k, mi, li])
                    if name == "rmse":
                        row["spread"] = sp[si, mi, li]
                    rows.append(row)
    return pd.DataFrame(rows)


def precip_skill(ma, oa, prob, ocat, n_boot):
    years = ma["init_year"].values
    em = ma.mean("member")
    r, rc = cv.rps(prob, ocat), cv.climatology_rps(ocat)

    def scores(idx):
        a = cv.acc(em.isel(init_year=idx), oa.isel(init_year=idx))
        ss = 1 - r.isel(init_year=idx).sum("init_year") / rc.isel(init_year=idx).sum("init_year")
        return np.stack([a.transpose("strategy", "init_month", "region").values,
                         ss.transpose("strategy", "init_month", "region").values])

    full = scores(np.arange(len(years)))
    rng = np.random.default_rng(0)
    boot = np.array([scores(rng.integers(0, len(years), len(years))) for _ in range(n_boot)])
    lo, hi = interval(boot)
    i0, i1 = STRATS.index("FOSIR"), STRATS.index("Reanalysis")
    dlo, dhi = interval(boot[:, :, i0] - boot[:, :, i1])
    rows = []
    for k, name in enumerate(("acc", "rpss")):
        for si, s in enumerate(ma["strategy"].values):
            for mi, m in enumerate(ma["init_month"].values):
                for ri, reg in enumerate(ma["region"].values):
                    row = dict(score=name, strategy=str(s), init_month=int(m), region=str(reg), value=full[k, si, mi, ri],
                               p05=lo[k, si, mi, ri], p95=hi[k, si, mi, ri])
                    if s == "FOSIR":
                        row.update(diff_fosir_minus_reanalysis=full[k, i0, mi, ri] - full[k, i1, mi, ri],
                                   diff_p05=dlo[k, mi, ri], diff_p95=dhi[k, mi, ri])
                    rows.append(row)
    return pd.DataFrame(rows)


def main(argv=None):
    args = parse_args(argv)
    raw, cvdir, out = Path(args.raw_dir), Path(args.cv_dir), Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    cfg = es.load_config("cv")
    t0 = time.time()
    model_n, obs_n, model_p, obs_p, wy = load(raw)
    if tuple(model_n["strategy"].values) != STRATS:
        raise ValueError(f"expected strategies {STRATS}, got {model_n['strategy'].values}")
    for name, a in (("model Nino3.4", model_n), ("observed Nino3.4", obs_n), ("model precip", model_p), ("observed precip", obs_p)):
        if int(a.isnull().sum()):
            raise ValueError(f"{name} has {int(a.isnull().sum())} missing values")
    report = ["# Cross-validated skill (ENSO study)", "",
              f"Raw archive: `{raw}`. Folds: `{cvdir}`. Bootstrap: {args.n_boot} resamples of the evaluated years "
              "(same draws for both strategies); 5-95% intervals. Adjacent years are not independent, so the "
              "intervals are optimistic.", ""]
    prov = {"raw_dir": str(raw), "created": time.strftime("%Y-%m-%d %H:%M"), "detrend": str(cfg["detrend"]),
            "tercile_quantiles": str(cfg["tercile_quantiles"]), "quantile_method": cfg["quantile_method"]}
    for scheme in args.schemes:
        table = pd.read_csv(cvdir / f"cv_{scheme}_membership.csv")
        h = cv.membership_hash(table)
        attrs = dict(prov, scheme=scheme, membership_file=str(cvdir / f"cv_{scheme}_membership.csv"), membership_sha256=h,
                     processing_level="cross-validated anomalies (training-only climatologies)")
        man, oan, ntr = cv.cv_anomalies(model_n, obs_n, table)
        xr.Dataset({"nino34_anom": man.assign_attrs(units="degC"), "nino34_obs_anom": oan.assign_attrs(units="degC"),
                    "n_train_starts": ntr}, attrs=attrs).to_netcdf(out / f"cv_nino34_{scheme}.nc")
        map_, oap, _ = cv.cv_anomalies(model_p, obs_p, table)
        prob, ocat, bounds = cv.cv_tercile_probabilities(model_p, obs_p, table, tuple(cfg["tercile_quantiles"]),
                                                         cfg["quantile_method"])
        xr.Dataset({"precip_anom": map_.assign_attrs(units="mm"), "precip_obs_anom": oap.assign_attrs(units="mm"),
                    "tercile_prob": prob, "obs_category": ocat, "tercile_bounds": bounds.assign_attrs(units="mm"),
                    "winter_year": wy, "n_train_starts": ntr},
                   attrs=dict(attrs, categories="-1 below, 0 middle, +1 above (ties at a bound go to the middle)")
                   ).to_netcdf(out / f"cv_precip_{scheme}.nc")
        sn = nino_skill(man, oan.sel(strategy=list(STRATS)), args.n_boot)
        sp = precip_skill(map_, oap, prob, ocat, args.n_boot)
        sn.to_csv(out / f"skill_nino34_{scheme}.csv", index=False)
        sp.to_csv(out / f"skill_precip_{scheme}.csv", index=False)

        report += [f"## Scheme `{scheme}` (membership sha256 `{h[:12]}…`; training starts {int(ntr.min())}-{int(ntr.max())})", ""]
        acc = sn[sn.score == "acc"]
        sel = acc[acc.lead.isin([3, 6, 9, 12, 18, 23])]
        tab = sel.pivot_table(index=["init_month", "lead"], columns="strategy", values="value").round(2)
        d = sel[sel.strategy == "FOSIR"].set_index(["init_month", "lead"]).reindex(tab.index)
        tab["FOSIR-Rean (5-95%)"] = [f"{a:+.2f} ({b:+.2f}, {c:+.2f})" for a, b, c in
                                     zip(d.diff_fosir_minus_reanalysis, d.diff_p05, d.diff_p95)]
        report += ["### Nino3.4 ACC of the ensemble mean", "", es_md(tab.reset_index()), ""]
        for score in ("acc", "rpss"):
            s = sp[sp.score == score]
            tab = s.pivot_table(index=["init_month", "region"], columns="strategy", values="value").round(2)
            d = s[s.strategy == "FOSIR"].set_index(["init_month", "region"]).reindex(tab.index)
            tab["FOSIR-Rean (5-95%)"] = [f"{a:+.2f} ({b:+.2f}, {c:+.2f})" for a, b, c in
                                         zip(d.diff_fosir_minus_reanalysis, d.diff_p05, d.diff_p95)]
            report += [f"### First-winter (DJF) precipitation {score.upper()}", "", es_md(tab.reset_index()), ""]
        print(f"{scheme}: done ({time.time() - t0:.0f} s)", flush=True)
    (out / "cv_skill_report.md").write_text("\n".join(report) + "\n")
    print("\n".join(report))


def es_md(df):
    cols = [str(c) for c in df.columns]
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    lines += ["| " + " | ".join(str(v) for v in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join(lines)


if __name__ == "__main__":
    sys.exit(main())
