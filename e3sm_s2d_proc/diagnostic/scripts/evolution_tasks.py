#!/usr/bin/env python
"""ENSO study step 8: how the forecasts evolve (framework Results 4, H2-H3; notebook 40).

Reads the native-history equatorial extraction (``extract_ocean_evolution.py``) and the observed references
already in the study data folder, and writes the diagnostics behind notebook 40 sections 8-12:

- drift (ensemble mean minus observed) by lead along the equator (D20 vs EN4, zonal stress vs ERA5) and in
  boxes (D20 W/h/E, Nino-4 stress, Nino-3.4 SST vs HadISST);
- early adjustment (leads 0-2) vs later drift (least-squares slope over leads 3-23), and the link between the
  initial D20 error and the later Nino-3.4 SST drift across starts;
- the FOSIR - Reanalysis equatorial temperature section by lead (no monthly observed section is used);
- composites of successful and failed DJF1 forecasts (``skill_tasks.py`` per-start errors, may_nov sample);
- drift before and after 1999 (the Reanalysis error shift).

The drift here is a diagnostic over all available years (not cross-validated): it describes the systems; skill
uses the cross-validated anomalies of ``skill_tasks.py``. Year sets: ``all`` (39 years, May/Nov) and ``16``
(the four-season years, so that Feb/Aug compare with May/Nov over the same years).

Outputs (``--output-dir``): drift_sections.nc, t_section_diff.nc, drift_boxes.csv, adjustment.csv,
ic_error_link.csv, composites.nc, composite_summary.csv, shift1999.csv, qc_checks.csv, evolution_report.md.
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from util import enso_cv as cv  # noqa: E402
from util import enso_study as es  # noqa: E402

BOXVARS = {"d20_W": "d20_EqPac_W", "d20_h": "d20_EqPac_h", "d20_E": "d20_EqPac_E"}
NINO4 = (160.0, 210.0)
SPLIT = 1999


def obs_series(data):
    """Observed monthly references, each indexed by (obs_year, obs_month) along one dimension."""
    d20 = xr.open_dataset(data / "d20" / "d20_obs_monthly.nc")
    d20 = d20.rename(time="obs_time").assign_coords(obs_year=("obs_time", d20.year.values),
                                                    obs_month=("obs_time", d20.month.values))
    d20 = d20.drop_vars(["obs_time", "year", "month"])
    st = xr.open_dataset(data / "stress" / "stress_obs.nc")
    ref = xr.open_dataset(data / "raw" / "obs_reference.nc")
    taux_eq = st.taux_eq_profile
    out = {
        "d20_eq": d20.d20_eq,
        "d20_W": d20.d20.sel(box="EqPac_W", drop=True),
        "d20_h": d20.d20.sel(box="EqPac_h", drop=True),
        "d20_E": d20.d20.sel(box="EqPac_E", drop=True),
        "taux_eq": taux_eq,
        "taux_nino4": taux_eq.sel(lon=slice(*NINO4)).mean("lon"),
        "sst_nino34": ref.nino34_obs.assign_coords(obs_year=ref.obs_year, obs_month=ref.obs_month),
    }
    if float(out["sst_nino34"].mean()) > 200:   # guard: compare in degC
        out["sst_nino34"] = out["sst_nino34"] - 273.15
    return out


def model_fields(ev):
    m = {"d20_eq": ev.d20_eq, "taux_eq": ev.taux_eq, "sst_nino34": ev.sst_nino34,
         "taux_nino4": ev.taux_eq.sel(lon=slice(*NINO4)).mean("lon"),
         "t300": ev.tmean_0_300m, "t700": ev.tmean_0_700m}
    m.update({k: ev[v] for k, v in BOXVARS.items()})
    return m


def year_sets(ev):
    fs = ev.n_members.sel(strategy="Reanalysis", init_month=8)
    y16 = ev.init_year.values[fs.values > 0]
    return {"all": ev.init_year.values, "16": y16}


def lead_slope(x, leads):
    """Least-squares slope per unit lead along ``lead`` (NaN-aware)."""
    xl = x.sel(lead=leads)
    t = xr.DataArray(np.asarray(leads, float), dims="lead", coords={"lead": leads})
    ok = xl.notnull()
    tm = (t * ok).sum("lead") / ok.sum("lead")
    xm = xl.mean("lead")
    return ((t - tm) * (xl - xm)).sum("lead") / (((t - tm) ** 2) * ok).sum("lead")


def bootstrap_diff(a, b, n=2000, seed=0):
    """Mean(a) - mean(b) with a 5-95 % iid bootstrap over cases."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    if len(a) < 2 or len(b) < 2:
        return np.nan, np.nan, np.nan
    rng = np.random.default_rng(seed)
    d = rng.choice(a, (n, len(a))).mean(1) - rng.choice(b, (n, len(b))).mean(1)
    return a.mean() - b.mean(), *np.percentile(d, [5, 95])


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data-dir", required=True, help="study data folder (holds ocean_evolution, d20, stress, raw, "
                                                    "skill_tasks)")
    p.add_argument("--output-dir", required=True)
    p.add_argument("--seed", type=int, default=0)
    a = p.parse_args()
    t0 = time.time()
    data, out = Path(a.data_dir), Path(a.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    ev = xr.open_dataset(data / "ocean_evolution" / "ocean_evolution.nc")
    leads = ev.lead.values.tolist()
    years = ev.init_year.values.tolist()
    months = ev.init_month.values.tolist()
    obs = obs_series(data)
    mod = model_fields(ev)
    ysets = year_sets(ev)

    obs_s = {k: cv.obs_by_start(o, months, years, leads) for k, o in obs.items()}
    ens = {k: v.mean("member") for k, v in mod.items()}
    err = {k: ens[k] - obs_s[k] for k in obs_s}         # (strategy, init_month, init_year, lead[, lon])

    qc = []

    # ---- 1. equatorial drift sections ----------------------------------------------------------------
    secs = []
    for ys, yv in ysets.items():
        d = xr.Dataset({f"{k}_drift": err[k].sel(init_year=yv).mean("init_year") for k in ("d20_eq", "taux_eq")})
        d = d.assign({f"{k}_model": ens[k].sel(init_year=yv).mean("init_year") for k in ("d20_eq", "taux_eq")})
        d = d.assign({f"{k}_obs": obs_s[k].sel(init_year=yv).mean("init_year") for k in ("d20_eq", "taux_eq")})
        n = ev.n_members.sel(init_year=yv).astype(bool).sum("init_year")
        secs.append(d.assign(n_years=n).expand_dims(years=[ys]))
    secs = xr.concat(secs, "years")
    secs.attrs = {"drift": "ensemble mean minus observed, averaged over the years with that start",
                  "d20_obs": "EN4.2.2 (extract_d20.py)", "taux_obs": "ERA5 (extract_stress.py), stress on the ocean",
                  "taux_units": "N m-2", "created": time.strftime("%Y-%m-%d %H:%M")}
    secs.to_netcdf(out / "drift_sections.nc")

    # FOSIR - Reanalysis temperature section (ensemble means; May/Nov; all years; and pre/post SPLIT)
    tdiff = ev.t_eq.sel(strategy="FOSIR") - ev.t_eq.sel(strategy="Reanalysis")
    zf = ev.z_eq.sel(strategy="Reanalysis").sel(init_month=[5, 11]).mean(["init_month", "init_year", "lead"])
    pre = [y for y in years if y < SPLIT]
    post = [y for y in years if y >= SPLIT]
    tds = xr.Dataset({
        "t_diff": tdiff.sel(init_month=[5, 11]).mean("init_year"),
        "t_diff_pre": tdiff.sel(init_month=[5, 11], init_year=pre).mean("init_year"),
        "t_diff_post": tdiff.sel(init_month=[5, 11], init_year=post).mean("init_year"),
        "t_reanalysis": ev.t_eq.sel(strategy="Reanalysis", init_month=[5, 11]).mean("init_year"),
        "z_mid": zf.mean("lon"),
    })
    tds.attrs = {"t_diff": "FOSIR minus Reanalysis ensemble-mean temperature (degC), 5S-5N", "split": SPLIT,
                 "z_mid": "layer-centre depth (m), mean over the section", "created": time.strftime("%Y-%m-%d %H:%M")}
    tds.to_netcdf(out / "t_section_diff.nc")

    # ---- 2. box drift by lead -------------------------------------------------------------------------
    rows = []
    for ys, yv in ysets.items():
        for k in ("d20_W", "d20_h", "d20_E", "taux_nino4", "sst_nino34"):
            e = err[k].sel(init_year=yv)
            for s in ev.strategy.values:
                for m in months:
                    x = e.sel(strategy=s, init_month=m)
                    if int(x.notnull().sum()) == 0:
                        continue
                    for ld in leads:
                        v = x.sel(lead=ld).dropna("init_year")
                        rows.append({"years": ys, "var": k, "strategy": s, "init_month": m, "lead": ld,
                                     "n": v.size, "drift": float(v.mean()), "sd": float(v.std(ddof=1)),
                                     "model": float(ens[k].sel(strategy=s, init_month=m, lead=ld)
                                                    .sel(init_year=v.init_year).mean()),
                                     "obs": float(obs_s[k].sel(init_month=m, lead=ld)
                                                  .sel(init_year=v.init_year).mean())})
        for k in ("t300", "t700"):   # no monthly observed reference: change since lead 0
            for s in ev.strategy.values:
                for m in months:
                    x = ens[k].sel(strategy=s, init_month=m, init_year=yv)
                    if int(x.notnull().sum()) == 0:
                        continue
                    for ld in leads:
                        v = (x.sel(lead=ld) - x.sel(lead=0)).dropna("init_year")
                        rows.append({"years": ys, "var": f"{k}_change", "strategy": s, "init_month": m, "lead": ld,
                                     "n": v.size, "drift": float(v.mean()), "sd": float(v.std(ddof=1)),
                                     "model": float(x.sel(lead=ld).mean()), "obs": np.nan})
    boxes = pd.DataFrame(rows)
    boxes.to_csv(out / "drift_boxes.csv", index=False)

    # ---- 3. early adjustment vs later drift -----------------------------------------------------------
    rows = []
    late = [ld for ld in leads if ld >= 3]
    for ys, yv in ysets.items():
        for k in ("d20_W", "d20_h", "d20_E", "taux_nino4", "sst_nino34"):
            e = err[k].sel(init_year=yv)
            for s in ev.strategy.values:
                for m in months:
                    x = e.sel(strategy=s, init_month=m).dropna("init_year", how="all")
                    if x.init_year.size == 0:
                        continue
                    adj = (x.sel(lead=2) - x.sel(lead=0))
                    slope = lead_slope(x, late) * 12
                    rows.append({"years": ys, "var": k, "strategy": s, "init_month": m, "n": x.init_year.size,
                                 "err_lead0": float(x.sel(lead=0).mean()),
                                 "err_lead2": float(x.sel(lead=2).mean()),
                                 "adjust_0_2": float(adj.mean()), "adjust_0_2_sd": float(adj.std(ddof=1)),
                                 "slope_3_23_per_yr": float(slope.mean()),
                                 "err_lead12_23": float(x.sel(lead=list(range(12, 24))).mean())})
    adj = pd.DataFrame(rows)
    adj.to_csv(out / "adjustment.csv", index=False)

    # initial D20 error vs later Nino-3.4 SST error, across starts (per strategy, month; and FOSIR - Reanalysis)
    rows = []
    for m in months:
        for s in list(ev.strategy.values) + ["FOSIR-Reanalysis"]:
            def get(k):
                if s == "FOSIR-Reanalysis":
                    return err[k].sel(strategy="FOSIR", init_month=m) - err[k].sel(strategy="Reanalysis", init_month=m)
                return err[k].sel(strategy=s, init_month=m)
            for box in ("d20_W", "d20_h", "d20_E"):
                x0 = get(box).sel(lead=0)
                for win, variant in [(w, v) for w in ((1, 3), (4, 6), (7, 9), (10, 12)) for v in ("raw", "regime")]:
                    y = get("sst_nino34").sel(lead=list(range(win[0], win[1] + 1))).mean("lead")
                    ok = np.isfinite(x0.values) & np.isfinite(y.values)
                    if ok.sum() < 8:
                        continue
                    xv, yv_ = x0.values[ok].copy(), y.values[ok].copy()
                    if variant == "regime":   # remove the before/after SPLIT means (the 1999 shift)
                        late_ = x0.init_year.values[ok] >= SPLIT
                        for g in (late_, ~late_):
                            if g.sum() > 1:
                                xv[g] -= xv[g].mean()
                                yv_[g] -= yv_[g].mean()
                    r = np.corrcoef(xv, yv_)[0, 1]
                    rng = np.random.default_rng(a.seed)
                    rb = [np.corrcoef(xv[i], yv_[i])[0, 1] for i in rng.integers(0, ok.sum(), (2000, ok.sum()))]
                    rows.append({"init_month": m, "strategy": s, "d20_box": box, "sst_leads": f"{win[0]}-{win[1]}",
                                 "variant": variant,
                                 "n": int(ok.sum()), "r": r, "r_p05": np.nanpercentile(rb, 5),
                                 "r_p95": np.nanpercentile(rb, 95),
                                 "slope_degC_per_10m": np.polyfit(xv, yv_, 1)[0] * 10})
    link = pd.DataFrame(rows)
    link.to_csv(out / "ic_error_link.csv", index=False)

    # ---- 4. success / failure composites (DJF1, may_nov) ----------------------------------------------
    per = pd.read_csv(data / "skill_tasks" / "may_nov" / "per_start.csv")
    per = per[(per.target.astype(str) == "DJF1") & per.forecaster.isin(ev.strategy.values)].copy()
    per["abs_err"] = (per["mean"] - per["obs"]).abs()
    comp, summ = [], []
    for s in ev.strategy.values:
        for m in (5, 11):
            d = per[(per.forecaster == s) & (per.init_month == m)]
            lo, hi = d.abs_err.quantile([1 / 3, 2 / 3])
            groups = {"success": d[d.abs_err <= lo].init_year.values, "failure": d[d.abs_err >= hi].init_year.values}
            # drift-removed errors (mean error over all years removed per lead): the error of the anomaly
            fields = {}
            for k in ("d20_eq", "taux_eq", "d20_W", "d20_h", "d20_E", "taux_nino4", "sst_nino34"):
                e = err[k].sel(strategy=s, init_month=m)
                fields[k] = e - e.mean("init_year")
            for g, yv in groups.items():
                comp.append(xr.Dataset({f"{k}_err": fields[k].sel(init_year=yv).mean("init_year")
                                        for k in ("d20_eq", "taux_eq")})
                            .expand_dims(strategy=[s], init_month=[m], group=[g]))
            for k in ("d20_W", "d20_h", "d20_E", "taux_nino4", "sst_nino34"):
                for ld in (0, 2, 5):
                    f = fields[k].sel(lead=ld)
                    a_ = f.sel(init_year=groups["failure"]).values
                    b_ = f.sel(init_year=groups["success"]).values
                    dm, p5, p95 = bootstrap_diff(a_, b_, seed=a.seed)
                    summ.append({"strategy": s, "init_month": m, "var": k, "lead": ld,
                                 "n_success": len(groups["success"]), "n_failure": len(groups["failure"]),
                                 "success_mean": np.nanmean(b_), "failure_mean": np.nanmean(a_),
                                 "fail_minus_success": dm, "p05": p5, "p95": p95,
                                 "abs_err_success": float(d[d.init_year.isin(groups["success"])].abs_err.mean()),
                                 "abs_err_failure": float(d[d.init_year.isin(groups["failure"])].abs_err.mean()),
                                 "failure_years": " ".join(map(str, groups["failure"]))})
    comp = xr.merge(comp, compat="no_conflicts", join="outer")
    comp.attrs = {"definition": "DJF1 |ensemble mean - obs| (skill_tasks.py per_start, CV anomalies) in the lower "
                                "(success) and upper (failure) tercile per system and start month; fields: "
                                "error minus its all-year mean at that lead (drift removed)",
                  "created": time.strftime("%Y-%m-%d %H:%M")}
    comp.to_netcdf(out / "composites.nc")
    summ = pd.DataFrame(summ)
    summ.to_csv(out / "composite_summary.csv", index=False)

    # ---- 5. drift before and after 1999 ---------------------------------------------------------------
    rows = []
    for k in ("d20_W", "d20_h", "d20_E", "taux_nino4", "sst_nino34"):
        for s in ev.strategy.values:
            for m in (5, 11):
                e = err[k].sel(strategy=s, init_month=m)
                for win in ((0, 0), (1, 3), (4, 6), (10, 12), (13, 23)):
                    x = e.sel(lead=list(range(win[0], win[1] + 1))).mean("lead")
                    dm, p5, p95 = bootstrap_diff(x.sel(init_year=post).values, x.sel(init_year=pre).values,
                                                 seed=a.seed)
                    o = obs_s[k].sel(init_month=m, lead=list(range(win[0], win[1] + 1))).mean("lead")
                    rows.append({"var": k, "strategy": s, "init_month": m, "leads": f"{win[0]}-{win[1]}",
                                 "pre": float(x.sel(init_year=pre).mean()), "post": float(x.sel(init_year=post).mean()),
                                 "post_minus_pre": dm, "p05": p5, "p95": p95,
                                 "obs_post_minus_pre": float(o.sel(init_year=post).mean() - o.sel(init_year=pre).mean())})
    shift = pd.DataFrame(rows)
    shift.to_csv(out / "shift1999.csv", index=False)

    # ---- QC --------------------------------------------------------------------------------------------
    st = xr.open_dataset(data / "stress" / "stress_raw.nc")
    a1 = ev.taux_eq.sel(init_month=[5, 11]).mean("member")
    b1 = st.taux_eq_profile.mean("member")
    r = float(xr.corr(a1, b1))
    qc.append(("PASS" if r > 0.95 else "FAIL", "native ocean zonal stress vs EAM post-processed stress "
               f"(ensemble means, May/Nov, all lon/lead): r = {r:.3f}, mean {float(a1.mean()):.4f} vs "
               f"{float(b1.mean()):.4f} N m-2"))
    dic = xr.open_dataset(data / "d20" / "d20_ic.nc").d20.sel(box="EqPac_W", init_month=[5, 11])
    x = ens["d20_W"].sel(lead=0, init_month=[5, 11])
    y = dic.sel(strategy=x.strategy, init_year=x.init_year)
    ok = np.isfinite(x.values) & np.isfinite(y.values)
    rr = np.corrcoef(x.values[ok], y.values[ok])[0, 1]
    qc.append(("PASS" if rr > 0.8 else "FAIL", f"lead-0 monthly D20 (EqPac_W) vs restart D20 at the start "
               f"(May/Nov, both systems): r = {rr:.3f}, mean {np.mean(x.values[ok]):.1f} vs {np.mean(y.values[ok]):.1f} m"))
    nobs = {k: int(obs_s[k].sel(init_month=[5, 11]).notnull().sum()) for k in ("d20_W", "taux_nino4", "sst_nino34")}
    qc.append(("PASS", "observed start-lead values available (May/Nov): " +
               ", ".join(f"{k} {v}/{2 * 39 * 24}" for k, v in nobs.items())))
    pd.DataFrame(qc, columns=["status", "check"]).to_csv(out / "qc_checks.csv", index=False)

    # ---- report ----------------------------------------------------------------------------------------
    L = ["# Ocean evolution diagnostics (framework step 8)", "",
         f"Years: all = {len(ysets['all'])}, four-season = {len(ysets['16'])}; split at {SPLIT}.", "", "## QC", ""]
    L += [f"- {s} {c}" for s, c in qc]
    L += ["", "## Early adjustment vs later drift (all years; 16 years for Feb/Aug)", ""]
    t = adj[(adj.years == "all") | adj.init_month.isin([2, 8])].copy()
    t = t[~((t.years == "all") & t.init_month.isin([2, 8]))]
    L += [es.md(t.round(3)), ""]
    L += ["## Initial D20 error vs later Nino-3.4 SST error (r)", ""]
    L += [es.md(link.pivot_table(index=["init_month", "strategy", "d20_box"], columns=["variant", "sst_leads"], values="r")
                .round(2).reset_index()), ""]
    L += ["## Success vs failure (DJF1), failure minus success, drift removed", ""]
    L += [es.md(summ[summ.lead == 0].drop(columns=["failure_years"]).round(3)), ""]
    L += ["## Drift after minus before 1999", ""]
    L += [es.md(shift.round(3)), ""]
    L += [f"_runtime {time.time() - t0:.0f} s_"]
    (out / "evolution_report.md").write_text("\n".join(L) + "\n")
    print("\n".join(f"{s} {c}" for s, c in qc))
    print(f"done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
