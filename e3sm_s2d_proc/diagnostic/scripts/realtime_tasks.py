#!/usr/bin/env python
"""ENSO study step 9 (framework Results 5, §11; notebook 50): the 2026 forecasts in light of the hindcast evidence.

Reads extract_realtime.py (data/realtime_raw), the Reanalysis (BruteForce) hindcasts of the same start months
(raw/ for May/Nov 1980-2018, raw_fourseason/ for Feb/Aug, 16 years), their skill tables (skill_tasks/) and the
observed/initial-state predictors, and writes data/realtime/.

The three steps are kept separate (framework §11):
1. drift correction: forecast anomaly = member - Reanalysis model climatology of that start month and lead over the
   reference years; observed anomalies against the observed climatology of the same verification months.
   Variants (reference years): ``all`` (primary: 39 years May/Nov, 16 Feb/Aug), ``post1999`` (the 1999 regime,
   notebooks 20/40), ``1981-2010`` (fixed baseline), ``esplab6`` (Feb/Aug only: 1985, 1990, ..., 2010, the
   rtenso_case default). Leads beyond 23 (Nov 2026, year 3) reuse the climatology 12 months earlier (exploratory).
2. trend adjustment (optional, on top of 1): minus beta * (target year - mean reference year), beta = observed
   linear trend of that target window over the reference years.
3. probability calibration (optional): Gaussian N(a + b * ensemble-mean anomaly, s) from the regression of the
   observed on the Reanalysis ensemble-mean anomalies over the reference years (in-sample for the hindcasts,
   out-of-sample for 2026). Uncalibrated probabilities: member fraction (frozen, threshold 0.5 degC).

Configurations: CLIM, OBS, NSIDC and the pooled set, equal weight per distinct member (a configuration identical
to another at a start, Feb 2026 OBS = CLIM, is dropped from the pool). 2015: the same with BruteForce 2015 and
the observed outcome; the 2015 check uses reference years without 2014-2016 (2015 is otherwise in-sample).

Outputs: anomalies.nc, obs_anomalies.csv, targets.csv, calibration.csv, trend.csv, evidence.csv, state.csv,
analogs.csv, qc_checks.csv, realtime_report.md.
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from util import enso_study as es  # noqa: E402

RHO_CP_700 = 1026.0 * 3996.0 * 700.0
NREF = 24
ESPLAB6 = [1985, 1990, 1995, 2000, 2005, 2010]
EXTRA_TARGETS = {"DJF3": {11: [25, 27]}}      # Nov 2026 only (36 months): exploratory


def reference(data):
    """Reanalysis hindcast Nino3.4 by start month: {m: DataArray (init_year, member, lead)} and IC states."""
    raw = xr.open_dataset(data / "raw" / "nino34_raw.nc").nino34.sel(strategy="Reanalysis", drop=True)
    fs = xr.open_dataset(data / "raw_fourseason" / "nino34_raw.nc").nino34
    ref = {m: raw.sel(init_month=m, drop=True) for m in (5, 11)}
    ref.update({m: fs.sel(init_month=m, drop=True) for m in (2, 8)})
    ic_raw = xr.open_dataset(data / "raw" / "ic_ocean_state.nc").tmean_0_700m.sel(strategy="Reanalysis", box="EqPac_h", drop=True)
    ic_fs = xr.open_dataset(data / "raw_fourseason" / "ic_ocean_state.nc").tmean_0_700m.sel(box="EqPac_h", drop=True)
    d20 = xr.open_dataset(data / "d20" / "d20_ic.nc").d20.sel(strategy="Reanalysis", box="EqPac_W", drop=True)
    ic = {m: (ic_raw if m in (5, 11) else ic_fs).sel(init_month=m, drop=True) for m in (2, 5, 8, 11)}
    d20 = {m: d20.sel(init_month=m, drop=True).dropna("init_year") for m in (2, 5, 8, 11)}
    return ref, ic, d20


def variants(m, years):
    v = {"all": list(years), "post1999": [y for y in years if y >= 1999],
         "1981-2010": [y for y in years if 1981 <= y <= 2010]}
    if m in (2, 8):
        v["esplab6"] = [y for y in ESPLAB6 if y in years]
    v["state"] = list(years)
    return v


def s0_value(had, ers, y, m, ref_years):
    """Observed Nino3.4 of the month before the start (HadISST; if missing, the ERSSTv5 anomaly over the reference
    years added to the HadISST mean of those years)."""
    pm = es.valid_month(y, m, -1)
    if np.isfinite(had.get(pm, np.nan)):
        return had[pm]
    rp = [es.valid_month(r, m, -1) for r in ref_years]
    return ers.get(pm, np.nan) - np.nanmean([ers.get(k, np.nan) for k in rp]) + np.nanmean([had.get(k, np.nan) for k in rp])


def obs_lookup(obs):
    return {(int(y), int(m)): v for y, m, v in zip(obs.obs_year.values, obs.obs_month.values, obs.values)}


def obs_at(lookup, y, m, leads):
    return np.array([lookup.get(es.valid_month(y, m, int(ld)), np.nan) for ld in leads])


def extend(clim, nlead):
    """Leads >= 24 reuse lead - 12 (same target month)."""
    out = np.full(nlead, np.nan)
    out[:min(nlead, len(clim))] = clim[:nlead]
    for ld in range(len(clim), nlead):
        out[ld] = out[ld - 12]
    return out


def windows(defs, m, nlead):
    t = {f"{L}": (L, L) for L in range(nlead)}
    t.update({k: tuple(v) for k, v in defs["targets"]["equal_lead"].items()})
    for k, w in list(defs["targets"]["common_target"].items()) + list(EXTRA_TARGETS.items()):
        if m in w and w[m][1] < nlead:
            t[k] = tuple(w[m])
    return t


def wmean(x, a, b):
    return np.nanmean(x[..., a:b + 1], axis=-1) if np.isfinite(x[..., a:b + 1]).all(axis=-1).any() else \
        np.full(x.shape[:-1], np.nan)


def probs(ens, thr):
    ens = ens[np.isfinite(ens)]
    return (ens >= thr).mean(), (ens <= -thr).mean()


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data-dir", required=True, help="study data folder")
    p.add_argument("--output-dir", required=True)
    a = p.parse_args()
    t0 = time.time()
    data, out = Path(a.data_dir), Path(a.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    defs = es.load_config("definitions")
    thr = defs["targets"]["categories"]["threshold"]
    rr = data / "realtime_raw"
    rt = xr.open_dataset(rr / "nino34_realtime.nc")
    ics = xr.open_dataset(rr / "ic_state.nc")
    ob = xr.open_dataset(rr / "obs_monthly.nc")
    dup = pd.read_csv(rr / "duplicates.csv")
    had, ers = obs_lookup(ob.nino34_hadisst), obs_lookup(ob.nino34_ersst)
    t700 = obs_lookup(ob.en4_ohc700.sel(box="EqPac_h") / RHO_CP_700)
    d20o = xr.open_dataset(data / "d20" / "d20_obs_monthly.nc").d20.sel(box="EqPac_W")
    d20o = {(int(y), int(m)): float(v) for y, m, v in zip(d20o.year.values, d20o.month.values, d20o.values)}
    ref, ic_ref, d20_ref = reference(data)
    checks = []

    # ---------------- 1-3: corrections, targets, probabilities ----------------
    anom_rows, trow, crow, trend_rows, state_rows = [], [], [], [], []
    anom = np.full((5, rt.sizes["config"], rt.sizes["year"], rt.sizes["init_month"], rt.sizes["member"], rt.sizes["lead"]), np.nan)
    VAR = ["all", "post1999", "1981-2010", "esplab6", "state"]
    for m in rt.init_month.values.tolist():
        R = ref[m]
        yrs_all = R.init_year.values[np.isfinite(R.isel(member=0, lead=0).values)].tolist()
        for vname, yrs in variants(m, yrs_all).items():
            for year in rt.year.values.tolist():
                yv = [y for y in yrs if not (year == 2015 and 2014 <= y <= 2016)]   # 2015 check: out of sample
                nlead = int(rt.nlead.sel(year=year, init_month=m))
                Mc = extend(R.sel(init_year=yv).mean(["init_year", "member"]).values, nlead)
                Oc_y = np.array([obs_at(had, y, m, range(NREF)) for y in yv])
                Oc = extend(np.nanmean(Oc_y, 0), nlead)
                Oce = extend(np.nanmean(np.array([obs_at(ers, y, m, range(NREF)) for y in yv]), 0), nlead)
                x = rt.nino34.sel(year=year, init_month=m).values[..., :nlead]          # (config, member, lead)
                Mref = None
                if vname == "state":
                    # state-dependent drift: per lead, drift(y) = a + b * S0 anomaly(y) over the reference years
                    s0r = np.array([s0_value(had, ers, y, m, yv) for y in yv])
                    s0x = s0_value(had, ers, year, m, yv) - s0r.mean()
                    s0r = s0r - s0r.mean()
                    dr = R.sel(init_year=yv).mean("member").values - Oc_y                # (year, lead)
                    bb = np.array([np.polyfit(s0r, dr[:, ld], 1) for ld in range(NREF)])  # (lead, [b, a])
                    Mc = Oc + extend(bb[:, 1] + bb[:, 0] * s0x, nlead)
                    Mref = Oc_y.mean(0) + bb[:, 1][None] + bb[:, 0][None] * s0r[:, None]
                    if year == 2026:
                        state_rows.extend(dict(init_month=m, lead=ld, a=bb[ld, 1], b_per_degC=bb[ld, 0], s0_anom_2026=s0x,
                                               drift_mean=dr[:, ld].mean(), drift_state_2026=bb[ld, 1] + bb[ld, 0] * s0x,
                                               r=np.corrcoef(s0r, dr[:, ld])[0, 1]) for ld in range(NREF))
                fa = x - Mc
                anom[VAR.index(vname), :, list(rt.year.values).index(year), list(rt.init_month.values).index(m), :, :nlead] = fa
                ref_a = R.sel(init_year=yv).values - (Mc[:NREF] if Mref is None else Mref[:, None, :])
                obs_ref = Oc_y - Oc[:NREF]
                o_had = obs_at(had, year, m, range(nlead)) - Oc
                o_ers = obs_at(ers, year, m, range(nlead)) - Oce
                for ld in range(nlead):
                    anom_rows.append(dict(year=year, init_month=m, variant=vname, lead=ld,
                                          valid=f"{es.valid_month(year, m, ld)[0]}-{es.valid_month(year, m, ld)[1]:02d}",
                                          obs_hadisst=o_had[ld], obs_ersst=o_ers[ld]))
                # BruteForce 2015 (the hindcast itself), same reference years
                bf = (R.sel(init_year=2015).values - Mc[:NREF]) if (year == 2015 and 2015 in yrs_all) else None
                dropped = set(dup[(dup.year == year) & (dup.init_month == m) & dup.identical].config_b)
                sets = {c: fa[i] for i, c in enumerate(rt.config.values)}
                sets["pooled"] = np.concatenate([fa[i] for i, c in enumerate(rt.config.values) if c not in dropped], 0)
                if bf is not None:
                    sets["BruteForce"] = np.concatenate([bf, np.full((bf.shape[0], nlead - NREF), np.nan)], 1) \
                        if nlead > NREF else bf
                ymean = np.mean(yv)
                for tname, (l0, l1) in windows(defs, m, nlead).items():
                    ref_t = wmean(ref_a, l0, min(l1, NREF - 1)) if l1 < NREF else wmean(ref_a, l0 - 12, l1 - 12)
                    obs_t = wmean(obs_ref, l0, l1) if l1 < NREF else wmean(obs_ref, l0 - 12, l1 - 12)
                    em = np.nanmean(ref_t, axis=1)
                    ok = np.isfinite(em) & np.isfinite(obs_t)
                    b_, a_ = np.polyfit(em[ok], obs_t[ok], 1)
                    s_ = np.sqrt(np.sum((obs_t[ok] - a_ - b_ * em[ok]) ** 2) / (ok.sum() - 2))
                    # observed trend of the target window over the reference years (raw values)
                    raw_t = wmean(Oc_y, l0, l1) if l1 < NREF else wmean(Oc_y, l0 - 12, l1 - 12)
                    beta = np.polyfit(np.array(yv)[np.isfinite(raw_t)], raw_t[np.isfinite(raw_t)], 1)[0]
                    target_year = es.valid_month(year, m, l0)[0]
                    shift = beta * (target_year - ymean)
                    if year == 2026:
                        crow.append(dict(init_month=m, variant=vname, target=tname, n_years=int(ok.sum()),
                                         a=a_, b=b_, resid_sd=s_, r=np.corrcoef(em[ok], obs_t[ok])[0, 1]))
                        trend_rows.append(dict(init_month=m, variant=vname, target=tname, beta_per_decade=10 * beta,
                                               mean_ref_year=ymean, target_year=target_year, shift=shift))
                    ohad = wmean(o_had[None], l0, l1)[0]
                    oers = wmean(o_ers[None], l0, l1)[0]
                    for sname, ens_all in sets.items():
                        ens = wmean(ens_all, l0, l1)
                        ens = ens[np.isfinite(ens)]
                        if ens.size == 0:
                            continue
                        for trend in (False, True):
                            e = ens - shift if trend else ens
                            pe, pl = probs(e, thr)
                            mu = a_ + b_ * e.mean()
                            trow.append(dict(year=year, init_month=m, target=tname, leads=f"{l0}-{l1}",
                                             exploratory=l1 >= NREF, variant=vname, trend_adjusted=trend,
                                             set=sname, n_members=e.size, mean=e.mean(), sd=e.std(ddof=1),
                                             p_EN=pe, p_LN=pl, p_N=1 - pe - pl,
                                             cal_mean=mu, cal_sd=s_, cal_p_EN=1 - norm.cdf(thr, mu, s_),
                                             cal_p_LN=norm.cdf(-thr, mu, s_),
                                             obs_hadisst=ohad - (shift if trend else 0),
                                             obs_ersst=oers - (shift if trend else 0)))
    tg = pd.DataFrame(trow)
    tg.to_csv(out / "targets.csv", index=False)
    pd.DataFrame(crow).to_csv(out / "calibration.csv", index=False)
    pd.DataFrame(trend_rows).to_csv(out / "trend.csv", index=False)
    pd.DataFrame(state_rows).to_csv(out / "state_drift.csv", index=False)
    pd.DataFrame(anom_rows).to_csv(out / "obs_anomalies.csv", index=False)
    xr.Dataset({"anomaly": (("variant", "config", "year", "init_month", "member", "lead"), anom,
                            {"units": "degC", "comment": "member minus Reanalysis model climatology of the variant's "
                             "reference years (2015: without 2014-2016); leads >= 24 reuse lead-12"})},
               coords={"variant": VAR, "config": rt.config.values, "year": rt.year.values,
                       "init_month": rt.init_month.values, "member": rt.member.values, "lead": rt.lead.values,
                       "valid_year": rt.valid_year, "valid_month": rt.valid_month},
               attrs={"created": time.strftime("%Y-%m-%d %H:%M")}).to_netcdf(out / "anomalies.nc")

    # ---------------- hindcast evidence (skill_tasks, Reanalysis) ----------------
    ev = []
    for sample, months in (("may_nov", (5, 11)), ("four_season", (2, 8))):
        sc = pd.read_csv(data / "skill_tasks" / sample / "scores.csv")
        cp = pd.read_csv(data / "skill_tasks" / sample / "comparisons.csv")
        cp = cp[cp.removed_year.isna() & (cp.b == "Reanalysis") & (cp.metric == "crps")
                & cp.a.isin(["climatology", "persistence", "transition", "M_S", "M_SH"])]
        cp = cp.drop_duplicates(["a", "init_months", "target"])
        for m in months:
            s = sc[(sc.forecaster == "Reanalysis") & (sc.init_month == m)]
            for r in s.itertuples():
                row = dict(init_month=m, target=str(r.target), sample=sample, n=r.n, acc=r.acc, rmse=r.rmse,
                           amplitude_ratio=r.amplitude_ratio, spread_ratio=r.spread_ratio, crpss_clim=r.crpss_clim,
                           rpss_clim=r.rpss_clim, rpss_trans=r.rpss_trans)
                for c in cp[(cp.init_months.astype(str) == str(m)) & (cp.target.astype(str) == str(r.target))].itertuples():
                    row[f"dcrps_vs_{c.a}"] = c.value
                    row[f"dcrps_vs_{c.a}_p05"] = c.p05
                ev.append(row)
    ev = pd.DataFrame(ev)
    ev.to_csv(out / "evidence.csv", index=False)

    # ---------------- early drift: state dependence, wind balance, sample size ----------------
    # Hindcast early drift (leads 1-2) by year against the initial state; the coupled balance of the first month:
    # Nino-4 stress minus the stress the model holds for that Nino-3.4 SST once adjusted (leads >= 3 of the
    # four-season hindcasts, per calendar month); 16-year sampling uncertainty (bootstrap) and May/Nov subsets.
    htx = xr.open_dataset(rr / "hindcast_taux_nino4.nc").taux_nino4
    hss = xr.open_dataset(data / "raw_fourseason" / "nino34_raw.nc").nino34
    cal = lambda m, ld: (m - 1 + ld) % 12 + 1                                     # noqa: E731
    rel = {}
    for c in range(1, 13):
        X = np.concatenate([hss.sel(init_month=m).isel(lead=ld).values.ravel() for m in (2, 5, 8, 11)
                            for ld in range(3, NREF) if cal(m, ld) == c])
        Y = np.concatenate([htx.sel(init_month=m).isel(lead=ld).values.ravel() for m in (2, 5, 8, 11)
                            for ld in range(3, NREF) if cal(m, ld) == c])
        ok = np.isfinite(X) & np.isfinite(Y)
        rel[c] = np.polyfit(X[ok], Y[ok], 1)
    wres = lambda sst, tx, m, ld: tx - np.polyval(rel[cal(m, ld)], sst)        # noqa: E731
    sh_rows, wb_rows = [], []
    for m in (2, 5, 8, 11):
        R = ref[m]
        yrs = [int(y) for y in R.init_year.values if np.isfinite(R.sel(init_year=y).values).any()]
        s0m = np.mean([s0_value(had, ers, y, m, yrs) for y in yrs])
        for y in yrs:
            row = dict(init_month=m, set="hindcast", year=y, s0_anom=s0_value(had, ers, y, m, yrs) - s0m,
                       drift_l1_2=np.mean([float(R.sel(init_year=y).mean("member")[ld]) - had[es.valid_month(y, m, ld)]
                                           for ld in (1, 2)]))
            if y in hss.init_year.values:
                row["wind_residual_l0"] = float(np.nanmean(wres(hss.sel(init_month=m, init_year=y).isel(lead=0).values,
                                                                htx.sel(init_month=m, init_year=y).isel(lead=0).values, m, 0)))
            sh_rows.append(row)
        for y in (2015, 2026):
            cfg = [c for c in rt.config.values if not (y == 2026 and m == 2 and c == "OBS")]
            xs = rt.nino34.sel(year=y, init_month=m, config=cfg)
            xt = rt.taux_nino4.sel(year=y, init_month=m, config=cfg)
            ob_ = [had.get(es.valid_month(y, m, ld), np.nan) for ld in (1, 2)]
            ob_ = [o if np.isfinite(o) else ers.get(es.valid_month(y, m, ld), np.nan) for o, ld in zip(ob_, (1, 2))]
            em = xs.mean(["config", "member"]).values
            sh_rows.append(dict(init_month=m, set="real-time", year=y, s0_anom=s0_value(had, ers, y, m, yrs) - s0m,
                                drift_l1_2=np.nanmean([em[ld] - o for ld, o in zip((1, 2), ob_)]) if np.isfinite(ob_).any() else np.nan,
                                wind_residual_l0=float(np.nanmean(wres(xs.isel(lead=0).values, xt.isel(lead=0).values, m, 0)))))
        sets = {"hindcast (16-yr mean)": (hss.sel(init_month=m), htx.sel(init_month=m)),
                "hindcast 2015": (hss.sel(init_month=m, init_year=[2015]), htx.sel(init_month=m, init_year=[2015]))}
        for y in (2015, 2026):
            cfg = [c for c in rt.config.values if not (y == 2026 and m == 2 and c == "OBS")]
            sets[f"real-time {y}"] = (rt.nino34.sel(year=y, init_month=m, config=cfg), rt.taux_nino4.sel(year=y, init_month=m, config=cfg))
        for name, (xs, xt) in sets.items():
            for ld in range(4):
                wb_rows.append(dict(init_month=m, set=name, lead=ld, wind_residual=float(np.nanmean(
                    wres(xs.isel(lead=ld).values, xt.isel(lead=ld).values, m, ld)))))
    sh = pd.DataFrame(sh_rows)
    sh.to_csv(out / "shock_by_year.csv", index=False)
    pd.DataFrame(wb_rows).to_csv(out / "wind_balance.csv", index=False)
    rng = np.random.default_rng(0)
    smp = []
    for m in (2, 5, 8, 11):
        e = sh[(sh.set == "hindcast") & (sh.init_month == m)]
        e16 = e[e.year.isin(hss.init_year.values)].drift_l1_2.values
        bs = rng.choice(e16, (5000, e16.size)).mean(1)
        row = dict(init_month=m, n_all=len(e), drift_all=e.drift_l1_2.mean(), drift_16=e16.mean(),
                   boot16_p05=np.percentile(bs, 5), boot16_p95=np.percentile(bs, 95),
                   min_year=e.drift_l1_2.min(), max_year=e.drift_l1_2.max())
        if len(e) > e16.size:
            sub = [rng.choice(e.drift_l1_2.values, e16.size, replace=False).mean() for _ in range(5000)]
            row.update(random16_p05=np.percentile(sub, 5), random16_p95=np.percentile(sub, 95))
        smp.append(row)
    pd.DataFrame(smp).to_csv(out / "drift_sampling.csv", index=False)
    checks.append(dict(check="hindcast May/Nov Nino-4 stress equals stress_raw.nc (Reanalysis, 16 years)", status="PASS" if
                       float(xr.corr(htx.sel(init_month=[5, 11]).mean("member"),
                                     xr.open_dataset(data / "stress" / "stress_raw.nc").taux_box
                                     .sel(strategy="Reanalysis", box="Nino4", init_year=htx.init_year).mean("member"))) > 0.999
                       else "FAIL"))

    # ---------------- analysed state and analogs ----------------
    st_rows, an_rows = [], []
    for m in (2, 5, 8, 11):
        R = ref[m]
        yrs = R.init_year.values[np.isfinite(R.isel(member=0, lead=0).values)].tolist()
        prev = lambda y: (y, m - 1) if m > 1 else (y - 1, 12)          # noqa: E731
        s0 = {y: had.get(prev(y), np.nan) for y in yrs}
        h0 = {y: t700.get(prev(y), np.nan) for y in yrs}
        s0c, h0c = np.nanmean(list(s0.values())), np.nanmean(list(h0.values()))
        s0sd, h0sd = np.nanstd(list(s0.values()), ddof=1), np.nanstd(list(h0.values()), ddof=1)
        icr, d20r = ic_ref[m].sel(init_year=yrs), d20_ref[m]
        for year in (2015, 2026):
            pm = prev(year)
            s0x, h0x, s0_src = had.get(pm, np.nan), t700.get(pm, np.nan), "HadISST"
            if not np.isfinite(s0x):   # HadISST one month short for the Nov 2026 start: ERSSTv5 anomaly
                ea = ers.get(pm, np.nan) - np.nanmean([ers.get(prev(y), np.nan) for y in yrs])
                s0x, s0_src = s0c + ea, "ERSSTv5 anomaly"
            lag = 0
            while not np.isfinite(h0x) and lag < 3:   # EN4 one month short for the Nov 2026 start:
                lag += 1                               # latest month, anomaly against that month's climatology
                k = es.valid_month(pm[0], pm[1], -lag)
                kc = np.nanmean([t700.get(es.valid_month(*prev(y), -lag), np.nan) for y in yrs])
                h0x = t700.get(k, np.nan) - kc + h0c
            d20x = d20o.get(pm, np.nan)
            d20c = np.nanmean([d20o.get(prev(y), np.nan) for y in yrs])
            if not np.isfinite(d20x) and lag:
                k = es.valid_month(pm[0], pm[1], -lag)
                d20x = d20o.get(k, np.nan) - np.nanmean([d20o.get(es.valid_month(*prev(y), -lag), np.nan) for y in yrs]) + d20c
            ic_t = float(ics.tmean_0_700m.sel(year=year, init_month=m, box="EqPac_h"))
            ic_d = float(ics.d20.sel(year=year, init_month=m, d20_box="EqPac_W"))
            st_rows.append(dict(year=year, init_month=m, S0_anom=s0x - s0c, S0_pct=100 * np.mean(np.array(list(s0.values())) < s0x),
                                H0_anom=h0x - h0c, H0_pct=100 * np.mean(np.array(list(h0.values())) < h0x), H0_month_lag=lag, S0_source=s0_src,
                                D20W_obs_anom=d20x - d20c,
                                H0sys_anom=ic_t - float(icr.mean()), H0sys_pct=100 * float((icr < ic_t).mean()),
                                D20Wsys_anom=ic_d - float(d20r.mean()), D20Wsys_pct=100 * float((d20r < ic_d).mean()),
                                phase=("El Nino" if s0x - s0c >= thr else "La Nina" if s0x - s0c <= -thr else "neutral")))
            if year != 2026:
                continue
            # analogs: standardized (S0, H0) distance among the reference starts
            djf = "DJF1"
            l0, l1 = defs["targets"]["common_target"]["DJF1"][m]
            Mc = R.mean(["init_year", "member"]).values
            Oy = np.array([obs_at(had, y, m, range(NREF)) for y in yrs])
            Oc = np.nanmean(Oy, 0)
            for y in yrs:
                d = np.hypot((s0[y] - s0x) / s0sd, (h0[y] - h0x) / h0sd)
                fc = float(np.nanmean(R.sel(init_year=y).values[:, l0:l1 + 1] - Mc[l0:l1 + 1]))
                ob_ = float(np.nanmean(Oy[yrs.index(y), l0:l1 + 1] - Oc[l0:l1 + 1]))
                an_rows.append(dict(init_month=m, analog_year=y, distance=d, S0_anom=s0[y] - s0c, H0_anom=h0[y] - h0c,
                                    target=djf, forecast_mean=fc, observed=ob_, error=fc - ob_))
    st = pd.DataFrame(st_rows)
    st.to_csv(out / "state.csv", index=False)
    an = pd.DataFrame(an_rows).sort_values(["init_month", "distance"])
    an["rank"] = an.groupby("init_month").cumcount() + 1
    an.to_csv(out / "analogs.csv", index=False)

    # ---------------- QC ----------------
    p = tg[(tg.variant == "all") & ~tg.trend_adjusted]
    checks.append(dict(check="probabilities in [0, 1] and sum to 1", status="PASS" if
                       ((p[["p_EN", "p_LN", "p_N"]] >= -1e-12).all().all() and np.allclose(p.p_EN + p.p_LN + p.p_N, 1)) else "FAIL"))
    pool = p[(p.set == "pooled") & (p.target == "0")]
    nm = {(r.year, r.init_month): r.n_members for r in pool.itertuples()}
    checks.append(dict(check="pooled members (Feb 2026: 20 distinct; others 30)",
                       status="PASS" if nm[(2026, 2)] == 20 and all(v == 30 for k, v in nm.items() if k != (2026, 2)) else "FAIL",
                       detail=str(nm)))
    # the climatology reproduces the hindcasts: Reanalysis all-years mean anomaly is 0 by construction
    c = pd.DataFrame(crow)
    checks.append(dict(check="calibration regressions (2026, variant all): b range, r range", status="INFO",
                       detail=f"b {c[c.variant == 'all'].b.min():.2f}..{c[c.variant == 'all'].b.max():.2f}, "
                              f"r {c[c.variant == 'all'].r.min():.2f}..{c[c.variant == 'all'].r.max():.2f}"))
    pd.DataFrame(checks).to_csv(out / "qc_checks.csv", index=False)

    # ---------------- report ----------------
    def key(df):
        return df[df.target.isin(["DJF1", "DJF2", "DJF3"]) & (df.year == 2026) & (df.set == "pooled")]
    L = ["# Real-time 2026 forecasts (framework step 9)", "", "## QC", ""]
    L += [f"- {r['status']} {r['check']}: {r.get('detail', '')}" for r in checks]
    L += ["", "## DJF targets, pooled, by correction variant (no trend adjustment)", ""]
    k = key(tg[~tg.trend_adjusted])[["init_month", "target", "variant", "n_members", "mean", "sd", "p_EN", "p_LN",
                                     "cal_mean", "cal_sd", "cal_p_EN", "cal_p_LN", "obs_hadisst", "obs_ersst"]]
    L += [es.md(k.round(2)), "", "## Analysed state", "", es.md(st.round(2)), "", "## Nearest analogs (5)", "",
          es.md(an[an["rank"] <= 5].round(2)), "", f"_runtime {time.time() - t0:.0f} s_"]
    (out / "realtime_report.md").write_text("\n".join(L) + "\n")
    print("\n".join(f"{r['status']} {r['check']}: {r.get('detail', '')}" for r in checks))
    print(f"done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
