#!/usr/bin/env python
"""Recharge-discharge evolution in the hindcasts against observations and the large ensemble (notebook 40 §15-17).

h = 0-700 m mean temperature in EqPac_h (120E-80W, 5S-5N; the H0 box), T = Nino3.4 SST.
- observations: EN4.2.2 OHC700 / (rho cp 700) and HadISST (realtime_raw/obs_monthly.nc), 1980-2019;
- LE: 25 members, 1980-2019 (le/le_raw.nc nino34, le_feedbacks/le_feedback_series.nc t700 EqPac_h);
- hindcasts: every member and lead of FOSIR/Reanalysis (ocean_evolution/ocean_evolution.nc: tmean_0_700m EqPac_h,
  top-level Nino3.4).
Anomalies: observations and LE from their own 1981-2010 monthly climatology; hindcasts from the lead-dependent
ensemble-mean climatology of their start month over all start years (drift removed, not cross-validated), and the
observed counterpart from the observed mean at the same verification months of the same start years.

1. Recharge memory: corr(h at the start, T k months later) and discharge: corr(T at the start, h k months later),
   across start years; hindcasts (ensemble mean) vs observations at the same verification months vs the LE (the same
   statistic over 1980-2017 for the start calendar month, per member).
2. Recharge oscillator (Jin 1997) fitted by least squares on monthly anomalies: dT/dt = a11 T + a12 h,
   dh/dt = a21 T + a22 h (centred differences, per year); eigenvalues give the growth rate and the period.
   Observations: 5-95 % moving-block bootstrap (3-year blocks); LE: per member; hindcasts: within-forecast tendencies
   of every member, leads 1-22, per system and start month.
3. Event trajectories: (h, T) composites by lead for observed El Nino / La Nina DJF1 (|anomaly| >= 0.5 degC) of the
   May/Nov starts; LE composites of member-years with the same DJF criterion, aligned on the start month.

Outputs: recharge_memory.csv, oscillator.csv, trajectories.csv, qc_checks.csv, recharge_report.md.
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
from util import enso_study as es  # noqa: E402

RHO_CP_700 = 1026.0 * 3996.0 * 700.0
YEARS = (1980, 2019)
CLIM = (1981, 2010)
KMAX = 23


def monthly_anom(x, years, months, clim=CLIM):
    """Anomaly from the 1981-2010 monthly climatology along the last axis."""
    years, months = np.asarray(years), np.asarray(months)
    out = np.array(x, float).copy()
    inc = (years >= clim[0]) & (years <= clim[1])
    for m in range(1, 13):
        sel = months == m
        out[..., sel] -= np.nanmean(out[..., sel & inc], axis=-1, keepdims=True)
    return out


def lag_corr(h, t, years, months, m0, y0, y1, k):
    """corr over years y in [y0, y1] of h(year y, month m0) and t(k months later); series indexed by (years, months)."""
    idx = {(int(y), int(m)): i for i, (y, m) in enumerate(zip(years, months))}
    a, b = [], []
    for y in range(y0, y1 + 1):
        i = idx.get((y, m0))
        j = idx.get(es.valid_month(y, m0, k))
        if i is not None and j is not None:
            a.append(h[i])
            b.append(t[j])
    a, b = np.array(a), np.array(b)
    ok = np.isfinite(a) & np.isfinite(b)
    return np.corrcoef(a[ok], b[ok])[0, 1] if ok.sum() > 5 else np.nan


def fit_ro(T, h):
    """Least-squares recharge oscillator from monthly anomaly sequences (list of 1-D arrays, contiguous months).
    Returns a 2x2 matrix per month and the eigen properties (growth per year, period in months)."""
    X, dT, dh = [], [], []
    for t_, h_ in zip(T, h):
        if len(t_) < 3:
            continue
        dT.append((t_[2:] - t_[:-2]) / 2.0)
        dh.append((h_[2:] - h_[:-2]) / 2.0)
        X.append(np.c_[t_[1:-1], h_[1:-1]])
    X, dT, dh = np.concatenate(X), np.concatenate(dT), np.concatenate(dh)
    ok = np.isfinite(X).all(1) & np.isfinite(dT) & np.isfinite(dh)
    A = np.vstack([np.linalg.lstsq(X[ok], dT[ok], rcond=None)[0], np.linalg.lstsq(X[ok], dh[ok], rcond=None)[0]])
    ev = np.linalg.eigvals(A)
    i = np.argmax(np.abs(ev.imag))
    period = 2 * np.pi / abs(ev[i].imag) if abs(ev[i].imag) > 1e-9 else np.inf
    return dict(a11=A[0, 0], a12=A[0, 1], a21=A[1, 0], a22=A[1, 1], growth_per_yr=12 * ev[i].real,
                period_months=period, coupling=-A[0, 1] * A[1, 0], n=int(ok.sum()))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data-dir", required=True, help="study data folder")
    p.add_argument("--output-dir", required=True)
    p.add_argument("--n-boot", type=int, default=1000)
    p.add_argument("--seed", type=int, default=0)
    a = p.parse_args()
    t0 = time.time()
    data, out = Path(a.data_dir), Path(a.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    checks = []

    # ---- observations ----
    ob = xr.open_dataset(data / "realtime_raw" / "obs_monthly.nc")
    sel = (ob.obs_year >= YEARS[0]) & (ob.obs_year <= YEARS[1])
    oy, om = ob.obs_year.values[sel], ob.obs_month.values[sel]
    oT = monthly_anom(ob.nino34_hadisst.values[sel], oy, om)
    oh = monthly_anom(ob.en4_ohc700.sel(box="EqPac_h").values[sel] / RHO_CP_700, oy, om)
    checks.append(dict(check="observed months 1980-2019 complete", status="PASS" if np.isfinite(oT).all() and np.isfinite(oh).all()
                       else "FAIL", detail=f"{len(oy)} months"))

    # ---- LE ----
    le = xr.open_dataset(data / "le" / "le_raw.nc")
    lf = xr.open_dataset(data / "le_feedbacks" / "le_feedback_series.nc")
    assert (le.year.values == lf.year.values).all() and (le.month.values == lf.month.values).all()
    ly, lm = le.year.values, le.month.values
    lT = monthly_anom(le.nino34.values, ly, lm)
    lh = monthly_anom(lf.t700.sel(ohc_box="EqPac_h").values, ly, lm)
    checks.append(dict(check="LE: 25 members, 1980-2019 complete", status="PASS" if np.isfinite(lT).all() and np.isfinite(lh).all()
                       else "FAIL", detail=f"{lT.shape}"))

    # ---- hindcasts ----
    ev = xr.open_dataset(data / "ocean_evolution" / "ocean_evolution.nc")
    H = ev.tmean_0_700m
    T = ev.sst_nino34
    Ha = H - H.mean(["init_year", "member"])          # drift removed (lead-dependent, all start years)
    Ta = T - T.mean(["init_year", "member"])
    o_lookup = {}
    for name, series in (("T", ob.nino34_hadisst.values), ("h", ob.en4_ohc700.sel(box="EqPac_h").values / RHO_CP_700)):
        o_lookup[name] = {(int(y), int(m)): v for y, m, v in zip(ob.obs_year.values, ob.obs_month.values, series)}

    def obs_by_lead(name, m, yrs):
        x = np.array([[o_lookup[name].get(es.valid_month(int(y), m, ld), np.nan) for ld in range(24)] for y in yrs])
        return x - np.nanmean(x, 0)                    # same verification months, same start years

    # ---- 1. recharge memory and discharge ----
    rows = []
    for m in (2, 5, 8, 11):
        for s in ev.strategy.values:
            n = ev.n_members.sel(strategy=s, init_month=m)
            yrs = ev.init_year.values[n.values > 0]
            if len(yrs) == 0:
                continue
            hm = Ha.sel(strategy=s, init_month=m, init_year=yrs).mean("member").values      # (year, lead)
            tm = Ta.sel(strategy=s, init_month=m, init_year=yrs).mean("member").values
            for k in range(KMAX + 1):
                rows.append(dict(init_month=m, source=s, n_years=len(yrs), k=k,
                                 recharge=np.corrcoef(hm[:, 0], tm[:, k])[0, 1],
                                 discharge=np.corrcoef(tm[:, 0], hm[:, k])[0, 1]))
            if s == "Reanalysis":     # observations over the same start years
                ho, to = obs_by_lead("h", m, yrs), obs_by_lead("T", m, yrs)
                for k in range(KMAX + 1):
                    rows.append(dict(init_month=m, source=f"obs ({len(yrs)} yr)", n_years=len(yrs), k=k,
                                     recharge=np.corrcoef(ho[:, 0], to[:, k])[0, 1],
                                     discharge=np.corrcoef(to[:, 0], ho[:, k])[0, 1]))
        for k in range(KMAX + 1):
            r = [lag_corr(lh[i], lT[i], ly, lm, m, 1980, 2017, k) for i in range(lT.shape[0])]
            d = [lag_corr(lT[i], lh[i], ly, lm, m, 1980, 2017, k) for i in range(lT.shape[0])]
            rows.append(dict(init_month=m, source="LE median", n_years=38, k=k, recharge=np.median(r), discharge=np.median(d),
                             recharge_p05=np.percentile(r, 5), recharge_p95=np.percentile(r, 95),
                             discharge_p05=np.percentile(d, 5), discharge_p95=np.percentile(d, 95)))
            rows.append(dict(init_month=m, source="obs (1980-2017, monthly)", n_years=38, k=k,
                             recharge=lag_corr(oh, oT, oy, om, m, 1980, 2017, k),
                             discharge=lag_corr(oT, oh, oy, om, m, 1980, 2017, k)))
    mem = pd.DataFrame(rows)
    mem.to_csv(out / "recharge_memory.csv", index=False)

    # ---- 2. recharge oscillator ----
    rows = []
    years_obs = np.arange(YEARS[0], YEARS[1] + 1)
    base = fit_ro([oT], [oh])
    boots = []
    nb = len(years_obs) // 3
    for _ in range(a.n_boot):
        starts = rng.integers(0, len(years_obs) - 2, nb)
        segs_T, segs_h = [], []
        for st in starts:
            selm = (oy >= years_obs[st]) & (oy <= years_obs[st] + 2)
            segs_T.append(oT[selm])
            segs_h.append(oh[selm])
        boots.append(fit_ro(segs_T, segs_h))
    bdf = pd.DataFrame(boots)
    rows.append(dict(source="obs", **base, **{f"{c}_p05": np.percentile(bdf[c][np.isfinite(bdf[c])], 5)
                                               for c in ("growth_per_yr", "period_months", "coupling", "a11", "a22")},
                     **{f"{c}_p95": np.percentile(bdf[c][np.isfinite(bdf[c])], 95)
                        for c in ("growth_per_yr", "period_months", "coupling", "a11", "a22")}))
    for i, mb in enumerate(le.member.values):
        rows.append(dict(source="LE", member=str(mb), **fit_ro([lT[i]], [lh[i]])))
    for s in ev.strategy.values:
        for m in (2, 5, 8, 11):
            n = ev.n_members.sel(strategy=s, init_month=m)
            yrs = ev.init_year.values[n.values > 0]
            if len(yrs) == 0:
                continue
            tt = Ta.sel(strategy=s, init_month=m, init_year=yrs).values.reshape(-1, 24)[:, 1:23]
            hh = Ha.sel(strategy=s, init_month=m, init_year=yrs).values.reshape(-1, 24)[:, 1:23]
            rows.append(dict(source=s, init_month=m, **fit_ro(list(tt), list(hh))))
            if s == "Reanalysis":
                to = obs_by_lead("T", m, yrs)[:, 1:23]
                ho = obs_by_lead("h", m, yrs)[:, 1:23]
                rows.append(dict(source="obs (same windows)", init_month=m, **fit_ro(list(to), list(ho))))
    ro = pd.DataFrame(rows)
    ro.to_csv(out / "oscillator.csv", index=False)

    # ---- 3. event trajectories ----
    rows = []
    djf = {5: (7, 9), 11: (1, 3)}
    for m, (l0, l1) in djf.items():
        yrs = ev.init_year.values
        to_raw = obs_by_lead("T", m, yrs)
        ho_raw = obs_by_lead("h", m, yrs)
        djf_obs = to_raw[:, l0:l1 + 1].mean(1)
        for phase, cond in (("El Nino", djf_obs >= 0.5), ("La Nina", djf_obs <= -0.5)):
            ys = yrs[cond]
            for ld in range(24):
                rows.append(dict(init_month=m, phase=phase, source="obs", n=len(ys), lead=ld,
                                 h=np.nanmean(ho_raw[cond, ld]), T=np.nanmean(to_raw[cond, ld])))
            for s in ev.strategy.values:
                hm = Ha.sel(strategy=s, init_month=m, init_year=ys).mean(["member", "init_year"]).values
                tm = Ta.sel(strategy=s, init_month=m, init_year=ys).mean(["member", "init_year"]).values
                for ld in range(24):
                    rows.append(dict(init_month=m, phase=phase, source=s, n=len(ys), lead=ld, h=hm[ld], T=tm[ld]))
            # LE member-years with the same DJF criterion, aligned on the start month
            hs_, ts_ = [], []
            idx = {(int(y), int(mm)): i for i, (y, mm) in enumerate(zip(ly, lm))}
            for i in range(lT.shape[0]):
                for y in range(1980, 2018):
                    j0 = idx.get((y, m))
                    if j0 is None or j0 + 24 > lT.shape[1]:
                        continue
                    seg_t, seg_h = lT[i, j0:j0 + 24], lh[i, j0:j0 + 24]
                    v = seg_t[l0:l1 + 1].mean()
                    if (phase == "El Nino" and v >= 0.5) or (phase == "La Nina" and v <= -0.5):
                        ts_.append(seg_t)
                        hs_.append(seg_h)
            ts_, hs_ = np.array(ts_), np.array(hs_)
            for ld in range(24):
                rows.append(dict(init_month=m, phase=phase, source="LE", n=len(ts_), lead=ld,
                                 h=hs_[:, ld].mean(), T=ts_[:, ld].mean()))
    tr = pd.DataFrame(rows)
    tr.to_csv(out / "trajectories.csv", index=False)

    pd.DataFrame(checks).to_csv(out / "qc_checks.csv", index=False)
    L = ["# Recharge-discharge evolution (notebook 40 §15-17)", "", "## QC", ""]
    L += [f"- {c['status']} {c['check']}: {c['detail']}" for c in checks]
    piv = mem[mem.k.isin([0, 3, 6, 9, 12])].pivot_table(index=["init_month", "source"], columns="k", values="recharge")
    L += ["", "## Recharge memory corr(h0, T_k)", "", es.md(piv.round(2).reset_index()), ""]
    piv = mem[mem.k.isin([0, 3, 6, 9, 12])].pivot_table(index=["init_month", "source"], columns="k", values="discharge")
    L += ["## Discharge corr(T0, h_k)", "", es.md(piv.round(2).reset_index()), ""]
    L += ["## Recharge oscillator", "", es.md(ro.drop(columns=[c for c in ro.columns if c.endswith(("_p05", "_p95"))])
                                              .groupby(["source", "init_month"], dropna=False).median(numeric_only=True)
                                              .round(3).reset_index()), ""]
    L += [f"_runtime {time.time() - t0:.0f} s_"]
    (out / "recharge_report.md").write_text("\n".join(L) + "\n")
    print("\n".join(f"{c['status']} {c['check']}: {c['detail']}" for c in checks))
    print(f"done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
