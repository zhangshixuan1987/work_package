#!/usr/bin/env python
"""XRO trained on the free-running large ensemble (L_hist) against XRO trained on observations (L_obs).

    python xro_le.py --raw-dir RAW --obs-state OBS_STATE --output-dir OUT [--ncopy 100]

RAW: output of extract_xro_le.py (le_xro_boxes.nc). OBS_STATE: the cached observed XRO state vector of
util/xro_case.obs_state (HadISST 1.1 SST, EN4.2.2 OHC700, anomalies from 1981-2010), so L_obs is the
control XRO of the enso/06-09 notebooks: xro_case.fit_xro on 1981-2025, XRO_SETUP.

State vector: xro_case.XRO_VARS from the LE box means (same boxes and combinations as
xro_case.state_vector).
Forced response (primary, "ensmean"): each member minus the 25-member mean of the same month, times
sqrt(N/(N-1)) so the anomaly variance is unbiased. Sensitivity ("detrend"): anomalies from each member's
own 1981-2010 monthly climatology, then the XRO_SETUP polynomial trend of the training window removed
per member, as xro_case.fit_xro does for the observations.

Pooled fit: the members' training blocks (January to December of whole years) are joined with 12
missing months between members. XRO derives the calendar phase from the sample position and drops
tendencies that touch a missing value, so no tendency spans two members. On the observations, one, two
or three joined copies reproduce xro_case.fit operator and nonlinear coefficients to 1e-13; the noise
statistics (xi_std, xi_stdac, xi_a1) differ by up to 0.03 (residuals at the block edges).

Fits: L_obs 1981-2025; L_hist ensmean pooled 1981-2025 (primary), 1900-1949, 1950-1999, 2000-2049,
1900-2049; detrend pooled 1981-2025; ensmean per member 1981-2025 (the spread of a 45-year record).

  le_xro_state.nc       LE state anomalies (method, member, time)
  ro_parameters.csv     recharge-oscillator parameters (annual) of every fit; ro_seasonal.nc by month
  sim_stats.csv         Nino3.4 statistics of stochastic simulations vs the data each operator was fitted to
  skill.csv             Nino3.4 and h ACC/RMSE by lead: L_hist leave-one-member-out on LE members,
                        L_obs on LE members, L_obs rolling (cache) and L_hist on observations
  qc_checks.csv, xro_le_report.md
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from XRO import XRO

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # diagnostic/
from util import xro_case as xc  # noqa: E402

VARS = xc.XRO_VARS
SETUP = xc.XRO_SETUP
TRAIN = (1981, 2025)
CLIM = (1981, 2010)
WINDOWS = {"1981-2025": (1981, 2025), "1900-1949": (1900, 1949), "1950-1999": (1950, 1999),
           "2000-2049": (2000, 2049), "1900-2049": (1900, 2049)}
NLEAD = 24
SIM_YEARS = 45


# -----------------------------------------------------------------------------
# State vectors
# -----------------------------------------------------------------------------
def le_state(raw):
    """Raw LE state (member, time) of XRO_VARS from the box means, with datetime64 month-start times."""
    b = {str(k): raw["box"].sel(box_name=k, drop=True) for k in raw["box_name"].values}
    out = {"Nino34": b["Nino34"], "WWV": b["WWV"], "NPMM": b["NPMM"], "SPMM": b["SPMM"], "IOB": b["IOB"],
           "IOD": b["IODw"] - b["IODe"], "SIOD": b["SIODe"] - b["SIODw"], "TNA": b["TNA"], "ATL3": b["ATL3"],
           "SASD": b["SASD_SW"] - b["SASD_NE"]}
    ds = xr.Dataset(out)[VARS]
    t = pd.to_datetime({"year": raw["year"].values, "month": raw["month"].values, "day": 1})
    return ds.assign_coords(time=t.values).drop_vars(["year", "month"], errors="ignore")


def ensmean_anomaly(X, members=None):
    """Members minus the mean of ``members`` (default all), scaled by sqrt(N/(N-1))."""
    ref = X if members is None else X.sel(member=members)
    n = ref.sizes["member"]
    return (X - ref.mean("member")) * np.sqrt(n / (n - 1.0))


def own_clim_anomaly(X):
    base = X.sel(time=slice(f"{CLIM[0]}-01", f"{CLIM[1]}-12"))
    clim = base.groupby("time.month").mean("time")
    return (X.groupby("time.month") - clim).drop_vars("month")


def detrend_members(A, window):
    """Each member minus its XRO_SETUP polynomial trend over ``window``."""
    out = []
    for m in A["member"].values:
        x = A.sel(member=m)
        c = xc.fit_trend(x, window, SETUP["detrend_order"])
        out.append(x - xc.trend_values(c, x["time"].values))
    return xr.concat(out, "member")


# -----------------------------------------------------------------------------
# Fits
# -----------------------------------------------------------------------------
def pooled_fit(blocks):
    """XRO fit (XRO_SETUP) of several (time) Datasets of XRO_VARS, each Jan-Dec of whole years, joined
    with 12 missing months between them. Returns {"model", "fit", "n_samples"}."""
    parts = []
    for k, b in enumerate(blocks):
        if b.sizes["time"] % 12 or int(b["time"].dt.month[0]) != 1:
            raise ValueError("blocks must cover whole calendar years starting in January")
        parts.append(np.stack([b[v].values for v in VARS]))
        if k < len(blocks) - 1:
            parts.append(np.full((len(VARS), 12), np.nan))
    A = np.concatenate(parts, axis=1)
    ds = xr.Dataset({v: ("time", A[i]) for i, v in enumerate(VARS)}, coords={"time": np.arange(A.shape[1])})
    model = XRO(ncycle=12, ac_order=SETUP["ac_order"])
    with xc.quiet_xro():
        f = model.fit_matrix(ds, maskb=list(SETUP["maskb"]), maskNT=list(SETUP["maskNT"]))
    return {"model": model, "fit": f, "n_samples": int(sum(b.sizes["time"] for b in blocks))}


def window(A, w):
    return A.sel(time=slice(f"{w[0]}-01", f"{w[1]}-12"))


# -----------------------------------------------------------------------------
# Statistics, simulations, forecasts
# -----------------------------------------------------------------------------
def nino_stats(x, months):
    """Nino3.4 statistics of a 1-D anomaly series (monthly, calendar ``months``)."""
    x = np.asarray(x, float)
    ok = np.isfinite(x)
    x, months = x[ok], np.asarray(months)[ok]
    sd_m = pd.Series(x).groupby(months).std(ddof=1)
    x0 = x - x.mean()
    return {"sd": float(x.std(ddof=1)), "skewness": float((x0 ** 3).mean() / x0.std() ** 3),
            "acf_lag12": float(np.corrcoef(x[:-12], x[12:])[0, 1]), "acf_lag6": float(np.corrcoef(x[:-6], x[6:])[0, 1]),
            "sd_max_month": int(sd_m.idxmax()), "sd_min_month": int(sd_m.idxmin()),
            "phase_lock_ratio": float(sd_m.max() / sd_m.min())}


def simulate(fitd, X0, ncopy, seed, threshold):
    with xc.quiet_xro():
        sim = fitd["model"].simulate(fit_ds=fitd["fit"], X0_ds=X0, nyear=SIM_YEARS, ncopy=ncopy, seed=seed,
                                     is_xi_stdac=False)
    n = sim["Nino34"].transpose("member", "time")
    bad = (np.abs(n) > threshold).any("time").values
    months = sim["time"].dt.month.values if np.issubdtype(sim["time"].dtype, np.datetime64) else \
        (np.arange(sim.sizes["time"]) % 12) + 1
    rows = [nino_stats(n.isel(member=k).values, months) for k in np.flatnonzero(~bad)]
    return pd.DataFrame(rows), int(bad.sum())


def reforecast(fitd, series, inits):
    """Deterministic forecasts (init, lead) of a (time) Dataset from the listed init positions."""
    init_ds = series.isel(time=inits)[VARS]
    with xc.quiet_xro():
        fc = fitd["model"].reforecast(fit_ds=fitd["fit"], init_ds=init_ds, n_month=NLEAD, noise_type="zero")
    return fc


def verify(fc, series, inits):
    """ACC/RMSE accumulators (sum terms) by lead for Nino34 and WWV against ``series``."""
    out = {}
    nt = series.sizes["time"]
    for v in ("Nino34", "WWV"):
        f = fc[v].transpose("init", "lead").values
        idx = np.asarray(inits)[:, None] + fc["lead"].values[None, :]
        ok_t = idx < nt
        o = np.where(ok_t, series[v].values[np.minimum(idx, nt - 1)], np.nan)
        out[v] = (f, o)
    return out


def skill_rows(pairs, source):
    """pairs: {var: [(f, o), ...]} pooled over members/blocks -> rows of ACC/RMSE by lead."""
    rows = []
    for v, lst in pairs.items():
        f = np.concatenate([p[0] for p in lst]); o = np.concatenate([p[1] for p in lst])
        for L in range(f.shape[1]):
            a, b = f[:, L], o[:, L]
            ok = np.isfinite(a) & np.isfinite(b)
            rows.append(dict(source=source, var=v, lead=L, n=int(ok.sum()),
                             acc=float(np.corrcoef(a[ok], b[ok])[0, 1]) if ok.sum() > 2 else np.nan,
                             rmse=float(np.sqrt(np.mean((a[ok] - b[ok]) ** 2))) if ok.any() else np.nan,
                             obs_sd=float(b[ok].std(ddof=1)) if ok.sum() > 2 else np.nan))
    return rows


def md(df):
    cols = [str(c) for c in df.columns]
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    lines += ["| " + " | ".join(str(v) for v in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join(lines)


# -----------------------------------------------------------------------------
def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ("--raw-dir", "--obs-state", "--output-dir"):
        p.add_argument(a, required=True)
    p.add_argument("--obs-rolling", help="cached xro_case.rolling_hindcasts det file of the control setup "
                                         "(optional; L_obs out-of-sample skill on observations)")
    p.add_argument("--ncopy", type=int, default=100)
    args = p.parse_args(argv)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    checks = []

    def check(name, ok, detail=""):
        checks.append(dict(check=name, status="PASS" if ok else "FAIL", detail=detail))

    raw = xr.open_dataset(Path(args.raw_dir) / "le_xro_boxes.nc").load()
    X = le_state(raw)
    members = [str(m) for m in X["member"].values]
    A_em = ensmean_anomaly(X)
    A_own = own_clim_anomaly(X)
    A_dt = detrend_members(A_own, TRAIN)
    state = xr.concat([A_em, A_own], pd.Index(["ensmean", "own_clim"], name="method"))
    state.attrs = {"ensmean": "member minus 25-member mean of the month, x sqrt(25/24)",
                   "own_clim": "member minus its own 1981-2010 monthly climatology (detrending applied per fit)",
                   "WWV_units": "GJ m-2", "source": str(Path(args.raw_dir) / "le_xro_boxes.nc")}
    state.to_netcdf(out / "le_xro_state.nc")

    # Observations: the control XRO of xro_case
    Xo = xr.open_dataset(args.obs_state).load()
    check("obs state variables", list(Xo.data_vars)[:len(VARS)] == VARS or set(VARS) <= set(Xo.data_vars),
          ", ".join(Xo.data_vars))
    obs_fit = xc.fit_xro(Xo, TRAIN)
    obs_series = xc.to_month_start(obs_fit["X_dt"])[VARS]
    obs_train = window(obs_series, TRAIN)
    check("obs training window complete", bool(obs_train.to_array().notnull().all()),
          f"{obs_train.sizes['time']} months {TRAIN}")
    L_obs = {"model": obs_fit["model"], "fit": obs_fit["fit"], "n_samples": obs_train.sizes["time"]}
    re = pooled_fit([obs_train])
    d = float(np.abs(re["fit"]["Lac"].values - L_obs["fit"]["Lac"].values).max())
    check("pooled_fit on the single observed block equals xro_case.fit_xro", d < 1e-10, f"max|dLac| {d:.1e}")

    # Fits
    fits = {"L_obs 1981-2025": L_obs}
    for name, w in WINDOWS.items():
        fits[f"L_hist ensmean {name}"] = pooled_fit([window(A_em.sel(member=m), w) for m in members])
    fits["L_hist detrend 1981-2025"] = pooled_fit([window(A_dt.sel(member=m), TRAIN) for m in members])
    per_member = {m: pooled_fit([window(A_em.sel(member=m), TRAIN)]) for m in members}
    rows, seas = [], []
    for name, fd in list(fits.items()) + [(f"member {m}", fd) for m, fd in per_member.items()]:
        pm, ann = xc.ro_parameters(fd)
        rows.append(dict(fit=name, n_samples=fd["n_samples"], **ann))
        if not name.startswith("member"):
            seas.append(pm.expand_dims(fit=[name]))
    ro = pd.DataFrame(rows)
    ro.to_csv(out / "ro_parameters.csv", index=False)
    xr.concat(seas, "fit").to_netcdf(out / "ro_seasonal.nc")
    print(f"fits done ({time.time() - t0:.0f} s)", flush=True)

    # Simulations vs the data each operator was fitted to
    max_obs = float(np.abs(obs_train["Nino34"]).max())
    max_le = float(np.abs(window(A_em, TRAIN)["Nino34"]).max())
    thr_obs, thr_le = max(SETUP["diverge_threshold"], 1.5 * max_obs), max(SETUP["diverge_threshold"], 1.5 * max_le)
    sim_rows = []
    for name, fd, thr, X0 in [("L_obs 1981-2025", L_obs, thr_obs, obs_train.isel(time=0)),
                              ("L_hist ensmean 1981-2025", fits["L_hist ensmean 1981-2025"], thr_le,
                               window(A_em.sel(member=members[0]), TRAIN).isel(time=0)),
                              ("L_hist detrend 1981-2025", fits["L_hist detrend 1981-2025"], thr_le,
                               window(A_dt.sel(member=members[0]), TRAIN).isel(time=0))]:
        st, nbad = simulate(fd, X0, args.ncopy, SETUP["seed"], thr)
        check(f"simulation {name}: diverged copies", nbad <= 0.05 * args.ncopy,
              f"{nbad}/{args.ncopy} beyond |Nino34| {thr:.1f} degC")
        for _, r in st.iterrows():
            sim_rows.append(dict(source=f"sim {name}", **r.to_dict()))
    mo = obs_train["time"].dt.month.values
    sim_rows.append(dict(source="observed 1981-2025 (detrended)", **nino_stats(obs_train["Nino34"].values, mo)))
    for m in members:
        x = window(A_em.sel(member=m), TRAIN)
        sim_rows.append(dict(source="LE member 1981-2025 (ensmean)", member=m,
                             **nino_stats(x["Nino34"].values, x["time"].dt.month.values)))
    sims = pd.DataFrame(sim_rows)
    sims.to_csv(out / "sim_stats.csv", index=False)
    print(f"simulations done ({time.time() - t0:.0f} s)", flush=True)

    # Forecast skill. LE: inits Jan 1981 - Dec 2025 of each member, verified against the same member.
    srows = []
    t_le = A_em["time"]
    inits = np.flatnonzero((t_le.dt.year.values >= TRAIN[0]) & (t_le.dt.year.values <= TRAIN[1]))
    loo, lobs_le = {"Nino34": [], "WWV": []}, {"Nino34": [], "WWV": []}
    for m in members:
        others = [o for o in members if o != m]
        A_tr = ensmean_anomaly(X, others).sel(member=others)       # training anomalies without member m
        A_ho = (X.sel(member=m) - X.sel(member=others).mean("member")) * np.sqrt(len(others) / (len(others) + 1.0))
        fd = pooled_fit([window(A_tr.sel(member=o), TRAIN) for o in others])
        for v, pr in verify(reforecast(fd, A_ho, inits), A_ho, inits).items():
            loo[v].append(pr)
        for v, pr in verify(reforecast(L_obs, A_em.sel(member=m), inits), A_em.sel(member=m), inits).items():
            lobs_le[v].append(pr)
    srows += skill_rows(loo, "L_hist on LE (leave one member out)")
    srows += skill_rows(lobs_le, "L_obs on LE members")
    # Observations: inits 1995-2025 (the years of the cached rolling validation)
    t_o = obs_series["time"]
    oinit = np.flatnonzero((t_o.dt.year.values >= 1995) & (t_o.dt.year.values <= 2025))
    oinit = np.array([i for i in oinit if bool(obs_series.isel(time=i).to_array().notnull().all())])
    pr = verify(reforecast(fits["L_hist ensmean 1981-2025"], obs_series, oinit), obs_series, oinit)
    srows += skill_rows({v: [pr[v]] for v in pr}, "L_hist on observations (1995-2025 inits)")
    pr = verify(reforecast(L_obs, obs_series, oinit), obs_series, oinit)
    srows += skill_rows({v: [pr[v]] for v in pr}, "L_obs on observations, in-sample (1995-2025 inits)")
    if args.obs_rolling:
        det = xr.open_dataset(args.obs_rolling).load()
        tgt = xc.target_obs(det, Xo)
        # rolling forecasts carry the training trend; verify against the raw anomalies, as notebook enso/06
        pairs = {v: [(det[v].transpose("init", "lead").values[:, :NLEAD], tgt[v].transpose("init", "lead").values[:, :NLEAD])]
                 for v in ("Nino34", "WWV")}
        srows += skill_rows(pairs, "L_obs on observations, rolling out-of-sample (cache)")
    sk = pd.DataFrame(srows)
    sk.to_csv(out / "skill.csv", index=False)
    print(f"skill done ({time.time() - t0:.0f} s)", flush=True)

    # Report
    cdf = pd.DataFrame(checks)
    cdf.to_csv(out / "qc_checks.csv", index=False)
    show = ro[~ro.fit.str.startswith("member")].copy()
    pm_ = ro[ro.fit.str.startswith("member")]
    for c in ("R", "F1", "F2", "epsilon", "growth", "period"):
        show[c] = show[c].map(lambda v: f"{v:+.3f}" if c != "period" else f"{v:.2f}")
    mrow = {"fit": "per member 1981-2025: median (5-95%)", "n_samples": int(pm_.n_samples.iloc[0])}
    for c in ("R", "F1", "F2", "epsilon", "growth", "period"):
        lo, med, hi = np.nanpercentile(pm_[c], [5, 50, 95])
        mrow[c] = f"{med:.2f} ({lo:.2f}, {hi:.2f})"
    show = pd.concat([show, pd.DataFrame([mrow])], ignore_index=True)
    obs_ann = ro[ro.fit == "L_obs 1981-2025"].iloc[0]
    rank = {c: float((pm_[c] < obs_ann[c]).mean() * 100) for c in ("R", "epsilon", "growth", "period", "F1", "F2")}
    st_sum = sims.groupby("source")[["sd", "skewness", "acf_lag6", "acf_lag12", "phase_lock_ratio"]].median().round(2)
    st_sum["sd_max_month (mode)"] = sims.groupby("source")["sd_max_month"].agg(lambda s: int(s.mode().iloc[0]))
    st_sum["n"] = sims.groupby("source").size()
    sel = sk[sk.lead.isin([3, 6, 9, 12, 18])].pivot_table(index=["var", "source"], columns="lead", values="acc").round(2)
    rep = ["# XRO trained on the large ensemble (L_hist) vs observations (L_obs)", "",
           f"LE: {len(members)} members; state from extract_xro_le.py; primary anomalies = member minus ensemble mean "
           f"(x sqrt(N/(N-1))). L_obs = xro_case control fit on {TRAIN[0]}-{TRAIN[1]} (HadISST 1.1, EN4.2.2). "
           "h = 5S-5N, 120E-80W OHC700 (GJ m-2) for both. Setup XRO_SETUP (ac_order 2, IOD quadratic, T2 and TH in "
           "the T equation).", "",
           f"QC: {len(cdf)} checks, {int((cdf.status != 'PASS').sum())} failed. {time.time() - t0:.0f} s.", "",
           "## Recharge-oscillator parameters (annual mean; per year)", "",
           "dT/dt = R T + F1 h, dh/dt = -F2 T - epsilon h; growth = (R - epsilon)/2, period in years. F1 and F2 "
           "depend on the units of h (both GJ m-2 here); growth and period do not.", "",
           md(show), "",
           "Observed value's percentile among the 25 single-member 45-year fits: "
           + ", ".join(f"{k} {v:.0f}" for k, v in rank.items()) + ".", "",
           "## Nino3.4 statistics: stochastic simulations vs the fitted data (medians)", "",
           f"Simulations: {args.ncopy} copies x {SIM_YEARS} years, red noise as fitted; copies with |Nino3.4| beyond "
           f"{thr_obs:.1f} (L_obs) / {thr_le:.1f} (L_hist) degC excluded (1.5 x the training maximum, at least "
           f"{SETUP['diverge_threshold']}).", "",
           md(st_sum.reset_index()), "",
           "## Forecast skill (ACC by lead; lead 0 = initial month)", "",
           "L_hist on LE: fitted without the verified member (its anomalies from the other 24 members' mean). "
           "L_obs on observations in-sample uses the 1981-2025 fit; the rolling cache refits each year on the "
           "preceding years only.", "",
           md(sel.reset_index()), ""]
    (out / "xro_le_report.md").write_text("\n".join(rep) + "\n")
    print("\n".join(rep))
    print(f"done ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    sys.exit(main())
