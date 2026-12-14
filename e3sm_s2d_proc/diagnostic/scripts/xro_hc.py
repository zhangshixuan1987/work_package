#!/usr/bin/env python
"""XRO trained on the hindcasts (L_hc) against L_obs (observations) and L_hist (large ensemble).

    python xro_hc.py --raw-dir RAW --le-xro-dir XLE --obs-state OBS_STATE --output-dir OUT

RAW: output of extract_xro_hc.py (hc_xro_boxes.nc). XLE: output of xro_le.py (L_hist parameters and the
fitting code it shares). OBS_STATE: the cached observed XRO state of util/xro_case.obs_state.

Anomalies: per strategy, start month, lead and state variable, the XRO_SETUP polynomial in the target
time (linear for SST indices, quadratic for h) fitted across start years and members is removed. This
takes out the lead-dependent drift and the forced trend together (the hindcast analogue of
xro_case.fit_xro detrending), in-sample.

Pooled fit (xro_le.pooled_fit): each member's 24 leads sit on a 36-month grid starting in January of the
start year, missing elsewhere, so XRO sees the true calendar month; tendencies touching a missing month
are dropped. Lead windows: all (0-23), early (0-5), late (6-23; values outside the window set missing).
Fits: FOSIR May+Nov; Reanalysis May+Nov; Reanalysis Feb+May+Aug+Nov (Feb/Aug: 16 years) - with May/Nov
only, the early window has no tendencies in October and April and calendar month and lead are confounded.

Emulation test: XRO started from each hindcast member's lead-0 anomaly state, run 23 months, verified
against the same member's anomalies (May/Nov starts). Operators: L_obs, L_hist, and L_hc refitted without
the verified start year, either on May+Nov pooled or on the verified start month only. XRO coefficients
depend on calendar month only; pooling May and Nov mixes lead times within a calendar month (August is
lead 3 of May starts and lead 9 of Nov starts), which a single-start-month fit avoids (its 24 leads still
cover all 12 calendar months).

  hc_xro_state.nc, ro_parameters.csv, ro_seasonal.nc, emulation_skill.csv, qc_checks.csv, xro_hc_report.md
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
sys.path.insert(0, str(Path(__file__).resolve().parent))
from util import xro_case as xc  # noqa: E402
from xro_le import SETUP, VARS, md, pooled_fit  # noqa: E402

WINDOWS = {"all": (0, 23), "early": (0, 5), "late": (6, 23)}
FITS = {"FOSIR May+Nov": ("FOSIR", [5, 11]), "Reanalysis May+Nov": ("Reanalysis", [5, 11]),
        "Reanalysis Feb+May+Aug+Nov": ("Reanalysis", [2, 5, 8, 11]),
        "FOSIR May": ("FOSIR", [5]), "FOSIR Nov": ("FOSIR", [11]),
        "Reanalysis May": ("Reanalysis", [5]), "Reanalysis Nov": ("Reanalysis", [11])}
NLEAD = 24


def state(raw):
    b = {str(k): raw["box"].sel(box_name=k, drop=True) for k in raw["box_name"].values}
    out = {"Nino34": b["Nino34"], "WWV": b["WWV"], "NPMM": b["NPMM"], "SPMM": b["SPMM"], "IOB": b["IOB"],
           "IOD": b["IODw"] - b["IODe"], "SIOD": b["SIODe"] - b["SIODw"], "TNA": b["TNA"], "ATL3": b["ATL3"],
           "SASD": b["SASD_SW"] - b["SASD_NE"]}
    return xr.Dataset(out)[VARS]


def detrend(S):
    """Remove the XRO_SETUP polynomial in target time per (strategy, init_month, lead, variable)."""
    out = S.copy(deep=True)
    years = S["init_year"].values.astype(float)
    for v in VARS:
        order = SETUP["detrend_order"].get(v, SETUP["detrend_order"]["default"])
        a = out[v].transpose("strategy", "init_month", "lead", "init_year", "member").values
        for i in range(a.shape[0]):
            for j in range(a.shape[1]):
                for L in range(a.shape[2]):
                    x = a[i, j, L]                       # (init_year, member)
                    ok = np.isfinite(x)
                    if ok.sum() < order + 2:
                        continue
                    t = (years[:, None] + (S["init_month"].values[j] - 1 + L + 0.5) / 12.0) * np.ones_like(x)
                    c = np.polyfit(t[ok], x[ok], order)
                    a[i, j, L] = x - np.polyval(c, t)
        out[v] = (("strategy", "init_month", "lead", "init_year", "member"), a)
    return out.transpose("strategy", "init_month", "init_year", "member", "lead")


def block(A, s, mth, y, m, window):
    """36-month Jan-aligned Dataset of one member, missing outside the start's leads and the window."""
    grid = np.full((len(VARS), 36), np.nan)
    x = np.stack([A[v].sel(strategy=s, init_month=mth, init_year=y, member=m).values for v in VARS])
    lo, hi = window
    grid[:, mth - 1 + lo: mth - 1 + hi + 1] = x[:, lo:hi + 1]
    t = pd.date_range(f"{y}-01-01", periods=36, freq="MS")
    return xr.Dataset({v: ("time", grid[i]) for i, v in enumerate(VARS)}, coords={"time": t})


def blocks_for(A, s, months, window, exclude_year=None):
    out = []
    for mth in months:
        for y in A["init_year"].values:
            if y == exclude_year or not np.isfinite(A["Nino34"].sel(strategy=s, init_month=mth, init_year=y).values).any():
                continue
            out += [block(A, s, mth, int(y), int(m), window) for m in A["member"].values]
    return out


def emulate(fd, A, s, mth, years, members):
    """Forecast pairs (f, o) of Nino34 and WWV: (n, lead) arrays, XRO from each member's lead-0 state."""
    res = {"Nino34": ([], []), "WWV": ([], [])}
    for y in years:
        for m in members:
            x = A.sel(strategy=s, init_month=mth, init_year=y, member=m)
            if not np.isfinite(x["Nino34"].values).all():
                continue
            init = x.isel(lead=0)[VARS].expand_dims(time=[pd.Timestamp(int(y), int(mth), 1)])
            with xc.quiet_xro():
                fc = fd["model"].reforecast(fit_ds=fd["fit"], init_ds=init, n_month=NLEAD - 1,
                                            noise_type="zero").isel(init=0)
            for v in res:
                res[v][0].append(fc[v].values)
                res[v][1].append(x[v].values)
    return {v: (np.array(f), np.array(o)) for v, (f, o) in res.items()}


def skill_rows(pairs, **keys):
    rows = []
    for v, (f, o) in pairs.items():
        for L in range(1, f.shape[1]):
            a, b = f[:, L], o[:, L]
            ok = np.isfinite(a) & np.isfinite(b)
            rows.append(dict(**keys, var=v, lead=L, n=int(ok.sum()), acc=float(np.corrcoef(a[ok], b[ok])[0, 1]),
                             rmse=float(np.sqrt(np.mean((a[ok] - b[ok]) ** 2))), target_sd=float(b[ok].std(ddof=1))))
    return rows


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ("--raw-dir", "--le-xro-dir", "--obs-state", "--output-dir"):
        p.add_argument(a, required=True)
    args = p.parse_args(argv)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    checks = []

    def check(name, ok, detail=""):
        checks.append(dict(check=name, status="PASS" if ok else "FAIL", detail=detail))

    raw = xr.open_dataset(Path(args.raw_dir) / "hc_xro_boxes.nc").load()
    A = detrend(state(raw))
    A.attrs = {"anomaly": "XRO_SETUP polynomial in target time removed per strategy, start month, lead, variable "
                          "(fitted across start years and members)", "WWV_units": "GJ m-2"}
    A.to_netcdf(out / "hc_xro_state.nc")
    resid = float(abs(A["Nino34"].mean(("init_year", "member"))).max())
    check("anomalies have zero mean per start month and lead", resid < 1e-8, f"max |mean| {resid:.1e}")

    # Reference operators
    Xo = xr.open_dataset(args.obs_state).load()
    of = xc.fit_xro(Xo, (1981, 2025))
    L_obs = {"model": of["model"], "fit": of["fit"]}
    le = Path(args.le_xro_dir)
    ro_le = pd.read_csv(le / "ro_parameters.csv")
    seas_le = xr.open_dataset(le / "ro_seasonal.nc").load()
    raw_le = xr.open_dataset(le / "le_xro_state.nc").sel({"method": "ensmean"}).load()
    members_le = [str(m) for m in raw_le["member"].values]
    L_hist = pooled_fit([raw_le.sel(member=m, time=slice("1981-01", "2025-12"))[VARS] for m in members_le])
    _, ann = xc.ro_parameters(L_hist)
    ref = ro_le[ro_le.fit == "L_hist ensmean 1981-2025"].iloc[0]
    check("L_hist refit equals xro_le.py", abs(ann["period"] - ref["period"]) < 1e-9, f"period {ann['period']:.4f}")

    # L_hc fits
    rows, seas = [], []
    for name in ("L_obs 1981-2025", "L_hist ensmean 1981-2025"):
        r = ro_le[ro_le.fit == name].iloc[0].to_dict()
        rows.append(dict(fit=name, window="-", **{k: r[k] for k in ("n_samples", "R", "F1", "F2", "epsilon", "growth", "period")}))
        seas.append(seas_le.sel(fit=[name]))
    for fname, (s, months) in FITS.items():
        for wname, w in WINDOWS.items():
            # calendar months with a tendency (forward difference: leads w[0]..w[1]-1)
            cover = sorted({(mth - 1 + L) % 12 + 1 for mth in months for L in range(w[0], w[1])})
            if len(cover) < 12:
                gap = [m for m in range(1, 13) if m not in cover]
                rows.append(dict(fit=f"L_hc {fname}", window=f"{wname} {w[0]}-{w[1]}", n_samples=0,
                                 note=f"not fittable: no tendencies in months {gap}"))
                check(f"L_hc {fname} {wname}: calendar coverage", True, f"skipped by design, months {gap} absent")
                print(f"fit {fname} {wname}: not fittable (months {gap})", flush=True)
                continue
            bl = blocks_for(A, s, months, w)
            fd = pooled_fit(bl)
            pm, ann = xc.ro_parameters(fd)
            nsamp = int(sum(int(b["Nino34"].notnull().sum()) for b in bl))
            rows.append(dict(fit=f"L_hc {fname}", window=f"{wname} {w[0]}-{w[1]}", n_samples=nsamp, **ann))
            seas.append(pm.expand_dims(fit=[f"L_hc {fname} {wname}"]))
            print(f"fit {fname} {wname}: period {ann['period']:.2f} ({time.time() - t0:.0f} s)", flush=True)
    ro = pd.DataFrame(rows)
    ro.to_csv(out / "ro_parameters.csv", index=False)
    # object dtype: a fixed-width fit name of the first element would truncate the longer names
    seas = [x.assign_coords(fit=np.array([str(f) for f in x["fit"].values], dtype=object)) for x in seas]
    sea = xr.concat(seas, "fit")
    if len(set(sea["fit"].values)) != sea.sizes["fit"]:
        raise ValueError("duplicate fit names in ro_seasonal")
    sea.to_netcdf(out / "ro_seasonal.nc")

    # Emulation of the hindcasts (May/Nov starts)
    srows = []
    years = [int(y) for y in A["init_year"].values]
    members = [int(m) for m in A["member"].values]
    for s in ("FOSIR", "Reanalysis"):
        months = FITS[f"{s} May+Nov"][1]
        for mth in months:
            srows += skill_rows(emulate(L_obs, A, s, mth, years, members), strategy=s, init_month=mth, operator="L_obs")
            srows += skill_rows(emulate(L_hist, A, s, mth, years, members), strategy=s, init_month=mth, operator="L_hist")
        loyo = {(op, mth): {"Nino34": ([], []), "WWV": ([], [])} for op in ("pooled", "same") for mth in months}
        for y in years:
            fds = {"pooled": {mth: fd for fd in [pooled_fit(blocks_for(A, s, months, WINDOWS["all"], exclude_year=y))]
                              for mth in months},
                   "same": {mth: pooled_fit(blocks_for(A, s, [mth], WINDOWS["all"], exclude_year=y)) for mth in months}}
            for op in fds:
                for mth in months:
                    pr = emulate(fds[op][mth], A, s, mth, [y], members)
                    for v in pr:
                        loyo[(op, mth)][v][0].append(pr[v][0]); loyo[(op, mth)][v][1].append(pr[v][1])
        names = {"pooled": "L_hc May+Nov (leave start year out)", "same": "L_hc same start month (leave start year out)"}
        for (op, mth), d in loyo.items():
            pairs = {v: (np.concatenate(d[v][0]), np.concatenate(d[v][1])) for v in ("Nino34", "WWV")}
            srows += skill_rows(pairs, strategy=s, init_month=mth, operator=names[op])
        print(f"emulation {s} done ({time.time() - t0:.0f} s)", flush=True)
    sk = pd.DataFrame(srows)
    sk.to_csv(out / "emulation_skill.csv", index=False)
    check("emulation pairs per strategy/start month", bool((sk.groupby(["strategy", "init_month", "operator"]).n.min() > 300).all()),
          f"min n {int(sk.n.min())}")

    # Report
    cdf = pd.DataFrame(checks)
    cdf.to_csv(out / "qc_checks.csv", index=False)
    show = ro.copy()
    for c in ("R", "F1", "F2", "epsilon", "growth"):
        show[c] = show[c].map(lambda v: f"{v:+.2f}" if np.isfinite(v) else "-")
    show["period"] = show["period"].map(lambda v: f"{v:.2f}" if np.isfinite(v) else "-")
    if "note" in show:
        show["note"] = show["note"].fillna("")
    e = sk[sk.lead.isin([3, 6, 9, 12, 18])].pivot_table(index=["var", "strategy", "init_month", "operator"],
                                                       columns="lead", values="acc").round(2).reset_index()
    rep = ["# XRO trained on the hindcasts (L_hc) vs observations (L_obs) and the large ensemble (L_hist)", "",
           "Hindcast anomalies: XRO_SETUP polynomial in target time removed per strategy, start month, lead and variable "
           "(drift and forced trend together, in-sample). Lead 0 = start month. Feb/Aug starts are Reanalysis only "
           "(16 years). With May/Nov only, the early window has no October or April tendencies.", "",
           f"QC: {len(cdf)} checks, {int((cdf.status != 'PASS').sum())} failed. {time.time() - t0:.0f} s.", "",
           "## Recharge-oscillator parameters (annual mean, per year)", "",
           "dT/dt = R T + F1 h, dh/dt = -F2 T - epsilon h; growth = (R - epsilon)/2; F1, F2 with h in GJ m-2.", "",
           md(show), "",
           "## Emulating the hindcasts: XRO from each member's lead-0 state vs the member's own evolution (ACC)", "",
           md(e), ""]
    (out / "xro_hc_report.md").write_text("\n".join(rep) + "\n")
    print("\n".join(rep))
    print(f"done ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    sys.exit(main())
