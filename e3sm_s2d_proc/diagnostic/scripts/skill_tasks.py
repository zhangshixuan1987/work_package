#!/usr/bin/env python
"""Step 6 of docs/framework.md §12: benchmark-relative Nino3.4 skill for the frozen targets and scores
(configs/definitions.yaml), on one fold table.

    python skill_tasks.py --data-dir DATA --output-dir OUT --sample may_nov|four_season [--n-boot 2000]

DATA: study data root (raw/, raw_fourseason/, cv/, catalogue/). Samples:
  may_nov      FOSIR and Reanalysis, May/Nov 1980-2018, cv_primary_membership.csv (Experiment B; P1-P3, P5)
  four_season  Reanalysis, Feb/May/Aug/Nov of the 16 selected years, cv_fourseason_membership.csv (Experiment C; P4)

Targets: monthly leads 0-23, equal-lead 3-month means, DJF1/DJF2 (definitions.yaml). Raw values are averaged
first, then turned into cross-validated anomalies: model with enso_cv.cv_anomalies; observations and every
observation-based benchmark with the fold's training-start mean, recomputed in each fold for the training
starts too, so the benchmarks never see the evaluated year.

Forecasters: the hindcasts (10-member ensembles); climatology (training observed anomalies as an ensemble);
persistence (S0 unscaled) and the regressions M_S (S0), M_SH (S0 + observed H0) and M_SHsys_<system>
(S0 + that system's restart H0), and with D20 in place of H0 when OUT/../d20 (extract_d20.py) exists: M_SD
(S0 + EN4 D20 the month before) and M_SDsys_<system> (S0 + restart D20), Gaussian (enso_cv.cv_regression); transition climatology (categories only).
Categories +-0.5 on CV anomalies. Scores (util/enso_skill.py): ACC (uncentred), RMSE, bias, amplitude ratio,
spread ratio, fair CRPS, RPS and El Nino / La Nina Brier (fair for the hindcasts), and their skill scores against
climatology and the transition climatology. Termination (established starts): per-member sustained-termination
lead and the fair Brier score of "terminated by lead 12" against the training termination rate.

Sensitivity --split YEAR: every climatology (model, observed, benchmark fits and their training anomalies) is the
mean of the training starts on the same side of YEAR as the start (enso_cv.fold_level), as cv_skill.py
--split-sensitivity; outputs in OUT/<sample>_split<YEAR>/.

Uncertainty: paired moving-block bootstrap of start years (all start months of a year together; same draws for
every forecaster), and the episode-removal sensitivity (definitions.yaml). Outputs in OUT/<sample>/:
per_start.csv, anomalies.nc, scores.csv, comparisons.csv, termination.csv, termination_scores.csv,
skill_report.md.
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
from util import enso_skill as sk  # noqa: E402
from util import enso_study as es  # noqa: E402

RHO_CP = 1026.0 * 3996.0
HINDCASTS = ("FOSIR", "Reanalysis")


# -----------------------------------------------------------------------------
# Inputs
# -----------------------------------------------------------------------------
def load_sample(data, sample, exp, cvc, defs):
    if sample == "may_nov":
        table = pd.read_csv(data / "cv" / "cv_primary_membership.csv")
        raw = xr.open_dataset(data / "raw" / "nino34_raw.nc").nino34.load()
        ic = xr.open_dataset(data / "raw" / "ic_ocean_state.nc").tmean_0_700m.sel(box="EqPac_h", drop=True).load()
        en4 = xr.open_dataset(data / "raw" / "obs_reference.nc").en4_ohc700_prev_month.sel(box="EqPac_h", drop=True)
    else:
        table = pd.read_csv(data / "cv" / "cv_fourseason_membership.csv")
        s = cvc["four_season"]["strategy"]
        raw = xr.open_dataset(data / "raw_fourseason" / "nino34_raw.nc").nino34.load().expand_dims(strategy=[s])
        ic = (xr.open_dataset(data / "raw_fourseason" / "ic_ocean_state.nc").tmean_0_700m.sel(box="EqPac_h", drop=True)
              .load().expand_dims(strategy=[s]))
        en4 = xr.open_dataset(data / "raw_fourseason" / "obs_predictors.nc").en4_ohc700_prev_month.sel(box="EqPac_h", drop=True)
    h0 = (en4 / (RHO_CP * defs["predictors"]["H0"]["depth_m"])).load()
    return table, raw, ic, h0


def observed_monthly(data):
    """HadISST Nino3.4 by month (catalogue index_monthly.csv, raw K): DataArray along obs_time with obs_year,
    obs_month coordinates (enso_cv.obs_at_valid)."""
    idx = pd.read_csv(data / "catalogue" / "index_monthly.csv")
    per = pd.PeriodIndex(idx.month, freq="M")
    return xr.DataArray(idx.nino34_raw_K.values, dims="obs_time",
                        coords={"obs_year": ("obs_time", per.year), "obs_month": ("obs_time", per.month)})


def target_windows(defs, months):
    """{target name: {init_month: (lead0, lead1)}}: monthly leads, equal-lead means, DJF1/DJF2."""
    t = {f"{L}": {m: (L, L) for m in months} for L in range(24)}
    for k, (a, b) in defs["targets"]["equal_lead"].items():
        t[k] = {m: (a, b) for m in months}
    for k, w in defs["targets"]["common_target"].items():
        t[k] = {m: tuple(w[m]) for m in months if m in w}
    return t


def build_targets(raw, obs_by_lead, windows):
    """Model (strategy, init_month, init_year, member, target) and observed (init_month, init_year, target) raw
    target values (window means; NaN where a start month has no such target)."""
    months = raw.init_month.values.tolist()
    names = list(windows)
    mv = np.full(raw.shape[:-1] + (len(names),), np.nan)
    ov = np.full((len(months), raw.sizes["init_year"], len(names)), np.nan)
    for k, n in enumerate(names):
        for i, m in enumerate(months):
            if m not in windows[n]:
                continue
            a, b = windows[n][m]
            mv[:, i, ..., k] = sk.window_mean(raw.isel(init_month=i).values, a, b)
            ov[i, :, k] = sk.window_mean(obs_by_lead.sel(init_month=m, lead=list(range(0, 24))).values, a, b)
    coords = {d: raw[d].values for d in ("strategy", "init_month", "init_year", "member")}
    model = xr.DataArray(mv, dims=("strategy", "init_month", "init_year", "member", "target"),
                         coords=dict(coords, target=names))
    obs = xr.DataArray(ov, dims=("init_month", "init_year", "target"),
                       coords={"init_month": months, "init_year": raw.init_year.values, "target": names})
    return model, obs


def fold_obs(values, table, strategy, split=None):
    """Observed CV anomalies per fold. ``values`` (init_month, init_year, k). Returns {(m, fy): (train_years,
    train_anomalies (n, k), fold-year anomaly (k,))}, all from the fold's training mean."""
    out = {}
    for m in values.init_month.values:
        v = values.sel(init_month=m)
        for fy in values.init_year.values:
            yrs = cv.training_years(table, int(fy), strategy, int(m))
            tr = v.sel(init_year=yrs).values
            if split is None:
                c = np.nanmean(tr, axis=0)
                out[(int(m), int(fy))] = (yrs, tr - c, v.sel(init_year=fy).values - c)
            else:   # regime means (enso_cv.fold_level): each training start and the fold year use their own side
                lev, lev0 = cv.fold_level(yrs, tr, int(fy), split=split)
                out[(int(m), int(fy))] = (yrs, tr - lev, v.sel(init_year=fy).values - lev0)
    return out


# -----------------------------------------------------------------------------
# Scores
# -----------------------------------------------------------------------------
def aggregate(rows, threshold):
    """Scores per (forecaster, init_month, target) from per-start rows."""
    d = pd.DataFrame(rows)
    out = []
    for (f, m, t), g in d.groupby(["forecaster", "init_month", "target"], sort=False):
        g = g[g.obs.notna()]
        if len(g) < 3:
            continue
        r = {"forecaster": f, "init_month": m, "target": t, "n": len(g),
             "rps": float(g.rps.mean()), "brier_EN": float(g.brier_EN.mean()), "brier_LN": float(g.brier_LN.mean()),
             "n_obs_EN": int((g.obs >= threshold).sum()), "n_obs_LN": int((g.obs <= -threshold).sum())}
        h = g[g["mean"].notna()]
        if len(h) == len(g):
            err = h["mean"] - h.obs
            rmse = float(np.sqrt((err ** 2).mean()))
            den = np.sqrt((h["mean"] ** 2).sum() * (h.obs ** 2).sum())
            r.update({"acc": float((h["mean"] * h.obs).sum() / den) if den > 0 else np.nan,
                      "rmse": rmse, "bias": float(err.mean()), "amplitude_ratio": sk.amplitude_ratio(h["mean"], h.obs),
                      "spread_ratio": float(np.sqrt((h.spread ** 2).mean()) / rmse * h.spread_factor.mean()),
                      "crps": float(h.crps.mean())})
        out.append(r)
    s = pd.DataFrame(out)
    ref = s[s.forecaster == "climatology"].set_index(["init_month", "target"])
    trn = s[s.forecaster == "transition"].set_index(["init_month", "target"])
    key = list(zip(s.init_month, s.target))
    s["crpss_clim"] = 1 - s.crps.values / ref.crps.reindex(key).values
    s["rpss_clim"] = 1 - s.rps.values / ref.rps.reindex(key).values
    s["rpss_trans"] = 1 - s.rps.values / trn.rps.reindex(key).values
    return s


def paired(per, a, b, metric, months, target, make_idx, years, drop_year=None):
    """Mean difference a - b of a per-start score over the start months ``months`` (start years resampled by
    ``idx`` positions over ``years``; all start months of a year together). ACC: difference of correlations."""
    def frame(f):
        g = per[(per.forecaster == f) & per.init_month.isin(months) & (per.target == target)]
        return g.set_index(["init_year", "init_month"]).sort_index()
    fa, fb = frame(a), frame(b)
    yrs = [y for y in years if y != drop_year]
    pos = {y: k for k, y in enumerate(yrs)}
    idx = make_idx(len(yrs))
    sel = [(y, m) for y in yrs for m in months if (y, m) in fa.index and (y, m) in fb.index]
    ya = np.array([pos[y] for y, _ in sel])

    def value(rows_a, rows_b):
        if metric == "acc":
            def acc(r):
                return (r["mean"] * r.obs).sum() / np.sqrt((r["mean"] ** 2).sum() * (r.obs ** 2).sum())
            return acc(rows_a) - acc(rows_b)
        return float((rows_a[metric].values - rows_b[metric].values).mean())

    A, B = fa.loc[sel], fb.loc[sel]
    ok = A[metric if metric != "acc" else "mean"].notna().values & B[metric if metric != "acc" else "mean"].notna().values \
        & A.obs.notna().values
    A, B, ya = A[ok], B[ok], ya[ok]
    full = value(A, B)
    by_year = {k: np.where(ya == k)[0] for k in range(len(yrs))}
    draws = []
    for row in idx:
        take = np.concatenate([by_year[k] for k in row if k in by_year])
        draws.append(value(A.iloc[take], B.iloc[take]) if len(take) > 2 else np.nan)
    draws = np.array(draws)
    return {"value": full, "p05": np.nanpercentile(draws, 5), "p95": np.nanpercentile(draws, 95),
            "frac_positive": float(np.nanmean(draws > 0)), "n_starts": len(A)}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data-dir", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--sample", choices=["may_nov", "four_season"], required=True)
    p.add_argument("--n-boot", type=int, default=None)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--split", type=int, help="sensitivity: regime climatologies before/after this start year "
                   "(enso_cv.fold_level); outputs go to <sample>_split<YEAR>")
    args = p.parse_args()
    t0 = time.time()
    exp, cvc, defs, catc = (es.load_config(n) for n in ("experiments", "cv", "definitions", "catalogue"))
    data = Path(args.data_dir)
    out = Path(args.output_dir) / (args.sample + (f"_split{args.split}" if args.split else ""))
    out.mkdir(parents=True, exist_ok=True)
    thr = defs["targets"]["categories"]["threshold"]
    smooth = defs["benchmarks"]["transition_climatology"]["smoothing"]
    term = defs["targets"]["termination"]
    nboot = args.n_boot or defs["uncertainty"]["block_bootstrap"]["n_boot"]
    block = defs["uncertainty"]["block_bootstrap"]["block_years"]

    table, raw, ic, h0 = load_sample(data, args.sample, exp, cvc, defs)
    strategies = raw.strategy.values.tolist()
    s_ref = strategies[0]                    # folds are identical across strategies
    months, years = raw.init_month.values.tolist(), raw.init_year.values.tolist()
    obs_m = observed_monthly(data)
    obs_lead = cv.obs_by_start(obs_m, months, years, list(range(-4, 24)))
    windows = target_windows(defs, months)
    model_t, obs_t = build_targets(raw, obs_lead, windows)
    targets = obs_t.target.values.tolist()

    # model CV anomalies (hindcasts), observed anomalies per fold
    ma, oa_chk, _ = cv.cv_anomalies(model_t, obs_t, table, split=args.split)
    fo = fold_obs(obs_t, table, s_ref, args.split)
    iss = xr.concat([obs_lead.sel(lead=[-3, -2, -1]).mean("lead"), obs_lead.sel(lead=[-4, -3, -2]).mean("lead")],
                    "k").transpose("init_month", "init_year", "k")
    fi = fold_obs(iss, table, s_ref, args.split)
    oa = xr.full_like(obs_t, np.nan)
    for (m, fy), (_, _, a) in fo.items():
        oa.loc[dict(init_month=m, init_year=fy)] = a
    d = float(np.nanmax(abs(oa_chk.sel(strategy=s_ref) - oa)))
    assert d < 1e-9, f"observed CV anomalies differ from enso_cv.cv_anomalies by {d}"

    # predictors: S0 (month before), H0 (EN4), H0 of each system's restart
    s0 = obs_lead.sel(lead=-1, drop=True)
    preds = {"M_S": xr.concat([s0], "predictor").assign_coords(predictor=["S0"]),
             "M_SH": xr.concat([s0, h0.sel(init_month=months, init_year=years)], "predictor").assign_coords(predictor=["S0", "H0"])}
    for s in strategies:
        preds[f"M_SHsys_{s}"] = xr.concat([s0, ic.sel(strategy=s, drop=True).sel(init_month=months, init_year=years)],
                                          "predictor").assign_coords(predictor=["S0", "H0sys"])
    # D20 sensitivity (definitions.yaml predictors.D20_sensitivity): EN4 D20 the month before, each restart's D20
    d20dir = data / "d20"
    box = defs["predictors"]["D20_sensitivity"]["box"]
    if (d20dir / "d20_obs_monthly.nc").exists() and (d20dir / "d20_ic.nc").exists():
        do = xr.open_dataset(d20dir / "d20_obs_monthly.nc").d20.sel(box=box, drop=True).load()
        key = {(int(y), int(mo)): float(v) for y, mo, v in zip(do.year.values, do.month.values, do.values)}
        prev = [[key.get((y, m - 1) if m > 1 else (y - 1, 12), np.nan) for y in years] for m in months]
        d20o = xr.DataArray(prev, dims=("init_month", "init_year"), coords={"init_month": months, "init_year": years})
        preds["M_SD"] = xr.concat([s0, d20o], "predictor").assign_coords(predictor=["S0", "D20"])
        di = xr.open_dataset(d20dir / "d20_ic.nc").d20.sel(box=box, drop=True).load()
        for s in strategies:
            preds[f"M_SDsys_{s}"] = xr.concat([s0, di.sel(strategy=s, drop=True).sel(init_month=months, init_year=years)],
                                              "predictor").assign_coords(predictor=["S0", "D20sys"])
    preds = {k: v.transpose("init_month", "init_year", "predictor") for k, v in preds.items()}
    reg = {k: cv.cv_regression(v, obs_t, table, s_ref, split=args.split) for k, v in preds.items()}
    d = float(np.nanmax(abs(reg["M_S"].obs_anom - oa.transpose(*reg["M_S"].obs_anom.dims))))
    assert d < 1e-9, f"regression observed anomalies differ by {d}"

    # per-start scores
    rows = []
    M = int(raw.sizes["member"])
    for i, m in enumerate(months):
        for j, fy in enumerate(years):
            yrs, tr_iss, iss0 = fi[(m, fy)]
            phase = sk.category(iss0[0], thr)
            yrs_t, tr_anom, _ = fo[(m, fy)]
            tr_phase = sk.category(tr_iss[:, 0], thr)
            for k, t in enumerate(targets):
                o = float(oa.values[i, j, k])
                if np.isnan(o) and np.isnan(obs_t.values[i, j, k]):
                    continue
                oc = float(sk.category(o, thr))
                base = {"init_month": m, "init_year": fy, "target": t, "obs": o, "obs_cat": oc,
                        "phase_issuance": float(phase)}
                for s in strategies:
                    x = ma.values[strategies.index(s), i, j, :, k]
                    if np.isnan(x).all():
                        continue
                    pr = sk.ensemble_probs(x, thr)
                    rows.append({**base, "forecaster": s, "mean": float(np.nanmean(x)),
                                 "spread": float(np.nanstd(x, ddof=1)), "spread_factor": np.sqrt((M + 1) / M),
                                 "crps": float(cv.fair_crps(xr.DataArray(x, dims="member"), o)),
                                 "rps": float(sk.rps(pr, oc, members=M)),
                                 "brier_EN": float(sk.brier(pr[2], oc == 1, members=M)) if not np.isnan(oc) else np.nan,
                                 "brier_LN": float(sk.brier(pr[0], oc == -1, members=M)) if not np.isnan(oc) else np.nan,
                                 "p_LN": pr[0], "p_N": pr[1], "p_EN": pr[2]})
                ce = tr_anom[:, k]
                ce = ce[~np.isnan(ce)]
                pr = sk.ensemble_probs(ce, thr)
                ocb = (np.nan if np.isnan(oc) else oc)
                rows.append({**base, "forecaster": "climatology", "mean": 0.0, "spread": float(ce.std(ddof=1)),
                             "spread_factor": np.sqrt((len(ce) + 1) / len(ce)),
                             "crps": float(cv.fair_crps(xr.DataArray(ce, dims="member"), o)),
                             "rps": float(sk.rps(pr, ocb)), "brier_EN": float(sk.brier(pr[2], oc == 1)) if not np.isnan(oc) else np.nan,
                             "brier_LN": float(sk.brier(pr[0], oc == -1)) if not np.isnan(oc) else np.nan,
                             "p_LN": pr[0], "p_N": pr[1], "p_EN": pr[2]})
                tp = sk.transition_probs(tr_phase, sk.category(tr_anom[:, k], thr), phase, smooth) \
                    if not np.isnan(phase) else np.full(3, np.nan)
                rows.append({**base, "forecaster": "transition", "mean": np.nan, "spread": np.nan, "spread_factor": np.nan,
                             "crps": np.nan, "rps": float(sk.rps(tp, ocb)),
                             "brier_EN": float(sk.brier(tp[2], oc == 1)) if not np.isnan(oc) else np.nan,
                             "brier_LN": float(sk.brier(tp[0], oc == -1)) if not np.isnan(oc) else np.nan,
                             "p_LN": tp[0], "p_N": tp[1], "p_EN": tp[2]})
                gauss = {"persistence": (reg["M_S"].persistence, reg["M_S"].persistence_sd)}
                gauss.update({n: (r["mean"], r["sd"]) for n, r in reg.items()})
                for n, (mu, sd) in gauss.items():
                    mu_, sd_ = float(mu.values[i, j, k]), float(sd.values[i, j, k])
                    pr = sk.gaussian_probs(mu_, sd_, thr)
                    rows.append({**base, "forecaster": n, "mean": mu_, "spread": sd_, "spread_factor": 1.0,
                                 "crps": float(cv.crps_gaussian(mu_, sd_, o)), "rps": float(sk.rps(pr, ocb)),
                                 "brier_EN": float(sk.brier(pr[2], oc == 1)) if not np.isnan(oc) else np.nan,
                                 "brier_LN": float(sk.brier(pr[0], oc == -1)) if not np.isnan(oc) else np.nan,
                                 "p_LN": pr[0], "p_N": pr[1], "p_EN": pr[2]})
    per = pd.DataFrame(rows)
    per.to_csv(out / "per_start.csv", index=False)
    scores = aggregate(rows, thr)
    scores.to_csv(out / "scores.csv", index=False)
    xr.Dataset({"model_anom": ma.assign_attrs(units="degC"), "obs_anom": oa.assign_attrs(units="degC"),
                "obs_raw": obs_t.assign_attrs(units="K", long_name="HadISST 1.1 Nino3.4, target mean"),
                "model_raw": model_t.assign_attrs(units="degC", long_name="hindcast Nino3.4, target mean")},
               attrs={"processing_level": "cross-validated anomalies (training-only climatologies)", "sample": args.sample,
                      "split": args.split if args.split else "none",
                      "fold_table": "cv_primary_membership.csv" if args.sample == "may_nov" else "cv_fourseason_membership.csv",
                      "fold_sha256": cv.membership_hash(table), "created": time.strftime("%Y-%m-%d %H:%M")}
               ).to_netcdf(out / "anomalies.nc")

    # termination (established starts)
    mon = [str(L) for L in range(24)]
    km = [targets.index(t) for t in mon]
    trows = []
    for i, m in enumerate(months):
        for j, fy in enumerate(years):
            yrs, tr_iss, iss0 = fi[(m, fy)]
            ph = sk.category(iss0, thr)
            if np.isnan(ph).any() or ph[0] == 0 or ph[0] != ph[1]:
                continue
            sign = int(ph[0])
            obs_traj = oa.values[i, j, km]
            ol, oc_ = sk.termination_lead(obs_traj, sign, catc["threshold"], catc["sustain"], tuple(term["seasons"]))
            # benchmark: training established starts of the same start month, with the fold's anomalies
            _, tr_anom, _ = fo[(m, fy)]
            tph = sk.category(tr_iss, thr)
            ev = []
            for r in range(len(yrs)):
                if np.isnan(tph[r]).any() or tph[r, 0] == 0 or tph[r, 0] != tph[r, 1]:
                    continue
                L, _ = sk.termination_lead(tr_anom[r, km], int(tph[r, 0]), catc["threshold"], catc["sustain"],
                                           tuple(term["seasons"]))
                ev.append(L is not None and L <= term["primary_lead"])
            p_clim = (sum(ev) + 1) / (len(ev) + 2)
            row = {"init_month": m, "init_year": fy, "phase": sign, "obs_lead": ol, "obs_censored": oc_,
                   "obs_event": float(ol is not None and ol <= term["primary_lead"]), "p_climatology": p_clim,
                   "n_train_established": len(ev)}
            for s in strategies:
                leads = [sk.termination_lead(ma.values[strategies.index(s), i, j, e, km], sign, catc["threshold"],
                                             catc["sustain"], tuple(term["seasons"]))[0] for e in range(M)]
                pe = np.mean([L is not None and L <= term["primary_lead"] for L in leads])
                fin = [L for L in leads if L is not None]
                row.update({f"p_{s}": pe, f"median_lead_{s}": float(np.median(fin)) if fin else np.nan,
                            f"censored_members_{s}": M - len(fin),
                            f"brier_{s}": float(sk.brier(pe, row["obs_event"], members=M))})
            row["brier_climatology"] = float(sk.brier(p_clim, row["obs_event"]))
            trows.append(row)
    tdf = pd.DataFrame(trows)
    tdf.to_csv(out / "termination.csv", index=False)
    ts = []
    for m in months:
        g = tdf[tdf.init_month == m]
        r = {"init_month": m, "n_established": len(g), "n_obs_terminated_by_lead": int(g.obs_event.sum()),
             "brier_climatology": g.brier_climatology.mean()}
        for s in strategies:
            r[f"brier_{s}"] = g[f"brier_{s}"].mean()
            r[f"bss_{s}"] = 1 - r[f"brier_{s}"] / r["brier_climatology"]
        ts.append(r)
    pd.DataFrame(ts).to_csv(out / "termination_scores.csv", index=False)

    # paired comparisons with the block bootstrap and episode removal
    def make_idx(n):
        return cv.block_bootstrap_indices(n, block, nboot, args.seed)
    idx = make_idx(len(years))
    comp = []
    removal = [None] + [y for y in defs["uncertainty"]["episode_removal"] if y in years]
    eq = [t for t in defs["targets"]["equal_lead"]] + ["DJF1", "DJF2"]

    def add(cid, a, b, metric, mlist, t, label=None):
        for dy in (removal if cid.startswith("P") else [None]):
            r = paired(per, a, b, metric, mlist, t, make_idx, years, dy)
            comp.append({"comparison": cid, "a": a, "b": b, "metric": metric, "init_months": ",".join(map(str, mlist)),
                         "target": t, "removed_year": dy if dy is not None else "", **r})

    if args.sample == "may_nov":
        for m in months:
            for t in ["1-3", "4-6", "7-9", "10-12", "DJF1"]:
                add("P1", "Reanalysis", "FOSIR", "crps", [m], t)
            for t in ["DJF1", "DJF2"]:
                add("P2", "Reanalysis", "FOSIR", "rps", [m], t)
                add("P2-ref", "transition", "Reanalysis", "rps", [m], t)
                add("P2-ref", "transition", "FOSIR", "rps", [m], t)
            for t in ["DJF1", "1-3", "4-6", "7-9", "10-12"]:
                add("P5", "M_S", "M_SH", "crps", [m], t)
                for s in strategies:
                    add("P5", "M_S", f"M_SHsys_{s}", "crps", [m], t)
                if "M_SD" in reg:
                    add("P5-D20", "M_S", "M_SD", "crps", [m], t)
                    for s in strategies:
                        add("P5-D20", "M_S", f"M_SDsys_{s}", "crps", [m], t)
            for t in eq:
                for s in strategies:
                    for b in ("climatology", "M_S", "M_SH"):
                        add("benchmark", b, s, "crps", [m], t)
                add("exploratory", "Reanalysis", "FOSIR", "acc", [m], t)
        # P3: termination Brier, paired over established starts
        for m in months:
            g = tdf[tdf.init_month == m].set_index("init_year")
            pos = {y: k for k, y in enumerate(years)}
            ya = np.array([pos[y] for y in g.index])
            dv = (g["brier_Reanalysis"] - g["brier_FOSIR"]).values
            draws = []
            for row in idx:
                take = np.concatenate([np.where(ya == k)[0] for k in row])
                draws.append(dv[take].mean() if len(take) else np.nan)
            comp.append({"comparison": "P3", "a": "Reanalysis", "b": "FOSIR", "metric": "brier_termination_by_12",
                         "init_months": str(m), "target": "termination", "removed_year": "", "value": float(dv.mean()),
                         "p05": np.nanpercentile(draws, 5), "p95": np.nanpercentile(draws, 95),
                         "frac_positive": float(np.nanmean(np.array(draws) > 0)), "n_starts": len(dv)})
    else:
        s = strategies[0]
        for t in ["DJF1", "1-3", "4-6", "7-9"]:
            for m in months:
                for b in ("climatology", "M_S", "transition"):
                    add("P4", b, s, "rps" if b == "transition" else "crps", [m], t)
                add("P4", "climatology", s, "rps", [m], t)
            for a, b in ((2, 5), (5, 8), (8, 11), (2, 11), (5, 11)):
                # start months compared on the same verification years (DJF1: the same winter)
                for metric in ("crps", "rps"):
                    g = per[(per.forecaster == s) & (per.target == t)]
                    ga = g[g.init_month == a].set_index("init_year")
                    gb = g[g.init_month == b].set_index("init_year")
                    dv = (ga[metric] - gb[metric]).reindex(years).values
                    draws = np.array([np.nanmean(dv[row]) for row in idx])
                    comp.append({"comparison": "P4-months", "a": f"{s} {a:02d}", "b": f"{s} {b:02d}", "metric": metric,
                                 "init_months": f"{a},{b}", "target": t, "removed_year": "",
                                 "value": float(np.nanmean(dv)), "p05": np.nanpercentile(draws, 5),
                                 "p95": np.nanpercentile(draws, 95), "frac_positive": float(np.mean(draws > 0)),
                                 "n_starts": int(np.sum(~np.isnan(dv)))})
    comp = pd.DataFrame(comp)
    comp.to_csv(out / "comparisons.csv", index=False)

    # report
    def tab(df, nd=3):
        x = df.reset_index(drop=True).copy()
        for c in x.columns:
            if x[c].dtype.kind == "f":
                x[c] = x[c].round(nd)
        return es.md(x)
    key = ["forecaster", "init_month", "target", "n", "acc", "rmse", "amplitude_ratio", "spread_ratio", "crps",
           "crpss_clim", "rps", "rpss_clim", "rpss_trans"]
    focus = ["1-3", "4-6", "7-9", "10-12", "DJF1", "DJF2"]
    L = [f"# Benchmark-relative skill: sample `{args.sample}`", "",
         f"Fold table sha256 `{cv.membership_hash(table)}`; {len(years)} years, start months {months}, "
         f"strategies {strategies}; block bootstrap {nboot} draws of {block}-year blocks. {time.time() - t0:.0f} s.", "",
         "## Scores (selected targets)", "", tab(scores[scores.target.isin(focus)][key]), "",
         "## Primary comparisons (value = a - b; > 0 means b scores better for CRPS/RPS/Brier)", "",
         tab(comp[comp.comparison.str.startswith("P") & (comp.removed_year == "")]), "",
         "## Termination", "", tab(pd.DataFrame(ts)), ""]
    (out / "skill_report.md").write_text("\n".join(L))
    print(f"wrote {out} ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
