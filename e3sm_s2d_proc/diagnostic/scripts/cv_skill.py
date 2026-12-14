#!/usr/bin/env python
"""Cross-validated anomalies, tercile probabilities and skill of the raw ENSO-study archive.

    python cv_skill.py --raw-dir RAW --cv-dir CV --output-dir OUT [--schemes primary loyo] [--n-boot 2000]
        [--block-length 3] [--detrend-sensitivity] [--split-sensitivity 1999]

RAW: outputs of extract_raw.py; CV: cv_<scheme>_membership.csv of make_cv_folds.py (the folds are
read, never rebuilt). For every scheme:

  cv_nino34_<scheme>.nc   model/observed CV anomalies of Nino3.4 (strategy, init_month, init_year, [member,] lead)
  cv_precip_<scheme>.nc   CV anomalies of first-winter regional precipitation, tercile probabilities,
                          observed categories and the fold thresholds
  skill_nino34_<scheme>.csv  ACC, RMSE and ensemble spread of the ensemble mean, per strategy, start month and lead
  skill_precip_<scheme>.csv  ACC and RPSS per strategy, start month and region
  skill_nino34_full_<scheme>.csv  every forecaster and score (below), per start month and target
  skill_nino34_diff_<scheme>.csv  paired differences (A - B) of every score
  cv_benchmarks_<scheme>.nc  observed predictors, benchmark forecasts and fold coefficients
  skill_precip_full_<scheme>.csv, skill_precip_diff_<scheme>.csv, cv_benchmarks_precip_<scheme>.nc
                          the same for first-winter regional precipitation (below)
  cv_skill_report.md

Nino3.4 targets: lead months 0-23 and the first-season means of lead months 1-3 and 7-9 (May starts:
JJA and DJF; November starts: DJF and JJA). Forecasters, all cross-validated on the same folds:
  FOSIR, Reanalysis   the hindcast ensembles (CV anomalies)
  climatology         the training starts' observed target anomalies, as an ensemble
  persistence         the observed Nino3.4 anomaly of the month before the start (S0), unscaled; Gaussian
                      spread = RMS of its training errors
  M_S                 least-squares regression of the target on S0 (damped persistence)
  M_SH                regression on S0 and H0 (EN4 0-700 m mean T anomaly over EqPac_h, 5S-5N 120E-80W,
                      the month before the start); M_S and M_SH Gaussian with the predictive standard
                      deviation of the fold's fit (cv.cv_regression)
Scores: acc (uncentred), rmse, msss (1 - MSE / mean squared observed CV anomaly, i.e. against the
target's own training climatology), bias (mean CV error), bias_raw (raw ensemble mean minus raw
observation: drift; hindcasts only), spread (RMS over years of the member sd, or of the Gaussian sd),
spread_ratio (spread / rmse, times sqrt((M+1)/M) for an M-member ensemble), crps (fair CRPS, Ferro
2014, for ensembles; closed form for Gaussian forecasts), crpss (1 - CRPS / CRPS of climatology).
The difference M_S - M_SH of crps is the Delta-CRPS estimand (> 0: H0 adds information).

First-winter (DJF) regional precipitation, per start month and region: FOSIR, Reanalysis, climatology,
M_S and M_SH (regressions of the observed precipitation total on S0 and on S0+H0, training starts only;
no persistence). Same scores (mm), plus rps and rpss: the regression forecasts are given tercile
probabilities from their Gaussian predictive distribution and the fold's observed tercile bounds (as
anomalies), so their RPSS is comparable with the hindcasts' (reference: 1/3 each).

Uncertainty: the evaluated years are resampled with replacement (--n-boot draws; the same draws for
every forecaster and both strategies), giving 5-95% intervals (p05, p95) of each score and difference.
Adjacent years are not independent, so these intervals are optimistic. A moving-block bootstrap of
--block-length consecutive start years (same draws for every forecaster) gives p05_block, p95_block;
a start year carries both its May and November starts, which verify in the same winter.

--detrend-sensitivity also writes *_detrended files: every climatology (model, observed, predictors,
tercile training values) is the training starts' linear trend in start year, evaluated at the
held-out year, instead of their mean (cv.fold_level).
--split-sensitivity YEAR also writes *_split<YEAR> files: every climatology is the mean of the training
starts on the same side of YEAR as the held-out year (a regime climatology; for the Reanalysis error shift
near 1999, decisions.md "Why the FOSIR vs Reanalysis comparison depends on the trend").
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
WINDOWS = {"1-3": (1, 3), "7-9": (7, 9)}  # first-season targets: short lead and primary
SEASON = {(5, "1-3"): "JJA", (5, "7-9"): "DJF", (11, "1-3"): "DJF", (11, "7-9"): "JJA"}
FORECASTERS = ("FOSIR", "Reanalysis", "climatology", "persistence", "M_S", "M_SH")
SCORES = ("acc", "rmse", "msss", "bias", "bias_raw", "spread", "spread_ratio", "crps", "crpss")
PAIRS = ([("FOSIR", "Reanalysis")] + [(a, b) for a in STRATS for b in ("climatology", "persistence", "M_S", "M_SH")]
         + [("M_S", "M_SH"), ("persistence", "M_S")])
P_FORECASTERS = ("FOSIR", "Reanalysis", "climatology", "M_S", "M_SH")
P_PAIRS = ([("FOSIR", "Reanalysis")] + [(a, b) for a in STRATS for b in ("climatology", "M_S", "M_SH")]
           + [("M_S", "M_SH"), ("M_S", "climatology"), ("M_SH", "climatology")])
RHO_CP_700 = 1026.0 * 3996.0 * 700.0  # OHC700 (J m-2) -> 0-700 m mean temperature (degC)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--raw-dir", required=True)
    p.add_argument("--cv-dir", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--schemes", nargs="+", default=["primary", "loyo"])
    p.add_argument("--n-boot", type=int, default=2000)
    p.add_argument("--block-length", type=int, default=3, help="moving-block bootstrap block, in start years")
    p.add_argument("--detrend-sensitivity", action="store_true",
                   help="also write *_detrended outputs (training-fold linear trend removed)")
    p.add_argument("--split-sensitivity", type=int, default=None, metavar="YEAR",
                   help="also write *_split<YEAR> outputs (climatology of the held-out year's regime)")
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
    # Observed predictors, the month before each start: S0 (HadISST Nino3.4) and H0 (EN4 EqPac_h T700)
    months, years = n["init_month"].values.tolist(), n["init_year"].values.tolist()
    s0 = cv.obs_by_start(o["nino34_obs"].assign_coords(obs_year=o["obs_year"], obs_month=o["obs_month"]).load(),
                         months, years, [-1]).isel(lead=0, drop=True)
    h0 = (o["en4_ohc700_prev_month"].sel(box="EqPac_h", drop=True) / RHO_CP_700).sel(init_month=months, init_year=years)
    pred = xr.concat([s0, h0], "predictor").assign_coords(predictor=["S0", "H0"]).transpose(
        "init_month", "init_year", "predictor").load()
    return model_n, obs_n, model_p, obs_p, wy, pred


def with_targets(x):
    """lead -> target: the monthly leads ('0'..'23') and the WINDOWS seasonal means. Coordinates along
    lead other than lead itself (valid dates) are dropped."""
    x = x.drop_vars([c for c in x.coords if c != "lead" and "lead" in x[c].dims])
    parts = [x.assign_coords(lead=[str(int(v)) for v in x["lead"].values]).rename(lead="target")]
    parts += [x.sel(lead=slice(a, b)).mean("lead").expand_dims(target=[k]) for k, (a, b) in WINDOWS.items()]
    return xr.concat(parts, "target")


def interval(samples):
    return np.nanpercentile(samples, 5, axis=0), np.nanpercentile(samples, 95, axis=0)


def nino_skill(ma, oa, draws):
    """``draws``: {column suffix: (n_boot, n_years) year indices}; "" must be the iid draws."""
    em = ma.mean("member")
    spread = ma.std("member", ddof=1)

    def scores(idx):
        f, o = em.isel(init_year=idx), oa.isel(init_year=idx)
        a = cv.acc(f, o)
        r = np.sqrt(((f - o) ** 2).mean("init_year"))
        return np.stack([a.values, r.values])  # (score, strategy, init_month, lead)

    full = scores(np.arange(ma.sizes["init_year"]))
    i0, i1 = STRATS.index("FOSIR"), STRATS.index("Reanalysis")
    ci = {}
    for sfx, ix in draws.items():
        boot = np.array([scores(i) for i in ix])
        ci[sfx] = interval(boot) + interval(boot[:, :, i0] - boot[:, :, i1])
    sp = np.sqrt((spread**2).mean("init_year")).values
    rows = []
    for k, name in enumerate(("acc", "rmse")):
        for si, s in enumerate(ma["strategy"].values):
            for mi, m in enumerate(ma["init_month"].values):
                for li, lead in enumerate(ma["lead"].values):
                    row = dict(score=name, strategy=str(s), init_month=int(m), lead=int(lead), value=full[k, si, mi, li])
                    for sfx, (lo, hi, dlo, dhi) in ci.items():
                        row.update({f"p05{sfx}": lo[k, si, mi, li], f"p95{sfx}": hi[k, si, mi, li]})
                    if s == "FOSIR":
                        row["diff_fosir_minus_reanalysis"] = full[k, i0, mi, li] - full[k, i1, mi, li]
                        for sfx, (lo, hi, dlo, dhi) in ci.items():
                            row.update({f"diff_p05{sfx}": dlo[k, mi, li], f"diff_p95{sfx}": dhi[k, mi, li]})
                    if name == "rmse":
                        row["spread"] = sp[si, mi, li]
                    rows.append(row)
    return order_columns(pd.DataFrame(rows))


def precip_skill(ma, oa, prob, ocat, draws):
    em = ma.mean("member")
    r, rc = cv.rps(prob, ocat), cv.climatology_rps(ocat)

    def scores(idx):
        a = cv.acc(em.isel(init_year=idx), oa.isel(init_year=idx))
        ss = 1 - r.isel(init_year=idx).sum("init_year") / rc.isel(init_year=idx).sum("init_year")
        return np.stack([a.transpose("strategy", "init_month", "region").values,
                         ss.transpose("strategy", "init_month", "region").values])

    full = scores(np.arange(ma.sizes["init_year"]))
    i0, i1 = STRATS.index("FOSIR"), STRATS.index("Reanalysis")
    ci = {}
    for sfx, ix in draws.items():
        boot = np.array([scores(i) for i in ix])
        ci[sfx] = interval(boot) + interval(boot[:, :, i0] - boot[:, :, i1])
    rows = []
    for k, name in enumerate(("acc", "rpss")):
        for si, s in enumerate(ma["strategy"].values):
            for mi, m in enumerate(ma["init_month"].values):
                for ri, reg in enumerate(ma["region"].values):
                    row = dict(score=name, strategy=str(s), init_month=int(m), region=str(reg), value=full[k, si, mi, ri])
                    for sfx, (lo, hi, dlo, dhi) in ci.items():
                        row.update({f"p05{sfx}": lo[k, si, mi, ri], f"p95{sfx}": hi[k, si, mi, ri]})
                    if s == "FOSIR":
                        row["diff_fosir_minus_reanalysis"] = full[k, i0, mi, ri] - full[k, i1, mi, ri]
                        for sfx, (lo, hi, dlo, dhi) in ci.items():
                            row.update({f"diff_p05{sfx}": dlo[k, mi, ri], f"diff_p95{sfx}": dhi[k, mi, ri]})
                    rows.append(row)
    return order_columns(pd.DataFrame(rows))


def order_columns(df):
    """The pre-existing columns first, in their old order; the block-bootstrap columns after them."""
    first = [c for c in df.columns if not c.endswith("_block")]
    return df[first + [c for c in df.columns if c.endswith("_block")]]


def nino_full(ma, oa, raw_err, reg_s, reg_sh, n_members, draws):
    """Every forecaster and score of Nino3.4 on the lead and seasonal targets, with paired differences."""
    def keys(m, t):
        return dict(init_month=int(m), target=str(t), kind="season" if t in WINDOWS else "month",
                    season=SEASON.get((int(m), str(t)), ""))
    return full_scores(ma, oa, raw_err, reg_s, reg_sh, n_members, draws, FORECASTERS, PAIRS, keys)


def full_scores(ma, oa, raw_err, reg_s, reg_sh, n_members, draws, forecasters, pairs, keys, rps=None):
    """Every forecaster and score on a ``target`` dimension, with paired differences.

    ``ma`` (strategy, init_month, init_year, member, target) and ``oa`` (init_month, init_year, target)
    CV anomalies; ``raw_err`` (strategy, init_month, init_year, target) raw ensemble mean minus raw
    observation; ``reg_s``/``reg_sh``: cv.cv_regression on S0 and on S0+H0 (same folds, same target
    anomalies). ``forecasters``: the hindcasts, "climatology" and any of "persistence", "M_S", "M_SH", in
    that order. ``keys(init_month, target)``: the identifying columns of a row. ``rps``: optional
    {forecaster: RPS DataArray (init_month, init_year, target)} including "climatology" (the 1/3
    reference), adding rps and rpss = 1 - sum RPS / sum RPS_clim. Returns (scores, differences).
    """
    dims = ("init_month", "target", "init_year")
    o = oa.transpose(*dims).values
    F, V, C, R = [], [], [], []
    for s in STRATS:
        e = ma.sel(strategy=s).transpose(*dims, "member")
        F.append(e.mean("member").values)
        V.append(e.var("member", ddof=1).values)
        C.append(cv.fair_crps(e, oa.transpose(*dims)).transpose(*dims).values)
        R.append(raw_err.sel(strategy=s).transpose(*dims).values)
    ce = reg_s["clim_ens"].transpose(*dims, "clim_member")
    F.append(np.zeros_like(o))
    V.append(ce.var("clim_member", ddof=1).values)
    C.append(cv.fair_crps(ce, oa.transpose(*dims), "clim_member").transpose(*dims).values)
    R.append(np.full_like(o, np.nan))
    gauss = {"persistence": (reg_s["persistence"], reg_s["persistence_sd"]), "M_S": (reg_s["mean"], reg_s["sd"]),
             "M_SH": (reg_sh["mean"], reg_sh["sd"])}
    if tuple(forecasters[:3]) != STRATS + ("climatology",) or not set(forecasters[3:]) <= set(gauss):
        raise ValueError(f"unexpected forecaster list {forecasters}")
    for name in forecasters[3:]:
        mu, sd = (a.transpose(*dims).values for a in gauss[name])
        F.append(mu)
        V.append(sd**2)
        C.append(cv.crps_gaussian(mu, sd, o))
        R.append(np.full_like(o, np.nan))
    F, V, C, R = (np.stack(a) for a in (F, V, C, R))  # (forecaster, init_month, target, year)
    n_clim = float(ce.notnull().sum("clim_member").mean())
    fac = np.array([np.sqrt((n_members + 1) / n_members)] * 2 + [np.sqrt((n_clim + 1) / n_clim)]
                   + [1.0] * (len(forecasters) - 3))
    ic = forecasters.index("climatology")
    score_names = SCORES + (("rps", "rpss") if rps is not None else ())
    P = None if rps is None else np.stack([rps[f].transpose(*dims).values for f in forecasters])

    def scores(idx):
        """idx (B, Y) -> (score, B, forecaster, init_month, target)."""
        f, v, c, r, ob = F[..., idx], V[..., idx], C[..., idx], R[..., idx], o[..., idx]
        extra = []
        if P is not None:
            rp = np.moveaxis(P[..., idx], 3, 0).mean(-1)
            extra = [rp, 1 - rp / rp[:, [ic]]]
        f, v, c, r = (np.moveaxis(a, 3, 0) for a in (f, v, c, r))  # (B, F, M, T, Y)
        ob = np.moveaxis(ob, 2, 0)[:, None]  # (B, 1, M, T, Y)
        err = f - ob
        mse = (err**2).mean(-1)
        with np.errstate(invalid="ignore", divide="ignore"):
            acc = (f * ob).sum(-1) / np.sqrt((f**2).sum(-1) * (ob**2).sum(-1))
        acc[:, ic] = np.nan
        rmse = np.sqrt(mse)
        spread = np.sqrt(v.mean(-1))
        crps = c.mean(-1)
        return np.stack([acc, rmse, 1 - mse / (ob**2).mean(-1), err.mean(-1), r.mean(-1), spread,
                         fac[None, :, None, None] * spread / rmse, crps, 1 - crps / crps[:, [ic]]] + extra)

    full = scores(np.arange(o.shape[-1])[None])[:, 0]
    fi = {k: i for i, k in enumerate(forecasters)}
    ci, dci = {}, {}
    for sfx, ix in draws.items():
        boot = np.concatenate([scores(ix[k:k + 250]) for k in range(0, len(ix), 250)], axis=1)
        ci[sfx] = interval(np.moveaxis(boot, 1, 0))
        dci[sfx] = {pr: interval(np.moveaxis(boot[:, :, fi[pr[0]]] - boot[:, :, fi[pr[1]]], 1, 0)) for pr in pairs}
    months, targets = oa["init_month"].values, oa["target"].values
    rows, drows = [], []
    for k, sc in enumerate(score_names):
        for a, fc in enumerate(forecasters):
            for i, m in enumerate(months):
                for j, t in enumerate(targets):
                    if not np.isfinite(full[k, a, i, j]):
                        continue
                    row = dict(score=sc, forecaster=fc, **keys(m, t), value=full[k, a, i, j])
                    for sfx, (lo, hi) in ci.items():
                        row.update({f"p05{sfx}": lo[k, a, i, j], f"p95{sfx}": hi[k, a, i, j]})
                    rows.append(row)
        for pr in pairs:
            d = full[k, fi[pr[0]]] - full[k, fi[pr[1]]]
            for i, m in enumerate(months):
                for j, t in enumerate(targets):
                    if not np.isfinite(d[i, j]):
                        continue
                    row = dict(score=sc, a=pr[0], b=pr[1], **keys(m, t), value=d[i, j])
                    for sfx in draws:
                        lo, hi = dci[sfx][pr]
                        row.update({f"p05{sfx}": lo[k, i, j], f"p95{sfx}": hi[k, i, j]})
                    drows.append(row)
    return pd.DataFrame(rows), pd.DataFrame(drows)


def main(argv=None):
    args = parse_args(argv)
    raw, cvdir, out = Path(args.raw_dir), Path(args.cv_dir), Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    cfg = es.load_config("cv")
    t0 = time.time()
    model_n, obs_n, model_p, obs_p, wy, pred = load(raw)
    if tuple(model_n["strategy"].values) != STRATS:
        raise ValueError(f"expected strategies {STRATS}, got {model_n['strategy'].values}")
    for name, a in (("model Nino3.4", model_n), ("observed Nino3.4", obs_n), ("model precip", model_p),
                    ("observed precip", obs_p), ("observed predictors S0/H0", pred)):
        if int(a.isnull().sum()):
            raise ValueError(f"{name} has {int(a.isnull().sum())} missing values")
    report = ["# Cross-validated skill (ENSO study)", "",
              f"Raw archive: `{raw}`. Folds: `{cvdir}`. Bootstrap: {args.n_boot} resamples of the evaluated years "
              "(same draws for both strategies and every benchmark); 5-95% intervals. Adjacent years are not "
              f"independent, so these intervals are optimistic; the `_block` columns use a moving-block bootstrap "
              f"of {args.block_length} consecutive start years.", ""]
    ny = model_n.sizes["init_year"]
    draws = {"": cv.iid_bootstrap_indices(ny, args.n_boot, seed=0),
             "_block": cv.block_bootstrap_indices(ny, args.block_length, args.n_boot, seed=0)}
    model_t, obs_t = with_targets(model_n), with_targets(obs_n)
    raw_err = model_t.mean("member") - obs_t
    prov = {"raw_dir": str(raw), "created": time.strftime("%Y-%m-%d %H:%M"), "detrend": str(cfg["detrend"]),
            "tercile_quantiles": str(cfg["tercile_quantiles"]), "quantile_method": cfg["quantile_method"],
            "n_boot": args.n_boot, "block_length": args.block_length}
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
        sn = nino_skill(man, oan.sel(strategy=list(STRATS)), draws)
        sp = precip_skill(map_, oap, prob, ocat, draws)
        sn.to_csv(out / f"skill_nino34_{scheme}.csv", index=False)
        sp.to_csv(out / f"skill_precip_{scheme}.csv", index=False)
        extra = []
        variants = [("", dict(detrend=False, split=None))]
        if args.detrend_sensitivity:
            variants.append(("_detrended", dict(detrend=True, split=None)))
        if args.split_sensitivity is not None:
            variants.append((f"_split{args.split_sensitivity}", dict(detrend=False, split=args.split_sensitivity)))
        for sfx, level in variants:
            full, diff = full_analysis(model_t, obs_t, raw_err, pred, table, level, draws,
                                       out / f"cv_benchmarks_{scheme}{sfx}.nc", attrs)
            full.to_csv(out / f"skill_nino34_full_{scheme}{sfx}.csv", index=False)
            diff.to_csv(out / f"skill_nino34_diff_{scheme}{sfx}.csv", index=False)
            if sfx:
                mad, oad, _ = cv.cv_anomalies(model_n, obs_n, table, **level)
                xr.Dataset({"nino34_anom": mad.assign_attrs(units="degC"), "nino34_obs_anom": oad.assign_attrs(units="degC")},
                           attrs=dict(attrs, detrend=level_desc(level))).to_netcdf(out / f"cv_nino34_{scheme}{sfx}.nc")
                mapd, oapd, _ = cv.cv_anomalies(model_p, obs_p, table, **level)
                probd, ocatd, boundsd = cv.cv_tercile_probabilities(model_p, obs_p, table, tuple(cfg["tercile_quantiles"]),
                                                                    cfg["quantile_method"], **level)
                xr.Dataset({"precip_anom": mapd.assign_attrs(units="mm"), "precip_obs_anom": oapd.assign_attrs(units="mm"),
                            "tercile_prob": probd, "obs_category": ocatd, "tercile_bounds": boundsd.assign_attrs(units="mm"),
                            "winter_year": wy}, attrs=dict(attrs, detrend=level_desc(level))
                           ).to_netcdf(out / f"cv_precip_{scheme}{sfx}.nc")
                precip_skill(mapd, oapd, probd, ocatd, draws).to_csv(out / f"skill_precip_{scheme}{sfx}.csv", index=False)
            extra += full_report(full, diff, scheme + sfx)
            pf, pd_ = precip_full(model_p, obs_p, pred, table, level, cfg, draws,
                                  out / f"cv_benchmarks_precip_{scheme}{sfx}.nc", attrs)
            pf.to_csv(out / f"skill_precip_full_{scheme}{sfx}.csv", index=False)
            pd_.to_csv(out / f"skill_precip_diff_{scheme}{sfx}.csv", index=False)
            extra += precip_report(pf, pd_, scheme + sfx)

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
        report += extra
        print(f"{scheme}: done ({time.time() - t0:.0f} s)", flush=True)
    (out / "cv_skill_report.md").write_text("\n".join(report) + "\n")
    print("\n".join(report))


def level_desc(level):
    if level["detrend"]:
        return "training-fold linear trend"
    if level["split"] is not None:
        return f"training-start mean of the held-out year's regime (split at {level['split']})"
    return "none"


def full_analysis(model_t, obs_t, raw_err, pred, table, level, draws, nc_path, attrs):
    ma, oa, _ = cv.cv_anomalies(model_t, obs_t, table, **level)
    oa1 = oa.sel(strategy="FOSIR", drop=True)
    if not np.allclose(oa1, oa.sel(strategy="Reanalysis", drop=True), equal_nan=True):
        raise ValueError("observed CV anomalies differ between strategies: the folds are not shared")
    reg_s = cv.cv_regression(pred.sel(predictor=["S0"]), obs_t, table, "FOSIR", **level)
    reg_sh = cv.cv_regression(pred, obs_t, table, "FOSIR", **level)
    for r in (reg_s, reg_sh):  # the regressions verify the same anomalies as the hindcasts
        if not np.allclose(r["obs_anom"], oa1.transpose(*r["obs_anom"].dims), atol=1e-10):
            raise ValueError("benchmark target anomalies differ from the hindcast CV anomalies")
    ds = xr.Dataset({"predictors": pred.assign_attrs(units="degC", S0="HadISST Nino3.4, month before the start",
                                                     H0="EN4.2.2 OHC700/(1026*3996*700 m), EqPac_h, month before the start"),
                     "obs_anom": reg_s["obs_anom"],
                     "persistence": reg_s["persistence"], "persistence_sd": reg_s["persistence_sd"],
                     "M_S_mean": reg_s["mean"], "M_S_sd": reg_s["sd"], "M_S_coef": reg_s["coef"].isel(predictor=0, drop=True),
                     "M_SH_mean": reg_sh["mean"], "M_SH_sd": reg_sh["sd"],
                     "M_SH_coef": reg_sh["coef"].rename(predictor="predictor_sh"),
                     "climatology_ensemble": reg_s["clim_ens"]},
                    attrs=dict(attrs, detrend=level_desc(level),
                               processing_level="cross-validated benchmark forecasts (training-only fits)"))
    ds.to_netcdf(nc_path)
    return nino_full(ma.transpose("strategy", "init_month", "init_year", "member", "target"), oa1, raw_err,
                     reg_s, reg_sh, model_t.sizes["member"], draws)


def precip_full(model_p, obs_p, pred, table, level, cfg, draws, nc_path, attrs):
    """Benchmarks and every score of first-winter regional precipitation (see the module docstring)."""
    from scipy.stats import norm
    ma, oa, _ = cv.cv_anomalies(model_p, obs_p, table, **level)
    prob, ocat, bounds = cv.cv_tercile_probabilities(model_p, obs_p, table, tuple(cfg["tercile_quantiles"]),
                                                     cfg["quantile_method"], **level)
    oa1, oc1 = oa.sel(strategy="FOSIR", drop=True), ocat.sel(strategy="FOSIR", drop=True)
    if not (np.allclose(oa1, oa.sel(strategy="Reanalysis", drop=True)) and oc1.equals(ocat.sel(strategy="Reanalysis", drop=True))):
        raise ValueError("observed precipitation anomalies or categories differ between strategies")
    tgt = obs_p.rename(region="target")
    reg_s = cv.cv_regression(pred.sel(predictor=["S0"]), tgt, table, "FOSIR", **level)
    reg_sh = cv.cv_regression(pred, tgt, table, "FOSIR", **level)
    oa1t = oa1.rename(region="target")
    for r in (reg_s, reg_sh):
        if not np.allclose(r["obs_anom"], oa1t.transpose(*r["obs_anom"].dims), atol=1e-8):
            raise ValueError("benchmark precipitation anomalies differ from the hindcast CV anomalies")
    # observed tercile bounds as anomalies of the same fold (raw bounds minus the training mean)
    ob = bounds.sel(source="obs", strategy="FOSIR", drop=True).rename(region="target")
    anomaly_bounds = level["detrend"] or level["split"] is not None  # bounds already relative to the level
    thr = ob if anomaly_bounds else ob - (tgt - oa1t)
    cats = xr.DataArray([-1, 0, 1], dims="category", coords={"category": [-1, 0, 1]})
    ocat_t = oc1.rename(region="target")
    rps, gprob = {}, {}
    for name, r in (("M_S", reg_s), ("M_SH", reg_sh)):
        lo = xr.DataArray(norm.cdf((thr.sel(bound="lower", drop=True) - r["mean"]) / r["sd"]), dims=r["mean"].dims, coords=r["mean"].coords)
        hi = xr.DataArray(norm.cdf((thr.sel(bound="upper", drop=True) - r["mean"]) / r["sd"]), dims=r["mean"].dims, coords=r["mean"].coords)
        pr = xr.concat([lo, hi - lo, 1 - hi], "category").assign_coords(category=cats["category"]).transpose(..., "category")
        gprob[name] = pr
        rps[name] = cv.rps(pr, ocat_t)
    for st in STRATS:
        rps[st] = cv.rps(prob.sel(strategy=st, drop=True).rename(region="target"), ocat_t)
    rps["climatology"] = cv.climatology_rps(ocat_t)
    raw_err = (model_p.mean("member") - obs_p).rename(region="target")
    xr.Dataset({"predictors": pred.assign_attrs(units="degC"), "obs_anom": reg_s["obs_anom"].assign_attrs(units="mm"),
                "M_S_mean": reg_s["mean"], "M_S_sd": reg_s["sd"], "M_S_coef": reg_s["coef"].isel(predictor=0, drop=True),
                "M_SH_mean": reg_sh["mean"], "M_SH_sd": reg_sh["sd"], "M_SH_coef": reg_sh["coef"].rename(predictor="predictor_sh"),
                "M_S_tercile_prob": gprob["M_S"], "M_SH_tercile_prob": gprob["M_SH"],
                "obs_tercile_bounds_anom": thr.assign_attrs(units="mm"), "obs_category": ocat_t,
                "climatology_ensemble": reg_s["clim_ens"]},
               attrs=dict(attrs, target="first-winter DJF regional precipitation total (mm); target = region",
                          detrend=level_desc(level),
                          processing_level="cross-validated benchmark forecasts (training-only fits)")).to_netcdf(nc_path)

    def keys(m, t):
        return dict(init_month=int(m), region=str(t))
    return full_scores(ma.rename(region="target").transpose("strategy", "init_month", "init_year", "member", "target"),
                       oa1t, raw_err, reg_s, reg_sh, model_p.sizes["member"], draws, P_FORECASTERS, P_PAIRS, keys, rps)


def precip_report(full, diff, label):
    out = [f"### First-winter (DJF) precipitation, all forecasters (`{label}`)", "",
           "Value, 5-95% iid interval (), moving-block interval [].", ""]
    for sc in ("rpss", "crpss", "msss", "acc"):
        t = full[full.score == sc].copy()
        t["cell"] = [f"{v:+.2f} ({a:+.2f}, {b:+.2f})" for v, a, b in zip(t.value, t.p05, t.p95)]
        tab = t.pivot_table(index=["init_month", "region"], columns="forecaster", values="cell", aggfunc="first")
        out += [f"#### {sc}", "", es_md(tab[[c for c in P_FORECASTERS if c in tab.columns]].reset_index()), ""]
    d = diff[(diff.score == "crps") & (diff.a == "M_S") & (diff.b == "M_SH")].copy()
    d["Delta-CRPS (mm)"] = [f"{v:+.2f} ({a:+.2f}, {b:+.2f}) [{c:+.2f}, {e:+.2f}]"
                            for v, a, b, c, e in zip(d.value, d.p05, d.p95, d.p05_block, d.p95_block)]
    out += ["#### Delta-CRPS = CRPS(M_S) - CRPS(M_SH) (> 0: H0 adds information)", "",
            es_md(d[["init_month", "region", "Delta-CRPS (mm)"]]), ""]
    return out


def full_report(full, diff, label):
    out = [f"### Nino3.4 first-season targets, all forecasters (`{label}`)", "",
           "Value, 5-95% iid interval (), moving-block interval [].", ""]
    s = full[full.kind == "season"]
    for sc in ("acc", "msss", "crpss", "spread_ratio", "bias_raw"):
        t = s[s.score == sc].copy()
        t["cell"] = [f"{v:+.2f} ({a:+.2f}, {b:+.2f})" for v, a, b in zip(t.value, t.p05, t.p95)]
        tab = t.pivot_table(index=["init_month", "target", "season"], columns="forecaster", values="cell", aggfunc="first")
        tab = tab[[c for c in FORECASTERS if c in tab.columns]]
        out += [f"#### {sc}", "", es_md(tab.reset_index()), ""]
    d = diff[(diff.kind == "season") & (diff.score == "crps")].copy()
    d["cell"] = [f"{v:+.3f} ({a:+.3f}, {b:+.3f}) [{c:+.3f}, {e:+.3f}]"
                 for v, a, b, c, e in zip(d.value, d.p05, d.p95, d.p05_block, d.p95_block)]
    d["pair"] = d.a + " - " + d.b
    tab = d.pivot_table(index="pair", columns=["init_month", "target"], values="cell", aggfunc="first")
    out += ["#### CRPS differences A - B (degC; < 0: A better; M_S - M_SH > 0: H0 adds information)", "",
            es_md(tab.reset_index()), ""]
    return out


def es_md(df):
    cols = [str(c) for c in df.columns]
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    lines += ["| " + " | ".join(str(v) for v in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join(lines)


if __name__ == "__main__":
    sys.exit(main())
