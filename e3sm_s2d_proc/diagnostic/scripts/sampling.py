#!/usr/bin/env python
"""Step 4 of docs/framework.md §12 (Experiment D): is the 16-year four-season BruteForce sample representative
of the 39-year record?

    python sampling.py --obs-root OBS --data-dir DATA --output-dir OUT [--n-draw 5000]

OBS: unified reference archive (EN4 OHC700). DATA: study data root holding catalogue/ (enso_catalogue.py),
cv_skill/ (cv_skill.py) and raw/ (extract_raw.py).

Two comparisons, each against random 16-year subsets of the 39 hindcast years (util/enso_sampling.py):

1. Observed state and outcome, per start month (Feb/May/Aug/Nov, observed set of the catalogue): Nino3.4 at
   issuance (S0, the season centred two months before the start), equatorial 0-700 m temperature the month before
   (H0, EN4 EqPac_h, anomaly from the 1981-2010 mean of that month), phase at issuance, DJF categories, first-winter
   reversals, observed termination lead, share of years before 2000.
2. May/Nov Nino3.4 skill of both systems (cross-validated anomalies of cv_skill.py, primary scheme): ensemble-mean
   ACC and RMSE and fair CRPS by lead on the 39 years, the 16 years and random 16-year subsets; and the
   Reanalysis - FOSIR difference. The 16-year values use the 39-year cross-validated anomalies (the four-season
   folds of step 5 are not involved). The split-1999 anomalies give the sensitivity to the Reanalysis shift.

Outputs: cases.csv, state_representativeness.csv, skill_subset.csv, skill_split1999.csv, event_coverage.csv,
sampling_report.md.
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
from util import enso_sampling as sp  # noqa: E402
from util import enso_study as es  # noqa: E402

RHO_CP_700 = 1026.0 * 3996.0 * 700.0  # OHC700 (J m-2) -> 0-700 m mean temperature (degC), as cv_skill.py
MONTHS = (2, 5, 8, 11)
NLEAD = 24


def observed_cases(data_dir, obs_root, exp, reg, sel_years):
    st = pd.read_csv(data_dir / "catalogue" / "starts_fixed.csv")
    st = st[st.set == "observed"].drop(columns="set").reset_index(drop=True)
    ep = pd.read_csv(data_dir / "catalogue" / "episodes_fixed.csv")
    # H0: EN4 EqPac_h 0-700 m mean temperature, the month before each start
    prev = {(y, m): ((y, m - 1) if m > 1 else (y - 1, 12)) for y, m in zip(st.init_year, st.init_month)}
    pm = sorted(set(prev.values()))
    oh, _ = es.open_obs_months(obs_root, exp, "OHC700", pm)
    mean, _ = es.masked_mean(oh, lonlat=reg["boxes"]["EqPac_h"])
    vals = dict(zip(pm, mean.values / RHO_CP_700))
    st["H0_raw"] = [vals[prev[(y, m)]] for y, m in zip(st.init_year, st.init_month)]
    base = st[(st.init_year >= 1981) & (st.init_year <= 2010)].groupby("init_month")["H0_raw"].mean()
    st["H0"] = st.H0_raw - st.init_month.map(base)
    st["S0"] = st.issuance_value
    st["selected"] = st.init_year.isin(sel_years)
    # episode in progress at issuance and in DJF1 (catalogue episodes, fixed index)
    def episode_at(month):
        if pd.isna(month):
            return np.nan
        q = pd.Period(month, "M")
        hit = ep[(ep.onset.map(lambda s: pd.Period(s, "M")) <= q) & (ep.end.map(lambda s: pd.Period(s, "M")) >= q)]
        return int(hit.event.iloc[0]) if len(hit) else np.nan
    st["event_issuance"] = st.issuance_season.map(episode_at)
    st["event_djf1"] = [episode_at(f"{y + 1}-01") for y in st.init_year]
    return st


def state_stats():
    def frac(col, v):
        return lambda d: float((d[col] == v).mean()) if len(d) else np.nan

    def reversal(d):
        x = d[d.djf1_in_window & d.djf2_in_window & (d.djf1_category != 0) & (d.djf2_category != 0)]
        n = d[d.djf1_in_window & d.djf2_in_window]
        return float((x.djf1_category != x.djf2_category).sum() / len(n)) if len(n) else np.nan

    def first_winter_flip(d):
        x = d[d.phase_issuance != 0]
        return float(((x.djf1_category * x.phase_issuance) < 0).mean()) if len(x) else np.nan

    def term(d):
        x = d[d.established & (d.term_censored == False)]  # noqa: E712
        return float(x.term_lead_window.mean()) if len(x) else np.nan

    return {
        "S0 mean (degC)": lambda d: float(d.S0.mean()),
        "S0 sd (degC)": lambda d: float(d.S0.std(ddof=1)),
        "|S0| mean (degC)": lambda d: float(d.S0.abs().mean()),
        "H0 mean (degC)": lambda d: float(d.H0.mean()),
        "H0 sd (degC)": lambda d: float(d.H0.std(ddof=1)),
        "corr(S0, H0)": lambda d: float(np.corrcoef(d.S0, d.H0)[0, 1]),
        "El Nino at issuance": frac("phase_issuance", 1),
        "La Nina at issuance": frac("phase_issuance", -1),
        "established": lambda d: float(d.established.mean()),
        "DJF1 El Nino": frac("djf1_category", 1),
        "DJF1 La Nina": frac("djf1_category", -1),
        "DJF1 opposite to issuance phase": first_winter_flip,
        "DJF1 -> DJF2 sign reversal": reversal,
        "termination lead (months)": term,
        "years before 2000": lambda d: float((d.init_year < 2000).mean()),
    }


def skill_by_lead(ds, years_sel, n_draw, seed):
    """ACC, RMSE (ensemble mean) and fair CRPS by lead for each strategy and their difference, on all years,
    the selected years and random subsets of the same size."""
    years = ds.init_year.values
    sel = np.isin(years, years_sel)
    idx = sp.random_subsets(len(years), int(sel.sum()), n_draw, seed)
    em = ds.nino34_anom.mean("member")
    crps = cv.fair_crps(ds.nino34_anom, ds.nino34_obs_anom)
    rows = []
    for m in ds.init_month.values:
        for lead in ds.lead.values:
            score = {}
            for s in ds.strategy.values:
                f = em.sel(strategy=s, init_month=m, lead=lead).values
                o = ds.nino34_obs_anom.sel(strategy=s, init_month=m, lead=lead).values
                c = crps.sel(strategy=s, init_month=m, lead=lead).values
                score[s] = (f, o, c)
            for metric in ("ACC", "RMSE", "CRPS"):
                def stat(pos, s):
                    f, o, c = (a[pos] for a in score[s])
                    if metric == "ACC":
                        fa, oa = f - f.mean(-1, keepdims=True), o - o.mean(-1, keepdims=True)
                        return (fa * oa).sum(-1) / np.sqrt((fa ** 2).sum(-1) * (oa ** 2).sum(-1))
                    if metric == "RMSE":
                        return np.sqrt(((f - o) ** 2).mean(-1))
                    return c.mean(-1)
                allpos, selpos = np.arange(len(years)), np.where(sel)[0]
                for s in list(ds.strategy.values) + ["Reanalysis - FOSIR"]:
                    def g(pos):
                        if s == "Reanalysis - FOSIR":
                            return stat(pos, "Reanalysis") - stat(pos, "FOSIR")
                        return stat(pos, s)
                    draws = g(idx)
                    v = float(g(selpos))
                    rank, p = sp.subset_rank(v, draws)
                    rows.append({"init_month": int(m), "lead": int(lead), "metric": metric, "strategy": s,
                                 "full": float(g(allpos)), "selected": v,
                                 "random_p05": np.percentile(draws, 5), "random_p50": np.percentile(draws, 50),
                                 "random_p95": np.percentile(draws, 95), "rank": rank, "p_two_sided": p})
    return pd.DataFrame(rows)


def event_coverage(data_dir, exp, sel_years):
    ev = pd.read_csv(data_dir / "catalogue" / "events_fixed.csv")
    y0, y1 = exp["strategies"]["Reanalysis"]["years"]
    full = [(y, m) for y in range(y0, y1 + 1) for m in (5, 11)]
    sub_mn = [(y, m) for y in sel_years for m in (5, 11)]
    sub_4 = [(y, m) for y in sel_years for m in MONTHS]
    rows = []
    for e in ev.itertuples(index=False):
        cover = {k: sum(sp.window_overlap(e.onset, e.end, y, m, NLEAD) for y, m in starts)
                 for k, starts in (("starts_39_MayNov", full), ("starts_16_MayNov", sub_mn), ("starts_16_4season", sub_4))}
        if cover["starts_39_MayNov"]:
            rows.append({**e._asdict(), **cover})
    return pd.DataFrame(rows)


def fmt(df, cols=None, nd=3):
    d = df.reset_index(drop=True).copy()
    for c in d.columns:
        if d[c].dtype.kind == "f":
            d[c] = d[c].round(nd)
    return es.md(d if cols is None else d[cols])


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--obs-root", required=True)
    p.add_argument("--data-dir", required=True, help="study data root (catalogue/, cv_skill/, raw/)")
    p.add_argument("--output-dir", required=True)
    p.add_argument("--n-draw", type=int, default=5000)
    p.add_argument("--seed", type=int, default=0)
    args = p.parse_args()
    t0 = time.time()
    exp, reg = es.load_config("experiments"), es.load_config("regions")
    data, out = Path(args.data_dir), Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    sel_years = exp["extra_starts"]["Reanalysis"]["years"]

    cases = observed_cases(data, args.obs_root, exp, reg, sel_years)
    cases.to_csv(out / "cases.csv", index=False)
    rep = []
    for m in MONTHS:
        d = cases[cases.init_month == m].reset_index(drop=True)
        r = sp.compare_subset(d, state_stats(), d.selected.values, args.n_draw, args.seed)
        r.insert(0, "init_month", m)
        rep.append(r)
    rep = pd.concat(rep, ignore_index=True)
    rep.to_csv(out / "state_representativeness.csv", index=False)

    ds = xr.open_dataset(data / "cv_skill" / "cv_nino34_primary.nc").load()
    sk = skill_by_lead(ds, sel_years, args.n_draw, args.seed)
    sk.to_csv(out / "skill_subset.csv", index=False)
    dsp = xr.open_dataset(data / "cv_skill" / "cv_nino34_primary_split1999.nc").load()
    sks = skill_by_lead(dsp, sel_years, args.n_draw, args.seed)
    sks.to_csv(out / "skill_split1999.csv", index=False)

    cov = event_coverage(data, exp, sel_years)
    cov.to_csv(out / "event_coverage.csv", index=False)

    # report
    L = ["# Sampling sensitivity (framework step 4, Experiment D)", "",
         f"Selected years ({len(sel_years)}): {', '.join(map(str, sel_years))}. Random subsets: {args.n_draw} draws of "
         f"{len(sel_years)} from the 39 years 1980-2018 (seed {args.seed}). p: two-sided rank p-value.", "",
         "## Observed state and outcome", ""]
    flag = rep[rep.p_two_sided < 0.1]
    L += ["Statistics with p < 0.1:", "", fmt(flag) if len(flag) else "none", "",
          "All statistics:", "", fmt(rep), ""]
    L += ["## Nino3.4 skill, May/Nov, 16 vs 39 years", ""]
    for lab, d in (("primary anomalies", sk), ("split-1999 anomalies", sks)):
        agg = (d[d.lead.between(1, 12)].groupby(["init_month", "metric", "strategy"])
               [["full", "selected", "random_p05", "random_p95", "rank"]].mean().reset_index())
        L += [f"Mean over leads 1-12 ({lab}; rank = mean of the per-lead ranks):", "", fmt(agg), ""]
    L += ["## Event coverage", "",
          f"{len(cov)} catalogue events touch a May/Nov 1980-2018 window; "
          f"{int((cov.starts_16_MayNov > 0).sum())} touch a May/Nov window of the 16 years, "
          f"{int((cov.starts_16_4season > 0).sum())} any four-season window of the 16 years.", "",
          "Events missed by the 16-year four-season sample:", "",
          fmt(cov[cov.starts_16_4season == 0][["event", "phase", "onset", "end", "peak_value", "multi_year"]]), ""]
    (out / "sampling_report.md").write_text("\n".join(L))
    print(f"wrote {out} ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
