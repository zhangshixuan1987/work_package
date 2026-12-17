#!/usr/bin/env python
"""Step 3 of docs/framework.md §12: the observed ENSO event catalogue.

    python enso_catalogue.py --obs-root OBS --output-dir OUT [--raw-dir RAW]

OBS: unified reference archive (experiments.yaml observations). RAW: extract_raw.py output, used only to check that
the observed Nino3.4 equals the one the skill drivers use.

Definitions: configs/catalogue.yaml, util/enso_catalogue.py, docs/decisions.md "Event catalogue". Two indices:
`fixed` (primary: HadISST 1.1 Nino3.4 anomaly from the fixed 1981-2010 monthly climatology) and `relative`
(sensitivity: minus the 20S-20N tropical-mean anomaly, rescaled to the Nino3.4 standard deviation of 1981-2010).

For every study start (hindcasts, incl. Feb/Aug, the real-time 2015/2026 starts, and set `observed`: Feb/May/Aug/Nov of every hindcast
year, the reference for the sampling comparison) and index: the phase at issuance
and whether it is established; the observed seasons at leads 1-22 and, for established starts, the lead of the
observed sustained termination inside that window (censored if none fits) and in the full record; the observed
category of DJF Y/Y+1 and DJF Y+1/Y+2 (descriptive anomalies; the skill notebooks use cross-validated anomalies).

Outputs: index_monthly.csv, episodes_<index>.csv, events_<index>.csv, starts_<index>.csv, qc_checks.csv,
catalogue_report.md.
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
from util import enso_catalogue as ec  # noqa: E402
from util import enso_study as es  # noqa: E402
from audit_inventory import starts as hindcast_starts  # noqa: E402

NLEAD = 24


def study_starts(exp):
    rows = [{"set": f"hindcast {s}", "init_year": y, "init_month": m} for s, y, m, _ in hindcast_starts(exp)]
    rt = exp["realtime"]
    rows += [{"set": "realtime", "init_year": y, "init_month": m} for y in rt["years"] for m in rt["init_months"]]
    # every start month in every hindcast year: the observed reference for the sampling comparison (step 4)
    y0, y1 = exp["strategies"]["Reanalysis"]["years"]
    rows += [{"set": "observed", "init_year": y, "init_month": m} for y in range(y0, y1 + 1) for m in (2, 5, 8, 11)]
    return pd.DataFrame(rows).drop_duplicates(["set", "init_year", "init_month"]).reset_index(drop=True)


def category(v, thr):
    return np.nan if np.isnan(v) else (1 if v >= thr else (-1 if v <= -thr else 0))


def start_table(seasons, starts, cfg):
    thr = cfg["threshold"]
    out = []
    for r in starts.itertuples(index=False):
        ph, val, est = ec.issuance_phase(seasons, r.init_year, r.init_month, thr, cfg["established_seasons"])
        p0 = pd.Period(f"{r.init_year}-{r.init_month:02d}", "M")
        win = np.array([seasons.get(p0 + L, np.nan) for L in range(NLEAD)])
        win[0] = win[-1] = np.nan                       # the forecast's own seasons exist at leads 1-22 only
        row = {**r._asdict(), "issuance_season": str(p0 - 2), "issuance_value": round(val, 3), "phase_issuance": ph,
               "established": est, "window_complete": bool((~np.isnan(win[1:-1])).all())}
        if est:
            t, cens = ec.termination(win, ph, thr, cfg["sustain"], first=1)
            row.update(term_lead_window=t, term_censored=cens)
            full = np.array([seasons.get(p0 + L, np.nan) for L in range(1, 121)])
            tf, _ = ec.termination(full, ph, thr, cfg["sustain"])
            row["term_lead_full"] = None if tf is None else tf + 1
        for k, lab in ((0, "djf1"), (1, "djf2")):
            jan = pd.Period(f"{r.init_year + 1 + k}-01", "M")
            lead = (jan - p0).n
            v = seasons.get(jan, np.nan)
            row[f"{lab}_lead"] = lead
            row[f"{lab}_in_window"] = 1 <= lead <= NLEAD - 2
            row[f"{lab}_value"] = round(float(v), 3) if not np.isnan(v) else np.nan
            row[f"{lab}_category"] = category(v, thr)
        out.append(row)
    return pd.DataFrame(out)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--obs-root", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--raw-dir", help="extract_raw.py output (consistency check of the observed Nino3.4)")
    args = p.parse_args()
    cfg, exp, reg = es.load_config("catalogue"), es.load_config("experiments"), es.load_config("regions")
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    per = pd.period_range(cfg["period"][0], cfg["period"][1], freq="M")
    months = [(q.year, q.month) for q in per]
    sst, qsrc = es.open_obs_months(args.obs_root, exp, cfg["product"], months)
    n34, i34 = es.masked_mean(sst, lonlat=reg["boxes"][cfg["box"]])
    trop, itr = es.masked_mean(sst, lonlat=cfg["tropics"])
    n34 = pd.Series(n34.values, index=per)
    trop = pd.Series(trop.values, index=per)
    checks = [{"check": "Nino3.4 box has no missing cells", "status": "PASS" if i34["n_missing"] == 0 else "FAIL",
               "detail": f"{i34['n_cells']} cells"},
              {"check": "no missing months", "status": "PASS" if not n34.isna().any() else "FAIL", "detail": f"{len(per)} months"}]
    if args.raw_dir:
        ob = xr.open_dataset(Path(args.raw_dir) / "obs_reference.nc")
        ref = pd.Series(ob.nino34_obs.values, index=pd.PeriodIndex([f"{y}-{m:02d}" for y, m in
                                                                     zip(ob.obs_year.values, ob.obs_month.values)], freq="M"))
        # extract_raw stores degC; the archive SST is K
        d = float(np.nanmax(np.abs((n34.reindex(ref.index) - 273.15).to_numpy() - ref.to_numpy())))
        checks.append({"check": "Nino3.4 equals extract_raw obs_reference (degC)", "status": "PASS" if d < 1e-4 else "FAIL",
                       "detail": f"max |diff| {d:.2e} (float32 rounding) over {ref.index[0]}-{ref.index[-1]}"})
    anom = ec.monthly_anomaly(n34, cfg["base"])
    tanom = ec.monthly_anomaly(trop, cfg["base"])
    idx = {"fixed": anom, "relative": ec.relative_index(anom, tanom, cfg["base"])}
    table = pd.DataFrame({"month": per.astype(str), "nino34_raw_K": n34.values, "tropics_raw_K": trop.values})
    starts = study_starts(exp)
    lines = [f"# Observed ENSO event catalogue ({time.strftime('%Y-%m-%d')})", "",
             f"HadISST 1.1, {per[0]} to {per[-1]}; base {cfg['base'][0]}-{cfg['base'][1]}; seasons = centred 3-month means; "
             f"phase ±{cfg['threshold']} °C; episode ≥ {cfg['min_seasons']} seasons; multi-year merge gap ≤ {cfg['merge_gap']} "
             f"seasons; established = issuance season + {cfg['established_seasons']} before in the same phase; termination = "
             f"{cfg['sustain']} consecutive seasons below threshold.", ""]
    for name in cfg["indices"]:
        a = idx[name]
        s = ec.seasonal(a)
        table[f"anom_{name}"] = a.values
        table[f"season_{name}"] = s.values
        table[f"phase_{name}"] = ec.phase(s.to_numpy(), cfg["threshold"])
        eps = ec.episodes(s, cfg["threshold"], cfg["min_seasons"])
        eps, events = ec.multiyear_events(eps, cfg["merge_gap"])
        for df in (eps, events):
            for c in ("onset", "end", "peak"):
                if c in df:
                    df[c] = df[c].astype(str)
        eps["peak_value"] = eps.peak_value.round(3)
        events["peak_value"] = events.peak_value.round(3)
        eps.to_csv(out / f"episodes_{name}.csv", index=False)
        events.to_csv(out / f"events_{name}.csv", index=False)
        st = start_table(s, starts, cfg)
        st.to_csv(out / f"starts_{name}.csv", index=False)
        hc = st[st.set.str.startswith("hindcast") & (st.init_year <= 2018)]
        lines += [f"## Index `{name}`", "",
                  f"Episodes: {dict(eps.phase.value_counts())}; events {len(events)} "
                  f"({int(events.multi_year.sum())} multi-year). Episodes with peak in 1980-2020: "
                  f"{int(((eps.peak >= '1980-01') & (eps.peak <= '2020-12')).sum())}.", "",
                  es.md(eps[["phase", "onset", "end", "seasons", "peak", "peak_value", "event", "truncated"]].round(2)), "",
                  "Phase at issuance (hindcast starts; 1 El Niño, 0 neutral, -1 La Niña) and established starts:", "",
                  es.md(hc.groupby(["set", "init_month"]).agg(starts=("init_year", "size"),
                        el_nino=("phase_issuance", lambda x: int((x == 1).sum())),
                        neutral=("phase_issuance", lambda x: int((x == 0).sum())),
                        la_nina=("phase_issuance", lambda x: int((x == -1).sum())),
                        established=("established", "sum"))), "",
                  "Established hindcast starts and the observed termination (lead of the first of the sustained seasons; "
                  "censored = not inside leads 1-22):", "",
                  es.md(hc[hc.established].drop_duplicates(["init_year", "init_month"])[
                      ["init_year", "init_month", "phase_issuance", "issuance_value", "term_lead_window", "term_censored",
                       "term_lead_full"]].sort_values(["init_month", "init_year"]).reset_index(drop=True)), ""]
    table.to_csv(out / "index_monthly.csv", index=False)
    pd.DataFrame(checks).to_csv(out / "qc_checks.csv", index=False)
    # which episodes differ between the indices (by peak season within 3 months)
    ef, er = pd.read_csv(out / "episodes_fixed.csv"), pd.read_csv(out / "episodes_relative.csv")
    def unmatched(a, b):
        pb = pd.PeriodIndex(b.peak, freq="M")
        return a[[not any((abs((pd.Period(x, "M") - q).n) <= 3) and s == t for q, t in zip(pb, b.sign))
                  for x, s in zip(a.peak, a.sign)]]
    lines += ["## Fixed vs relative index", "",
              "Episodes only in `fixed`:", "", es.md(unmatched(ef, er)[["phase", "onset", "end", "peak", "peak_value"]].reset_index(drop=True)), "",
              "Episodes only in `relative`:", "", es.md(unmatched(er, ef)[["phase", "onset", "end", "peak", "peak_value"]].reset_index(drop=True)), "",
              "## QC", "", es.md(pd.DataFrame(checks)), "", f"Source: {qsrc['path'].split(';')[0]} ... ({qsrc['nrecords_used']} months)."]
    (out / "catalogue_report.md").write_text("\n".join(lines) + "\n")
    print(f"wrote {out} ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
