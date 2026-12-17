#!/usr/bin/env python
"""Step 8 of docs/framework.md §12: equatorial ocean evolution in every hindcast member from the native MPAS-O monthly
history (timeSeriesStatsMonthly), for notebook 40 (memory retention and coupled evolution).

    # extraction (one Slurm array task per --task; finished member runs are skipped)
    python extract_ocean_evolution.py --raw-root Reanalysis=RAW_BF --raw-root FOSIR=RAW_FOSIRL --ic-root IC \\
        --work-dir WORK --task K --ntasks N [--workers 32]
    # combine
    python extract_ocean_evolution.py ... --work-dir WORK --output-dir OUT --combine

Per member run (strategy, start, member; 24 monthly files), from timeMonthly_avg_activeTracers_temperature,
timeMonthly_avg_layerThickness and timeMonthly_avg_windStressZonal (stress on the ocean, N m-2, positive eastward):
  t_eq     temperature section, mean over 2S-2N in 1-degree longitude bins 120E-80W, levels down to 500 m
  z_eq     layer-centre depth of the same bins and levels (from the monthly mean layer thickness)
  d20_eq   D20 (util/enso_study.isotherm_depth; surfaced isotherm = 0 m), same bins
  taux_eq  zonal wind stress, same bins
  box      D20 (EqPac_W, EqPac_h, EqPac_E), 0-300 and 0-700 m mean temperature (EqPac_h), top-level Nino3.4
Cells are weighted by areaCell; the mesh (latCell, lonCell, areaCell, maxLevelCell) comes from one restart (all runs
share the IcoswISC30E3r5 mesh; the restart and the history agree on nCells, checked).

Outputs (OUT): ocean_evolution.nc with per-member d20_eq, taux_eq and box quantities (strategy, init_month, init_year,
member, lead, ...) and the ensemble-mean t_eq (strategy, init_month, init_year, lead, lon, level); qc_checks.csv,
qc_summary.md. Starts: May/Nov both systems 1980-2018 and Reanalysis Feb/Aug in the 16 selected years (NaN elsewhere).
"""
from __future__ import annotations

import argparse
import glob
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # diagnostic/
sys.path.insert(0, str(Path(__file__).resolve().parent))
from util import enso_study as es  # noqa: E402
from audit_inventory import starts as hindcast_starts  # noqa: E402

EQ_LON = np.arange(120.5, 280.0, 1.0)
EQ_LAT = 2.0
ZMAX = 500.0
BOXES = ["EqPac_W", "EqPac_h", "EqPac_E"]
NMEM = 10


def mesh(ic_root, exp, reg):
    import netCDF4
    sc = exp["strategies"]["Reanalysis"]
    path = Path(ic_root) / exp["ic_layout"]["ocean"].format(ic_set=sc["ic_set"], date="1997-11-01")
    with netCDF4.Dataset(path) as d:
        lat = np.rad2deg(d["latCell"][:].data)
        lon = np.rad2deg(d["lonCell"][:].data) % 360.0
        area = d["areaCell"][:].data
        maxlev = d["maxLevelCell"][:].data
        h0 = d["layerThickness"][0].data
        ncells = d.dimensions["nCells"].size
    idx = np.flatnonzero((np.abs(lat) <= 5.0) & (lon >= 120.0) & (lon <= 280.0))
    n34 = reg["boxes"]["Nino3.4"]
    idx_n34 = np.flatnonzero((lat >= n34[2]) & (lat <= n34[3]) & (lon >= n34[0]) & (lon <= n34[1]))
    zmid0 = np.cumsum(h0[idx], 1) - 0.5 * h0[idx]
    nlev_keep = int((np.nanmedian(np.where(h0[idx] > 0, zmid0, np.nan), axis=0) <= ZMAX).sum())
    return {"lat": lat[idx], "lon": lon[idx], "area": area[idx], "maxlev": maxlev[idx], "idx": idx,
            "idx_n34": idx_n34, "area_n34": area[idx_n34], "ncells": ncells, "nlev_keep": nlev_keep,
            "boxes": {b: reg["boxes"][b] for b in BOXES}}


def bins(lat, lon):
    band = np.abs(lat) <= EQ_LAT
    k = np.floor(lon - 120.0).astype(int)
    return [np.flatnonzero(band & (k == i)) for i in range(len(EQ_LON))]


def one_run(task):
    """All months of one member run -> dict of arrays (lead first)."""
    import netCDF4
    files, msh, nlead = task
    idx, area, maxlev = msh["idx"], msh["area"], msh["maxlev"]
    b = bins(msh["lat"], msh["lon"])
    L = msh["nlev_keep"]
    out = {k: np.full((nlead, len(EQ_LON), L), np.nan) for k in ("t_eq", "z_eq")}
    out.update({k: np.full((nlead, len(EQ_LON)), np.nan) for k in ("d20_eq", "taux_eq")})
    out.update({k: np.full(nlead, np.nan) for k in ["d20_" + x for x in BOXES] + ["tmean_0_300m", "tmean_0_700m",
                                                                                     "sst_nino34"]})
    out["months"] = []
    lo, hi = idx.min(), idx.max() + 1
    for lead, f in enumerate(files[:nlead]):
        with netCDF4.Dataset(f) as d:
            if d.dimensions["nCells"].size != msh["ncells"]:
                raise ValueError(f"{f}: nCells differs from the mesh")
            t = d["timeMonthly_avg_activeTracers_temperature"][0, lo:hi, :].data[idx - lo]
            h = d["timeMonthly_avg_layerThickness"][0, lo:hi, :].data[idx - lo]
            tx = d["timeMonthly_avg_windStressZonal"][0, lo:hi].data[idx - lo]
            sst = d["timeMonthly_avg_activeTracers_temperature"][0, msh["idx_n34"], 0].data
            out["months"].append(str(netCDF4.chartostring(d["xtime_startMonthly"][0]))[:7])
        active = np.arange(t.shape[1])[None, :] < maxlev[:, None]
        h = np.where(active, h, 0.0)
        z = np.cumsum(h, 1) - 0.5 * h
        tt = np.where(active, t, np.nan)
        d20, _, _ = es.isotherm_depth(tt, z, maxlev, 20.0, outcrop_value=0.0)
        for i, sel in enumerate(b):
            if not len(sel):
                continue
            w = area[sel]
            ok = np.isfinite(tt[sel, :L])
            out["t_eq"][lead, i] = np.nansum(tt[sel, :L] * w[:, None], 0) / np.sum(ok * w[:, None], 0)
            out["z_eq"][lead, i] = (z[sel, :L] * w[:, None]).sum(0) / w.sum()
            okd = np.isfinite(d20[sel])
            out["d20_eq"][lead, i] = (d20[sel][okd] * w[okd]).sum() / w[okd].sum() if okd.any() else np.nan
            out["taux_eq"][lead, i] = (tx[sel] * w).sum() / w.sum()
        for name, bx in msh["boxes"].items():
            sel = (msh["lat"] >= bx[2]) & (msh["lat"] <= bx[3]) & (msh["lon"] >= bx[0]) & (msh["lon"] <= bx[1]) \
                & np.isfinite(d20)
            out["d20_" + name][lead] = (d20[sel] * area[sel]).sum() / area[sel].sum()
        bx = msh["boxes"]["EqPac_h"]
        sel = (msh["lat"] >= bx[2]) & (msh["lat"] <= bx[3]) & (msh["lon"] >= bx[0]) & (msh["lon"] <= bx[1])
        for depth in (300.0, 700.0):
            ti, dz = es.column_integral(np.nan_to_num(t), h, maxlev, depth)
            deep = sel & (dz >= depth - 1e-6)
            out[f"tmean_0_{int(depth)}m"][lead] = float((ti[deep] / dz[deep] * area[deep]).sum() / area[deep].sum())
        out["sst_nino34"][lead] = float((sst * msh["area_n34"]).sum() / msh["area_n34"].sum())
    return out


def run_list(exp, raw_roots):
    runs = []
    for s, y, m, nlead in hindcast_starts(exp):
        case = es.case_prefix(exp, s)
        for k in range(NMEM):
            pat = str(Path(raw_roots[s]) / exp["raw_ocean_history_layout"].format(case=case, yyyymm=f"{y}{m:02d}",
                                                                                 member=k))
            runs.append((s, m, y, k, pat, nlead))
    return runs


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--raw-root", action="append", required=True, help="STRATEGY=PATH")
    p.add_argument("--ic-root", required=True, help="restart root (mesh)")
    p.add_argument("--work-dir", required=True, help="per-run outputs (resumable)")
    p.add_argument("--output-dir")
    p.add_argument("--task", type=int, default=0)
    p.add_argument("--ntasks", type=int, default=1)
    p.add_argument("--workers", type=int, default=16)
    p.add_argument("--combine", action="store_true")
    p.add_argument("--limit", type=int, help="test: only the first N runs of this task")
    args = p.parse_args()
    t0 = time.time()
    exp, reg = es.load_config("experiments"), es.load_config("regions")
    raw_roots = dict(r.split("=", 1) for r in args.raw_root)
    work = Path(args.work_dir)
    work.mkdir(parents=True, exist_ok=True)
    runs = run_list(exp, raw_roots)
    msh = mesh(args.ic_root, exp, reg)

    def key(r):
        return f"{r[0]}_{r[2]}{r[1]:02d}_EN{r[3]:02d}"

    if not args.combine:
        mine = [r for i, r in enumerate(runs) if i % args.ntasks == args.task and not (work / f"{key(r)}.npz").exists()]
        if args.limit:
            mine = mine[: args.limit]
        print(f"task {args.task}/{args.ntasks}: {len(mine)} runs to do", flush=True)
        tasks = [(sorted(glob.glob(r[4])), msh, r[5]) for r in mine]
        with ProcessPoolExecutor(args.workers) as pool:
            for n, (r, res) in enumerate(zip(mine, pool.map(one_run, tasks))):
                np.savez(work / f"{key(r)}.npz", **{k: np.asarray(v) for k, v in res.items()})
                if (n + 1) % 10 == 0 or n + 1 == len(mine):
                    print(f"{n + 1}/{len(mine)} runs ({time.time() - t0:.0f} s)", flush=True)
        return 0

    # combine
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    strategies = list(exp["strategies"])
    months, years, nlead, L = [2, 5, 8, 11], list(range(1980, 2019)), 24, msh["nlev_keep"]
    shp = (len(strategies), len(months), len(years), NMEM, nlead)
    per = {k: np.full(shp + (len(EQ_LON),), np.nan, np.float32) for k in ("d20_eq", "taux_eq")}
    scal = {k: np.full(shp, np.nan, np.float32) for k in ["d20_" + x for x in BOXES] + ["tmean_0_300m", "tmean_0_700m",
                                                                                         "sst_nino34"]}
    t_sum = np.zeros(shp[:3] + (nlead, len(EQ_LON), L))
    z_sum = np.zeros_like(t_sum)
    cnt = np.zeros(shp[:3])
    checks, missing, badmonth = [], [], 0
    for r in runs:
        f = work / f"{key(r)}.npz"
        if not f.exists():
            missing.append(key(r))
            continue
        d = np.load(f)
        i = (strategies.index(r[0]), months.index(r[1]), years.index(r[2]))
        exp_months = [f"{es.valid_month(r[2], r[1], l)[0]:04d}-{es.valid_month(r[2], r[1], l)[1]:02d}" for l in range(nlead)]
        if list(d["months"]) != exp_months:
            badmonth += 1
        for k in per:
            per[k][i + (r[3],)] = d[k]
        for k in scal:
            scal[k][i + (r[3],)] = d[k]
        t_sum[i] += d["t_eq"]
        z_sum[i] += d["z_eq"]
        cnt[i] += 1
    with np.errstate(invalid="ignore"):
        t_eq = (t_sum / cnt[..., None, None, None]).astype(np.float32)
        z_eq = (z_sum / cnt[..., None, None, None]).astype(np.float32)
    t_eq[cnt == 0] = np.nan
    z_eq[cnt == 0] = np.nan
    coords = {"strategy": strategies, "init_month": months, "init_year": years,
              "member": [f"EN{k:02d}" for k in range(NMEM)], "lead": np.arange(nlead), "lon": EQ_LON, "level": np.arange(L)}
    m5 = ("strategy", "init_month", "init_year", "member", "lead")
    ds = xr.Dataset({k: (m5 + ("lon",), v, {"units": "m" if k.startswith("d20") else "N m-2"}) for k, v in per.items()},
                    coords=coords)
    for k, v in scal.items():
        ds[k] = (m5, v, {"units": "m" if k.startswith("d20") else "degC"})
    ds["t_eq"] = (("strategy", "init_month", "init_year", "lead", "lon", "level"), t_eq,
                  {"units": "degC", "long_name": "ensemble-mean temperature, 2S-2N"})
    ds["z_eq"] = (("strategy", "init_month", "init_year", "lead", "lon", "level"), z_eq,
                  {"units": "m", "long_name": "ensemble-mean layer-centre depth, 2S-2N"})
    ds["n_members"] = (("strategy", "init_month", "init_year"), cnt.astype(int))
    ds.attrs = {"source": "native MPAS-O timeSeriesStatsMonthly (experiments.yaml raw_ocean_history_layout)",
                "raw_roots": str(raw_roots), "taux": "timeMonthly_avg_windStressZonal: stress on the ocean, positive eastward",
                "d20": "isotherm_depth, surfaced isotherm = 0 m", "created": time.strftime("%Y-%m-%d %H:%M")}
    ds.to_netcdf(out / "ocean_evolution.nc")
    checks.append({"check": "member runs extracted", "status": "PASS" if not missing else "FAIL",
                   "detail": f"{len(runs) - len(missing)}/{len(runs)}" + (f"; missing e.g. {missing[:3]}" if missing else "")})
    checks.append({"check": "file months match the start (24 consecutive)", "status": "PASS" if badmonth == 0 else "FAIL",
                   "detail": f"{badmonth} runs differ"})
    # consistency with the restart-based initial D20 is not expected to be exact (lead 0 is the first monthly mean)
    raw = Path(out).parent / "raw" / "nino34_raw.nc"
    if raw.exists():
        n = xr.open_dataset(raw).nino34
        a = ds.sst_nino34.sel(init_month=[5, 11]).mean("member")
        b = n.mean("member")
        c = float(xr.corr(a, b.sel(init_year=a.init_year)).values)
        checks.append({"check": "top-level Nino3.4 vs post-processed TS Nino3.4 (ensemble means, May/Nov)",
                       "status": "PASS" if c > 0.98 else "FAIL", "detail": f"correlation {c:.4f}"})
    cdf = pd.DataFrame(checks)
    cdf.to_csv(out / "qc_checks.csv", index=False)
    lines = ["# Ocean evolution extraction QC", "", f"levels kept: {L} (median layer centre <= {ZMAX} m)", ""] + \
        [f"- {r.status} {r.check}: {r.detail}" for r in cdf.itertuples()]
    (out / "qc_summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return int((cdf.status == "FAIL").any())


if __name__ == "__main__":
    sys.exit(main())
