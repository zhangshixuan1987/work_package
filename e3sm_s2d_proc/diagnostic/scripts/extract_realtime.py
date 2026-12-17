#!/usr/bin/env python
"""Raw Nino3.4 and initial ocean state of the real-time forecasts (RTENSO2026; framework Results 5, notebook 50).

Three IC configurations (experiments.yaml realtime: CLIM, OBS, NSIDC), Feb/May/Aug/Nov starts of 2015 and 2026,
10 members, 24 months (the 1 Nov 2026 start: 36). Members are read exactly as extract_raw.py reads the hindcasts
(Nino3.4 = TS where the land fraction at lead 0 < 0.5, regions.yaml box). The ocean state of each date comes from
its restart (shared by the configurations): box heat content / mean temperature (es.ic_ocean_states) and D20
(extract_d20.restart). Observations: HadISST Nino3.4 (primary) and ERSSTv5 Nino3.4 (supplementary, one month
longer) every month from 1979, EN4 OHC700 box means every month. Raw values only.

    python extract_realtime.py --realtime-root /global/cfs/cdirs/e3sm/S2S2D/RTENSO2026/post_process \\
        --realtime-ic-root /global/cfs/cdirs/e3sm/S2S2D/RTENSO2026/initial_conditions \\
        --obs-root /global/cfs/cdirs/e3sm/zhan391/data --hindcast-root /global/cfs/cdirs/e3sm/S2S2D/post_process \\
        --data-dir DATA --output-dir DATA/realtime_raw [--workers 16]

--data-dir (the study data folder) is read for the BruteForce 2015 restart values (raw/, raw_fourseason/, d20/)
to check whether the 2015 real-time ocean state equals the BruteForce one.

Outputs in --output-dir:
  nino34_realtime.nc  nino34 and taux_nino4 (config, year, init_month, member, lead[36]); NaN beyond a start's length
  ic_state.nc         ohc/tmean 0-300/0-700 m and D20 (year, init_month, box), d20_eq (year, init_month, lon)
  obs_monthly.nc      nino34_hadisst, nino34_ersst (obs_time), en4_ohc700 (obs_time, box), 1979-01 onward
  hindcast_taux_nino4.nc  Nino-4 stress of the Reanalysis four-season hindcasts (init_month, init_year, member, lead)
  duplicates.csv      configurations whose members are identical at a start
  qc_checks.csv, qc_summary.md
"""
from __future__ import annotations

import argparse
import copy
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
from extract_d20 import restart as d20_restart, EQ_LON, BOXES as D20_BOXES  # noqa: E402

LAND_MAX = 0.5
IC_BOXES = ["EqPac_h", "EqPac_W", "EqPac_E", "Nino3.4"]
IC_DEPTHS = [300.0, 700.0]


def realtime_exp(exp, config, year, init_month):
    """experiments dict in which ``config`` is a strategy with the real-time layout of this start."""
    rt = exp["realtime"]
    nlead = rt["nlead_extended"].get(f"{year}-{init_month:02d}", rt["nlead"])
    e = copy.deepcopy(exp)
    e["strategies"] = {config: {"case_tag": rt["configurations"][config], "nlead": nlead, "members": rt["members"]}}
    e["hindcast_layout"] = rt["layout"].replace("{length}", f"{nlead // 12}yr")
    return e, nlead


def process_start(task):
    args, exp, var, reg, config, year, init_month = task
    e, nlead = realtime_exp(exp, config, year, init_month)
    nino = np.full((e["realtime"]["members"], nlead), np.nan)
    taux = np.full((e["realtime"]["members"], nlead), np.nan)
    checks, sources = [], []
    for member in range(e["realtime"]["members"]):
        mid = dict(config=config, init=f"{year}-{init_month:02d}", member=f"EN{member:02d}")
        try:
            ts, q1 = es.open_hindcast_member(args.realtime_root, e, var, config, year, init_month, member, "TS")
            lf, q2 = es.open_hindcast_member(args.realtime_root, e, var, config, year, init_month, member, "LANDFRAC")
        except (FileNotFoundError, ValueError) as err:
            checks.append(dict(mid, check="member files readable", status="FAIL", detail=str(err)[:300]))
            continue
        sources += [dict(q, **mid) for q in (q1, q2)]
        n34, info = es.masked_mean(ts, mask=lf.isel(lead=0) < LAND_MAX, lonlat=reg["boxes"]["Nino3.4"])
        if info["n_missing"] or not bool(((n34 > 15) & (n34 < 35)).all()):
            checks.append(dict(mid, check="Nino3.4 complete and within 15-35 degC", status="FAIL",
                               detail=f"{info['n_missing']} NaN, {float(n34.min()):.2f}..{float(n34.max()):.2f}"))
        nino[member] = n34.values
        try:
            tx, q3 = es.open_hindcast_member(args.realtime_root, e, var, config, year, init_month, member, "TAUX")
            sources.append(dict(q3, **mid))
            taux[member] = es.masked_mean(tx, mask=lf.isel(lead=0) < LAND_MAX, lonlat=reg["boxes"]["Nino4"])[0].values
        except (FileNotFoundError, ValueError) as err:
            checks.append(dict(mid, check="TAUX readable", status="FAIL", detail=str(err)[:300]))
    return config, year, init_month, nino, taux, checks, sources


def hindcast_taux(task):
    """Nino-4 zonal stress (stress on the ocean, ocean cells) of one Reanalysis four-season start, all members."""
    args, exp, var, reg, init_month, year = task
    e = dict(exp, strategies={"Reanalysis": dict(exp["strategies"]["Reanalysis"], nlead=24)})
    out = np.full((exp["strategies"]["Reanalysis"]["members"], 24), np.nan)
    for member in range(out.shape[0]):
        try:
            tx, _ = es.open_hindcast_member(args.hindcast_root, e, var, "Reanalysis", year, init_month, member, "TAUX")
            lf, _ = es.open_hindcast_member(args.hindcast_root, e, var, "Reanalysis", year, init_month, member, "LANDFRAC")
        except (FileNotFoundError, ValueError):
            continue
        out[member] = es.masked_mean(tx, mask=lf.isel(lead=0) < LAND_MAX, lonlat=reg["boxes"]["Nino4"])[0].values
    return init_month, year, out


def ic_task(task):
    path, boxes_ic, boxes_d20, year, init_month = task
    st, q = es.ic_ocean_states(path, boxes_ic, IC_DEPTHS)
    _, d20, eq, qd = d20_restart((path, (year, init_month), boxes_d20))
    return year, init_month, st, d20, eq, dict(q, **{f"d20_{k}": v for k, v in qd.items()})


def obs_monthly(args, exp, reg, last):
    months = [(y, m) for y in range(1979, last[0] + 1) for m in range(1, 13) if (y, m) <= last]
    out, info = {}, {}
    for name, field, offset in (("nino34_hadisst", "SST", -273.15), ("nino34_ersst", "SST_ERSST", 0.0)):
        avail = [m for m in months if (Path(args.obs_root) / exp["observations"][field]["layout"]
                                       .format(year=m[0])).is_file()]
        got = []
        for y in sorted({m[0] for m in avail}):     # take every month the file holds
            ym = [m for m in avail if m[0] == y]
            try:
                da, _ = es.open_obs_months(args.obs_root, exp, field, ym)
                got.append((ym, da))
            except ValueError:
                for m in ym:
                    try:
                        got.append(([m], es.open_obs_months(args.obs_root, exp, field, [m])[0]))
                    except ValueError:
                        pass
        vals = {}
        for ym, da in got:
            if float(da.lon.min()) < 0:     # ERSST: -180..180 -> 0..360 as the box definitions
                da = da.assign_coords(lon=da.lon % 360.0).sortby("lon")
            n34, _ = es.masked_mean(da + offset, lonlat=reg["boxes"]["Nino3.4"])
            vals.update(zip(ym, n34.values))
        out[name] = np.array([vals.get(m, np.nan) for m in months])
        info[name] = max(vals)
    ohc = np.full((len(months), len(IC_BOXES)), np.nan)
    for y in range(1979, last[0] + 1):
        ym = [m for m in months if m[0] == y]
        try:
            da, _ = es.open_obs_months(args.obs_root, exp, "OHC700", ym)
        except ValueError:
            ym = [m for m in ym if _has(args, exp, m)]
            if not ym:
                continue
            da, _ = es.open_obs_months(args.obs_root, exp, "OHC700", ym)
        for b, box in enumerate(IC_BOXES):
            mean, _ = es.masked_mean(da, lonlat=reg["boxes"][box])
            for m, v in zip(ym, mean.values):
                ohc[months.index(m), b] = v
    info["en4_ohc700"] = max(m for i, m in enumerate(months) if np.isfinite(ohc[i, 0]))
    ds = xr.Dataset({"nino34_hadisst": ("obs_time", out["nino34_hadisst"], {"units": "degC", "product": "HadISST1.1"}),
                     "nino34_ersst": ("obs_time", out["nino34_ersst"], {"units": "degC", "product": "ERSSTv5"}),
                     "en4_ohc700": (("obs_time", "box"), ohc, {"units": "J m-2", "product": "EN4.2.2",
                                                              "comment": "box mean; T700 = OHC700 / (1026 * 3996 * 700)"})},
                    coords={"obs_year": ("obs_time", [m[0] for m in months]),
                            "obs_month": ("obs_time", [m[1] for m in months]), "box": IC_BOXES})
    return ds, info


def _has(args, exp, m):
    try:
        es.open_obs_months(args.obs_root, exp, "OHC700", [m])
        return True
    except ValueError:
        return False


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--realtime-root", required=True)
    p.add_argument("--realtime-ic-root", required=True)
    p.add_argument("--obs-root", required=True)
    p.add_argument("--hindcast-root", required=True, help="hindcast post-processing root (Reanalysis four-season stress)")
    p.add_argument("--data-dir", required=True, help="study data folder (BruteForce 2015 restart values for the QC)")
    p.add_argument("--output-dir", required=True)
    p.add_argument("--workers", type=int, default=8)
    args = p.parse_args(argv)
    exp, var, reg = (es.load_config(n) for n in ("experiments", "variables", "regions"))
    rt = exp["realtime"]
    configs, years, months = list(rt["configurations"]), rt["years"], rt["init_months"]
    nmax = max([rt["nlead"]] + list(rt["nlead_extended"].values()))
    nmem = rt["members"]
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    checks, sources = [], []

    nino = np.full((len(configs), len(years), len(months), nmem, nmax), np.nan)
    taux = np.full_like(nino, np.nan)
    tasks = [(args, exp, var, reg, c, y, m) for c in configs for y in years for m in months]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for c, y, m, v, tx, ck, src in pool.map(process_start, tasks, chunksize=1):
            nino[configs.index(c), years.index(y), months.index(m), :, :v.shape[1]] = v
            taux[configs.index(c), years.index(y), months.index(m), :, :v.shape[1]] = tx
            checks += ck
            sources += src
    print(f"members read ({time.time() - t0:.0f} s)", flush=True)
    n_ok = int(np.isfinite(nino[..., 0]).sum())
    checks.append(dict(check="members read", status="PASS" if n_ok == nino[..., 0].size else "FAIL",
                       detail=f"{n_ok}/{nino[..., 0].size}"))
    vy = np.array([[[es.valid_month(y, m, ld)[0] for ld in range(nmax)] for m in months] for y in years])
    vm = np.array([[[es.valid_month(y, m, ld)[1] for ld in range(nmax)] for m in months] for y in years])
    nlead = np.array([[rt["nlead_extended"].get(f"{y}-{m:02d}", rt["nlead"]) for m in months] for y in years])
    prov = {"processing_level": "raw values (no anomalies, no drift correction)", "realtime_root": args.realtime_root,
            "realtime_ic_root": args.realtime_ic_root, "obs_root": args.obs_root,
            "created": time.strftime("%Y-%m-%d %H:%M")}
    xr.Dataset({"nino34": (("config", "year", "init_month", "member", "lead"), nino,
                           {"units": "degC", "long_name": "Nino3.4 SST, raw",
                            "comment": f"TS where land fraction (lead 0) < {LAND_MAX}; lead 0 = start month"}),
                "taux_nino4": (("config", "year", "init_month", "member", "lead"), taux,
                               {"units": "N m-2", "long_name": "Nino-4 zonal stress on the ocean (EAM TAUX * -1)",
                                "comment": f"cos(lat) mean over cells with land fraction (lead 0) < {LAND_MAX}"}),
                "nlead": (("year", "init_month"), nlead)},
               coords={"config": configs, "year": years, "init_month": months,
                       "member": [f"EN{k:02d}" for k in range(nmem)], "lead": np.arange(nmax),
                       "valid_year": (("year", "init_month", "lead"), vy),
                       "valid_month": (("year", "init_month", "lead"), vm)},
               attrs=dict(prov, configurations=str(rt["configurations"]))).to_netcdf(out / "nino34_realtime.nc")

    # the same Nino-4 stress for the Reanalysis four-season hindcasts (the balance test of notebook 50)
    fs = exp["extra_starts"]["Reanalysis"]["years"]
    hmon = [2, 5, 8, 11]
    htx = np.full((len(hmon), len(fs), exp["strategies"]["Reanalysis"]["members"], 24), np.nan)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for m, y, v in pool.map(hindcast_taux, [(args, exp, var, reg, m, y) for m in hmon for y in fs], chunksize=1):
            htx[hmon.index(m), fs.index(y)] = v
    n_ok = int(np.isfinite(htx[..., 0]).sum())
    checks.append(dict(check="hindcast four-season TAUX members read", status="PASS" if n_ok == htx[..., 0].size else "FAIL",
                       detail=f"{n_ok}/{htx[..., 0].size}"))
    xr.Dataset({"taux_nino4": (("init_month", "init_year", "member", "lead"), htx,
                               {"units": "N m-2", "long_name": "Nino-4 zonal stress on the ocean (EAM TAUX * -1)"})},
               coords={"init_month": hmon, "init_year": fs, "member": [f"EN{k:02d}" for k in range(htx.shape[2])],
                       "lead": np.arange(24)},
               attrs=dict(prov, hindcast_root=args.hindcast_root, strategy="Reanalysis")).to_netcdf(out / "hindcast_taux_nino4.nc")
    print(f"hindcast stress read ({time.time() - t0:.0f} s)", flush=True)

    # identical members across configurations (Feb 2026 CLIM = OBS is expected)
    rows = []
    for y in years:
        for m in months:
            for i, a in enumerate(configs):
                for b in configs[i + 1:]:
                    x, z = nino[configs.index(a), years.index(y), months.index(m)], nino[configs.index(b), years.index(y), months.index(m)]
                    rows.append(dict(year=y, init_month=m, config_a=a, config_b=b,
                                     max_abs_diff=float(np.nanmax(np.abs(x - z))), identical=bool(np.array_equal(x, z, equal_nan=True))))
    dup = pd.DataFrame(rows)
    dup.to_csv(out / "duplicates.csv", index=False)
    ident = dup[dup.identical]
    checks.append(dict(check="identical configurations (expected: 2026-02 CLIM = OBS only)",
                       status="PASS" if list(zip(ident.year, ident.init_month, ident.config_a, ident.config_b))
                       == [(2026, 2, "CLIM", "OBS")] else "WARN",
                       detail="; ".join(f"{r.year}-{r.init_month:02d} {r.config_a}={r.config_b}" for r in ident.itertuples())))

    # initial ocean state of every date
    boxes_ic = {b: reg["boxes"][b] for b in IC_BOXES}
    boxes_d20 = {b: reg["boxes"][b] for b in D20_BOXES}
    qn = [f"{q}_0_{int(d)}m" for q in ("ohc", "tmean") for d in IC_DEPTHS]
    ic = np.full((len(years), len(months), len(IC_BOXES), len(qn)), np.nan)
    d20 = np.full((len(years), len(months), len(D20_BOXES)), np.nan)
    d20eq = np.full((len(years), len(months), len(EQ_LON)), np.nan)
    tasks = []
    for y in years:
        for m in months:
            date = f"{y}-{m:02d}-01"
            path = Path(args.realtime_ic_root) / rt["ic_layout_ocean"].format(yyyymmdd=f"{y}{m:02d}01", date=date)
            tasks.append((path, boxes_ic, boxes_d20, y, m))
    with ProcessPoolExecutor(max_workers=min(args.workers, len(tasks))) as pool:
        for y, m, st, dv, eq, q in pool.map(ic_task, tasks, chunksize=1):
            i, j = years.index(y), months.index(m)
            ic[i, j] = [[st[b][k] for k in qn] for b in IC_BOXES]
            d20[i, j] = [dv[b] for b in D20_BOXES]
            d20eq[i, j] = eq
            sources.append(dict(q, init=f"{y}-{m:02d}", kind="ic"))
    print(f"restarts read ({time.time() - t0:.0f} s)", flush=True)
    icds = xr.Dataset({k: (("year", "init_month", "box"), ic[..., n], {"units": "J m-2" if k.startswith("ohc") else "degC"})
                       for n, k in enumerate(qn)},
                      coords={"year": years, "init_month": months, "box": IC_BOXES})
    icds["d20"] = xr.DataArray(d20, dims=("year", "init_month", "d20_box"),
                               coords={"d20_box": D20_BOXES}, attrs={"units": "m", "definition": "extract_d20.py"})
    icds["d20_eq"] = xr.DataArray(d20eq, dims=("year", "init_month", "lon"), coords={"lon": EQ_LON},
                                  attrs={"units": "m", "comment": "2S-2N, 1-degree bins"})
    icds.attrs = dict(prov, source="MPAS-O restart at 00Z of the start date (experiments.yaml realtime ic_layout_ocean)")
    icds.to_netcdf(out / "ic_state.nc")
    checks.append(dict(check="restart state for every date", status="PASS" if np.isfinite(ic).all() and np.isfinite(d20).all()
                       else "FAIL", detail=f"{int(np.isfinite(ic[..., 0, 0]).sum())}/{len(tasks)} dates"))

    # 2015 real-time ocean state vs the BruteForce 2015 restart
    data = Path(args.data_dir)
    bf = xr.open_dataset(data / "d20" / "d20_ic.nc").d20.sel(strategy="Reanalysis", init_year=2015)
    raw = xr.open_dataset(data / "raw" / "ic_ocean_state.nc")
    rfs = xr.open_dataset(data / "raw_fourseason" / "ic_ocean_state.nc")
    for m in months:
        a = icds.d20.sel(year=2015, init_month=m).values
        b = bf.sel(init_month=m).values
        t_rt = float(icds.tmean_0_700m.sel(year=2015, init_month=m, box="EqPac_h"))
        src = raw.sel(strategy="Reanalysis", init_month=m) if m in raw.init_month.values else rfs.sel(init_month=m)
        t_bf = float(src.tmean_0_700m.sel(init_year=2015, box="EqPac_h"))
        same = np.allclose(a, b, atol=1e-6) and abs(t_rt - t_bf) < 1e-6
        checks.append(dict(check=f"2015-{m:02d} real-time ocean state vs BruteForce 2015 restart", status="INFO",
                           detail=("identical" if same else "differs") +
                           f": D20 W/h/E {np.round(a, 1).tolist()} vs {np.round(b, 1).tolist()} m; "
                           f"T700 EqPac_h {t_rt:.3f} vs {t_bf:.3f} degC"))

    last = max((int(y), int(m)) for y, m in zip(vy.ravel(), vm.ravel()))
    obs, info = obs_monthly(args, exp, reg, min(last, tuple(map(int, time.strftime("%Y %m").split()))))
    obs.attrs = prov
    obs.to_netcdf(out / "obs_monthly.nc")
    checks.append(dict(check="observations: last month on disk", status="INFO",
                       detail=", ".join(f"{k} {v[0]}-{v[1]:02d}" for k, v in info.items())))
    both = obs.nino34_hadisst.notnull() & obs.nino34_ersst.notnull()
    r = float(np.corrcoef(obs.nino34_hadisst[both], obs.nino34_ersst[both])[0, 1])
    checks.append(dict(check="HadISST vs ERSSTv5 Nino3.4 (common months, raw)", status="PASS" if r > 0.95 else "FAIL",
                       detail=f"r = {r:.3f}, mean difference {float((obs.nino34_ersst - obs.nino34_hadisst)[both].mean()):+.2f} degC"))

    qc = pd.DataFrame(checks)
    qc.to_csv(out / "qc_checks.csv", index=False)
    pd.DataFrame(sources).to_csv(out / "qc_sources.csv", index=False)
    lines = ["# Real-time extraction QC", ""] + [f"- {r.status} {r.check}: {r.detail}" for r in qc.itertuples()
                                                  if "member" not in qc.columns or pd.isna(getattr(r, "member", np.nan))]
    lines += ["", f"_runtime {time.time() - t0:.0f} s_"]
    (out / "qc_summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
