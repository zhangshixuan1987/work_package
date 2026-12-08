#!/usr/bin/env python
"""ENSO study pilot: raw Nino3.4, first-winter U.S. precipitation, initial ocean state, QC report.

Validates data handling on a small subset (configs/enso_study/pilot.yaml): one start year, May and
Nov starts, FOSIR and Reanalysis, two members. No anomalies, no drift correction, no skill.

    python run_pilot.py --hindcast-root /global/cfs/cdirs/e3sm/S2S2D/post_process \\
        --ic-root /global/cfs/cdirs/e3sm/zhan391/v3.LR.S2D.ENSINT \\
        --obs-root /global/cfs/cdirs/e3sm/zhan391/data \\
        --output-dir /pscratch/sd/z/zhan391/run_logs/enso_study_pilot \\
        [--index-cache-root /global/cfs/cdirs/e3sm/S2S2D/s2d_diag]

Outputs in --output-dir: nino34_raw.nc, first_winter_precip.nc, initial_ocean_state.nc,
qc_sources.csv (one row per file read), qc_checks.csv (one row per check) and qc_summary.md.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # diagnostic/
from util import enso_study as es  # noqa: E402


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--hindcast-root", required=True, help="root of the post-processed hindcast case folders")
    p.add_argument("--ic-root", required=True, help="root of the initial-condition sets (v3.LR.S2D.ENSINT)")
    p.add_argument("--obs-root", required=True, help="reference observation archive")
    p.add_argument("--output-dir", required=True, help="where the pilot products and QC report go")
    p.add_argument("--index-cache-root", help="s2d_diag root; cross-check Nino3.4 against ESP-Lab's caches")
    p.add_argument("--config", default="pilot", help="pilot configuration name in configs/enso_study")
    return p.parse_args(argv)


class Checks:
    def __init__(self):
        self.rows = []

    def add(self, name, ok, detail="", **keys):
        self.rows.append({"check": name, "status": "PASS" if ok else "FAIL", "detail": detail, **keys})
        return ok

    def info(self, name, detail, **keys):
        self.rows.append({"check": name, "status": "INFO", "detail": detail, **keys})


def main(argv=None):
    args = parse_args(argv)
    exp, var, reg, pilot = (es.load_config(n) for n in ("experiments", "variables", "regions", args.config))
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    year, inits, strategies, members = pilot["year"], pilot["init_months"], pilot["strategies"], pilot["members"]
    nino_box = reg["boxes"]["Nino3.4"]
    checks, sources = Checks(), []

    nino, precip, ocean = {}, {}, {}
    masks = None
    for strategy in strategies:
        cfg = exp["strategies"][strategy]
        for init in inits:
            key = (strategy, init)
            nlead = cfg["nlead"]
            winter = es.season_leads(init, pilot["winter_months"])
            for member in members:
                ids = dict(strategy=strategy, init=f"{year}-{init:02d}", member=f"EN{member:02d}")
                ts, q = es.open_hindcast_member(args.hindcast_root, exp, var, strategy, year, init, member, "TS")
                sources.append(q)
                lf, q = es.open_hindcast_member(args.hindcast_root, exp, var, strategy, year, init, member, "LANDFRAC")
                sources.append(q)
                pr, q = es.open_hindcast_member(args.hindcast_root, exp, var, strategy, year, init, member, "PRECT")
                sources.append(q)
                calendar = q["calendar"]
                checks.add("model calendar is noleap", calendar == "noleap", calendar, **ids)

                # Raw Nino3.4: TS (degC) over cells with model land fraction below the threshold.
                ocean_cells = lf.isel(lead=0) < pilot["land_fraction_max"]
                n34, info = es.masked_mean(ts, mask=ocean_cells, lonlat=nino_box)
                checks.add("Nino3.4 box has no missing cells", info["n_missing"] == 0,
                           f"{info['n_cells']} ocean cells, {info['n_missing']} with NaN", **ids)
                checks.add("Nino3.4 within 20-33 degC", bool(((n34 > 20) & (n34 < 33)).all()),
                           f"{float(n34.min()):.2f} to {float(n34.max()):.2f}", **ids)
                nino[(strategy, init, member)] = n34

                # First-winter precipitation totals (mm) by region.
                if masks is None:
                    masks = es.us_region_weights(pr["lat"].values, pr["lon"].values, reg["us_regions"], reg["conus"])
                    for r in masks["region"].values:
                        f = masks["fraction"].sel(region=r)
                        checks.info("region size", f"{int((f > 0).sum())} cells, {float(masks['weight'].sel(region=r).sum()) / 1e6:.0f} km2",
                                    region=str(r))
                wpr = pr.isel(lead=list(winter))
                vy, vm = wpr["valid_year"].values.tolist(), wpr["valid_month"].values.tolist()
                checks.add("first-winter months are DJF", vm == list(pilot["winter_months"]),
                           f"leads {list(winter)} -> {list(zip(vy, vm))}", **ids)
                tot = es.season_total(wpr, vy, vm, calendar)
                vals = []
                for r in masks["region"].values:
                    v, info = es.region_mean(tot, masks["weight"].sel(region=r, drop=True))
                    if info["n_missing"]:
                        checks.add("region has no missing cells", False, f"{info['n_missing']} NaN", region=str(r), **ids)
                    vals.append(float(v))
                precip[(strategy, init, member)] = (vals, winter, vy, vm)

            # Initial ocean state: one IC file per start, shared by the members.
            date = f"{year}-{init:02d}-01"
            path = Path(args.ic_root) / exp["ic_layout"]["ocean"].format(ic_set=cfg["ic_set"], date=date)
            state, q = es.ic_ocean_state(path, reg["boxes"][pilot["ic_box"]], pilot["ic_depths"])
            q.update(strategy=strategy, init=f"{year}-{init:02d}")
            sources.append(q)
            checks.info("IC cells shallower than the integration depth (excluded from the box mean)",
                        f"{q['shallow_cells']} of {q['n_cells']} cells", strategy=strategy, init=f"{year}-{init:02d}")
            checks.add("IC box has cells at every depth", q["n_cells"] > 0 and all(
                int(x.split(":")[1]) < q["n_cells"] for x in q["shallow_cells"].split(";")), q["shallow_cells"],
                strategy=strategy, init=f"{year}-{init:02d}")
            ohc_lead0 = []
            for member in members:
                ohc, q = es.open_hindcast_member(args.hindcast_root, exp, var, strategy, year, init, member, "OHC700")
                sources.append(q)
                m, _ = es.masked_mean(ohc.isel(lead=0), lonlat=reg["boxes"][pilot["ic_box"]])
                ohc_lead0.append(float(m))
            state["ohc700_lead0_monthly_mean_members"] = ohc_lead0
            ocean[key] = state
            # Information only: lead 0 is the first forecast-month mean, not the initial state, and
            # MPAS's OHC700 diagnostic may integrate T in K (a constant offset at fixed depth).
            rho_cp_d = q_rho_cp(sources) * 700.0
            checks.info("first-month OHC700 vs IC (not an initial state)",
                        "IC 0-700 m mean T %.2f degC; lead-0 OHC700/(rho0 cp 700 m) = %s (K if MPAS uses K)"
                        % (state["tmean_0_700m"], ", ".join("%.2f" % (v / rho_cp_d) for v in ohc_lead0)),
                        strategy=strategy, init=f"{year}-{init:02d}")

    # Observations at the valid months of each start.
    obs_nino, obs_precip = {}, {}
    for init in inits:
        nlead = exp["strategies"][strategies[0]]["nlead"]
        months = [es.valid_month(year, init, lead) for lead in range(nlead)]
        sst, q = es.open_obs_months(args.obs_root, exp, "SST", months)
        q["init"] = f"{year}-{init:02d}"
        sources.append(q)
        sst_c = sst - 273.15
        n34, info = es.masked_mean(sst_c, lonlat=nino_box)
        checks.add("observed Nino3.4 box has no missing cells", info["n_missing"] == 0,
                   f"{info['n_cells']} cells", init=f"{year}-{init:02d}")
        obs_nino[init] = n34.values
        winter = es.season_leads(init, pilot["winter_months"])
        wmonths = [months[lead] for lead in winter]
        gp, q = es.open_obs_months(args.obs_root, exp, "PRECT", wmonths)
        q["init"] = f"{year}-{init:02d}"
        sources.append(q)
        tot = es.season_total(gp, [m[0] for m in wmonths], [m[1] for m in wmonths], q["calendar"])
        vals = []
        for r in masks["region"].values:
            v, info = es.region_mean(tot, masks["weight"].sel(region=r, drop=True))
            checks.add("observed region has no missing cells", info["n_missing"] == 0,
                       f"{info['n_missing']} NaN", region=str(r), init=f"{year}-{init:02d}")
            vals.append(float(v))
        obs_precip[init] = vals

    # Optional cross-check with ESP-Lab's raw Nino3.4 caches (matched by valid month).
    if args.index_cache_root:
        cross_check(args.index_cache_root, exp, year, nino, checks)

    write_outputs(out_dir, year, strategies, inits, members, nino, precip, ocean, obs_nino, obs_precip, masks, exp)
    pd.DataFrame(sources).to_csv(out_dir / "qc_sources.csv", index=False)
    cdf = pd.DataFrame(checks.rows)
    cdf.to_csv(out_dir / "qc_checks.csv", index=False)
    write_summary(out_dir, cdf, sources, pilot)
    nfail = int((cdf.status == "FAIL").sum())
    print(f"{len(cdf)} checks, {nfail} failed; outputs in {out_dir}")
    return 1 if nfail else 0


def q_rho_cp(sources):
    ic = [s for s in sources if s.get("kind") == "ic"][-1]
    return ic["rho0"] * ic["cp"]


def cross_check(root, exp, year, nino, checks):
    for (strategy, init, member), n34 in nino.items():
        tag = exp["strategies"][strategy]["esp_lab_cache_tag"]
        path = Path(root) / exp["esp_lab_nino34_cache"].format(tag=tag, init_month=init)
        ids = dict(strategy=strategy, init=f"{year}-{init:02d}", member=f"EN{member:02d}")
        if not path.is_file():
            checks.add("ESP-Lab cache present", False, str(path), **ids)
            continue
        with xr.open_dataset(path, decode_times=es.TIME_CODER) as ds:
            y = f"{year}{init:02d}0100"
            if y not in ds["Y"].values:
                checks.add("ESP-Lab cache has the start", False, y, **ids)
                continue
            c = ds["sst"].sel(Y=y, M=f"EN{member:02d}").load()
            t = ds["time"].sel(Y=y).values
        cache = {(int(v.year), int(v.month)): float(x) for v, x in zip(t, c.values)}
        ours = {(int(a), int(b)): float(x) for a, b, x in zip(n34["valid_year"].values, n34["valid_month"].values, n34.values)}
        common = sorted(set(cache) & set(ours))
        diff = max(abs(cache[m] - ours[m]) for m in common)
        checks.add("Nino3.4 matches ESP-Lab cache (by valid month)", diff < 0.02 and len(common) == len(ours),
                   f"{len(common)} common months, max |diff| {diff:.4f} degC (ESP-Lab: Natural Earth land mask)", **ids)


def write_outputs(out_dir, year, strategies, inits, members, nino, precip, ocean, obs_nino, obs_precip, masks, exp):
    nlead = exp["strategies"][strategies[0]]["nlead"]
    lead = np.arange(nlead)
    vy = np.array([[es.valid_month(year, i, l)[0] for l in lead] for i in inits])
    vm = np.array([[es.valid_month(year, i, l)[1] for l in lead] for i in inits])
    arr = np.full((len(strategies), len(inits), len(members), nlead), np.nan)
    for (s, i, m), v in nino.items():
        arr[strategies.index(s), inits.index(i), members.index(m)] = v.values
    obs = np.full((len(inits), nlead), np.nan)
    for i, v in obs_nino.items():
        obs[inits.index(i), : len(v)] = v
    coords = {"strategy": strategies, "init_month": inits, "member": [f"EN{m:02d}" for m in members], "lead": lead,
              "valid_year": (("init_month", "lead"), vy), "valid_month": (("init_month", "lead"), vm)}
    xr.Dataset(
        {"nino34": (("strategy", "init_month", "member", "lead"), arr,
                    {"units": "degC", "long_name": "Nino3.4 SST, raw (not an anomaly)",
                     "comment": "model TS where land fraction < 0.5; lead 0 = start month"}),
         "nino34_obs": (("init_month", "lead"), obs,
                        {"units": "degC", "long_name": "observed Nino3.4 SST (HadISST 1.1), raw"})},
        coords=coords, attrs={"init_year": year, "processing_level": "index (raw values)"},
    ).to_netcdf(out_dir / "nino34_raw.nc")

    regions = [str(r) for r in masks["region"].values]
    pa = np.full((len(strategies), len(inits), len(members), len(regions)), np.nan)
    for (s, i, m), (vals, *_rest) in precip.items():
        pa[strategies.index(s), inits.index(i), members.index(m)] = vals
    po = np.array([obs_precip[i] for i in inits])
    wl = np.array([list(precip[(strategies[0], i, members[0])][1]) for i in inits])
    xr.Dataset(
        {"precip_total": (("strategy", "init_month", "member", "region"), pa,
                          {"units": "mm", "long_name": "first-winter (DJF) precipitation total, raw"}),
         "precip_total_obs": (("init_month", "region"), po, {"units": "mm", "long_name": "GPCP v2.3 DJF total"}),
         "winter_leads": (("init_month", "season_month"), wl), "region_weight": masks["weight"]},
        coords={"strategy": strategies, "init_month": inits, "member": [f"EN{m:02d}" for m in members],
                "region": regions, "season_month": [12, 1, 2]},
        attrs={"init_year": year, "regions": "NOAA/NCEI U.S. climate regions, fractional-overlap area weights; CONUS from the 48-state union; state membership: " + es.load_config("regions")["us_regions_source"]["membership_status"],
               "processing_level": "regional totals (raw values)"},
    ).to_netcdf(out_dir / "first_winter_precip.nc")

    keys = [k for k in next(iter(ocean.values())) if not k.startswith("ohc700_lead0")]
    ds = xr.Dataset({k: (("strategy", "init_month"), np.array([[ocean[(s, i)][k] for i in inits] for s in strategies]))
                     for k in keys}, coords={"strategy": strategies, "init_month": inits})
    for k in keys:
        ds[k].attrs["units"] = "J/m2" if k.startswith("ohc") else "degC"
    ds.attrs.update(init_year=year, box="EqPac_h 120E-80W, 5S-5N", source="MPAS-O restart (initial state; shared by members)",
                    processing_level="initial state (native grid, raw)")
    ds.to_netcdf(out_dir / "initial_ocean_state.nc")


def md_table(df):
    df = df.fillna("").astype(str)
    rows = ["| " + " | ".join(df.columns) + " |", "|" + "---|" * len(df.columns)]
    rows += ["| " + " | ".join(r) + " |" for r in df.values.tolist()]
    return "\n".join(rows)


def write_summary(out_dir, cdf, sources, pilot):
    fails = cdf[cdf.status == "FAIL"]
    lines = [f"# ENSO study pilot QC ({pilot['year']}, starts {pilot['init_months']}, "
             f"{pilot['strategies']}, members {pilot['members']})", "",
             f"- Files read: {len(sources)}; checks: {(cdf.status != 'INFO').sum()}, failed: {len(fails)}", ""]
    lines += ["## Checks", "", md_table(cdf.groupby(["check", "status"]).size().rename("n").reset_index()), ""]
    if len(fails):
        lines += ["## Failures", "", md_table(fails), ""]
    info = cdf[cdf.status == "INFO"]
    lines += ["## Information", "", md_table(info), ""]
    (out_dir / "qc_summary.md").write_text("\n".join(lines))


if __name__ == "__main__":
    sys.exit(main())
