"""What is left of the 2012 heat error once the upstream winds are right (``jupyter/hind_heatwave_2012`` notebook 21).

The runs are those of notebook 20 (``util/heatwave_nudging.py``): the 9 June 2012 start of E3SM-DART/DART free, and with
the winds nudged over Asia or the North Pacific, 10 members each. ``METHODS.md`` section 7h.

* Two baselines for every error: ``actual`` (model minus reference) and ``anomaly`` (each against its own climatology).
  They differ by the model's climatological bias, which is not small next to the error that remains.
* Regional means over the study region from the raw output: the atmosphere on ne30pg2 with the regridding weights applied
  to the region mask, the land on its 0.5 degree grid. Fluxes, radiation, cloud and rain are 00Z-24Z means; Tmax is the
  maximum of the day; T700, T850, winds and heights are the 00Z state ending the day, for ERA5 as well.
* References: ERA5; CERES SYN1deg for shortwave and its cloud effect; GPCP for rain; ERA5-Land for root-zone water, only
  as standardized anomalies, because the absolute water of two land models is not comparable.
* The May relation: Tmax on ridge, shortwave (and evaporative fraction or low-level southerly wind), fitted to the
  departures of the May-start members from their configuration-and-start mean on the same calendar days, then applied to
  the nudged runs, which it has not seen. An association, not a causal decomposition.
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import netCDF4 as nc
import numpy as np
import pandas as pd
import xarray as xr

from util.heatwave_case import climatologies, observed_box, region_weights
from util.heatwave_nudging import COLORS, FREE, LABELS
from util.heatwave_pathway import region_mean
from util.heatwave_precursor import eddy, ridge_index
from util.hind_case_io import cached_dataset, cached_table

FLUX = ("FSDS", "FSDSC", "FLDS", "FSNS", "FLNS", "CLDTOT", "SHFLX", "LHFLX", "PRECT", "TREFHT")   # eam.h2, 6-hourly means
STATE = ("TREFHTMX", "T850", "T700", "V850", "OMEGA500")                                         # eam.h1, one per day
MAPS = ("Z500", "T700", "U850", "V850")                                                         # eam.h1, ensemble-mean maps
WITH_CLIM = ("TREFHTMX", "TREFHT", "T850", "T700", "V850", "FSDS", "SHFLX", "LHFLX", "PRECT")   # have an AMIP climatology
OBS_ONLY = ("FSDSC", "OMEGA500")
MAP_BOX = dict(lat=(20.0, 65.0), lon=(200.0, 300.0))
ROOT_LAYERS = 7                                                                                 # ELM layers of 0-83 cm
ELM_DZ_MM = (17.5, 27.6, 45.5, 75.0, 123.6, 203.8, 336.0)


# ----------------------------------------------------------------------
# Model
# ----------------------------------------------------------------------
def _files(job):
    root, name, member, *_ = job
    return Path(root) / name / member / "archive", f"{name}.{member}"


def _read_atm(job):
    """Regional daily means (FLUX, STATE) and the daily fields of MAPS of one member."""
    *_, days, w = job
    p, stem = _files(job)
    n = len(days)
    flux, count, state = np.zeros((len(FLUX), n)), np.zeros(n), np.full((len(STATE), n), np.nan)
    maps = np.full((len(MAPS), n, w.size), np.nan, "f4")
    for i in range(n + 1):
        day = days[0] + pd.Timedelta(days=i)
        with nc.Dataset(p / f"atm/hist/{stem}.eam.h2.{day:%Y-%m-%d}-00000.nc") as d:
            b = nc.num2date(d["time_bnds"][:], d["time"].units, d["time"].calendar)
            for r, (t0, t1) in enumerate(b):
                k = (pd.Timestamp(t0.isoformat()).normalize() - days[0]).days
                if (t1 - t0).total_seconds() == 21600 and 0 <= k < n:
                    count[k] += 1
                    for q, v in enumerate(FLUX):
                        flux[q, k] += d[v][r].data @ w
        if i:
            with nc.Dataset(p / f"atm/hist/{stem}.eam.h1.{day:%Y-%m-%d}-00000.nc") as d:
                b = nc.num2date(d["time_bnds"][-1], d["time"].units, d["time"].calendar)
                if b[0].strftime("%Y-%m-%d") != f"{days[i - 1]:%Y-%m-%d}" or (b[1] - b[0]).days != 1:
                    raise ValueError(f"{stem} {day.date()}: interval {b}")
                state[:, i - 1] = [d[v][0].data @ w for v in STATE]
                for q, v in enumerate(MAPS):
                    maps[q, i - 1] = d[v][0]
    if not (count == 4).all():
        raise ValueError(f"{stem}: 6-hourly records per day {count}")
    return flux / 4, state, maps


def _read_root_zone(job):
    """Regional root-zone water (0-83 cm, kg m-2) of one member, by day."""
    *_, days, region = job
    p, stem = _files(job)
    with nc.Dataset(p / f"lnd/hist/{stem}.elm.h1.{days[0]:%Y-%m-%d}-00000.nc") as d:
        lat, lon = d["lat"][:].data, d["lon"][:].data % 360
        j = np.where((lat > region["lat"][0]) & (lat < region["lat"][1]))[0]
        i = np.where((lon > region["lon"][0]) & (lon < region["lon"][1]))[0]
        sj, si = slice(j[0], j[-1] + 1), slice(i[0], i[-1] + 1)
        w = np.cos(np.deg2rad(lat[sj]))[:, None] * d["landfrac"][sj, si].filled(0)
        b = nc.num2date(d["time_bounds"][:], d["time"].units, d["time"].calendar)
        t = [k for k, (t0, t1) in enumerate(b) if (t1 - t0).total_seconds() == 86400
             and days[0] <= pd.Timestamp(t0.isoformat()) <= days[-1]]
        if len(t) != len(days):
            raise ValueError(f"{stem}: {len(t)} land days, expected {len(days)}")
        h = d["H2OSOI"][t[0]:t[-1] + 1, :ROOT_LAYERS, sj, si]
    w = w * ~np.ma.getmaskarray(h)[0, 0]
    return (h.filled(0) * np.array(ELM_DZ_MM)[None, :, None, None] * w).sum((1, 2, 3)) / w.sum()


def _mask_weights(cfg, lat, lon):
    import util.heatwave_workflow as HW
    return region_weights(HW.region_masks([cfg.region], lat, lon, land_support_dir=cfg.paths.land_support_dir)
                          .isel(region=0, drop=True))


def model_series(case, *, run_root, map_file, runs: dict, members, start: str, end: str, workers: int = 60) -> xr.Dataset:
    """Regional daily series of every member and ensemble-mean daily maps (``map_<variable>``) of every run."""
    from scipy.sparse import csr_matrix
    cfg, days = case.cfg, pd.date_range(start, end)
    with nc.Dataset(map_file) as m:
        ny, nx = (int(n) for n in m["dst_grid_dims"][:][::-1])
        a = csr_matrix((m["S"][:].data, (m["row"][:].data - 1, m["col"][:].data - 1)), shape=(ny * nx, m.dimensions["n_a"].size))
        lat, lon = m["yc_b"][:].data.reshape(ny, nx)[:, 0], m["xc_b"][:].data.reshape(ny, nx)[0]
    w = _mask_weights(cfg, lat, lon).values
    w = a.T @ (w / w.sum()).ravel()
    jobs = [(str(run_root), runs[c], e) for c in runs for e in members]
    with ProcessPoolExecutor(workers) as ex:
        atm = ex.map(_read_atm, [j + (days, w) for j in jobs])
        land = np.array(list(ex.map(_read_root_zone, [j + (days, cfg.region) for j in jobs])))
        atm = list(atm)
    shape, dims = (len(runs), len(members), len(days)), ("config", "member", "time")
    out = {v: (dims, np.array([r[0][q] for r in atm]).reshape(shape)) for q, v in enumerate(FLUX)}
    out.update({v: (dims, np.array([r[1][q] for r in atm]).reshape(shape)) for q, v in enumerate(STATE)})
    out["SM_1M"] = (dims, land.reshape(shape))
    ds = xr.Dataset(out, coords=dict(config=list(runs), member=list(members), time=days.values))
    ds["PRECT"] = ds.PRECT * 86400e3                                   # m s-1 -> mm day-1
    for q, v in enumerate(MAPS):
        f = np.stack([np.mean([atm[i * len(members) + j][2][q] for j in range(len(members))], 0) for i in range(len(runs))])
        g = (a @ f.reshape(-1, f.shape[-1]).T.astype("f8")).T.reshape(len(runs), len(days), ny, nx)
        g = xr.DataArray(g.astype("f4"), dims=("config", "time", "lat", "lon"), coords=dict(lat=lat, lon=lon))
        ds[f"map_{v}"] = g.sel(lat=slice(*MAP_BOX["lat"]), lon=slice(*MAP_BOX["lon"]))
    return ds


# ----------------------------------------------------------------------
# References
# ----------------------------------------------------------------------
def _reference(job):
    cfg, v, start, end, years = job
    p, days, out = cfg.paths, pd.date_range(start, end), {}
    x = observed_box(v, start, end, cfg.map_box, observation_root=p.observation_root)
    out["obs"] = region_mean(x, _mask_weights(cfg, x.lat.values, x.lon.values)).values
    if v in WITH_CLIM:      # over the whole observed period, as the other notebooks, then the days of the runs
        c = climatologies(v, *cfg.obs_period, years, cfg.map_box, observation_root=p.observation_root, amip_root=p.amip_root,
                          amip_cases=cfg.amip_cases, land_support_dir=p.land_support_dir).sel(time=days)
        for k in ("clim_obs", "clim_amip"):
            out[k] = region_mean(c[k], _mask_weights(cfg, c.lat.values, c.lon.values)).values
    return v, out


def _ceres(job):
    root, cfg, year, start, end = job
    with xr.open_dataset(Path(root) / f"CERES_SYN1deg/1x1/daily/CERES_SYN1deg.daily.{year}0501-{year}0831.nc") as d:
        d = d[["FSDS", "FSDSC"]].sel(time=slice(f"{year}{start[4:]}", f"{year}{end[4:]}")).load()
    w = _mask_weights(cfg, d.lat.values, d.lon.values)
    return np.array([region_mean(d[v], w).values for v in ("FSDS", "FSDSC")])


def reference_series(case, *, start: str, end: str, workers: int = 16) -> xr.Dataset:
    """Regional daily references: ``<variable>_obs`` with ``_clim_obs`` and ``_clim_amip`` where they exist, CERES
    (``<variable>_ceres``, ``_clim_ceres``: daily mean of the climatology years), and ERA5's maps."""
    cfg, days = case.cfg, pd.date_range(start, end)
    root = cfg.paths.observation_root
    out = {}
    with ProcessPoolExecutor(workers) as ex:
        ceres = ex.map(_ceres, [(root, cfg, y, start, end) for y in [*case.years, days[0].year]])
        for v, r in ex.map(_reference, [(cfg, v, start, end, case.years) for v in WITH_CLIM + OBS_ONLY]):
            out.update({f"{v}_{k}": ("time", x) for k, x in r.items()})
        ceres = np.stack(list(ceres))
    for q, v in enumerate(("FSDS", "FSDSC")):
        out[f"{v}_ceres"], out[f"{v}_clim_ceres"] = ("time", ceres[-1, q]), ("time", ceres[:-1, q].mean(0))
    ds = xr.Dataset(out, coords=dict(time=days.values))
    for v in MAPS:
        ds[f"map_{v}"] = observed_box(v, start, end, MAP_BOX, observation_root=root).astype("f4")
    return ds


def deficit_datasets(case, *, run_root, map_file, runs, members, start, end, workers: int = 60):
    """(model, reference) cached in the case's data folder. The first call reads about 4000 files: use a compute node."""
    stamp = case.stamp("amip_cases", "clim_years", "exclude_years", "map_box", "region") + f"|deficit1|{start}|{end}"
    m = cached_dataset(case.data_dir / "deficit_model.nc", lambda: model_series(
        case, run_root=run_root, map_file=map_file, runs=runs, members=members, start=start, end=end, workers=workers),
        stamp + f"|{runs}|{list(members)}", force=case.force_inputs)
    r = cached_dataset(case.data_dir / "deficit_reference.nc", lambda: reference_series(case, start=start, end=end), stamp,
                       force=case.force_inputs)
    return m, r


# ----------------------------------------------------------------------
# Errors by phase
# ----------------------------------------------------------------------
def add_derived(m: xr.Dataset, r: xr.Dataset, nudge: xr.Dataset, cfg, land: pd.DataFrame) -> tuple[xr.Dataset, xr.Dataset]:
    """Ridge index, evaporative fraction (%), shortwave cloud effect and standardized root-zone water, on both sides."""
    m, r = m.copy(), r.copy()
    r["ridge_obs"] = ridge_index(cfg, nudge.obs).reset_coords(drop=True)          # already anomalies
    m["ridge"] = ridge_index(cfg, nudge.Z).reset_coords(drop=True).transpose("config", "member", "time")
    r["ridge_shift"] = ridge_index(cfg, nudge.clim_shift).reset_coords(drop=True)  # ERA5 minus model climatology
    ef = lambda lh, sh: 100 * lh / (lh + sh)
    m["EF"] = ef(m.LHFLX, m.SHFLX)
    for k in ("obs", "clim_obs", "clim_amip"):
        r[f"EF_{k}"] = ef(r[f"LHFLX_{k}"], r[f"SHFLX_{k}"])
    m["SWCRE"] = m.FSDS - m.FSDSC
    r["SWCRE_obs"], r["SWCRE_ceres"] = r.FSDS_obs - r.FSDSC_obs, r.FSDS_ceres - r.FSDSC_ceres
    x = land.set_index(pd.DatetimeIndex(land["time"] if "time" in land else land.index)).reindex(m.time.to_index())
    c = {k: xr.DataArray(x[k].to_numpy(float), dims="time", coords=dict(time=m.time)) for k in x if k.endswith("SM_1M")}
    m["SMz"] = (m.SM_1M - c["clim_amip_SM_1M"]) / c["sd_amip_SM_1M"]
    r["SMz_obs"] = (c["obs_SM_1M"] - c["clim_obs_SM_1M"]) / c["sd_obs_SM_1M"]
    return m, r


def _boot(d: np.ndarray, n: int = 4000) -> tuple[float, float]:
    rng = np.random.default_rng(0)
    return tuple(np.percentile(d[rng.integers(0, len(d), (n, len(d)))].mean(1), [5, 95]))


ERRORS = {"TREFHTMX": "Tmax (K)", "T700": "T700 (K)", "ridge": "ridge (m)", "FSDS": "shortwave (W m-2)",
          "FSDS|ceres": "shortwave, CERES (W m-2)", "SWCRE": "cloud effect (W m-2)", "SWCRE|ceres": "cloud effect, CERES (W m-2)",
          "PRECT": "rain (mm/day)", "EF": "evaporative fraction (%)", "SHFLX": "sensible heat (W m-2)",
          "LHFLX": "latent heat (W m-2)", "V850": "V850 (m/s)", "SMz": "root-zone water (SD)"}


def error_table(m: xr.Dataset, r: xr.Dataset, phases: dict) -> pd.DataFrame:
    """Model minus reference by variable, phase, run and baseline, with the 5-95 % range of the member sampling."""
    rows = []
    for key, label in ERRORS.items():
        v, _, src = key.partition("|")
        for base in ("actual", "anomaly"):
            shift = 0.0
            if src:
                if base == "anomaly":
                    continue
                o = r[f"{v}_{src}"]
            elif v == "ridge":
                o = r.ridge_obs + (r.ridge_shift if base == "actual" else 0)
            elif v == "SMz":
                if base == "actual":
                    continue
                o = r.SMz_obs
            else:
                o = r[f"{v}_obs"]
                if base == "anomaly":
                    if f"{v}_clim_amip" not in r:
                        continue
                    shift = r[f"{v}_clim_amip"] - r[f"{v}_clim_obs"]
            e = m[v] - o - shift
            for ph, span in phases.items():
                x = e.sel(time=slice(*span)).mean("time")
                for c in m.config.values:
                    y = x.sel(config=c).values
                    lo, hi = _boot(y)
                    rows.append(dict(variable=key, label=label, baseline=base, phase=ph, run=str(c), error=y.mean(), lo=lo, hi=hi))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------
# The May relation applied to the nudged runs
# ----------------------------------------------------------------------
PREDICTORS = {"ridge": ("ridge",), "ridge + shortwave": ("ridge", "FSDS"), "ridge + shortwave + EF": ("ridge", "FSDS", "EF"),
              "ridge + shortwave + V850": ("ridge", "FSDS", "V850")}
_TERMS = ("ridge", "FSDS", "EF", "V850")


def may_members(case, configs, phases: dict) -> pd.DataFrame:
    """Phase means of Tmax, ridge, shortwave, EF and V850 of every May-start member (saved by notebooks 04-18)."""
    cfg = case.cfg
    o = xr.open_dataset(case.data_dir / "precursor_fields.nc")
    rz = ridge_index(cfg, o.Z.load())
    rows = []
    for c in configs:
        s = {}
        for v in ("TREFHTMX", "FSDS", "LHFLX", "SHFLX", "V850"):
            x = xr.load_dataarray(case.data_dir / f"box_{c}_{cfg.season}_{v}.nc")
            s[v] = region_mean(x, _mask_weights(cfg, x.lat.values, x.lon.values)).transpose("init", "member", "lead")
        for i, init in enumerate(s["FSDS"].init.values):
            t = pd.Timestamp(init) + pd.to_timedelta(s["FSDS"].lead.values - 1, unit="D")
            for ph, span in phases.items():
                k = (t >= span[0]) & (t <= span[1])
                if k.sum() != len(pd.date_range(*span)):
                    raise ValueError(f"{c} {init}: {ph} not covered")
                q = {v: s[v].values[i][:, k].mean(1) for v in s}
                z = rz.sel(config=c, init=init, time=slice(*span)).mean("time").values
                rows.append(pd.DataFrame(dict(config=c, init=str(init)[:10], member=np.arange(len(z)), phase=ph, ridge=z,
                                              TREFHTMX=q["TREFHTMX"], FSDS=q["FSDS"], V850=q["V850"],
                                              EF=100 * q["LHFLX"] / (q["LHFLX"] + q["SHFLX"]))))
    return pd.concat(rows, ignore_index=True)


def may_table(case, configs, phases) -> pd.DataFrame:
    return cached_table(case.data_dir / "deficit_may_members.csv", lambda: may_members(case, configs, phases),
                        case.metrics_stamp + f"|deficit_may1|{list(configs)}|{phases}", force=case.force)


def relation_test(may: pd.DataFrame, m: xr.Dataset, r: xr.Dataset, phases: dict, *, n_boot: int = 2000) -> pd.DataFrame:
    """For each phase and predictor set: the coefficients fitted to the May members, the Tmax gain (nudged minus free) and
    the remaining error (ERA5 minus nudged, both baselines) they imply, and the actual values. ``diff`` is implied minus
    actual, its range from resampling the May groups and members and the 10 nudged members together."""
    rows, rng = [], np.random.default_rng(0)
    for ph, span in phases.items():
        g = may[may.phase == ph].groupby(["config", "init"])
        Y = np.stack([(q[["TREFHTMX", *_TERMS]] - q[["TREFHTMX", *_TERMS]].mean()).to_numpy() for _, q in g])
        x = lambda d: np.stack([d[v].sel(time=slice(*span)).mean("time").values for v in ("TREFHTMX", *_TERMS)], -1)
        N = dict(zip(m.config.values, x(m)))
        mean = lambda n: float(r[n].sel(time=slice(*span)).mean())
        obs = np.array([mean("TREFHTMX_obs"), mean("ridge_obs"), mean("FSDS_obs"), mean("EF_obs"), mean("V850_obs")])
        shift = np.array([mean(f"{v}_clim_obs") - mean(f"{v}_clim_amip") if v != "ridge" else mean("ridge_shift")
                          for v in ("TREFHTMX", *_TERMS)])
        O = {"anomaly": obs - shift, "actual": obs.copy()}                 # what ERA5 would be on the model's scale
        O["anomaly"][1], O["actual"][1] = obs[1], obs[1] + shift[1]
        draws = [(rng.integers(0, len(Y), len(Y)), rng.integers(0, Y.shape[1], (len(Y), Y.shape[1])),
                  rng.integers(0, len(m.member), len(m.member))) for _ in range(n_boot)]
        for name, terms in PREDICTORS.items():
            js = [1 + _TERMS.index(t) for t in terms]
            fit = lambda y: np.linalg.lstsq(y.reshape(-1, y.shape[-1])[:, js], y.reshape(-1, y.shape[-1])[:, 0], rcond=None)[0]
            b = fit(Y)
            r2 = 1 - ((Y[..., 0] - Y[..., js] @ b) ** 2).sum() / (Y[..., 0] ** 2).sum()
            B = [(fit(np.stack([Y[i][k] for i, k in zip(gi, mi)])), ni) for gi, mi, ni in draws]
            for c in m.config.values:
                targets = {} if c == FREE else {"gain": (N[c], N[FREE])}
                for base in O:
                    targets[f"left, {base}"] = (O[base][None].repeat(len(m.member), 0), N[c])
                for what, (p, q) in targets.items():
                    d = p - q
                    bd = [d[ni].mean(0)[js] @ bb - d[ni].mean(0)[0] for bb, ni in B]
                    d = d.mean(0)
                    lo, hi = np.percentile(bd, [5, 95])
                    rows.append(dict(phase=ph, predictors=name, run=str(c), quantity=what, implied=d[js] @ b, actual=d[0],
                                     diff=d[js] @ b - d[0], lo=lo, hi=hi, r2=r2,
                                     **{f"part_{t}": d[j] * k for t, j, k in zip(terms, js, b)},
                                     **{f"coef_{t}": k for t, k in zip(terms, b)}))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------
# Figures
# ----------------------------------------------------------------------
def _daily(ax, t, m, order, band=True):
    for c in order:
        x = m.sel(config=c)
        if band:
            h = 1.645 * x.std("member", ddof=1) / np.sqrt(x.sizes["member"])
            ax.fill_between(t, x.mean("member") - h, x.mean("member") + h, color=COLORS[c], alpha=0.16, lw=0)
        ax.plot(t, x.mean("member"), color=COLORS[c], lw=3.4)


def _dates(ax, t, phases=None):
    import matplotlib.dates as mdates
    ax.set_xlim(t[0], t[-1])
    ax.set_xticks([d for d in t if (d - pd.Timestamp("2012-06-10")).days % 7 == 0])
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%-d %b"))
    for (a, b), col in zip(phases or [], ("#fee8a8", "#fdc9a0", "#fee8a8")):
        ax.axvspan(pd.Timestamp(a) - pd.Timedelta(hours=12), pd.Timestamp(b) + pd.Timedelta(hours=12), color=col, alpha=0.5, lw=0)


def _legend(fig, H, ncol):
    from util.fcst_init_plotting import LEGEND_BOX, fs
    fig.legend([a for a, _ in H], [b for _, b in H], loc="outside lower center", ncol=ncol, fontsize=fs("legend"), **LEGEND_BOX)


def plot_temperature(m, r, table, phases: dict, order=(FREE, "NUDGE_ASIA", "NUDGE_PAC"), figsize=None):
    """Daily Tmax error in both baselines, the daily ridge, and the error by phase."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from util.fcst_init_plotting import fig_size
    fig = plt.figure(figsize=figsize or fig_size(13.0, 9.0), layout="constrained")
    gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 0.01])
    t = m.time.to_index()
    shift = r.TREFHTMX_clim_amip - r.TREFHTMX_clim_obs
    e = m.TREFHTMX - r.TREFHTMX_obs
    lim = (min(float((e - shift).mean("member").min()), -1) - 1, float(e.mean("member").max()) + 1)
    for k, (x, title) in enumerate(((e, "(a) Tmax error, actual temperature"), (e - shift, "(b) Tmax error, anomalies"))):
        ax = fig.add_subplot(gs[0, k])
        _dates(ax, t, phases.values())
        _daily(ax, t, x, order)
        ax.axhline(0, color="k", lw=1.4)
        ax.set(ylim=lim, ylabel="E3SM minus ERA5 (K)")
        ax.set_title(title, loc="left")
    ax = fig.add_subplot(gs[1, 0])
    _dates(ax, t, phases.values())
    _daily(ax, t, m.ridge, order)
    ax.plot(t, r.ridge_obs, color="k", lw=3.4)
    ax.axhline(0, color="k", lw=1.4)
    ax.set(ylabel="Eddy Z500 anomaly (m)")
    ax.set_title("(c) Ridge", loc="left")
    ax = fig.add_subplot(gs[1, 1])
    q = table[table.variable == "TREFHTMX"].set_index(["baseline", "phase", "run"])
    for i, ph in enumerate(phases):
        for j, c in enumerate(order):
            for base, dx, face in (("actual", -0.06, COLORS[c]), ("anomaly", 0.06, "w")):
                z = q.loc[(base, ph, c)]
                xx = i + 0.27 * (j - 1) + dx
                ax.errorbar(xx, z.error, yerr=[[z.error - z.lo], [z.hi - z.error]], fmt="o", ms=13, mfc=face, mec=COLORS[c],
                            mew=2.6, color=COLORS[c], elinewidth=2.4, capsize=0)
    ax.axhline(0, color="k", lw=1.4)
    ax.set_xticks(range(len(phases)))
    ax.set_xticklabels(list(phases))
    ax.set(xlim=(-0.5, len(phases) - 0.5), ylabel="E3SM minus ERA5 (K)")
    ax.set_title("(d) Tmax error by phase", loc="left")
    H = [(Line2D([], [], color=COLORS[c], lw=4), LABELS[c]) for c in order] + [(Line2D([], [], color="k", lw=4), "ERA5")]
    H += [(Line2D([], [], marker="o", ls="", ms=13, color="0.3"), "actual temperature"),
          (Line2D([], [], marker="o", ls="", ms=13, mfc="w", mec="0.3", mew=2.6), "anomalies")]
    _legend(fig, H, 3)
    return fig


def map_errors(m, r, phases: dict) -> xr.Dataset:
    """Phase means of the ensemble-mean error maps; Z500 without its domain mean (the runs' global height offset)."""
    out = []
    for ph, span in phases.items():
        s = dict(time=slice(*span))
        d = xr.Dataset({v: m[f"map_{v}"].sel(**s).mean("time") - r[f"map_{v}"].sel(**s).mean("time") for v in MAPS})
        d["Z500"] = d.Z500.copy(data=eddy(d.Z500.values, d.lat.values))
        out.append(d.reset_coords(drop=True))
    return xr.concat(out, pd.Index(list(phases), name="phase"))


def plot_maps(cfg, err: xr.Dataset, order=(FREE, "NUDGE_ASIA", "NUDGE_PAC"), *, vmax: float = 6.0, figsize=None):
    """T700 error (shading), Z500 error (contours every 20 m, dashed negative) and 850 hPa wind error (arrows)."""
    import cartopy.crs as ccrs
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from util.fcst_init_plotting import fig_size, fs
    pc = ccrs.PlateCarree()
    nr, ncol = len(order), err.sizes["phase"]
    fig, axes = plt.subplots(nr, ncol, figsize=figsize or fig_size(13.5, 10.0), layout="constrained",
                             subplot_kw=dict(projection=ccrs.PlateCarree(central_longitude=250)))
    lev = [x for x in np.arange(-vmax, vmax + 0.1, 1) if x]
    for i, c in enumerate(order):
        for j, ph in enumerate(err.phase.values):
            ax, d = axes[i, j], err.sel(config=c, phase=ph)
            im = ax.contourf(d.lon, d.lat, d.T700, levels=lev, cmap="RdBu_r", extend="both", transform=pc)
            ax.contour(d.lon, d.lat, d.Z500, levels=[x for x in range(-160, 161, 20) if x], colors="k", linewidths=1.5, transform=pc)
            k = 5
            q = ax.quiver(d.lon.values[2::k], d.lat.values[2::k], d.U850.values[2::k, 2::k], d.V850.values[2::k, 2::k],
                          color="#1a7a1a", scale=130, width=0.005, headwidth=4, transform=pc)
            key = q if (i, j) == (0, ncol - 1) else (key if i or j else None)
            ax.coastlines(lw=0.7, color="0.35")
            (s, n), (w, e) = cfg.region["lat"], cfg.region["lon"]
            ax.plot([w, e, e, w, w], [s, s, n, n, s], color="m", lw=3.2, transform=pc)
            ax.set_extent([MAP_BOX["lon"][0], MAP_BOX["lon"][1], MAP_BOX["lat"][0], MAP_BOX["lat"][1]], crs=pc)
            ax.set_aspect("auto")
            ax.grid(False)
            if j == 0:
                ax.set_yticks([30, 45, 60], crs=pc), ax.set_yticklabels(["30N", "45N", "60N"])
            if i == nr - 1:
                ax.set_xticks([220, 250, 280], crs=pc), ax.set_xticklabels(["140W", "110W", "80W"])
            ax.set_title(f"({'abcdefghi'[i * ncol + j]}) {LABELS[c].replace('E3SM, ', '')}, {ph}", loc="left", fontsize=0.85 * fs("title"))
    cb = fig.colorbar(im, ax=axes, orientation="vertical", pad=0.01, aspect=32, shrink=0.85)
    cb.set_ticks(lev)
    cb.ax.set_yticklabels([f"{x:g}" for x in lev])
    cb.set_label("T700 error (K)")
    axes[0, -1].quiverkey(key, 0.86, 1.045, 8, "8 m/s", labelpos="E", fontproperties=dict(size=0.8 * fs("tick")))
    _legend(fig, [(Line2D([], [], color="k", lw=2), "Z500 error > 0 (every 20 m)"), (Line2D([], [], color="k", lw=2, ls="--"), "Z500 error < 0"),
                  (Line2D([], [], color="#1a7a1a", lw=3), "850 hPa wind error"), (Patch(facecolor="none", edgecolor="m", lw=3), "study region")], 4)
    return fig


def plot_processes(m, r, phases: dict, order=(FREE, "NUDGE_ASIA", "NUDGE_PAC"), figsize=None):
    """Regional T700, shortwave, its cloud effect, accumulated rain, root-zone water and evaporative fraction."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from util.fcst_init_plotting import fig_size
    fig, axes = plt.subplots(3, 2, figsize=figsize or fig_size(13.0, 12.5), layout="constrained")
    t, s = m.time.to_index(), lambda x: x.rolling(time=3, center=True, min_periods=1).mean()
    acc = lambda x: x.cumsum("time")
    P = [("(a) T700", s(m.T700), s(r.T700_obs), None, "K"),
         ("(b) Surface shortwave", s(m.FSDS), s(r.FSDS_obs), s(r.FSDS_ceres), "W m$^{-2}$"),
         ("(c) Cloud effect on shortwave", s(m.SWCRE), s(r.SWCRE_obs), s(r.SWCRE_ceres), "W m$^{-2}$"),
         ("(d) Rain since 9 June", acc(m.PRECT), None, acc(r.PRECT_obs), "mm"),
         ("(e) Root-zone water anomaly", m.SMz, r.SMz_obs, None, "standard deviations"),
         ("(f) Evaporative fraction", s(m.EF), s(r.EF_obs), None, "%")]
    for ax, (title, x, o, sat, unit) in zip(axes.flat, P):
        _dates(ax, t, phases.values())
        _daily(ax, t, x, order)
        if o is not None:
            ax.plot(t, o, color="k", lw=3.4)
        if sat is not None:
            ax.plot(t, sat, color="k", lw=3.0, ls=(0, (3, 1.3)))
        ax.set_ylabel(unit)
        ax.set_title(title, loc="left")
    H = [(Line2D([], [], color=COLORS[c], lw=4), LABELS[c]) for c in order]
    H += [(Line2D([], [], color="k", lw=4), "ERA5; ERA5-Land in (e)"), (Line2D([], [], color="k", lw=3, ls=(0, (3, 1.3))), "CERES in (b, c); GPCP in (d)")]
    _legend(fig, H, 3)
    return fig


def plot_relation(rel: pd.DataFrame, phases, *, predictors: str = "ridge + shortwave", figsize=None):
    """Tmax gain and remaining error: parts implied by the May relation (bars) against the simulated values (diamonds).
    The bars on the diamonds are the 5-95 % range of implied minus simulated: outside it, the relation does not account for
    the value."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from util.fcst_init_plotting import fig_size
    fig, axes = plt.subplots(1, 3, figsize=figsize or fig_size(13.5, 5.2), layout="constrained", sharey=True)
    q = rel[rel.predictors == predictors].set_index(["quantity", "phase", "run"])
    terms = [c for c in q if c.startswith("part_") and q[c].notna().any()]
    cols = dict(part_ridge="#5b8ec4", part_FSDS="#f2b134", part_EF="#6aa84f", part_V850="#a64d79")
    names = dict(part_ridge="ridge", part_FSDS="shortwave", part_EF="evaporative fraction", part_V850="southerly wind")
    for ax, (what, title) in zip(axes, (("gain", "(a) Gain: nudged minus free"), ("left, actual", "(b) Left: ERA5 minus nudged, actual"),
                                       ("left, anomaly", "(c) Left: ERA5 minus nudged, anomalies"))):
        for i, ph in enumerate(phases):
            for j, c in enumerate(("NUDGE_ASIA", "NUDGE_PAC")):
                z, xx, up, dn = q.loc[(what, ph, c)], i + 0.4 * (j - 0.5), 0.0, 0.0
                for p in terms:
                    base = up if z[p] >= 0 else dn
                    ax.bar(xx, z[p], 0.32, bottom=base, color=cols[p], edgecolor=COLORS[c], lw=2.5)
                    up, dn = (up + z[p], dn) if z[p] >= 0 else (up, dn + z[p])
                ax.errorbar(xx, z.actual, yerr=[[z.hi - z["diff"]], [z["diff"] - z.lo]], fmt="D", ms=13, color=COLORS[c], mec="k", mew=1.8,
                            ecolor="k", elinewidth=2.4, zorder=5)
        ax.axhline(0, color="k", lw=1.4)
        ax.set_xticks(range(len(phases)))
        ax.set_xticklabels([p.replace("June-1", "June-\n1") for p in phases])
        ax.set_title(title, loc="left", fontsize="medium")
    axes[0].set_ylabel("Tmax (K)")
    H = [(Patch(facecolor=cols[p], edgecolor="0.3"), f"implied by {names[p]}") for p in terms]
    H += [(Line2D([], [], marker="D", ls="", ms=13, color=COLORS[c], mec="k", mew=1.8), f"{LABELS[c]}, simulated") for c in ("NUDGE_ASIA", "NUDGE_PAC")]
    _legend(fig, H, 4)
    return fig
