"""Regional wind nudging of the 9 June 2012 hindcast (``jupyter/hind_heatwave_2012`` notebook 20).

Question (``METHODS.md`` section 7g): do the central U.S. ridge and heat return when the winds are held to ERA5 in one
upstream region only, the North Pacific or South and East Asia?

* Runs: the same members, initial states, SST and executable; free, and with U and V relaxed to ERA5 (6 h, about
  50-850 hPa) inside one window from 9 June on. North America is free in all of them.
* Fields: raw daily history files (``eam.h1``, ne30pg2), one file per day, regridded to 1 x 1 degree. Z500 is the 00Z
  state ending the day, Tmax the maximum of the day.
* Measures are those of notebook 18: eddy Z500 (anomaly minus its mean over ``precursor_box``), its mean over the ridge
  box (``heatwave_precursor.ridge_index``) and over the upstream trough box (``heatwave_persistence.UP_BOX``), and the
  regional Tmax anomaly. Anomalies: model minus the free-running AMIP climatology, ERA5 minus its own.
* Nudged minus free is paired by member; intervals resample the pairs.
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import netCDF4 as nc
import numpy as np
import pandas as pd
import xarray as xr

from util.heatwave_case import climatologies, observed_box, region_mean, region_weights
from util.heatwave_persistence import UP_BOX, box_series, trough_test
from util.heatwave_precursor import _coarse_coords, _coarsen, eddy, ridge_days, ridge_index
from util.hind_case_io import cached_dataset

FREE = "DA_COUPLED"
WINDOWS = {                                # half-weight edges of the nudging windows (deg N, deg E)
    "NUDGE_ASIA": dict(lat=(0.0, 65.0), lon=(60.0, 140.0)),
    "NUDGE_PAC": dict(lat=(20.0, 70.0), lon=(150.0, 215.0)),
}
LABELS = {FREE: "E3SM, free run", "NUDGE_ASIA": "E3SM, Asia nudged", "NUDGE_PAC": "E3SM, Pacific nudged"}
COLORS = {FREE: "tab:red", "NUDGE_ASIA": "#8c6bb1", "NUDGE_PAC": "#1b9e9e"}
WIND_BOXES = {                             # U200 error against ERA5: window interiors and the free downstream region
    "Asia (nudged in Asia run)": dict(lat=(10.0, 55.0), lon=(70.0, 130.0)),
    "N Pacific (nudged in Pacific run)": dict(lat=(30.0, 60.0), lon=(160.0, 205.0)),
    "N America (free in all)": dict(lat=(25.0, 60.0), lon=(230.0, 290.0)),
}
VARS = ("Z500", "TREFHTMX", "U200")


# ----------------------------------------------------------------------
# Input
# ----------------------------------------------------------------------
def _read_member(job) -> np.ndarray:
    """(variable, day, ncol) of one member; day d is the file whose 24 h interval starts at 00Z of d."""
    root, name, member, days = job
    out = np.empty((len(VARS), len(days), 0), "f4")
    for k, day in enumerate(days):
        f = Path(root) / name / member / "archive/atm/hist" / (
            f"{name}.{member}.eam.h1.{day + pd.Timedelta(days=1):%Y-%m-%d}-00000.nc")
        with nc.Dataset(f) as d:
            b = nc.num2date(d["time_bnds"][-1], d["time"].units, d["time"].calendar)
            if len(d["time"]) != 1 or b[0].strftime("%Y-%m-%d") != str(day.date()) or (b[1] - b[0]).days != 1:
                raise ValueError(f"{f}: interval {b}, expected the day {day.date()}")
            if not out.shape[2]:
                out = np.full((len(VARS), len(days), d.dimensions["ncol"].size), np.nan, "f4")
            for q, v in enumerate(VARS):
                out[q, k] = d[v][0]
    if not np.isfinite(out).all():
        raise ValueError(f"{name} {member}: missing values")
    return out


def _regridder(map_file):
    from scipy.sparse import csr_matrix
    with nc.Dataset(map_file) as m:
        ny, nx = (int(n) for n in m["dst_grid_dims"][:][::-1])
        a = csr_matrix((m["S"][:].data, (m["row"][:].data - 1, m["col"][:].data - 1)), shape=(ny * nx, m.dimensions["n_a"].size))
        lat, lon = m["yc_b"][:].data.reshape(ny, nx)[:, 0], m["xc_b"][:].data.reshape(ny, nx)[0]

    def regrid(x: np.ndarray, box: dict) -> xr.DataArray:      # (config, member, time, ncol)
        g = (a @ x.reshape(-1, x.shape[-1]).T.astype("f8")).T.reshape(*x.shape[:-1], ny, nx)
        g = xr.DataArray(g, dims=("config", "member", "time", "lat", "lon"), coords=dict(lat=lat, lon=lon))
        return g.sel(lat=slice(*box["lat"]), lon=slice(*box["lon"]))
    return regrid


def nudging_fields(case, *, run_root, map_file, runs: dict, members, start: str, end: str, workers: int = 15) -> xr.Dataset:
    """Daily eddy Z500 (``Z``, ERA5 ``obs``), regional Tmax anomaly (``tmax``, ``tmax_obs``) and U200 error (``u_rmse``)
    of every run and member; ``clim_shift`` is the eddy Z500 of ERA5's climatology minus the model's."""
    import util.heatwave_workflow as HW
    cfg, p = case.cfg, case.cfg.paths
    days = pd.date_range(start, end)
    kw = dict(observation_root=p.observation_root, amip_root=p.amip_root, amip_cases=cfg.amip_cases,
              land_support_dir=p.land_support_dir)
    with ProcessPoolExecutor(workers) as ex:
        jobs = [(str(run_root), runs[c], m, days) for c in runs for m in members]
        fut = ex.map(_read_member, jobs)
        # the smoothing of the climatologies needs the whole observed period, as in the other notebooks
        cz = climatologies("Z500", *cfg.obs_period, case.years, cfg.precursor_box, **kw).sel(time=days)
        ct = climatologies("TREFHTMX", *cfg.obs_period, case.years, cfg.map_box, **kw).sel(time=days)
        raw = np.stack(list(fut))
    raw = raw.reshape(len(runs), len(members), *raw.shape[1:])
    regrid = _regridder(map_file)
    dims, k = ("config", "member", "time"), cfg.precursor_coarsen
    lat, lon = _coarse_coords(cz.lat.values, cz.lon.values, k)
    ed = lambda a: eddy(_coarsen(a, k), lat).astype("float32")

    z = regrid(raw[:, :, 0], cfg.precursor_box)
    np.testing.assert_allclose(z.lat, cz.lat), np.testing.assert_allclose(z.lon, cz.lon)
    zo = observed_box("Z500", start, end, cfg.precursor_box, observation_root=p.observation_root)
    ds = xr.Dataset({"Z": (dims + ("lat", "lon"), ed(z.values - cz.clim_amip.values)),
                     "obs": (("time", "lat", "lon"), ed(zo.values - cz.clim_obs.values)),
                     "clim_shift": (("time", "lat", "lon"), ed(cz.clim_obs.values - cz.clim_amip.values))},
                    coords=dict(config=list(runs), member=list(members), time=days.values, lat=lat, lon=lon))

    to = observed_box("TREFHTMX", start, end, cfg.map_box, observation_root=p.observation_root)
    w = region_weights(HW.region_masks([cfg.region], to.lat.values, to.lon.values, land_support_dir=p.land_support_dir)
                       .isel(region=0, drop=True))
    t = regrid(raw[:, :, 1], cfg.map_box)                      # K, as both climatologies and ``to``
    if not all(200 < float(x.mean()) < 340 for x in (t, to, ct.clim_amip, ct.clim_obs)):
        raise ValueError("Tmax and its climatologies are not all in K")
    ds["tmax"] = (dims, region_mean(t, w).transpose(*dims).values - region_mean(ct.clim_amip, w).values)
    ds["tmax_obs"] = ("time", region_mean(to - ct.clim_obs, w).values)

    rm = []
    for b in WIND_BOXES.values():
        o = observed_box("U200", start, end, b, observation_root=p.observation_root)
        e = regrid(raw[:, :, 2], b) - xr.DataArray(o.values, dims=("time", "lat", "lon"))
        rm.append(np.sqrt((e ** 2).weighted(np.cos(np.deg2rad(e.lat))).mean(("lat", "lon"))).values)
    ds["u_rmse"] = (("wind_box",) + dims, np.stack(rm))
    return ds.assign_coords(wind_box=list(WIND_BOXES))


def nudging_dataset(case, **kw) -> xr.Dataset:
    """``nudging_fields`` cached in the case's data folder, so the notebook outlives the raw output on scratch."""
    s = {k: v for k, v in kw.items() if k not in ("run_root", "map_file", "workers")}
    stamp = case.stamp("amip_cases", "clim_years", "exclude_years", "precursor_box", "map_box", "region") + f"|nudge1|{s}|{WIND_BOXES}"
    return cached_dataset(case.data_dir / "nudging_june9.nc", lambda: nudging_fields(case, **kw), stamp,
                          force=case.force_inputs)


# ----------------------------------------------------------------------
# Measures
# ----------------------------------------------------------------------
MEASURES = {"ridge_mean": "ridge (m)", "ridge_days": "ridge days", "up_mean": "upstream trough (m)",
            "trough_days": "trough days", "tmax_onset": "Tmax, onset (K)", "tmax_event": "Tmax, whole (K)"}


def member_table(cfg, ds: xr.Dataset, *, ridge_span, trough_span, onset_span) -> pd.DataFrame:
    """Measures of ERA5 (first row) and every member."""
    hf = xr.Dataset({"Z": ds.Z.expand_dims(init=[np.datetime64(ds.time.values[0], "ns")], axis=1), "obs": ds.obs})
    names = {str(c): tuple(ds.member.values) for c in ds.config.values}
    out = ridge_days(cfg, hf, names, ridge_span)
    tr, obs = trough_test(hf, names, trough_span)
    out = out.merge(tr[["config", "member", "up_mean", "trough_days"]], on=["config", "member"], how="left")
    out.loc[out.config == "ERA5", ["up_mean", "trough_days"]] = obs["up_mean"], obs["trough_days"]
    for name, span in (("tmax_onset", onset_span), ("tmax_event", ridge_span)):
        sl = dict(time=slice(*span))
        m = ds.tmax.sel(**sl).mean("time")
        out[name] = [float(ds.tmax_obs.sel(**sl).mean()) if c == "ERA5" else float(m.sel(config=c, member=e))
                     for c, e in zip(out.config, out.member)]
    return out[["config", "member", *MEASURES]]


def effect_table(t: pd.DataFrame, *, n_boot: int = 10000) -> pd.DataFrame:
    """Nudged minus free, paired by member: mean, 5-95 % range, and the share of the free run's error removed."""
    rng = np.random.default_rng(0)
    era = t[t.config == "ERA5"].iloc[0]
    x = {c: g.set_index("member")[list(MEASURES)] for c, g in t[t.config != "ERA5"].groupby("config")}
    rows = []
    for c in x:
        if c == FREE:
            continue
        d = (x[c] - x[FREE]).dropna()
        b = d.values[rng.integers(0, len(d), (n_boot, len(d)))].mean(1)
        for j, v in enumerate(MEASURES):
            lo, hi = np.percentile(b[:, j], [5, 95])
            rows.append(dict(run=c, measure=v, free=x[FREE][v].mean(), nudged=x[c][v].mean(), ERA5=era[v], effect=d[v].mean(),
                             lo=lo, hi=hi, error_removed=d[v].mean() / (era[v] - x[FREE][v].mean()), n=len(d)))
    return pd.DataFrame(rows)


def phase_table(cfg, ds: xr.Dataset, spans: dict) -> pd.DataFrame:
    """Ensemble-mean ridge, trough and Tmax anomaly by phase, with ERA5."""
    s = {"ridge (m)": (ridge_index(cfg, ds.Z), ridge_index(cfg, ds.obs)),
         "trough (m)": (box_series(ds.Z, UP_BOX), box_series(ds.obs, UP_BOX)), "Tmax (K)": (ds.tmax, ds.tmax_obs)}
    rows = []
    for name, (m, o) in s.items():
        for phase, sp in spans.items():
            q = m.sel(time=slice(*sp)).mean(("time", "member"))
            rows.append(dict(measure=name, phase=phase, **{str(c): float(q.sel(config=c)) for c in ds.config.values},
                             ERA5=float(o.sel(time=slice(*sp)).mean())))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------
# Figure
# ----------------------------------------------------------------------
def plot_nudging(cfg, ds: xr.Dataset, table: pd.DataFrame, *, span, order=(FREE, "NUDGE_ASIA", "NUDGE_PAC"),
                 vmax: float = 80.0, figsize=None):
    """Maps of eddy Z500 over ``span`` (ERA5 and ensemble means), daily ridge, trough and Tmax, and member ridge against
    Tmax."""
    import cartopy.crs as ccrs
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from util.fcst_init_plotting import LEGEND_BOX, fig_size, fs
    fig = plt.figure(figsize=figsize or fig_size(13.0, 14.0), layout="constrained")
    gs = fig.add_gridspec(5, 2, height_ratios=[1.0, 1.0, 1.2, 1.2, 0.01])
    pc, sl = ccrs.PlateCarree(), dict(time=slice(*span))
    maps = [("ERA5", ds.obs.sel(**sl).mean("time"))] + [
        (LABELS[c], ds.Z.sel(config=c, **sl).mean(("time", "member"))) for c in order]
    lev = [x for x in np.arange(-vmax, vmax + 1, 10) if x]
    axm = []
    for k, (name, z) in enumerate(maps):
        ax = fig.add_subplot(gs[k // 2, k % 2], projection=ccrs.PlateCarree(central_longitude=235))
        axm.append(ax)
        im = ax.contourf(z.lon, z.lat, z, levels=lev, cmap="RdBu_r", extend="both", transform=pc)
        ax.coastlines(lw=0.7, color="0.35")
        for b, col in ((cfg.ridge_box, "k"), (UP_BOX, "0.35")):
            (s, n), (w, e) = b["lat"], b["lon"]
            ax.plot([w, e, e, w, w], [s, s, n, n, s], color=col, lw=3, ls="-" if col == "k" else (0, (3, 1.2)), transform=pc)
        c = order[k - 1] if k else None
        if c in WINDOWS:                                       # the part of the nudging window inside the map
            (s, n), (w, e) = WINDOWS[c]["lat"], WINDOWS[c]["lon"]
            w = max(w, 122.0)
            s = max(s, float(ds.lat.min()))
            ax.fill([w, e, e, w], [s, s, n, n], facecolor="none", edgecolor=COLORS[c], hatch="//", lw=3, transform=pc)
        ax.set_extent([122, float(ds.lon.max()), float(ds.lat.min()), float(ds.lat.max())], crs=pc)
        ax.set_xticks([140, 180, 220, 260, 300], crs=pc)
        ax.set_xticklabels(["140E", "180", "140W", "100W", "60W"])
        ax.set_yticks([30, 45, 60, 75], crs=pc)
        ax.set_yticklabels(["30N", "45N", "60N", "75N"])
        ax.set_aspect("auto")
        ax.grid(False)
        ax.set_title(f"({'abcd'[k]}) {name}", loc="left")
    cb = fig.colorbar(im, ax=axm, orientation="vertical", pad=0.01, aspect=30, shrink=0.9)
    cb.set_ticks(np.arange(-vmax, vmax + 1, 20)[np.arange(-vmax, vmax + 1, 20) != 0])
    cb.set_label("Eddy Z500 anomaly (m)")

    series = [("(e) Ridge", ridge_index(cfg, ds.Z), ridge_index(cfg, ds.obs), "Eddy Z500 (m)"),
              ("(f) Upstream trough", box_series(ds.Z, UP_BOX), box_series(ds.obs, UP_BOX), "Eddy Z500 (m)"),
              ("(g) Central U.S. Tmax", ds.tmax, ds.tmax_obs, "Tmax anomaly (K)")]
    for (title, m, o, unit), g in zip(series, (gs[2, 0], gs[2, 1], gs[3, 0])):
        ax = fig.add_subplot(g)
        t = pd.to_datetime(ds.time.values)
        ax.axvspan(pd.Timestamp(span[0]), pd.Timestamp(span[1]), color="gold", alpha=0.2, lw=0)
        for c in order:
            x = m.sel(config=c)
            half = 1.645 * x.std("member", ddof=1) / np.sqrt(x.sizes["member"])      # 90 % range of the ensemble mean
            ax.fill_between(t, x.mean("member") - half, x.mean("member") + half, color=COLORS[c], alpha=0.18, lw=0)
            ax.plot(t, x.mean("member"), color=COLORS[c], lw=3.6)
        ax.plot(t, o, color="k", lw=3.6)
        ax.axhline(0, color="k", lw=1.2)
        ax.set(xlim=(t[0], t[-1]), ylabel=unit)
        ax.set_xticks([d for d in t if (d - pd.Timestamp("2012-06-10")).days % 7 == 0])
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%-d %b"))
        ax.set_title(title, loc="left")

    ax = fig.add_subplot(gs[3, 1])
    for c in order:
        g = table[table.config == c]
        ax.scatter(g.ridge_mean, g.tmax_event, s=130, color=COLORS[c], edgecolor="w", lw=1.0, zorder=3)
        ax.scatter(g.ridge_mean.mean(), g.tmax_event.mean(), s=480, marker="D", color=COLORS[c], edgecolor="k", lw=2, zorder=4)
    e = table[table.config == "ERA5"].iloc[0]
    ax.scatter(e.ridge_mean, e.tmax_event, s=650, marker="*", color="k", zorder=5)
    ax.axhline(0, color="k", lw=1.2), ax.axvline(0, color="k", lw=1.2)
    ax.set(xlabel="Ridge (m)", ylabel="Tmax anomaly (K)")
    ax.set_title("(h) Members, mean of the shaded days", loc="left")

    H = [(Line2D([], [], color="k", lw=4), "ERA5")] + [(Line2D([], [], color=COLORS[c], lw=4), LABELS[c]) for c in order]
    H += [(Patch(facecolor="none", edgecolor="k", lw=3), "ridge box"),
          (Patch(facecolor="none", edgecolor="0.35", lw=3, ls="--"), "trough box"),
          (Patch(facecolor="none", edgecolor="0.4", hatch="//"), "nudged window"),
          (Line2D([], [], marker="D", ls="", ms=15, color="w", mec="k", mew=2), "ensemble mean")]
    fig.legend([a for a, _ in H], [b for _, b in H], loc="outside lower center", ncol=4, fontsize=fs("legend"), **LEGEND_BOX)
    return fig
