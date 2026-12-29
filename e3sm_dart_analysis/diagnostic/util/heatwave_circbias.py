"""Circulation biases and predictability behind the missed 2012 ridge (s2s_heatwave_history 35).

Three questions, each on the June-July eddy Z500 of the North Pacific-North America sector (the fields of 33:
anomalies against each dataset's own leave-one-year-out climatology, minus the sector mean, at 2 degrees):

1. Variability and persistence. Does E3SMv3 make deep, persistent troughs upstream of the central U.S. ridge and
   highs downstream of it as often as ERA5? Daily and 13-day standard deviation, autocorrelation, and the frequency of
   13-day windows beyond a threshold (exceedance curves), with intervals from resampling years. The 2012 ERA5 trough
   (``target_trough``: 13-day mean and days at or below -30 m, from the same daily means as the windows) and the share
   of 2012 members that reach it are marked.
2. Mean state. June-July mean Z500 of ERA5, the two 1 May coupled sources (1980-2018, leads of 1-3 months) and the
   AMIP runs that serve as the reference of the 2012 prescribed-SST hindcasts (2001-2014): the stationary waves
   (Z500*, the departure from the mean over the sector's longitudes at each latitude) and the 500-hPa geostrophic zonal wind (the jet), each model minus ERA5.
3. Predictability. Weekly means of the upstream, ridge and downstream boxes. Actual skill: correlation across years of
   a 9-member ensemble mean with ERA5 (averaged over the 10 leave-one-out subsets). Perfect-model skill: correlation of
   each member with the mean of the other 9. Actual below perfect-model points to model error; both near zero to a
   limit of predictability in the model itself.

Associations within one model; the mean-state comparison mixes coupled drift (1 May sources) with the AMIP state.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from util.fcst_init_plotting import fs
from util.heatwave_case import _parallel_map
from util.heatwave_history import COLORS, _boot_years, _lw, _panel_title
from util.heatwave_persistence import DOWN_BOX, UP_BOX, box_series

BOXES = {"up": UP_BOX, "ridge": None, "down": DOWN_BOX}          # ridge: cfg.ridge_box
BOX_LABELS = {"up": "upstream trough box (35-55N, 140-115W)", "ridge": "ridge box (35-50N, 110-80W)",
              "down": "downstream box (40-60N, 80-50W)"}
JJ_DAYS = (31, 92)            # 1 June-31 July as days from 1 May
WINDOW = 13                   # days, the length of the 2012 trough window
TROUGH_START = "06-24"        # its first day (24 June-6 July, the window of hind 18)
TROUGH_DAY_M = -30.0
G0, OMEGA = 9.80665, 7.292e-5


def _boxes(cfg):
    return {k: (cfg.ridge_box if v is None else v) for k, v in BOXES.items()}


def _member_axis(z: xr.DataArray) -> xr.DataArray:
    return z if "member" in z.dims else z.expand_dims(member=[0])


# ---------------------------------------------------------------------------
# 1. Variability and persistence
# ---------------------------------------------------------------------------
def box_arrays(cfg, fields: dict) -> dict:
    """{group: {box: (year, member, day) June-July daily eddy Z500}}."""
    out = {}
    for g, ds in fields.items():
        z = _member_axis(ds.Z500_eddy).isel(day=slice(*JJ_DAYS))
        out[g] = {b: box_series(z, box).transpose("year", "member", "day").values for b, box in _boxes(cfg).items()}
    return out


def _windows(s: np.ndarray, n: int = WINDOW):
    """13-day running means and counts at or below / above +-30 m, (year, member, window)."""
    w = np.lib.stride_tricks.sliding_window_view(s, n, axis=-1)
    return w.mean(-1), (w <= TROUGH_DAY_M).sum(-1), (w >= -TROUGH_DAY_M).sum(-1)


def target_trough(cfg, arr: dict) -> dict:
    """ERA5's upstream trough of ``cfg.target_year`` over the ``WINDOW`` days from ``TROUGH_START``: ``depth`` (mean,
    m) and ``days`` (at or below ``TROUGH_DAY_M``), from the ERA5 series of ``arr`` (``box_arrays``)."""
    y = cfg.target_year
    k = (pd.Timestamp(f"{y}-{TROUGH_START}") - pd.Timestamp(f"{y}-05-01")).days - JJ_DAYS[0]
    x = arr["ERA5"]["up"][y - cfg.years[0], 0, k:k + WINDOW]
    return dict(depth=float(x.mean()), days=int((x <= TROUGH_DAY_M).sum()))


def _acf(s: np.ndarray, lags) -> np.ndarray:
    a = s - np.nanmean(s, -1, keepdims=True)
    out = []
    for k in lags:
        x, y = (a, a) if k == 0 else (a[..., :-k], a[..., k:])
        num = np.nansum(x * y, -1)
        den = np.sqrt(np.nansum(x * x, -1) * np.nansum(y * y, -1))
        out.append(np.nanmean(num / den))
    return np.array(out)


def variability_table(cfg, arr: dict, trough: dict, *, n_boot: int = 500) -> pd.DataFrame:
    """Per group and box: SD (daily, 13-day), lag-1 and lag-5 autocorrelation, the e-folding lag, and the share (%)
    of 13-day windows beyond the 2012 trough (``trough`` of ``target_trough``: its depth, the same height for the
    highs) and with at least its number of days beyond 30 m, 5-95 % over resampled years."""
    rows = []
    years = np.arange(next(iter(arr.values()))["up"].shape[0])
    boot = _boot_years(years, n_boot)
    for g, d in arr.items():
        for b, s in d.items():
            m13, lo_n, hi_n = _windows(s)
            sign = -1 if b == "up" else 1
            ext = (m13 <= trough["depth"]) if sign < 0 else (m13 >= -trough["depth"])
            per = (lo_n if sign < 0 else hi_n) >= trough["days"]
            acf = _acf(s, range(0, 21))
            efold = float(np.argmax(acf < np.exp(-1))) if (acf < np.exp(-1)).any() else np.nan
            f1 = lambda ix: (100 * np.nanmean(ext[ix]), 100 * np.nanmean(per[ix]))
            bs = np.array([f1(np.asarray(ix)) for ix in boot])
            v1, v2 = f1(slice(None))
            rows.append(dict(group=g, box=b, sd_daily=float(np.nanstd(s)), sd_13d=float(np.nanstd(m13)),
                             acf1=float(acf[1]), acf5=float(acf[5]), efold_days=efold,
                             pct_deep=v1, pct_deep_lo=np.percentile(bs[:, 0], 5), pct_deep_hi=np.percentile(bs[:, 0], 95),
                             pct_persist=v2, pct_persist_lo=np.percentile(bs[:, 1], 5),
                             pct_persist_hi=np.percentile(bs[:, 1], 95)))
    return pd.DataFrame(rows)


def acf_table(arr: dict, lags=range(0, 21)) -> pd.DataFrame:
    return pd.DataFrame([dict(group=g, box=b, lag=k, acf=v) for g, d in arr.items() for b, s in d.items()
                         for k, v in zip(lags, _acf(s, lags))])


def exceedance_table(arr: dict, *, thresholds=np.arange(0, 125, 5), n_boot: int = 300) -> pd.DataFrame:
    """Share (%) of 13-day windows with the box mean beyond each threshold: at or below -x for the upstream box,
    at or above +x for the ridge and downstream boxes; 5-95 % over resampled years."""
    rows = []
    years = np.arange(next(iter(arr.values()))["up"].shape[0])
    boot = _boot_years(years, n_boot, seed=1)
    for g, d in arr.items():
        for b, s in d.items():
            m13 = _windows(s)[0]
            v = -m13 if b == "up" else m13
            for x in thresholds:
                e = v >= x
                bs = [100 * np.nanmean(e[np.asarray(ix)]) for ix in boot]
                rows.append(dict(group=g, box=b, threshold=float(x), pct=100 * float(np.nanmean(e)),
                                 lo=np.percentile(bs, 5), hi=np.percentile(bs, 95)))
    return pd.DataFrame(rows)


def sd_maps(fields: dict) -> xr.Dataset:
    """Daily June-July SD of eddy Z500 per grid point (members pooled)."""
    out = {}
    for g, ds in fields.items():
        z = _member_axis(ds.Z500_eddy).isel(day=slice(*JJ_DAYS))
        out[g] = z.std(("year", "member", "day"))
    return xr.Dataset({"sd": xr.concat(list(out.values()), pd.Index(list(out), name="group"))})


def trough_rates_2012(tt: pd.DataFrame, trough: dict, exclude=("BruteForce", "JRA55_FOSIRL")) -> dict:
    """Share (%) of the 2012 prescribed-SST members (``precursor_trough_members.csv`` of hind 18; the 1 May coupled
    members of ``exclude`` left out) as deep as ERA5 (``trough``) over 24 June-6 July and with as many trough days."""
    m = tt[~tt.config.isin(list(exclude))]
    return dict(pct_deep=100 * float((m.up_mean <= trough["depth"]).mean()),
                pct_persist=100 * float((m.trough_days >= trough["days"]).mean()), n=int(len(m)))


# ---------------------------------------------------------------------------
# 2. Mean state
# ---------------------------------------------------------------------------
def _jj_mean_member(job):
    from util.heatwave_precursor import _read_member_z
    z = _read_member_z(job)
    return None if z is None else np.nanmean(z[JJ_DAYS[0]: JJ_DAYS[1]], 0)


def _jj_mean_era5(job):
    from util.heatwave_precursor import _read_era5_z
    z, lat, lon = _read_era5_z(job)
    return np.nanmean(z[JJ_DAYS[0]: JJ_DAYS[1]], 0), lat, lon


def mean_state(cfg, *, observation_root, amip_root, amip_cases, land_support_dir,
               amip_years=(2001, 2014)) -> xr.Dataset:
    """June-July mean Z500 (m) on the sector at 2 degrees: ERA5 1980-2018 (``ERA5``) and over ``amip_years``
    (``ERA5_amip``), each 1 May source (members and years pooled) and the AMIP climatology of the 2012 hindcasts
    (``AMIP``, monthly means interpolated to days, as in hind 14 and 18)."""
    from util.heatwave_case import climatologies
    from util.heatwave_precursor import _coarse_coords, _coarsen
    years = list(range(int(cfg.years[0]), int(cfg.years[1]) + 1))
    res = _parallel_map(_jj_mean_era5, [(cfg, observation_root, y) for y in years], min(cfg.workers, 8))
    lat, lon = res[0][1], res[0][2]
    e5 = np.stack([r[0] for r in res])
    sel = [i for i, y in enumerate(years) if amip_years[0] <= y <= amip_years[1]]
    fields = {"ERA5": e5.mean(0), "ERA5_amip": e5[sel].mean(0)}
    for src in cfg.sources:
        jobs = [(cfg, src, y, m) for y in years for m in range(cfg.members)]
        print(f"[READ] {src}: June-July Z500 of {len(jobs)} member-seasons ({cfg.workers} workers)", flush=True)
        r = [x for x in _parallel_map(_jj_mean_member, jobs, cfg.workers) if x is not None]
        fields[src] = np.nanmean(np.stack(r), 0)
    box = dict(cfg.precursor_box)
    c = climatologies("Z500", "2012-06-01", "2012-07-31", list(range(amip_years[0], amip_years[1] + 1)), box,
                      observation_root=observation_root, amip_root=amip_root, amip_cases=amip_cases,
                      land_support_dir=land_support_dir)
    k = cfg.precursor_coarsen
    fields["AMIP"] = _coarsen(c.clim_amip.mean("time").values.astype("float32"), k)
    fields["ERA5_amip_clim"] = _coarsen(c.clim_obs.mean("time").values.astype("float32"), k)
    arr = np.stack([fields[g] for g in fields])
    return xr.Dataset({"z500": (("group", "lat", "lon"), arr)},
                      coords=dict(group=list(fields), lat=lat, lon=lon),
                      attrs=dict(note="June-July mean Z500 (m); AMIP and ERA5_amip_clim from the hind climatology "
                                      "routine (monthly AMIP interpolated to days)", amip_years=str(amip_years)))


def stationary_wave(z: xr.DataArray) -> xr.DataArray:
    """Z500 minus its mean over the sector's longitudes at each latitude (the stationary waves, Z500*)."""
    return z - z.mean("lon")


def geostrophic_u(z: xr.DataArray) -> xr.DataArray:
    """500-hPa geostrophic zonal wind (m s-1) from Z500 (m): -(g / f) dZ/dy."""
    f = 2 * OMEGA * np.sin(np.deg2rad(z.lat))
    dy = np.deg2rad(1.0) * 6.371e6
    dz = z.differentiate("lat") / dy
    return (-G0 / f * dz).rename("u500g")


def mean_state_table(ms: xr.Dataset, cfg) -> pd.DataFrame:
    """Per field: jet (U500g) maximum and its latitude averaged over 220-290E, and the stationary-wave Z500 averaged
    over each box; differences from the matching ERA5."""
    ref = {"ERA5": "ERA5", "BruteForce": "ERA5", "JRA55_FOSIRL": "ERA5", "AMIP": "ERA5_amip_clim",
           "ERA5_amip": "ERA5_amip", "ERA5_amip_clim": "ERA5_amip_clim"}
    u = geostrophic_u(ms.z500).sel(lat=slice(25, 70), lon=slice(220, 290))
    sw = stationary_wave(ms.z500)
    rows = []
    for g in ms.group.values:
        uu = u.sel(group=g).mean("lon")
        row = dict(group=str(g), jet_max=float(uu.max()), jet_lat=float(uu.lat[int(uu.argmax("lat"))]))
        for b, box in _boxes(cfg).items():
            s = sw.sel(group=g, lat=slice(*box["lat"]), lon=slice(*box["lon"]))
            row[f"sw_{b}"] = float(s.weighted(np.cos(np.deg2rad(s.lat))).mean())
        rows.append(row)
    t = pd.DataFrame(rows).set_index("group")
    base = list(t.columns)
    for g, r in ref.items():
        if g in t.index and g != r:
            for c in base:
                t.loc[g, f"d_{c}"] = t.loc[g, c] - t.loc[r, c]
    return t.reset_index()


# ---------------------------------------------------------------------------
# 3. Predictability
# ---------------------------------------------------------------------------
def _corr(x, y):
    x, y = x - x.mean(), y - y.mean()
    return float((x * y).sum() / np.sqrt((x * x).sum() * (y * y).sum()))


def weekly(s: np.ndarray, first_day: int = JJ_DAYS[0]) -> tuple[np.ndarray, list[int]]:
    """Weekly means of (year, member, day) from day ``first_day`` of the full May-1 series; lead weeks (1 = days
    0-6 from 1 May)."""
    n = s.shape[-1] // 7
    w = s[..., : n * 7].reshape(*s.shape[:-1], n, 7).mean(-1)
    return w, [first_day // 7 + 1 + k for k in range(n)]


def predictability_table(cfg, fields: dict, *, n_boot: int = 500) -> pd.DataFrame:
    """Per source, box and lead week: actual skill (9-member mean against ERA5, mean over the 10 leave-one-out
    subsets) and perfect-model skill (each member against the mean of the other 9), with 5-95 % over resampled years."""
    arr = {g: {b: box_series(_member_axis(ds.Z500_eddy).isel(day=slice(28, 91)), box)
               .transpose("year", "member", "day").values for b, box in _boxes(cfg).items()}
           for g, ds in fields.items()}          # 29 May-30 July: whole weeks 5-13
    rows = []
    for g in [x for x in arr if x != "ERA5"]:
        for b in arr[g]:
            wm, leads = weekly(arr[g][b], 28)
            wo, _ = weekly(arr["ERA5"][b], 28)
            wo = wo[:, 0]
            M = wm.shape[1]
            for k, lead in enumerate(leads):
                x = wm[:, :, k]                                    # (year, member)
                ok = np.isfinite(x).all(1)
                x, o = x[ok], wo[ok, k]
                others = (x.sum(1, keepdims=True) - x) / (M - 1)   # mean of the other 9
                def scores(ix):
                    act = np.mean([_corr(others[ix, m], o[ix]) for m in range(M)])
                    pm = np.mean([_corr(others[ix, m], x[ix, m]) for m in range(M)])
                    return act, pm
                a, p = scores(np.arange(len(o)))
                bs = np.array([scores(np.asarray(ix)) for ix in _boot_years(np.arange(len(o)), n_boot, seed=2)])
                rows.append(dict(group=g, box=b, lead_week=lead, actual=a, actual_lo=np.nanpercentile(bs[:, 0], 5),
                                 actual_hi=np.nanpercentile(bs[:, 0], 95), perfect=p,
                                 perfect_lo=np.nanpercentile(bs[:, 1], 5), perfect_hi=np.nanpercentile(bs[:, 1], 95),
                                 n_years=int(len(o))))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------
def plot_variability(cfg, acf: pd.DataFrame, exc: pd.DataFrame, rates: dict, trough: dict, labels: dict, *, title=None,
                     figsize=None):
    """(a) autocorrelation of the upstream daily eddy Z500, (b) upstream troughs and (c) downstream highs: share of
    13-day windows beyond each threshold, 5-95 %; dashed: ERA5 2012; star: the 2012 members."""
    from util.heatwave_history import _panel_grid, _shared_legend, _style_panel
    fig, axes = _panel_grid(1, 3, figsize=figsize, sharex=False, dates=False, aspect=0.8, panel_width=6.0)
    ax = axes.flat[0]
    for g in acf.group.unique():
        for b, ls in (("up", "-"), ("down", ":")):
            d = acf[(acf.group == g) & (acf.box == b)]
            ax.plot(d.lag, d.acf, ls, color=COLORS.get(g, "0.5"), lw=_lw(2),
                    label=labels.get(g, g) if b == "up" else None)
    ax.axhline(np.exp(-1), color="0.5", lw=_lw(1), ls="--")
    _style_panel(ax, cfg, "(a) autocorrelation, daily", "correlation", dates=False, xlabel="lag (days)")
    for ax, b, txt in ((axes.flat[1], "up", "(b) upstream troughs, 13-day means"),
                       (axes.flat[2], "down", "(c) downstream highs, 13-day means")):
        for g in exc.group.unique():
            d = exc[(exc.group == g) & (exc.box == b)]
            ax.plot(d.threshold, d.pct, color=COLORS.get(g, "0.5"), lw=_lw(2))
            ax.fill_between(d.threshold, d.lo.clip(lower=1e-3), d.hi, color=COLORS.get(g, "0.5"), alpha=0.15, lw=0)
        ax.set_yscale("log")
        ax.set_ylim(0.05, 100)
        ax.axvline(-trough["depth"], color="k", ls="--", lw=_lw(1.5))
        if b == "up":
            ax.plot([-trough["depth"]], [max(rates["pct_deep"], 0.06)], "*", ms=18, color="gold", mec="k",
                    label="2012 prescribed-SST members")
        _style_panel(ax, cfg, txt, "share of windows (%)", dates=False,
                     xlabel="depth of the trough (m)" if b == "up" else "height of the high (m)")
    h = [l for l in axes.flat[0].get_lines() if l.get_label() and not l.get_label().startswith("_")]
    h += [plt.Line2D([], [], color="0.3", ls="-", lw=_lw(2), label="(a) upstream box"),
          plt.Line2D([], [], color="0.3", ls=":", lw=_lw(2), label="(a) downstream box"),
          plt.Line2D([], [], color="k", ls="--", lw=_lw(1.5), label="ERA5 2012 (24 Jun-6 Jul)")]
    h += [l for l in axes.flat[1].get_lines() if l.get_label().startswith("2012")]
    _shared_legend(fig, h, title=title)
    return fig


def _map(ax, cfg, lat, lon, a, lev, cmap, contour=None, clev=None):
    import cartopy.crs as ccrs
    pc = ccrs.PlateCarree()
    cf = ax.contourf(lon, lat, a, levels=lev, cmap=cmap, extend="both", transform=pc)
    if contour is not None:
        cs = ax.contour(lon, lat, contour, levels=clev, colors="k", linewidths=_lw(0.7), transform=pc)
        ax.clabel(cs, fontsize=fs("tick") * 0.55, fmt="%d")
    ax.coastlines(lw=0.5)
    for b, box in _boxes(cfg).items():
        (a0, a1), (o0, o1) = box["lat"], box["lon"]
        ax.plot([o0, o1, o1, o0, o0], [a0, a0, a1, a1, a0], color="g" if b == "ridge" else "m", lw=_lw(1.3),
                transform=pc)
    ax.set_extent([float(lon.min()), float(lon.max()), float(lat.min()), float(lat.max())], pc)
    return cf


def plot_sd_maps(cfg, sd: xr.Dataset, labels: dict, *, title=None, figsize=None):
    """(a) ERA5 daily SD of June-July eddy Z500; (b, c) each source's SD as a ratio to ERA5's."""
    from util.heatwave_precursor import _map_axes
    G = list(sd.group.values)
    fig, axes = _map_axes(1, len(G), figsize, panel=(6.2, 2.6))
    lat, lon = sd.lat.values, sd.lon.values
    cf0 = _map(axes[0, 0], cfg, lat, lon, sd.sd.sel(group="ERA5").values, np.arange(20, 125, 10), "viridis")
    axes[0, 0].set_title(_panel_title("(a) ERA5, daily SD (m)"), loc="left", fontsize=fs("title") * 0.85)
    cf1 = None
    for j, g in enumerate([x for x in G if x != "ERA5"], start=1):
        r = (sd.sd.sel(group=g) / sd.sd.sel(group="ERA5")).values
        cf1 = _map(axes[0, j], cfg, lat, lon, r, np.arange(0.6, 1.45, 0.05), "RdBu_r")
        axes[0, j].set_title(_panel_title(f"({chr(97 + j)}) {labels.get(g, g)} / ERA5"), loc="left",
                             fontsize=fs("title") * 0.85)
    for cf, ax, lab in ((cf0, axes[0, 0], "SD (m)"), (cf1, axes[0, 1:], "SD ratio, model / ERA5")):
        cb = fig.colorbar(cf, ax=np.atleast_1d(ax).tolist(), orientation="horizontal", shrink=0.8, pad=0.03)
        cb.set_label(lab, fontsize=fs("label"))
        cb.ax.tick_params(labelsize=fs("tick"))
    if title:
        fig.suptitle(title, fontsize=fs("suptitle"))
    return fig


def plot_mean_state(cfg, ms: xr.Dataset, labels: dict, *, title=None, figsize=None):
    """Rows: stationary waves (Z500*) and 500-hPa geostrophic zonal wind; columns: each 1 May source minus ERA5
    (1980-2018) and AMIP minus ERA5 (2001-2014). Contours: the ERA5 field."""
    from util.heatwave_precursor import _map_axes
    cols = [(g, "ERA5") for g in ("BruteForce", "JRA55_FOSIRL") if g in ms.group.values] + [("AMIP", "ERA5_amip_clim")]
    fig, axes = _map_axes(2, len(cols), figsize, panel=(6.2, 2.6))
    sw, u = stationary_wave(ms.z500), geostrophic_u(ms.z500).where(ms.lat >= 25)
    lat, lon = ms.lat.values, ms.lon.values
    cfs = []
    for i, (fld, lev, clev, unit) in enumerate(((sw, np.arange(-30, 33, 3), np.arange(-120, 130, 20), "m"),
                                                 (u, np.arange(-5, 5.5, 0.5), np.arange(5, 30, 5), "m s-1"))):
        for j, (g, r) in enumerate(cols):
            cf = _map(axes[i, j], cfg, lat, lon, (fld.sel(group=g) - fld.sel(group=r)).values, lev, "RdBu_r",
                      contour=fld.sel(group=r).values, clev=clev)
            name = labels.get(g, "AMIP (2001-2014)" if g == "AMIP" else g)
            what = "Z500*" if i == 0 else "U500 (geostrophic)"
            axes[i, j].set_title(_panel_title(f"({chr(97 + i * len(cols) + j)}) {name} minus ERA5, {what}"),
                                 loc="left", fontsize=fs("title") * 0.72)
        cfs.append((cf, axes[i, :], f"{'Z500*' if i == 0 else 'U500'} bias ({unit})"))
    for cf, ax, lab in cfs:
        cb = fig.colorbar(cf, ax=ax.tolist(), orientation="vertical", shrink=0.9, pad=0.01)
        cb.set_label(lab, fontsize=fs("label") * 0.8)
        cb.ax.tick_params(labelsize=fs("tick") * 0.8)
    if title:
        fig.suptitle(title, fontsize=fs("suptitle"))
    return fig


def plot_predictability(cfg, pt: pd.DataFrame, labels: dict, *, title=None, figsize=None):
    """Weekly skill by lead week per box: actual (solid, 5-95 % shaded) and perfect-model (dashed)."""
    from util.heatwave_history import _panel_grid, _shared_legend, _style_panel
    B = ["up", "ridge", "down"]
    fig, axes = _panel_grid(1, 3, figsize=figsize, sharex=False, dates=False, aspect=0.8, panel_width=6.0)
    for k, b in enumerate(B):
        ax = axes.flat[k]
        for g in pt.group.unique():
            d = pt[(pt.group == g) & (pt.box == b)]
            c = COLORS.get(g, "0.5")
            ax.plot(d.lead_week, d.actual, "-o", color=c, lw=_lw(2), ms=7, label=f"{labels.get(g, g)}, actual")
            ax.fill_between(d.lead_week, d.actual_lo, d.actual_hi, color=c, alpha=0.15, lw=0)
            ax.plot(d.lead_week, d.perfect, "--s", color=c, lw=_lw(2), ms=6, label=f"{labels.get(g, g)}, perfect model")
        ax.axhline(0, color="0.5", lw=_lw(1))
        ax.set_ylim(-0.4, 0.8)
        wk = sorted(pt.lead_week.unique())
        ax.set_xticks(wk)
        ax.set_xticklabels([f"wk {w}" for w in wk], rotation=45)
        _style_panel(ax, cfg, f"({chr(97 + k)}) {BOX_LABELS[b].split(' (')[0]}", "correlation", dates=False,
                     xlabel="lead week (from 1 May)")
    _shared_legend(fig, axes.flat[0].get_legend_handles_labels()[0], title=title, ncol=2)
    return fig
