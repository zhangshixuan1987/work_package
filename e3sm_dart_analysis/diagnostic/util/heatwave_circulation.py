"""Circulation on fixed dates and its relation to the onset temperature (``jupyter/hind_heatwave_2012`` notebook 14).

Question (``METHODS.md`` section 5): is the weak warming on the observed dates associated mainly with a failure to
develop the observed circulation, and does the land sensitivity depend on that circulation?

Every member is evaluated on the same calendar periods (the pre-onset week, the onset phase and the peak day of the
observed event), on the map box (CONUS) of the case study:

* the ridge: box-mean Z500 anomaly over ``ridge_box`` (the index of notebook 12, models against the AMIP
  climatology, ERA5 against its own), the anomaly-weighted centroid of the positive Z500 anomaly over the map box
  (location), and the pattern correlation and RMSE of the Z500 anomaly against ERA5 (centred, cos-lat weights);
  because the configurations with the DART atmosphere carry a domain-wide negative Z500 anomaly at these leads,
  the box mean mixes a uniform height offset with the ridge itself: ``zmean`` is the map-domain mean anomaly and
  ``ridge_eddy`` the ridge-box mean minus it (on the 1-degree maps), the ridge shape without the offset;
* the lower troposphere over the region's land: T850 anomaly, V850 (southerly flow), horizontal temperature
  advection at 850 hPa, ``-(u dT/dx + v dT/dy)`` from the daily 00Z states (K day-1);
* the surface bridge: downward shortwave (cloud) over the region;
* subsidence: the 500-hPa vertical velocity over the region (hPa day-1, positive downward; EAM 6-hour means, ERA5
  daily means).

Relationships are read within each configuration and start (member departures from their ensemble mean), pooled
and per configuration; the circulation-conditioned land contrasts are exploratory: the ridge is itself affected by
the initialization, so selecting members by their ridge changes the populations compared.
"""
from __future__ import annotations

import zlib

import numpy as np
import pandas as pd
import xarray as xr

from configs.fcst_init_experiment_config import config_label, relabel
from util.heatwave_case import climatologies, observed_box, region_mean
from util.hind_case_io import cached_dataset, cached_table

_A = 6.371e6                                    # Earth radius (m)
PERIODS = ("pre", "onset", "peak")   # plus the study-period windows of the case (periods)
PERIOD_LABELS = {"pre": "week before the sustained episode", "onset": "onset phase", "peak": "peak day", "period": "study period",
                 "spell": "first episode", "break": "below-threshold break", "late": "sustained heat"}
ANOMALY_VARIABLES = ("Z500", "T850", "FSDS")    # climatologies kept (FSDS: also raw); the others raw


def _seed(*keys) -> int:
    return zlib.crc32("|".join(map(str, keys)).encode())


def periods(lp) -> dict:
    peak = pd.Timestamp(lp.case.obs.peak)
    out = {"pre": lp.pre, "onset": lp.onset_phase, "peak": (peak, peak)}
    # the study period and its phases (the onset phase is already there; the days before the period are land only)
    out.update({k: v for k, v in getattr(lp, "period_windows", {}).items() if k not in out and k != "preperiod"})
    return out


def advection(T: xr.DataArray, U: xr.DataArray, V: xr.DataArray) -> xr.DataArray:
    """Horizontal temperature advection -(u dT/dx + v dT/dy) in K day-1 on a regular lat/lon grid."""
    lat, lon = np.deg2rad(T.lat.values), np.deg2rad(T.lon.values)
    t = T.values
    dtdx = np.gradient(t, lon, axis=-1) / (_A * np.cos(lat)[:, None])
    dtdy = np.gradient(t, lat, axis=-2) / _A
    return T.copy(data=-(U.values * dtdx + V.values * dtdy) * 86400.0)


def _period_mean(da: xr.DataArray, span) -> xr.DataArray:
    return da.sel(time=slice(np.datetime64(span[0], "ns"), np.datetime64(span[1], "ns"))).mean("time")


def circulation_maps(lp) -> xr.Dataset:
    """Period means on the map box: every member (config, init, member_index, period, lat, lon), ERA5 (obs_*) and the
    climatologies (clim_obs_*: ERA5, clim_amip_*: AMIP) of Z500 and T850; TADV is the 850-hPa advection."""
    case, cfg = lp.case, lp.cfg
    p = cfg.paths
    per = periods(lp)
    pidx = pd.Index(list(per), name="period")
    ds = xr.Dataset()
    model = {}
    for c in lp.configs:
        per_i = []
        for init in case.inits:
            f = {v: case.on_calendar(case.field(c, v), init) for v in cfg.circulation_variables}
            f["TADV"] = advection(f["T850"], f["U850"], f["V850"])
            per_i.append(xr.Dataset({v: xr.concat([_period_mean(x, per[k]) for k in per], pidx)
                                     for v, x in f.items()}).drop_vars("member").rename(member="member_index"))
        model[c] = xr.concat(per_i, pd.Index(np.array(case.inits, dtype="datetime64[ns]"), name="init"))
    for v in list(cfg.circulation_variables) + ["TADV"]:
        ds[v] = xr.concat([model[c][v] for c in lp.configs], pd.Index(lp.configs, name="config")).astype("float32")
    obs = {v: observed_box(v, *cfg.obs_period, cfg.map_box, observation_root=p.observation_root)
           for v in cfg.circulation_variables}
    obs["TADV"] = advection(obs["T850"], obs["U850"], obs["V850"])
    for v, x in obs.items():
        ds[f"obs_{v}"] = xr.concat([_period_mean(x, per[k]) for k in per], pidx)
    for v in ANOMALY_VARIABLES:
        cl = climatologies(v, *cfg.obs_period, case.years, cfg.map_box, observation_root=p.observation_root,
                           amip_root=p.amip_root, amip_cases=cfg.amip_cases, land_support_dir=p.land_support_dir)
        for name in ("clim_obs", "clim_amip"):
            ds[f"{name}_{v}"] = xr.concat([_period_mean(cl[name], per[k]) for k in per], pidx)
    ds.attrs.update(periods=str({k: (str(a.date()), str(b.date())) for k, (a, b) in per.items()}),
                    anomalies="model against the AMIP climatology, ERA5 against its own (2001-2014 without 2012)")
    return ds


def _pattern(a: np.ndarray, o: np.ndarray, w: np.ndarray):
    """Centred, weighted pattern correlation and RMSE of map ``a`` against ``o`` (finite points)."""
    ok = np.isfinite(a) & np.isfinite(o)
    w = w * ok
    ws = w.sum()
    am, om = (np.where(ok, a, 0) * w).sum() / ws, (np.where(ok, o, 0) * w).sum() / ws
    da, do = np.where(ok, a - am, 0), np.where(ok, o - om, 0)
    r = (w * da * do).sum() / np.sqrt((w * da ** 2).sum() * (w * do ** 2).sum())
    return float(r), float(np.sqrt((w * np.where(ok, a - o, 0) ** 2).sum() / ws))


def _centroid(a: np.ndarray, lat: np.ndarray, lon: np.ndarray, w: np.ndarray):
    """Anomaly-weighted centroid (lat, lon) of the positive part of map ``a``."""
    pos = np.where(np.isfinite(a) & (a > 0), a, 0.0) * w
    s = pos.sum()
    if s <= 0:
        return np.nan, np.nan
    return float((pos * lat[:, None]).sum() / s), float((pos * lon[None, :]).sum() / s)


def member_table(lp, maps: xr.Dataset, ridge: xr.Dataset) -> pd.DataFrame:
    """One row per configuration, start and member (and one ERA5 row): the circulation metrics of every period,
    the land stages and T2m anomalies of notebook 11 (``pathway_members``)."""
    case, cfg = lp.case, lp.cfg
    per = periods(lp)
    w_reg = case.obs.w
    lat, lon = maps.lat.values, maps.lon.values
    wmap = np.cos(np.deg2rad(lat))[:, None] * np.ones(lon.size)
    (b0, b1), (l0, l1) = cfg.ridge_box["lat"], cfg.ridge_box["lon"]
    wbox = wmap * ((lat[:, None] >= b0) & (lat[:, None] <= b1) & (lon[None, :] >= l0) & (lon[None, :] <= l1))

    def wmean(a, w):
        ok = np.isfinite(a)
        return float((np.where(ok, a, 0) * w).sum() / (w * ok).sum())

    def ridge_period(da, span):
        return da.sel(time=slice(np.datetime64(span[0], "ns"), np.datetime64(span[1], "ns"))).mean("time")

    rz_model = ridge.Z500 - ridge.amip_clim_Z500
    rz_obs = ridge.obs_Z500 - ridge.clim_Z500
    zo = {k: (maps.obs_Z500 - maps.clim_obs_Z500).sel(period=k).values for k in per}

    def metrics(z_anom: dict, t_anom: dict, v850: dict, tadv: dict, fsds: dict, rz: dict, omega: dict,
                fsds_anom: dict) -> dict:
        out = {}
        for k in per:
            r, e = _pattern(z_anom[k], zo[k], wmap)
            clat, clon = _centroid(z_anom[k], lat, lon, wmap)
            zm = wmean(z_anom[k], wmap)
            out.update({f"ridge_{k}": rz[k], f"zmean_{k}": zm, f"ridge_eddy_{k}": wmean(z_anom[k], wbox) - zm,
                        f"zpat_{k}": r, f"zrmse_{k}": e, f"ridge_lat_{k}": clat,
                        f"ridge_lon_{k}": clon, f"T850_{k}": t_anom[k], f"V850_{k}": v850[k], f"TADV_{k}": tadv[k],
                        f"FSDS_{k}": fsds[k], f"FSDS_anom_{k}": fsds_anom[k], f"OMEGA500_{k}": omega[k]})
        return out

    def reg(x):
        return float(region_mean(x, w_reg))

    rows = []
    for c in lp.configs:
        for init in maps.init.values:
            i10 = str(pd.Timestamp(init).date())
            names = list(case.members[c])
            for j, name in enumerate(names):
                sel = dict(config=c, init=init, member_index=j)
                z = {k: (maps.Z500.sel(**sel, period=k) - maps.clim_amip_Z500.sel(period=k)).values for k in per}
                t = {k: reg(maps.T850.sel(**sel, period=k) - maps.clim_amip_T850.sel(period=k)) for k in per}
                v = {k: reg(maps.V850.sel(**sel, period=k)) for k in per}
                a = {k: reg(maps.TADV.sel(**sel, period=k)) for k in per}
                f = {k: reg(maps.FSDS.sel(**sel, period=k)) for k in per}
                w = {k: reg(maps.OMEGA500.sel(**sel, period=k)) for k in per}
                fa = {k: reg(maps.FSDS.sel(**sel, period=k) - maps.clim_amip_FSDS.sel(period=k)) for k in per}
                rz = {k: float(ridge_period(rz_model.sel(config=c, init=init, member_index=j), per[k])) for k in per}
                rows.append(dict(config=c, init=i10, member=str(name), **metrics(z, t, v, a, f, rz, w, fa)))
    z = {k: zo[k] for k in per}
    t = {k: reg(maps.obs_T850.sel(period=k) - maps.clim_obs_T850.sel(period=k)) for k in per}
    v = {k: reg(maps.obs_V850.sel(period=k)) for k in per}
    a = {k: reg(maps.obs_TADV.sel(period=k)) for k in per}
    f = {k: reg(maps.obs_FSDS.sel(period=k)) for k in per}
    w = {k: reg(maps.obs_OMEGA500.sel(period=k)) for k in per}
    fa = {k: reg(maps.obs_FSDS.sel(period=k) - maps.clim_obs_FSDS.sel(period=k)) for k in per}
    rz = {k: float(ridge_period(rz_obs, per[k])) for k in per}
    oo = case.obs_onset
    temps = [k for k in ("pre_onset_anomaly", "onset_phase_anomaly", "onset_warming",
                         *[f"{w}_anomaly" for w in getattr(lp, "period_windows", {})]) if k in oo]
    rows.append(dict(config="ERA5", init="", member="", **metrics(z, t, v, a, f, rz, w, fa), **{k: oo[k] for k in temps}))
    tab = pd.DataFrame(rows)
    lm = lp.members()
    pw = tuple(getattr(lp, "period_windows", {}))
    land_cols = [k for k in lm.columns if k in ("SM_1M_pre", "EF_ATM_pre", "SHFLX_pre")
                 or (pw and k.rsplit("_", 1)[-1] in pw and not k.endswith("_anomaly"))]
    land = lm[["config", "init", "member", *land_cols, *temps]]
    model = tab[tab.config != "ERA5"].drop(columns=temps)
    model = model.merge(land, on=["config", "init", "member"], how="left", validate="one_to_one")
    return pd.concat([model, tab[tab.config == "ERA5"]], ignore_index=True)


SUMMARY_METRICS = ("ridge_pre", "ridge_onset", "zmean_onset", "ridge_eddy_onset", "zpat_onset", "ridge_lon_onset", "ridge_lat_onset", "T850_onset",
                   "V850_onset", "TADV_onset", "FSDS_onset", "OMEGA500_onset", "onset_phase_anomaly")
METRIC_LABELS = {"ridge_pre": "ridge Z500 anomaly, pre-onset (m)", "ridge_onset": "ridge Z500 anomaly, onset phase (m)",
                 "ridge_peak": "ridge Z500 anomaly, peak day (m)",
                 "zmean_onset": "domain-mean Z500 anomaly, onset (m)",
                 "ridge_eddy_pre": "ridge minus domain-mean Z500, pre-onset (m)",
                 "ridge_eddy_onset": "ridge minus domain-mean Z500, onset (m)",
                 "zpat_pre": "Z500 pattern correlation, pre-onset", "zpat_onset": "Z500 pattern correlation, onset phase",
                 "zrmse_onset": "Z500 pattern RMSE, onset phase (m)",
                 "ridge_lon_onset": "ridge centroid longitude, onset (E)", "ridge_lat_onset": "ridge centroid latitude, onset (N)",
                 "T850_onset": "T850 anomaly, onset phase (K)", "V850_onset": "V850, onset phase (m/s)",
                 "OMEGA500_pre": "500-hPa subsidence, pre-onset (hPa/day)",
                 "OMEGA500_onset": "500-hPa subsidence, onset phase (hPa/day)",
                 "FSDS_anom_pre": "shortwave down anomaly, pre-onset (W/m2)",
                 "FSDS_anom_onset": "shortwave down anomaly, onset phase (W/m2)",
                 "TADV_onset": "850-hPa T advection, onset (K/day)", "FSDS_onset": "shortwave down, onset phase (W/m2)",
                 "onset_phase_anomaly": "T2m anomaly, onset phase (K)", "pre_onset_anomaly": "T2m anomaly, pre-onset (K)",
                 "SM_1M_pre": "soil water 1 m, pre-onset (kg/m2)", "EF_ATM_pre": "evaporative fraction, pre-onset",
                 "SHFLX_pre": "sensible heat, pre-onset (W/m2)"}


def circulation_summary(tab: pd.DataFrame) -> pd.DataFrame:
    """Ensemble means per configuration and start, and the ERA5 values (start-resolved, nothing pooled)."""
    m = tab[tab.config != "ERA5"].groupby(["config", "init"], sort=False)[list(SUMMARY_METRICS)].mean().reset_index()
    o = tab[tab.config == "ERA5"][list(SUMMARY_METRICS)].assign(config="ERA5", init="")
    return pd.concat([m, o], ignore_index=True)


CIRC_LINKS = [("ridge_pre", "onset_phase_anomaly"), ("ridge_onset", "onset_phase_anomaly"),
              ("ridge_eddy_onset", "onset_phase_anomaly"), ("zmean_onset", "onset_phase_anomaly"),
              ("zpat_onset", "onset_phase_anomaly"), ("zrmse_onset", "onset_phase_anomaly"),
              ("T850_onset", "onset_phase_anomaly"), ("TADV_onset", "onset_phase_anomaly"),
              ("FSDS_onset", "onset_phase_anomaly"), ("ridge_onset", "FSDS_onset"),
              ("ridge_pre", "SM_1M_pre"), ("SM_1M_pre", "onset_phase_anomaly"), ("EF_ATM_pre", "onset_phase_anomaly")]


def _departures(g: pd.DataFrame, cols) -> pd.DataFrame:
    d = g[["config", "init", *cols]].dropna()
    for c in cols:
        d[c] = d[c] - d.groupby(["config", "init"])[c].transform("mean")
    return d


def circulation_links(tab: pd.DataFrame, configs, pairs=CIRC_LINKS, n_boot: int = 1000) -> pd.DataFrame:
    """r and slope of member departures (within configuration and start), pooled over all groups and per
    configuration; 5-95 % intervals of r from resampling members within each group."""
    m = tab[tab.config != "ERA5"]
    rows = []
    for name, g in [("pooled", m)] + [(c, m[m.config == c]) for c in configs]:
        for x, y in pairs:
            d = _departures(g, [x, y])
            if len(d) < 10 or d[x].std() == 0:
                continue
            grp = d.groupby(["config", "init"]).indices
            rng = np.random.default_rng(_seed(name, x, y))
            dx, dy = d[x].values, d[y].values
            bs = []
            for _ in range(n_boot):
                k = np.concatenate([rng.choice(v, v.size) for v in grp.values()])
                bs.append(np.corrcoef(dx[k], dy[k])[0, 1])
            rows.append(dict(group=name, x=x, y=y, r=float(np.corrcoef(dx, dy)[0, 1]),
                             r_lo=float(np.quantile(bs, 0.05)), r_hi=float(np.quantile(bs, 0.95)),
                             slope=float(dx @ dy / (dx @ dx)), n=len(d) - len(grp)))
    return pd.DataFrame(rows)


def descriptive_partial(tab: pd.DataFrame, y: str = "onset_phase_anomaly",
                        xs=(("ridge_onset", "SM_1M_pre"), ("ridge_onset", "EF_ATM_pre"), ("TADV_onset", "SM_1M_pre")),
                        n_boot: int = 1000) -> pd.DataFrame:
    """Standardized coefficients of y on two predictors jointly (member departures within configuration and start,
    pooled): a descriptive reading of the land term once the circulation term is in the fit, not an attribution."""
    m = tab[tab.config != "ERA5"]
    rows = []
    for x1, x2 in xs:
        d = _departures(m, [y, x1, x2])
        Z = np.column_stack([(d[c] - d[c].mean()) / d[c].std() for c in (x1, x2)])
        Y = ((d[y] - d[y].mean()) / d[y].std()).values
        beta = np.linalg.lstsq(Z, Y, rcond=None)[0]
        grp = d.groupby(["config", "init"]).indices
        rng = np.random.default_rng(_seed(y, x1, x2))
        bs = []
        for _ in range(n_boot):
            k = np.concatenate([rng.choice(v, v.size) for v in grp.values()])
            bs.append(np.linalg.lstsq(Z[k], Y[k], rcond=None)[0])
        bs = np.array(bs)
        for j, x in enumerate((x1, x2)):
            rows.append(dict(model=f"{y} ~ {x1} + {x2}", predictor=x, std_coef=float(beta[j]),
                             lo=float(np.quantile(bs[:, j], 0.05)), hi=float(np.quantile(bs[:, j], 0.95)),
                             r_x1_x2=float(np.corrcoef(Z[:, 0], Z[:, 1])[0, 1])))
    return pd.DataFrame(rows)


def ridge_conditioned(tab: pd.DataFrame, cfg, n_boot: int = 2000, min_members: int = 3,
                      index: str = "ridge_onset") -> tuple:
    """Exploratory circulation-conditioned land contrasts. The criterion is fixed beforehand: a member builds the
    ridge when its onset-phase ridge anomaly reaches ``ridge_fraction`` of ERA5's. Returns (counts per configuration
    and start; land contrasts within the ridge and no-ridge members, pooled over the starts where both sides have
    ``min_members``; the continuous interaction of land and ridge strength over the overlapping ridge range).
    ``index`` is the ridge measure (``ridge_onset``, or ``ridge_eddy_onset`` without the domain-wide offset)."""
    obs = tab[tab.config == "ERA5"].iloc[0]
    thr = cfg.ridge_fraction * float(obs[index])
    m = tab[tab.config != "ERA5"].copy()
    m["ridge_built"] = m[index] >= thr
    counts = (m.groupby(["config", "init"]).agg(members=("member", "size"), ridge_members=("ridge_built", "sum"),
                                                index_mean=(index, "mean"))
               .reset_index().assign(index=index, threshold_m=thr))
    rows, inter = [], []
    for name, (a, b) in cfg.land_contrasts.items():
        if a not in set(m.config) or b not in set(m.config):
            continue
        for y in ("onset_phase_anomaly", "pre_onset_anomaly", "SHFLX_pre", "EF_ATM_pre"):
            for built in (True, False):
                diffs, boots, na, nb = [], [], 0, 0
                for init in sorted(m.init.unique()):
                    xa = m[(m.config == a) & (m.init == init) & (m.ridge_built == built)][y].dropna().values
                    xb = m[(m.config == b) & (m.init == init) & (m.ridge_built == built)][y].dropna().values
                    if len(xa) < min_members or len(xb) < min_members:
                        continue
                    rng = np.random.default_rng(_seed(name, index, y, built, init))
                    diffs.append(xa.mean() - xb.mean())
                    boots.append(rng.choice(xa, (n_boot, xa.size)).mean(1) - rng.choice(xb, (n_boot, xb.size)).mean(1))
                    na, nb = na + len(xa), nb + len(xb)
                rows.append(dict(contrast=name, a=a, b=b, index=index, variable=y, members="ridge built" if built else "no ridge",
                                 starts=len(diffs), n_a=na, n_b=nb,
                                 diff=float(np.mean(diffs)) if diffs else np.nan,
                                 lo=float(np.quantile(np.mean(boots, 0), 0.05)) if diffs else np.nan,
                                 hi=float(np.quantile(np.mean(boots, 0), 0.95)) if diffs else np.nan))
        # continuous: y = start effects + land + ridge + land x ridge over the overlapping ridge range
        g = m[m.config.isin([a, b])][["config", "init", index, "onset_phase_anomaly"]].dropna()
        lo = max(g[g.config == a][index].quantile(0.05), g[g.config == b][index].quantile(0.05))
        hi = min(g[g.config == a][index].quantile(0.95), g[g.config == b][index].quantile(0.95))
        g = g[(g[index] >= lo) & (g[index] <= hi)]
        if len(g) < 20:
            inter.append(dict(contrast=name, a=a, b=b, index=index, overlap=f"{lo:.0f} to {hi:.0f} m", n=len(g), note="too few"))
            continue
        land = (g.config == a).astype(float).values
        rc = (g[index] - g[index].mean()).values / 10.0
        X = np.column_stack([pd.get_dummies(g.init).values.astype(float), land, rc, land * rc])
        Y = g.onset_phase_anomaly.values
        beta = np.linalg.lstsq(X, Y, rcond=None)[0][-3:]
        grp = g.groupby(["config", "init"]).indices
        rng = np.random.default_rng(_seed(name, "interaction"))
        bs = []
        for _ in range(n_boot):
            k = np.concatenate([rng.choice(v, v.size) for v in grp.values()])
            bs.append(np.linalg.lstsq(X[k], Y[k], rcond=None)[0][-3:])
        bs = np.array(bs)
        inter.append(dict(contrast=name, a=a, b=b, index=index, overlap=f"{lo:.0f} to {hi:.0f} m", n=len(g),
                          land_effect_K=beta[0], land_lo=np.quantile(bs[:, 0], 0.05), land_hi=np.quantile(bs[:, 0], 0.95),
                          ridge_K_per_10m=beta[1], interaction_K_per_10m=beta[2],
                          inter_lo=np.quantile(bs[:, 2], 0.05), inter_hi=np.quantile(bs[:, 2], 0.95), note=""))
    return counts, pd.DataFrame(rows), pd.DataFrame(inter)


# ---------------------------------------------------------------------------
# Figures (the s2s_heatwave_history style: cfg first, panel grid, lettered panels, one shared legend, no overall
# title unless ``title`` is given)
# ---------------------------------------------------------------------------
def _style():
    from util import heatwave_case as HC
    from util import heatwave_history as H
    return H, HC


def _label(cfg, key: str) -> str:
    """Axis label of ``key`` with the definition's temperature name (Tmax for CTX90) in place of T2m."""
    H, _ = _style()
    return METRIC_LABELS.get(key, key).replace("T2m", H.temperature_name(cfg))


def _era5_star(H, ms=17):
    return H._marker("*", "k", "ERA5", mfc="gold", ms=ms * 0.75)


def plot_circulation_temperature(cfg, tab: pd.DataFrame, configs, styles: dict, links: pd.DataFrame, *,
                                 xs=("ridge_pre", "ridge_onset", "zpat_onset"), y: str = "onset_phase_anomaly",
                                 title=None, figsize=None):
    """Start-resolved: one column per start, one row per circulation metric against the onset-phase temperature
    anomaly, every member coloured by configuration; ERA5 star; the pooled within-group r (5-95 %) in the last panel
    of each row."""
    from util.fcst_init_plotting import fs
    H, HC = _style()
    m, o = tab[tab.config != "ERA5"], tab[tab.config == "ERA5"].iloc[0]
    inits = sorted(m.init.unique())
    fig, axes = H._panel_grid(len(xs), len(inits), figsize=figsize, sharex="row", sharey=True, dates=False,
                              aspect=0.85, panel_width=4.4)
    k = 0
    for i, x in enumerate(xs):
        lk = links[(links.group == "pooled") & (links.x == x) & (links.y == y)]
        for j, init in enumerate(inits):
            ax = axes[i, j]
            for c in configs:
                g = m[(m.config == c) & (m.init == init)]
                ax.scatter(g[x], g[y], s=22 * H._lw(1.0), color=styles.get(c, {}).get("color"), alpha=0.75, lw=0)
            ax.plot(o[x], o[y], "*", ms=17 * H._lw(1.0), color="gold", mec="k", zorder=5)
            if x.startswith("ridge"):
                ax.axvline(0, color="0.55", lw=H._lw(1.0), zorder=1)
            H._style_panel(ax, cfg, f"{HC._letter(k)} start {HC._start_label(init)}", _label(cfg, y) if j == 0 else "",
                           zero=True, dates=False, xlabel=_label(cfg, x))
            ax.tick_params(labelbottom=True)
            k += 1
        if len(lk):
            r = lk.iloc[0]
            axes[i, -1].text(0.03, 0.97, f"r = {r.r:+.2f}\n({r.r_lo:+.2f} to {r.r_hi:+.2f})",
                             transform=axes[i, -1].transAxes, va="top", ha="left", fontsize=fs("cell"),
                             bbox=dict(fc="white", ec="0.6", lw=H._lw(0.6), alpha=0.9))
    handles = HC._config_handles(H, configs, styles, kind="marker") + [_era5_star(H)]
    handles.append(H._patch("white", "r: within-group r of member departures, pooled (5-95 %)", edgecolor="0.6"))
    H._shared_legend(fig, handles, title)
    return fig


def plot_z500_maps(cfg, maps: xr.Dataset, configs, *, period: str = "onset", vmax: float = 90.0, title=None,
                   figsize=None):
    """Ensemble-mean Z500 anomaly (pooled over the starts) of each configuration and ERA5 for ``period`` (models
    against the AMIP climatology, ERA5 against its own); black contours: ERA5 +20/40/60/80 m; the ridge box (dashed)
    and the region (solid); pattern correlation with ERA5 in each title."""
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
    from util.fcst_init_plotting import fs
    H, HC = _style()
    lat, lon = maps.lat.values, maps.lon.values
    w = np.cos(np.deg2rad(lat))[:, None] * np.ones(lon.size)
    obs = (maps.obs_Z500 - maps.clim_obs_Z500).sel(period=period).values
    panels = [("ERA5", obs)] + [(c, (maps.Z500.sel(config=c, period=period).mean(("init", "member_index"))
                                     - maps.clim_amip_Z500.sel(period=period)).values) for c in configs]
    ncol = 3
    nrow = -(-len(panels) // ncol)
    fig, axes = HC._map_grid(nrow, ncol, figsize)
    lev = np.linspace(-vmax, vmax, 19)
    pc = ccrs.PlateCarree()
    cf = None
    for k, (ax, (name, a)) in enumerate(zip(axes.flat, panels)):
        cf = ax.contourf(lon, lat, a, levels=lev, cmap="RdBu_r", extend="both", transform=pc)
        ax.contour(lon, lat, obs, levels=[20, 40, 60, 80], colors="k", linewidths=H._lw(0.8), transform=pc)
        ax.coastlines(lw=0.6)
        ax.add_feature(cfeature.STATES, lw=0.35, edgecolor="0.5")
        for box, ls in ((cfg.ridge_box, "--"), (cfg.region, "-")):
            (a0, a1), (o0, o1) = box["lat"], box["lon"]
            ax.plot([o0, o1, o1, o0, o0], [a0, a0, a1, a1, a0], ls, color="k", lw=H._lw(1.4), transform=pc)
        ax.set_extent([float(lon.min()), float(lon.max()), float(lat.min()), float(lat.max())], pc)
        r = "" if name == "ERA5" else f", r = {_pattern(a, obs, w)[0]:+.2f}"
        ax.set_title(H._panel_title(f"{HC._letter(k)} " + ("ERA5" if name == "ERA5" else config_label(name)) + r), loc="left",
                     fontsize=fs("title"))
    HC._hide_spare(axes, len(panels))
    cb = fig.colorbar(cf, ax=axes.ravel().tolist(), orientation="horizontal", shrink=0.5)
    cb.set_label(f"Z500 anomaly, {PERIOD_LABELS.get(period, period)} (m); contours: ERA5 +20/40/60/80 m; dashed box: ridge box",
                 fontsize=fs("label"))
    cb.ax.tick_params(labelsize=fs("tick"))
    if title:
        fig.suptitle(title, fontsize=fs("suptitle"))
    return fig


def plot_circulation_summary(cfg, summary: pd.DataFrame, configs, styles: dict, *, metrics=SUMMARY_METRICS,
                             title=None, figsize=None):
    """Start-resolved ensemble means of each metric (one marker per start, coloured by configuration) against ERA5
    (black line)."""
    H, HC = _style()
    ncol = 5
    nrow = -(-len(metrics) // ncol)
    fig, axes = H._panel_grid(nrow, ncol, figsize=figsize, sharex=True, dates=False, aspect=0.65, panel_width=5.4)
    o = summary[summary.config == "ERA5"].iloc[0]
    m = summary[summary.config != "ERA5"]
    inits = sorted(m.init.unique())
    marks = dict(zip(inits, HC.START_MARKERS))
    for k, (ax, key) in enumerate(zip(axes.flat, metrics)):
        for i, c in enumerate(configs):
            for j, init in enumerate(inits):
                v = m[(m.config == c) & (m.init == init)][key]
                ax.plot(i + (j - (len(inits) - 1) / 2) * 0.14, v, marks[init], color=styles.get(c, {}).get("color"),
                        ms=8 * H._lw(1.0), mec="k", mew=H._lw(0.4))
        ax.axhline(o[key], color="k", lw=H._lw(2.0))
        H._style_panel(ax, cfg, f"{HC._letter(k)} {_label(cfg, key)}", "", dates=False, grid="y")
        ax.set_xticks(range(len(configs)), [config_label(c) for c in configs], rotation=40, ha="right")
    HC._hide_spare(axes, len(metrics))
    for k in range(len(metrics)):
        if k + ncol >= len(metrics):
            axes.flat[k].tick_params(labelbottom=True)
    handles = [H._marker(marks[i], "0.4", f"start {HC._start_label(i)}") for i in inits]
    handles += [H._line("k", "ERA5", lw=2.0)]
    H._shared_legend(fig, handles, title)
    return fig


def plot_ridge_conditioned(cfg, tab: pd.DataFrame, counts: pd.DataFrame, inter: pd.DataFrame, configs, styles: dict, *,
                           index: str = "ridge_onset", title=None, figsize=None):
    """Exploratory. (a) onset-phase ridge index of every member by configuration (markers by start), the predefined
    criterion (dashed) and ERA5 (star), with the count of members meeting it. Next panels: for each land contrast,
    onset-phase temperature against the ridge for the two configurations, with fits over the overlapping range
    (grey) and the land effect and land x ridge interaction (5-95 %)."""
    from util.fcst_init_plotting import fs
    H, HC = _style()
    m, o = tab[tab.config != "ERA5"], tab[tab.config == "ERA5"].iloc[0]
    pairs = [(n, a, b) for n, (a, b) in cfg.land_contrasts.items() if a in configs and b in configs]
    fig, axes = H._panel_grid(1, 1 + len(pairs), figsize=figsize, sharex=False, dates=False, aspect=0.85,
                              panel_width=6.0)
    axes = axes[0]
    ax = axes[0]
    inits = sorted(m.init.unique())
    marks = dict(zip(inits, HC.START_MARKERS))
    thr = float(counts.threshold_m.iloc[0])
    for i, c in enumerate(configs):
        for j, init in enumerate(inits):
            v = m[(m.config == c) & (m.init == init)][index]
            ax.scatter(np.full(v.size, i + (j - 1.5) * 0.13), v, s=18 * H._lw(1.0), marker=marks[init],
                       color=styles.get(c, {}).get("color"), alpha=0.7, lw=0)
        n = counts[counts.config == c]
        ax.text(i, 0.98, f"{int(n.ridge_members.sum())}/{int(n.members.sum())}",
                transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=fs("cell"))
    ax.axhline(thr, color="k", ls="--", lw=H._lw(1.4))
    ax.plot(len(configs) - 0.4, float(o[index]), "*", ms=17 * H._lw(1.0), color="gold", mec="k")
    ax.set_ylim(top=ax.get_ylim()[1] + 0.14 * np.ptp(ax.get_ylim()))   # room for the counts
    short = {"ridge_onset": "ridge index, onset (m)", "ridge_eddy_onset": "eddy ridge index, onset (m)"}
    H._style_panel(ax, cfg, f"(a) members reaching {cfg.ridge_fraction:.0%} of ERA5", short.get(index, index),
                   dates=False, grid="y")
    ax.set_xticks(range(len(configs)), [config_label(c) for c in configs], rotation=40, ha="right")
    for k, (ax, (name, a, b)) in enumerate(zip(axes[1:], pairs), start=1):
        for c in (a, b):
            g = m[m.config == c]
            ax.scatter(g[index], g.onset_phase_anomaly, s=18 * H._lw(1.0), color=styles.get(c, {}).get("color"),
                       alpha=0.6, lw=0)
        r = inter[inter.contrast == name]
        if len(r) and "overlap" in r and r.note.iloc[0] == "":
            lo, hi = (float(x.replace(" m", "")) for x in r.overlap.iloc[0].split(" to "))
            for c in (a, b):
                g = m[(m.config == c) & (m[index] >= lo) & (m[index] <= hi)]
                if len(g) > 5:
                    kk = np.polyfit(g[index], g.onset_phase_anomaly, 1)
                    xx = np.array([lo, hi])
                    ax.plot(xx, np.polyval(kk, xx), color=styles.get(c, {}).get("color"), lw=H._lw(2.6))
            ax.axvspan(lo, hi, color="0.92", zorder=0, lw=0)
            rr = r.iloc[0]
            ax.text(0.03, 0.97, f"{config_label(a)} - {config_label(b)}\nland {rr.land_effect_K:+.2f} K "
                                f"({rr.land_lo:+.2f} to {rr.land_hi:+.2f})\nx ridge {rr.interaction_K_per_10m:+.2f} "
                                f"K/10 m ({rr.inter_lo:+.2f} to {rr.inter_hi:+.2f})",
                    transform=ax.transAxes, va="top", ha="left", fontsize=fs("cell"),
                    bbox=dict(fc="white", ec="0.6", lw=H._lw(0.6), alpha=0.9))
        ax.plot(float(o[index]), o.onset_phase_anomaly, "*", ms=17 * H._lw(1.0), color="gold", mec="k", zorder=5)
        ax.axvline(thr, color="k", ls="--", lw=H._lw(1.0))
        H._style_panel(ax, cfg, f"{HC._letter(k)} {relabel(name)}", _label(cfg, "onset_phase_anomaly"),
                       dates=False, xlabel=_label(cfg, index))
    handles = HC._config_handles(H, configs, styles, kind="marker")
    handles += [_era5_star(H), H._line("k", f"criterion: {cfg.ridge_fraction:.0%} of ERA5", ls="--", lw=1.4),
                H._patch("0.92", "overlapping ridge range (fits)")]
    handles += [H._marker(marks[i], "0.4", f"start {HC._start_label(i)}") for i in inits]
    H._shared_legend(fig, handles, title)
    return fig


__all__ = ["circulation_maps", "member_table", "circulation_summary", "circulation_links", "descriptive_partial",
           "ridge_conditioned", "plot_circulation_temperature", "plot_z500_maps", "plot_circulation_summary",
           "plot_ridge_conditioned", "periods", "advection"]
