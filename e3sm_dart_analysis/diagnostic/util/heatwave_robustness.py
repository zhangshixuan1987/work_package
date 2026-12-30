"""Robustness checks of the 2012 initialization study for the paper (jupyter/hind_heatwave_2012 17).

Five checks, each on products already saved by notebooks 04, 11, 14, 15 and 16 (only the land references are read
from the reference archive):

1. **Initialization effect against the observational error** (``land_references``, ``member_anomalies``,
   ``error_budget``): by phase of the study period, each configuration's ensemble-mean error against ERA5
   (temperature, EF) or ERA5-Land (root-zone water) and the share of the E3SM-CLIM/CLIM error that A, L and the
   total remove. Root-zone water is compared at the same depth (the ELM layers whose bottom lies within 1 m,
   0-82.9 cm: ``SM_1M``; ERA5-Land is on the ELM layers) and against each system's own climatology over the same
   years and months (ERA5-Land monthly; AMIP monthly), standardized by each system's own June interannual s.d.
   (ELM and ERA5-Land soils differ in porosity and depth of water storage). EF anomalies are against each system's
   monthly LH and SH climatology (ERA5; AMIP). Episode outcomes (matched minus chance) need no reference.
2. **Transfer of the s2s bridge** (``bridge_transfer``): the coupled-hindcast regression (fixed coefficients, no
   tuning) applied to the F20TR members, by configuration and start: correlation, slope of simulated on predicted,
   mean error; plus the overlap of the F20TR predictors with the s2s training range.
3. **Transitions** (``transitions``): member changes first episode -> break -> onset phase of T, eddy ridge,
   shortwave and EF, against ERA5's; and each member's episode structure (separate / merged / neither).
4. **Ridge and shortwave accounting** (``ordering_shares``): the variance of the onset-phase (period) anomaly
   explained by each predictor entered first, last and averaged over orderings (Shapley, LMG), and the shortfall
   share of the ridge with the coefficient uncertainty propagated (``shortfall_shares``).
5. **Dependence on the starts** (``start_intervals``): the pooled interval with starts independent (member sampling
   only, as in 16) against a start-level t interval (the 4 start means as the sample) and a leave-one-start-out
   range.

Every effect is a difference of ensemble means for one event; the intervals are sampling intervals of that event,
not of 2012-like events in general.
"""
from __future__ import annotations

import itertools
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy import stats

from configs.fcst_init_experiment_config import config_label

PHASES = ("preperiod", "spell", "break", "onset", "late", "period")
PHASE_NAMES = {"preperiod": "before the period", "spell": "first episode", "break": "below-threshold break",
               "onset": "onset phase", "late": "sustained heat", "period": "whole period"}
TERMS = {"A": {"E10": 1, "E00": -1}, "L": {"E01": 1, "E00": -1}, "total": {"E11": 1, "E00": -1}}

# --------------------------------------------------------------------------
# 1. Initialization effect against the observational error
# --------------------------------------------------------------------------
ERA5LAND_DAILY = "sm/era5land_sm_elm10_{year}_l10flat.nc"            # relative to the ERA5-Land root (notebook input)
ERA5LAND_MONTHLY = "sm/era5land_sm_elm10_{year}_l10flat_monthly.nc"
ROOT_DEPTH_CM = 100.0     # SM_1M: the ELM layers whose bottom lies within this depth (0-82.9 cm)


def _era5land_rootzone(path, region: dict, depth_cm: float = ROOT_DEPTH_CM) -> pd.Series:
    """Regional (land cells, cos-lat) ERA5-Land soil water of the ELM layers whose bottom lies within ``depth_cm``
    (kg m-2), every time of one file."""
    lon0, lon1 = (x - 360.0 if x > 180 else x for x in region["lon"])
    with xr.open_dataset(path) as ds:
        edges = ds["layer_interfaces_cm"].values
        k = np.nonzero(edges[1:] <= depth_cm + 1e-6)[0]
        thick = (edges[1:] - edges[:-1])[k]
        sub = dict(lat=slice(*region["lat"]), lon=slice(lon0, lon1))
        sm = ds["sm10"].isel(levsoi=k).sel(**sub).values.astype("float64")        # (time, k, lat, lon)
        cell = ds["cellmask"].sel(**sub).values > 0
        lat = ds["lat"].sel(lat=sub["lat"]).values
        time = pd.DatetimeIndex(ds["time"].values)
    water = (np.nan_to_num(sm) * (thick * 10.0)[None, :, None, None]).sum(1)      # m3 m-3 x cm x 10 = kg m-2
    ok = np.isfinite(sm).all(1) & cell[None]
    w = np.cos(np.deg2rad(lat))[:, None] * np.ones_like(cell, dtype="float64")
    num = np.where(ok, water * w[None], 0.0).sum((1, 2))
    den = np.where(ok, w[None], 0.0).sum((1, 2))
    return pd.Series(num / den, index=time.normalize())


def _amip_rootzone(case: str, years, region: dict, *, amip_root, land_support_dir) -> pd.Series:
    """Monthly regional SM_1M (SOILLIQ + SOILICE of the root-zone layers, kg m-2) of one AMIP case, ELM month
    labels checked against cmip_ts."""
    from util.fcst_init_data import (_AMIP_LND, _amip_land_shift, _open_monthly, _shift_months, _year_files,
                                     region_masks)
    from util.heatwave_case import region_mean, region_weights
    from util.land_atm import root_zone_weights
    root = Path(amip_root)
    liq, ice = (_open_monthly(_year_files(root / _AMIP_LND.format(case=case, name=n), years), n, years)
                for n in ("SOILLIQ", "SOILICE"))
    w = root_zone_weights(land_support_dir)
    nlev = liq.sizes["levgrnd"]
    w = w.isel(levgrnd=slice(0, nlev)).reindex_like(liq.isel(time=0, drop=True), method="nearest", tolerance=0.01)
    water = ((liq + ice) * w.values[None]).sum("levgrnd", min_count=1)
    k, _ = _amip_land_shift(case, years, amip_root)
    water = _shift_months(water, k)
    water = water.sel(time=water.time.dt.year.isin(list(years)))
    mask = region_masks([region], water.lat.values, water.lon.values, land_support_dir=land_support_dir).isel(region=0, drop=True)
    s = region_mean(water, region_weights(mask)).load().to_series()
    s.index = pd.DatetimeIndex(s.index)
    return s


def _amip_flux(variable: str, case: str, years, region: dict, *, amip_root, land_support_dir) -> pd.Series:
    from util.fcst_init_data import _amip_monthly_series, region_masks
    from util.heatwave_case import region_mean, region_weights
    f = _amip_monthly_series(variable, case, years, amip_root, land_support_dir)
    mask = region_masks([region], f.lat.values, f.lon.values, land_support_dir=land_support_dir).isel(region=0, drop=True)
    s = region_mean(f, region_weights(mask)).load().to_series()
    s.index = pd.DatetimeIndex(s.index)
    return s


def _era5_flux_monthly(variable: str, years, region: dict, *, observation_root, land_support_dir) -> pd.Series:
    """Monthly regional means of the ERA5 daily series (catalog units), every month of ``years``."""
    from util.fcst_init_data import _convert, _reference_series, region_masks
    from util.heatwave_case import region_mean, region_weights
    out, w = [], None
    for y in years:
        s = _reference_series(variable, f"{y}-01-01", f"{y}-12-31", observation_root, sampling="daily_mean")
        s = _convert(s.sel(time=s.time.dt.year == y), variable)
        if w is None:
            mask = region_masks([region], s.lat.values, s.lon.values, land_support_dir=land_support_dir)
            w = region_weights(mask.isel(region=0, drop=True))
        m = region_mean(s, w).load().resample(time="MS").mean().to_series()
        out.append(m)
    s = pd.concat(out)
    s.index = pd.DatetimeIndex(s.index)
    return s


def _monthly_to_days(clim: pd.Series, days: pd.DatetimeIndex) -> pd.Series:
    """Linear interpolation of a calendar-month climatology (index 1-12) between mid-month values, at the midday of
    each day (as the temperature references: fcst_init_data._monthly_to_days)."""
    anchors = pd.date_range(days[0] - pd.offsets.MonthBegin(2), days[-1] + pd.offsets.MonthBegin(2),
                            freq="MS") + pd.Timedelta(days=14)
    x = anchors.values.astype("datetime64[h]").astype(float)
    t = (days + pd.Timedelta(hours=12)).values.astype("datetime64[h]").astype(float)
    return pd.Series(np.interp(t, x, clim.reindex(anchors.month).to_numpy(float)), index=days)


def land_references(cfg, *, era5land_root, observation_root, amip_root, land_support_dir) -> pd.DataFrame:
    """Daily (``time``) references of the target year over the obs period: ERA5-Land root-zone water of the target
    year (``obs_SM_1M``), the climatology and June-anchored interannual s.d. of each system (ERA5-Land and AMIP:
    ``clim_obs_SM_1M``, ``sd_obs_SM_1M``, ``clim_amip_SM_1M``, ``sd_amip_SM_1M``) and the EF climatology of each
    (ERA5 and AMIP monthly LH and SH: ``clim_obs_EF_ATM``, ``clim_amip_EF_ATM``). Climatologies over ``clim_years``
    without ``exclude_years``; s.d. over the same years (AMIP: all case-years about the case mean)."""
    target = int(cfg.obs_period[0][:4])
    years = [y for y in range(cfg.clim_years[0], cfg.clim_years[1] + 1) if y not in cfg.exclude_years]
    days = pd.date_range(*cfg.obs_period, freq="D")
    root = Path(era5land_root)

    def clim_sd(s: pd.Series, by_case=None) -> tuple[pd.Series, pd.Series]:
        df = pd.DataFrame({"v": s.values, "month": s.index.month, "year": s.index.year,
                           "case": by_case if by_case is not None else 0})
        df = df[df.year.isin(years)]
        clim = df.groupby("month").v.mean()
        dev = df.v - df.groupby(["case", "month"]).v.transform("mean")
        sd = dev.groupby(df.month).std(ddof=1)
        return clim, sd

    era = pd.concat([_era5land_rootzone(root / ERA5LAND_MONTHLY.format(year=y), cfg.region) for y in years])
    c_obs, s_obs = clim_sd(era)
    daily = _era5land_rootzone(root / ERA5LAND_DAILY.format(year=target), cfg.region).reindex(days)
    parts, cases = [], []
    for c in cfg.amip_cases:
        s = _amip_rootzone(c, years, cfg.region, amip_root=amip_root, land_support_dir=land_support_dir)
        parts.append(s)
        cases += [c] * len(s)
    amip = pd.concat(parts)
    c_am, s_am = clim_sd(amip, by_case=np.array(cases))
    out = pd.DataFrame({"obs_SM_1M": daily, "clim_obs_SM_1M": _monthly_to_days(c_obs, days),
                        "sd_obs_SM_1M": _monthly_to_days(s_obs, days), "clim_amip_SM_1M": _monthly_to_days(c_am, days),
                        "sd_amip_SM_1M": _monthly_to_days(s_am, days)}, index=days)
    flux = {}
    for v in ("LHFLX", "SHFLX"):
        o = _era5_flux_monthly(v, years, cfg.region, observation_root=observation_root, land_support_dir=land_support_dir)
        a = pd.concat([_amip_flux(v, c, years, cfg.region, amip_root=amip_root, land_support_dir=land_support_dir)
                       for c in cfg.amip_cases])
        flux[("obs", v)] = _monthly_to_days(o.groupby(o.index.month).mean(), days)
        flux[("amip", v)] = _monthly_to_days(a.groupby(a.index.month).mean(), days)
    for src in ("obs", "amip"):
        lh, sh = flux[(src, "LHFLX")], flux[(src, "SHFLX")]
        out[f"clim_{src}_EF_ATM"] = lh / (lh + sh)
    out.index.name = "time"
    return out


def _window_mean(s: pd.Series, a, b) -> float:
    return float(s.loc[pd.Timestamp(a):pd.Timestamp(b)].mean())


def member_anomalies(members: pd.DataFrame, era5: pd.Series, refs: pd.DataFrame, obs_ef: pd.Series,
                     windows: dict) -> tuple[pd.DataFrame, pd.Series]:
    """Per member and phase (``windows``: case.obs.period_windows, with ``period``): the temperature anomaly (as
    saved, AMIP reference), the EF anomaly against the AMIP EF climatology and the standardized root-zone anomaly
    against the AMIP climatology and s.d. (``T_<w>``, ``EF_<w>``, ``SMz_<w>``) and the eddy ridge (``Z_<w>``, as
    saved); and the same of ERA5 / ERA5-Land (``obs_ef``: ERA5 daily EF of the target year)."""
    m = members[["config", "init", "member"]].copy()
    obs = {}
    for w, (a, b) in windows.items():
        m[f"T_{w}"] = members[f"{w}_anomaly"]
        obs[f"T_{w}"] = era5[f"{w}_anomaly"]
        if f"ridge_eddy_{w}" in members and f"ridge_eddy_{w}" in era5:
            m[f"Z_{w}"] = members[f"ridge_eddy_{w}"]
            obs[f"Z_{w}"] = era5[f"ridge_eddy_{w}"]
        if f"EF_ATM_{w}" in members:
            m[f"EF_{w}"] = members[f"EF_ATM_{w}"] - _window_mean(refs.clim_amip_EF_ATM, a, b)
            obs[f"EF_{w}"] = _window_mean(obs_ef, a, b) - _window_mean(refs.clim_obs_EF_ATM, a, b)
        if f"SM_1M_{w}" in members:
            m[f"SMz_{w}"] = ((members[f"SM_1M_{w}"] - _window_mean(refs.clim_amip_SM_1M, a, b))
                             / _window_mean(refs.sd_amip_SM_1M, a, b))
            obs[f"SMz_{w}"] = ((_window_mean(refs.obs_SM_1M, a, b) - _window_mean(refs.clim_obs_SM_1M, a, b))
                               / _window_mean(refs.sd_obs_SM_1M, a, b))
    return m, pd.Series(obs)


QUANTITIES = {"SMz": ("root-zone water (0-83 cm)", "SD"), "EF": ("EF anomaly", ""), "T": ("T anomaly", "K"),
              "Z": ("eddy ridge", "m")}


def _start_means(tab: pd.DataFrame, config: str, col: str) -> pd.Series:
    d = tab[tab.config == config]
    return d.groupby("init")[col].mean()


def error_budget(anoms: pd.DataFrame, obs: pd.Series, roles: dict, *, extra=("ERA5CLIMFILL",)) -> pd.DataFrame:
    """By quantity and phase: the observed anomaly; each configuration's ensemble-mean error (mean of the starts);
    A, L and total of ``roles`` (E00 ... E11) with the pooled 90 % interval (members unpaired, starts independent)
    and the start-level t interval; and the share of the E00 error that each term removes (-term / error E00:
    1 = all of it, < 0 = it grows)."""
    rows = []
    cols = [c for c in anoms.columns if c.split("_")[0] in QUANTITIES]
    for col in cols:
        q, w = col.split("_", 1)
        o = float(obs[col])
        configs = list(roles.values()) + [c for c in extra if c in set(anoms.config)]
        err = {c: _start_means(anoms, c, col) - o for c in configs}
        row = dict(quantity=q, phase=w, observed=o)
        for c in configs:
            row[f"error_{c}"] = float(err[c].mean())
        base = row[f"error_{roles['E00']}"]
        for term, wts in TERMS.items():
            per = sum(v * _start_means(anoms, roles[k], col) for k, v in wts.items())
            se = np.sqrt(sum((v ** 2) * (anoms[anoms.config == roles[k]].groupby("init")[col].var(ddof=1)
                                         / anoms[anoms.config == roles[k]].groupby("init")[col].count())
                             for k, v in wts.items()))
            d = float(per.mean())
            se_pool = float(np.sqrt((se ** 2).sum()) / len(se))
            se_start = float(per.std(ddof=1) / np.sqrt(len(per)))
            t = stats.t.ppf(0.95, len(per) - 1)
            row.update({term: d, f"{term}_lo": d - 1.645 * se_pool, f"{term}_hi": d + 1.645 * se_pool,
                        f"{term}_start_lo": d - t * se_start, f"{term}_start_hi": d + t * se_start,
                        f"{term}_same_sign": int((np.sign(per) == np.sign(d)).sum()),
                        f"{term}_removed": -d / base if abs(base) > 1e-9 else np.nan})
        rows.append(row)
    out = pd.DataFrame(rows)
    out["phase"] = pd.Categorical(out.phase, [p for p in PHASES if p in set(out.phase)], ordered=True)
    out["quantity"] = pd.Categorical(out.quantity, list(QUANTITIES), ordered=True)
    return out.sort_values(["quantity", "phase"]).reset_index(drop=True)


def episode_budget(episodes: pd.DataFrame, roles: dict, *, extra=("ERA5CLIMFILL",)) -> pd.DataFrame:
    """Episode outcomes (notebook 04 ``episode_scores.csv``, mean of the starts) by configuration and the change by
    A, L and total: first episode and sustained episode matched minus chance, separate and merged episodes, days
    below the threshold in the break."""
    cols = {"episode_matched_minus_chance": "first episode matched - chance",
            "sustained_matched_minus_chance": "sustained episode matched - chance",
            "separate_fraction": "separate episodes (fraction)", "merged_fraction": "merged episodes (fraction)",
            "break_below_days": "break days below the threshold"}
    e = episodes[(episodes.config != "ERA5") & (episodes.bias == "amip")].copy()
    e = e[e.init.astype(str).str.match(r"\d{4}-")]
    e["init"] = e.init.astype(str).str[:10]
    rows = []
    for col, lab in cols.items():
        if col not in e:
            continue
        row = dict(outcome=lab, column=col)
        for c in list(roles.values()) + list(extra):
            if c in set(e.config):
                row[c] = float(e[e.config == c][col].mean())
        for term, wts in TERMS.items():
            per = sum(v * e[e.config == roles[k]].set_index("init")[col] for k, v in wts.items())
            row[term] = float(per.mean())
            row[f"{term}_same_sign"] = int((np.sign(per) == np.sign(per.mean())).sum())
        rows.append(row)
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------
# 2. Transfer of the s2s bridge to the F20TR members
# --------------------------------------------------------------------------
def _transfer_stats(y: np.ndarray, p: np.ndarray) -> dict:
    ok = np.isfinite(y) & np.isfinite(p)
    y, p = y[ok], p[ok]
    slope = np.polyfit(p, y, 1)[0] if p.std() > 0 else np.nan
    return dict(n=int(ok.sum()), r=float(np.corrcoef(y, p)[0, 1]), slope=float(slope),
                sd_simulated=float(y.std(ddof=1)), sd_predicted=float(p.std(ddof=1)),
                rmse=float(np.sqrt(np.mean((y - p) ** 2))), mean_error=float(np.mean(y - p)),
                skill=float(1 - np.mean((y - p) ** 2) / np.var(y, ddof=0)))


def bridge_transfer(tab: pd.DataFrame, coef: pd.Series, configs, *, ridge: str = "ridge_eddy",
                    y: str = "onset_phase_anomaly", ef: str = "EF_ATM_pre") -> pd.DataFrame:
    """The s2s regression with its coefficients fixed (``coef``: a per 10 m, b per 0.1), applied to the F20TR
    members without refitting. ``level`` ``members``: member departures from their configuration-and-start mean
    (the s2s fit's own ``within`` form), per configuration and start, per configuration (starts pooled) and all;
    ``ensembles``: the 20 configuration-and-start ensemble means as departures from their mean over everything (the
    level at which bridges 1 and 2 apply it). Slope of simulated on predicted (1: the s2s sensitivity transfers), r,
    skill = 1 - MSE / variance of the simulated departures."""
    rc = f"{ridge}_onset"
    m = tab[tab.config.isin(configs)].copy()
    g = m.groupby(["config", "init"])
    m["y_dep"] = m[y] - g[y].transform("mean")
    m["p_dep"] = coef.a * (m[rc] - g[rc].transform("mean")) / 10.0 + coef.b * (m[ef] - g[ef].transform("mean")) / 0.1
    rows = []
    for (c, i), d in m.groupby(["config", "init"]):
        rows.append(dict(level="members", config=c, init=i, **_transfer_stats(d.y_dep.values, d.p_dep.values)))
    for c, d in m.groupby("config"):
        rows.append(dict(level="members", config=c, init="pooled", **_transfer_stats(d.y_dep.values, d.p_dep.values)))
    rows.append(dict(level="members", config="all", init="pooled", **_transfer_stats(m.y_dep.values, m.p_dep.values)))
    e = g[[y, rc, ef]].mean().reset_index()
    ey = (e[y] - e[y].mean()).values
    ep = (coef.a * (e[rc] - e[rc].mean()) / 10.0 + coef.b * (e[ef] - e[ef].mean()) / 0.1).values
    rows.append(dict(level="ensembles", config="all", init="20 ensembles", **_transfer_stats(ey, ep)))
    return pd.DataFrame(rows)


def predictor_overlap(tab: pd.DataFrame, s2s_members: pd.DataFrame, ef_pre_anomaly: pd.Series, era5_ef_anomaly: float,
                      configs, *, ridge: str = "ridge_eddy") -> pd.DataFrame:
    """Where the F20TR predictors sit in the s2s training sample (the coupled members of both sources, all years):
    for the eddy ridge (onset phase, anomaly) and the pre-onset EF anomaly, the percentile in the s2s sample of each
    configuration's ensemble-mean value, its members' 5-95 % range, and ERA5's; ``outside`` = fraction of the
    configuration's members beyond the s2s 1-99 % range. ``ef_pre_anomaly``: the members' EF anomaly (index of
    ``tab``) against the AMIP EF climatology."""
    s = s2s_members[s2s_members.group != "ERA5"]
    sample = {"ridge": s[f"{ridge}_onset"].dropna().to_numpy(float), "EF": s["EF_pre"].dropna().to_numpy(float)}
    o = tab[tab.config == "ERA5"].iloc[0]
    rows = []
    for name, x_s in sample.items():
        lo, hi = np.percentile(x_s, [1, 99])
        pct = lambda v: float(stats.percentileofscore(x_s, v))
        obs_v = o[f"{ridge}_onset"] if name == "ridge" else era5_ef_anomaly
        rows.append(dict(predictor=name, config="ERA5", value=float(obs_v), percentile=pct(obs_v),
                         s2s_p01=lo, s2s_p99=hi, s2s_n=len(x_s)))
        for c in configs:
            d = tab[tab.config == c]
            v = d[f"{ridge}_onset"].to_numpy(float) if name == "ridge" else ef_pre_anomaly.loc[d.index].to_numpy(float)
            rows.append(dict(predictor=name, config=c, value=float(np.mean(v)), percentile=pct(np.mean(v)),
                             member_p05=float(np.percentile(v, 5)), member_p95=float(np.percentile(v, 95)),
                             outside=float(np.mean((v < lo) | (v > hi))), s2s_p01=lo, s2s_p99=hi, s2s_n=len(x_s)))
    return pd.DataFrame(rows)


def coefficient_sensitivity(dec: pd.DataFrame, coef: pd.Series, f20: pd.DataFrame, *, ridge: str = "ridge_eddy",
                            n_draw: int = 4000) -> pd.DataFrame:
    """Bridge 2 (``bridge_error_decomposition.csv``, mean of the starts) recomputed with (i) the s2s coefficients
    with their uncertainty propagated (a and b drawn independently from normals matching the 5-95 % ranges; the
    5-95 % of the ridge part, EF part and the residual), (ii) each configuration's own F20TR within fit and (iii)
    the pooled F20TR fit (``bridge_coefficients_f20tr.csv``)."""
    rng = np.random.default_rng(_seed("coefsens"))
    sa, sb = (coef.a_hi - coef.a_lo) / (2 * 1.645), (coef.b_hi - coef.b_lo) / (2 * 1.645)
    A, B = rng.normal(coef.a, sa, n_draw), rng.normal(coef.b, sb, n_draw)
    d = dec[dec.init == "mean of starts"]
    rows = []
    for _, r in d.iterrows():
        rp, ep = A * r.ridge_error / 10.0, B * r.EF_error / 0.1
        res = r.error - rp - ep
        row = dict(config=r.config, error=r.error, ridge_error=r.ridge_error, EF_error=r.EF_error,
                   ridge_part=coef.a * r.ridge_error / 10.0, EF_part=coef.b * r.EF_error / 0.1)
        row["residual"] = r.error - row["ridge_part"] - row["EF_part"]
        for k, v in (("ridge_part", rp), ("EF_part", ep), ("residual", res), ("ridge_share", rp / r.error)):
            row[f"{k}_p05"], row[f"{k}_p95"] = np.percentile(v, [5, 95])
        for lab, grp in (("own", r.config), ("pooled", "pooled")):
            f = f20[(f20.group == grp) & (f20.ridge_index == ridge)]
            if len(f):
                f = f.iloc[0]
                row[f"ridge_part_{lab}"] = f.a * r.ridge_error / 10.0
                row[f"EF_part_{lab}"] = f.b * r.EF_error / 0.1
                row[f"residual_{lab}"] = r.error - row[f"ridge_part_{lab}"] - row[f"EF_part_{lab}"]
        rows.append(row)
    return pd.DataFrame(rows)


def _seed(*keys) -> int:
    return zlib.crc32("|".join(map(str, keys)).encode())


def ridge_tail_check(s2s_members: pd.DataFrame, *, ridge: str = "ridge_eddy",
                     bins=(0, .05, .1, .25, .5, .75, .9, .95, .99, 1)) -> tuple[pd.DataFrame, pd.Series]:
    """Linearity of the s2s relation at the ridge values bridge 2 reaches (ERA5 2012: about the s2s 99th
    percentile): the mean residual of one pooled fit T_onset = c + a ridge/10 + b EF_pre/0.1 (all coupled members)
    by ridge quantile bin, and the fit on the upper quarter of the ridge alone."""
    s = s2s_members[s2s_members.group != "ERA5"].dropna(subset=["T_onset", f"{ridge}_onset", "EF_pre"]).copy()

    def fit(d):
        X = np.c_[np.ones(len(d)), d[f"{ridge}_onset"] / 10.0, d.EF_pre / 0.1]
        return np.linalg.lstsq(X, d.T_onset.to_numpy(float), rcond=None)[0], X
    beta, X = fit(s)
    s["residual"] = s.T_onset - X @ beta
    s["bin"] = pd.qcut(s[f"{ridge}_onset"], list(bins))
    tab = s.groupby("bin", observed=True).agg(n=("residual", "size"), ridge=(f"{ridge}_onset", "mean"),
                                               T_onset=("T_onset", "mean"), residual=("residual", "mean"),
                                               se=("residual", lambda x: x.std(ddof=1) / np.sqrt(len(x))))
    tab.index = [f"{int(100 * a)}-{int(100 * b)} %" for a, b in zip(bins[:-1], bins[1:])]
    up, _ = fit(s[s[f"{ridge}_onset"] > s[f"{ridge}_onset"].quantile(0.75)])
    return tab.reset_index(names="ridge_quantiles"), pd.Series(dict(a_all=beta[1], b_all=beta[2], a_upper=up[1],
                                                                     b_upper=up[2]))


# --------------------------------------------------------------------------
# 3. Transitions first episode -> below-threshold break -> onset phase
# --------------------------------------------------------------------------
TRANSITION_VARIABLES = {"T": ("{w}_anomaly", "T", "K"), "ridge": ("ridge_eddy_{w}", "eddy ridge", "m"),
                        "FSDS": ("FSDS_anom_{w}", "shortwave down", "W m-2"),
                        "EF": (None, "EF", "")}
TRANSITIONS = {"into the break": ("spell", "break"), "into the onset phase": ("break", "onset")}


def transitions(tab: pd.DataFrame, anoms: pd.DataFrame, obs_anoms: pd.Series, configs) -> pd.DataFrame:
    """Per configuration (starts pooled) and transition (first episode -> break, break -> onset phase), the member
    distribution of the change of T, eddy ridge, shortwave and EF anomaly (EF: ``member_anomalies``): mean,
    5/25/50/75/95 %, the fraction of members changing with ERA5's sign and the fraction reaching ERA5's change; and
    ERA5's change (row config ``ERA5``)."""
    m = tab[tab.config.isin(configs)].reset_index(drop=True)
    a = anoms.set_index(["config", "init", "member"]).reindex(pd.MultiIndex.from_frame(m[["config", "init", "member"]]))
    o = tab[tab.config == "ERA5"].iloc[0]
    rows = []
    for v, (pat, lab, unit) in TRANSITION_VARIABLES.items():
        for name, (w0, w1) in TRANSITIONS.items():
            if v == "EF":
                x = a[f"EF_{w1}"].to_numpy(float) - a[f"EF_{w0}"].to_numpy(float)
                ox = float(obs_anoms[f"EF_{w1}"] - obs_anoms[f"EF_{w0}"])
            else:
                x = (m[pat.format(w=w1)] - m[pat.format(w=w0)]).to_numpy(float)
                ox = float(o[pat.format(w=w1)] - o[pat.format(w=w0)])
            rows.append(dict(variable=v, label=lab, units=unit, transition=name, config="ERA5", mean=ox))
            for c in configs:
                xc = x[(m.config == c).to_numpy()]
                xc = xc[np.isfinite(xc)]
                q = np.percentile(xc, [5, 25, 50, 75, 95])
                rows.append(dict(variable=v, label=lab, units=unit, transition=name, config=c, mean=float(xc.mean()),
                                 p05=q[0], p25=q[1], p50=q[2], p75=q[3], p95=q[4],
                                 same_sign=float(np.mean(np.sign(xc) == np.sign(ox))),
                                 reach_era5=float(np.mean(xc / ox >= 1.0)) if ox != 0 else np.nan, n=len(xc)))
    return pd.DataFrame(rows)


def episode_structure(onset: pd.DataFrame, tab: pd.DataFrame, configs, *, bias: str = "amip") -> pd.DataFrame:
    """Each configuration's members by episode structure (notebook 04 per-member flags): separate episodes (as
    observed), merged into one, or neither; with the members' mean T, eddy-ridge and shortwave change into the onset
    phase in each class (does the observed-like structure come with the observed-like transition?)."""
    o = onset[(onset.bias == bias) & onset.config.isin(configs)].copy()
    o["init"] = o.init.astype(str).str[:10]
    t = tab.copy()
    t["init"] = t.init.astype(str).str[:10]
    m = o.merge(t[["config", "init", "member", "ridge_eddy_break", "ridge_eddy_onset", "FSDS_anom_break",
                   "FSDS_anom_onset"]], on=["config", "init", "member"], how="left")
    m["structure"] = np.where(m.separate_episodes.astype(bool), "separate",
                              np.where(m.merged_episodes.astype(bool), "merged", "neither"))
    m["dT"] = m.onset_anomaly - m.break_anomaly
    m["dridge"] = m.ridge_eddy_onset - m.ridge_eddy_break
    m["dFSDS"] = m.FSDS_anom_onset - m.FSDS_anom_break
    out = (m.groupby(["config", "structure"]).agg(n=("dT", "size"), dT=("dT", "mean"), dridge=("dridge", "mean"),
                                                  dFSDS=("dFSDS", "mean")).reset_index())
    out["fraction"] = out.n / out.groupby("config").n.transform("sum")
    return out


# --------------------------------------------------------------------------
# 4. Ridge, EF and shortwave accounting under every ordering
# --------------------------------------------------------------------------
ACCOUNT_PREDICTORS = {"ridge": ("ridge_eddy_onset", 10.0), "EF": ("EF_ATM_pre", 0.1), "shortwave": ("FSDS_anom_onset", 10.0)}


def _sequential(X: np.ndarray, y: np.ndarray, order) -> tuple[np.ndarray, list]:
    """Gram-Schmidt in ``order`` (column indices): coefficients of y on the successive orthogonalized predictors
    and the projection coefficients that orthogonalize each on those before it."""
    cols, proj = [], []
    for k in order:
        x = X[:, k]
        if cols:
            Z = np.column_stack([X[:, j] for j in order[:len(cols)]])
            g = np.linalg.lstsq(Z, x, rcond=None)[0]
            x = x - Z @ g
        else:
            g = np.array([])
        cols.append(x)
        proj.append(g)
    beta = np.linalg.lstsq(np.column_stack(cols), y, rcond=None)[0]
    return beta, proj


def _parts(beta, proj, order, d: np.ndarray) -> np.ndarray:
    """The part of each predictor (in the original order) for the difference vector ``d`` (scaled units)."""
    out = np.zeros(len(d))
    for i, k in enumerate(order):
        dk = d[k] - (proj[i] @ np.array([d[j] for j in order[:i]]) if i else 0.0)
        out[k] = beta[i] * dk
    return out


def ordering_accounting(members: pd.DataFrame, configs, observed: dict, errors: pd.DataFrame, *,
                        y: str = "onset_phase_anomaly", n_boot: int = 500) -> tuple[pd.DataFrame, pd.DataFrame]:
    """The onset-phase shortfall (ensemble mean minus observed, mean of the starts) split into ridge, EF and
    shortwave parts with the within fit on the F20TR members (departures from configuration-and-start means,
    configurations pooled) under every ordering of the three (the first takes the shared variance), their average
    (Shapley) and the ordering-free combined ridge + shortwave part. ``observed``: {name: {predictor column: value}}
    for each observed shortwave source (e.g. ERA5, CERES); ``errors``: (config, reference, error) of the T anomaly
    under each anomaly reference (bridge_reference_bracket). 5-95 % from resampling members within configuration
    and start. Also returns the R2 increments of each ordering (and Shapley)."""
    names = list(ACCOUNT_PREDICTORS)
    cols = [c for c, _ in ACCOUNT_PREDICTORS.values()]
    scale = np.array([s for _, s in ACCOUNT_PREDICTORS.values()])
    m = members[members.config.isin(configs)].dropna(subset=[y, *cols])
    g = m.groupby(["config", "init"])
    dep = m[[y, *cols]] - g[[y, *cols]].transform("mean")
    X, Y = (dep[cols].to_numpy(float) / scale), dep[y].to_numpy(float)
    orders = list(itertools.permutations(range(3)))
    groups = list(g.indices.values())
    pos = {k: i for i, k in enumerate(m.index)}
    groups = [np.array([pos[m.index[j]] for j in gi]) for gi in groups]
    rng = np.random.default_rng(_seed("ordering", y))
    boots = [np.arange(len(Y))] + [np.concatenate([rng.choice(gi, len(gi)) for gi in groups]) for _ in range(n_boot)]
    fits = [{o: _sequential(X[b], Y[b], o) for o in orders} for b in boots]
    ens = m.groupby("config")[cols].mean()          # mean over members = mean of the starts (equal members)
    rows = []
    for src, obs in observed.items():
        for c in configs:
            d = ((ens.loc[c, cols] - pd.Series(obs)[cols]).to_numpy(float)) / scale
            allp = np.array([[_parts(*f[o], o, d) for o in orders] for f in fits])      # (boot, order, predictor)
            shap = allp.mean(1)
            label = lambda o: " > ".join(names[k] for k in o)
            for oi, o in enumerate(orders):
                for k, n in enumerate(names):
                    rows.append(dict(source=src, config=c, ordering=label(o), predictor=n, part=allp[0, oi, k],
                                     lo=np.percentile(allp[1:, oi, k], 5), hi=np.percentile(allp[1:, oi, k], 95)))
            for k, n in enumerate(names):
                rows.append(dict(source=src, config=c, ordering="Shapley", predictor=n, part=shap[0, k],
                                 lo=np.percentile(shap[1:, k], 5), hi=np.percentile(shap[1:, k], 95)))
            comb = allp[:, 0, 0] + allp[:, 0, 2]             # ridge + shortwave: the same under every ordering
            rows.append(dict(source=src, config=c, ordering="any", predictor="ridge + shortwave", part=comb[0],
                             lo=np.percentile(comb[1:], 5), hi=np.percentile(comb[1:], 95)))
            tot = allp[:, 0].sum(1)
            rows.append(dict(source=src, config=c, ordering="any", predictor="all three", part=tot[0],
                             lo=np.percentile(tot[1:], 5), hi=np.percentile(tot[1:], 95)))
            for _, e in errors[errors.config == c].iterrows():
                rows.append(dict(source=src, config=c, ordering="any", predictor=f"left ({e.reference})",
                                 part=e.error - tot[0], lo=e.error - np.percentile(tot[1:], 95),
                                 hi=e.error - np.percentile(tot[1:], 5), error=e.error))
    r2 = []
    ss = float((Y ** 2).sum())
    for o in orders + ["Shapley"]:
        inc = np.zeros(3)
        for oo in (orders if o == "Shapley" else [o]):
            prev = 0.0
            for i in range(3):
                Z = X[:, list(oo[:i + 1])]
                res = Y - Z @ np.linalg.lstsq(Z, Y, rcond=None)[0]
                r = 1 - float((res ** 2).sum()) / ss
                inc[oo[i]] += (r - prev) / (len(orders) if o == "Shapley" else 1)
                prev = r
        lab = o if o == "Shapley" else " > ".join(names[k] for k in o)
        r2 += [dict(ordering=lab, predictor=names[k], r2_added=inc[k]) for k in range(3)]
    return pd.DataFrame(rows), pd.DataFrame(r2)


# --------------------------------------------------------------------------
# 5. Influence of 2012 and dependence on the starts
# --------------------------------------------------------------------------
def _seasonal_scores(o: np.ndarray, f: np.ndarray, years: np.ndarray) -> dict:
    det = lambda v: v - np.polyval(np.polyfit(years, v, 1), years)
    mse, mse_clim = np.mean((f - o) ** 2), np.mean((o - o.mean()) ** 2)
    return dict(ACC=float(np.corrcoef(o, f)[0, 1]), ACC_detrended=float(np.corrcoef(det(o), det(f))[0, 1]),
                spearman=float(stats.spearmanr(o, f)[0]), MSSS=float(1 - mse / mse_clim))


def seasonal_influence(rank: pd.DataFrame, *, target: int = 2012, n_boot: int = 2000) -> tuple[pd.DataFrame, pd.DataFrame]:
    """s2s seasonal skill (``history_seasonal_rank.csv``: per source, statistic and year the ERA5 value and the
    ensemble mean) with all years and without ``target``, with 5-95 % from resampling years; and every year's
    influence (ACC with all years minus ACC without that year), with the rank of ``target`` among them."""
    rows, infl = [], []
    for (src, st), d in rank.groupby(["source", "stat"]):
        d = d.sort_values("year")
        y, o, f = d.year.to_numpy(), d.era5.to_numpy(float), d.ens_mean.to_numpy(float)
        rng = np.random.default_rng(_seed("seasonal", src, st))
        for lab, keep in (("all years", np.ones(len(y), bool)), (f"without {target}", y != target)):
            s = _seasonal_scores(o[keep], f[keep], y[keep])
            idx = np.flatnonzero(keep)
            bs = [_seasonal_scores(o[b], f[b], y[b]) for b in (rng.choice(idx, len(idx)) for _ in range(n_boot))]
            for k, v in s.items():
                vals = np.array([b[k] for b in bs])
                rows.append(dict(source=src, stat=st, years=lab, n=int(keep.sum()), score=k, value=v,
                                 lo=float(np.nanpercentile(vals, 5)), hi=float(np.nanpercentile(vals, 95))))
        full = np.corrcoef(o, f)[0, 1]
        dd = pd.DataFrame(dict(source=src, stat=st, year=y,
                               influence=[full - np.corrcoef(np.delete(o, i), np.delete(f, i))[0, 1] for i in range(len(y))]))
        dd["rank"] = dd.influence.rank(ascending=False).astype(int)
        infl.append(dd)
    infl = pd.concat(infl, ignore_index=True)
    return pd.DataFrame(rows), infl


def start_dependence(anoms: pd.DataFrame, roles: dict, cols, *, terms=("A", "L", "total")) -> pd.DataFrame:
    """For each term of ``roles`` and column: the value per start, the mean of the starts with (i) the pooled 90 %
    interval of 16 (member sampling only, starts independent), (ii) the start-level t interval (the four start
    values as the sample: the starts, 5 days apart, as the replicates of the initialization) and (iii) the range of
    the leave-one-start-out means."""
    rows = []
    for col in cols:
        for term in terms:
            wts = TERMS[term]
            per = sum(v * _start_means(anoms, roles[k], col) for k, v in wts.items())
            var = sum((v ** 2) * (anoms[anoms.config == roles[k]].groupby("init")[col].var(ddof=1)
                                  / anoms[anoms.config == roles[k]].groupby("init")[col].count())
                      for k, v in wts.items())
            d = float(per.mean())
            se_pool = float(np.sqrt(var.sum()) / len(per))
            t = stats.t.ppf(0.95, len(per) - 1) * per.std(ddof=1) / np.sqrt(len(per))
            loso = [float(per.drop(i).mean()) for i in per.index]
            rows.append(dict(term=term, column=col, **{f"start_{str(i)[5:10]}": float(v) for i, v in per.items()},
                             mean=d, pooled_lo=d - 1.645 * se_pool, pooled_hi=d + 1.645 * se_pool,
                             start_lo=d - t, start_hi=d + t, loso_min=min(loso), loso_max=max(loso),
                             same_sign=int((np.sign(per) == np.sign(d)).sum()),
                             pooled_excludes_0=bool(abs(d) > 1.645 * se_pool), start_excludes_0=bool(abs(d) > t)))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Figures (house style: lettered closed panels, one boxed legend at the bottom, no overall title)
# ---------------------------------------------------------------------------
_TERM_COLORS = {"A": "#d95f02", "L": "#1b9e77", "total": "k"}
_TERM_NAMES = {"A": "A (atmosphere)", "L": "L (land)", "total": "total"}
_PRED_COLORS = {"ridge": "#7b3294", "EF": "#1b9e77", "shortwave": "#e66101"}


def _phase_ticks(ax, windows, names, *, labels=True):
    ax.set_xticks(range(len(names)))
    if labels:
        ax.set_xticklabels([f"{PHASE_NAMES.get(w, w)}\n{pd.Timestamp(windows[w][0]):%-d %b}-"
                            f"{pd.Timestamp(windows[w][1]):%-d %b}" for w in names], rotation=30, ha="right")
    ax.set_xlim(-0.6, len(names) - 0.4)


def plot_error_budget(cfg, eb: pd.DataFrame, windows: dict, roles: dict, styles: dict, *, extra=("ERA5CLIMFILL",),
                      title=None, figsize=None):
    """Top: each configuration's ensemble-mean error against the observations by phase (root-zone water in s.d.,
    EF anomaly, T anomaly; 0 = observed); bottom: the share of the E3SM-CLIM/CLIM error that A, L and the total
    remove (90 %, starts independent; open: the start-level interval)."""
    from util.heatwave_history import _line, _lw, _marker, _panel_grid, _shared_legend, _style_panel
    names = [p for p in PHASES if p in set(eb.phase.astype(str))]
    quants = [q for q in QUANTITIES if q in set(eb.quantity.astype(str))]
    configs = list(dict.fromkeys(list(roles.values()) + [c for c in extra if f"error_{c}" in eb]))
    fig, axes = _panel_grid(2, len(quants), figsize=figsize, sharex=True, dates=False, aspect=0.7)
    for j, q in enumerate(quants):
        d = eb[eb.quantity.astype(str) == q].set_index(eb.phase.astype(str)[eb.quantity.astype(str) == q])
        d = d.reindex(names)        # a phase without this quantity (the eddy ridge before the period) stays empty
        lab, unit = QUANTITIES[q]
        ax = axes[0, j]
        for k, c in enumerate(configs):
            x = np.arange(len(names)) + (k - (len(configs) - 1) / 2) * 0.12
            st = styles.get(c, {})
            ax.plot(x, d.loc[names, f"error_{c}"], marker="o", ls="-", color=st.get("color", "k"),
                    lw=_lw(1.4), ms=8 * _lw(1.0), mec="k", mew=_lw(0.5), zorder=3)
        _style_panel(ax, cfg, f"({chr(97 + j)}) {lab}: error", unit, zero=True, dates=False)
        ax = axes[1, j]
        for k, t in enumerate(TERMS):
            x = np.arange(len(names)) + (k - 1) * 0.22
            v = d.loc[names, f"{t}_removed"].to_numpy(float)
            base = -d.loc[names, f"error_{roles['E00']}"].to_numpy(float)
            lo, hi = d.loc[names, f"{t}_lo"].to_numpy(float) / base, d.loc[names, f"{t}_hi"].to_numpy(float) / base
            slo, shi = (d.loc[names, f"{t}_start_lo"].to_numpy(float) / base,
                        d.loc[names, f"{t}_start_hi"].to_numpy(float) / base)
            ax.vlines(x + 0.07, np.minimum(slo, shi), np.maximum(slo, shi), color=_TERM_COLORS[t], lw=_lw(1.0), ls=":")
            ax.errorbar(x, v, yerr=[v - np.minimum(lo, hi), np.maximum(lo, hi) - v], fmt="o", color=_TERM_COLORS[t],
                        ms=9 * _lw(1.0), mec="k", mew=_lw(0.6), capsize=3 * _lw(1.0), lw=_lw(1.6), zorder=3)
        ax.axhline(1, color="0.4", lw=_lw(0.8), ls="--")
        _style_panel(ax, cfg, f"({chr(97 + len(quants) + j)}) {lab}: share of the error removed", "fraction",
                     zero=True, dates=False)
        _phase_ticks(ax, windows, names)
    handles = [_line(styles.get(c, {}).get("color", "k"), config_label(c), marker="o", lw=1.4) for c in configs]
    handles += [_marker("o", _TERM_COLORS[t], _TERM_NAMES[t]) for t in TERMS]
    handles += [_line("0.3", "90 % (starts independent)", lw=1.6), _line("0.3", "start-level 90 %", lw=1.0, ls=":")]
    _shared_legend(fig, handles, title)
    return fig


def plot_start_dependence(cfg, sd: pd.DataFrame, windows: dict, *, quantity: str = "T", title=None, figsize=None):
    """A, L and the total of the T anomaly by phase: each start (grey), the mean with the pooled interval (starts
    independent, as in 16; filled) and with the start-level t interval (the starts as the sample; open)."""
    from util.heatwave_history import _line, _lw, _marker, _panel_grid, _shared_legend, _style_panel
    names = [p for p in PHASES if f"{quantity}_{p}" in set(sd.column)]
    terms = [t for t in TERMS if t in set(sd.term)]
    fig, axes = _panel_grid(1, len(terms), figsize=figsize, sharey=True, dates=False, aspect=0.75)
    scols = [c for c in sd.columns if c.startswith("start_") and c[6:8].isdigit()]
    for k, t in enumerate(terms):
        ax = axes[0, k]
        d = sd[(sd.term == t)].set_index("column")
        for i, p in enumerate(names):
            r = d.loc[f"{quantity}_{p}"]
            ax.plot(np.full(len(scols), i - 0.22), r[scols].to_numpy(float), ".", color="0.55", ms=8 * _lw(1.0))
            ax.errorbar(i - 0.06, r["mean"], yerr=[[r["mean"] - r.pooled_lo], [r.pooled_hi - r["mean"]]], fmt="o",
                        color=_TERM_COLORS[t], ms=9 * _lw(1.0), mec="k", mew=_lw(0.6), capsize=3 * _lw(1.0), lw=_lw(1.6))
            ax.errorbar(i + 0.12, r["mean"], yerr=[[r["mean"] - r.start_lo], [r.start_hi - r["mean"]]], fmt="o",
                        color=_TERM_COLORS[t], mfc="white", ms=9 * _lw(1.0), mew=_lw(1.4), capsize=3 * _lw(1.0),
                        lw=_lw(1.2), ls=":")
        _style_panel(ax, cfg, f"({chr(97 + k)}) {_TERM_NAMES[t]}", "K" if k == 0 else "", zero=True, dates=False)
        _phase_ticks(ax, windows, names)
    handles = [_marker(".", "0.55", "one start", ms=8),
               _marker("o", "0.3", "mean of starts, 90 % with starts independent (members only)"),
               _marker("o", "0.3", f"mean of starts, start-level 90 % (t, {len(scols) - 1} d.o.f.)", mfc="white")]
    _shared_legend(fig, handles, title)
    return fig


def plot_bridge_transfer(cfg, tab: pd.DataFrame, coef: pd.Series, configs, styles: dict, tail: pd.DataFrame,
                         era5_percentile: float, *, ridge: str = "ridge_eddy", title=None, figsize=None):
    """(a) F20TR member departures: simulated onset-phase T against the s2s-predicted a ridge/10 + b EF/0.1
    (coefficients fixed); (b) the 20 configuration-and-start ensemble means; (c) the s2s fit residual by ridge
    quantile, with ERA5's 2012 ridge percentile."""
    from util.heatwave_history import _line, _lw, _marker, _panel_grid, _shared_legend, _style_panel
    rc = f"{ridge}_onset"
    m = tab[tab.config.isin(configs)].copy()
    g = m.groupby(["config", "init"])
    m["y"] = m.onset_phase_anomaly - g.onset_phase_anomaly.transform("mean")
    m["p"] = coef.a * (m[rc] - g[rc].transform("mean")) / 10 + coef.b * (m.EF_ATM_pre - g.EF_ATM_pre.transform("mean")) / 0.1
    e = g[["onset_phase_anomaly", rc, "EF_ATM_pre"]].mean().reset_index()
    e["y"] = e.onset_phase_anomaly - e.onset_phase_anomaly.mean()
    e["p"] = coef.a * (e[rc] - e[rc].mean()) / 10 + coef.b * (e.EF_ATM_pre - e.EF_ATM_pre.mean()) / 0.1
    fig, axes = _panel_grid(1, 3, figsize=figsize, sharex=False, dates=False, aspect=0.85)
    for k, (d, ttl, ms) in enumerate(((m, "(a) members (departures)", 5), (e, "(b) ensemble means (departures)", 10))):
        ax = axes[0, k]
        for c in configs:
            dc = d[d.config == c]
            ax.plot(dc.p, dc.y, "o", color=styles.get(c, {}).get("color", "k"), ms=ms * _lw(1.0), alpha=0.75,
                    mec="k" if k else "none", mew=_lw(0.5))
        lim = np.nanmax(np.abs(np.r_[d.p, d.y])) * 1.08
        ax.plot([-lim, lim], [-lim, lim], ls="--", color="0.3", lw=_lw(1.2))
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        st = _transfer_stats(d.y.to_numpy(float), d.p.to_numpy(float))
        ax.text(0.03, 0.97, f"slope {st['slope']:.2f}, r {st['r']:.2f}", transform=ax.transAxes, va="top")
        _style_panel(ax, cfg, ttl, "simulated (K)", dates=False, xlabel="predicted from s2s (K)")
    ax = axes[0, 2]
    x = np.arange(len(tail))
    ax.errorbar(x, tail.residual, yerr=1.645 * tail.se, fmt="s", color="k", ms=8 * _lw(1.0), capsize=3 * _lw(1.0),
                lw=_lw(1.4))
    ax.set_xticks(x)
    ax.set_xticklabels([f"{q}\n{r:+.0f} m" for q, r in zip(tail.ridge_quantiles, tail.ridge)], rotation=45, ha="right")
    ax.axvline(len(tail) - 1.5, color="#e66101", lw=_lw(1.4), ls=":")
    ax.text(len(tail) - 1.55, ax.get_ylim()[0], f"ERA5 2012: {era5_percentile:.0f}th pct ", color="#e66101",
            va="bottom", ha="right")
    _style_panel(ax, cfg, "(c) s2s fit residual by eddy ridge", "residual (K)", zero=True, dates=False,
                 xlabel="ridge quantile (mean)")
    handles = [_marker("o", styles.get(c, {}).get("color", "k"), config_label(c)) for c in configs]
    handles += [_line("0.3", "1:1", ls="--", lw=1.2), _marker("s", "k", "(c) mean residual, 90 %")]
    _shared_legend(fig, handles, title)
    return fig


def plot_transitions(cfg, tr: pd.DataFrame, configs, styles: dict, *, title=None, figsize=None):
    """Member changes across the two transitions (rows) of T, eddy ridge, shortwave and EF (columns): box 25-75 %,
    whiskers 5-95 %, median line, mean dot per configuration; ERA5's change dashed."""
    from util.heatwave_history import _line, _lw, _marker, _panel_grid, _patch, _shared_legend, _style_panel
    vars_ = list(TRANSITION_VARIABLES)
    fig, axes = _panel_grid(len(TRANSITIONS), len(vars_), figsize=figsize, sharex=True, dates=False, aspect=0.8)
    k = 0
    for i, name in enumerate(TRANSITIONS):
        for j, v in enumerate(vars_):
            ax = axes[i, j]
            d = tr[(tr.variable == v) & (tr.transition == name)].set_index("config")
            for x, c in enumerate(configs):
                r = d.loc[c]
                col = styles.get(c, {}).get("color", "k")
                ax.add_patch(__import__("matplotlib").patches.Rectangle((x - 0.3, r.p25), 0.6, r.p75 - r.p25,
                                                                         facecolor=col, alpha=0.45, edgecolor=col))
                ax.vlines(x, r.p05, r.p95, color=col, lw=_lw(1.4))
                ax.hlines(r.p50, x - 0.3, x + 0.3, color="k", lw=_lw(1.4))
                ax.plot(x, r["mean"], "o", color=col, mec="k", ms=8 * _lw(1.0), mew=_lw(0.6), zorder=4)
            ax.axhline(d.loc["ERA5", "mean"], color="k", ls="--", lw=_lw(1.8))
            lab, unit = TRANSITION_VARIABLES[v][1:]
            _style_panel(ax, cfg, f"({chr(97 + k)}) {lab}, {name}", unit if unit else "", zero=True, dates=False,
                         grid="y")
            ax.set_xticks(range(len(configs)))
            ax.set_xticklabels([config_label(c) for c in configs], rotation=40, ha="right")
            ax.set_xlim(-0.6, len(configs) - 0.4)
            k += 1
    handles = [_patch(styles.get(c, {}).get("color", "k"), config_label(c), alpha=0.6) for c in configs]
    handles += [_line("k", "ERA5", ls="--", lw=1.8), _line("k", "median", lw=1.4),
                _marker("o", "0.5", "mean")]
    _shared_legend(fig, handles, title)
    return fig


def plot_ordering(cfg, acc: pd.DataFrame, configs, *, source: str = "ERA5", title=None, figsize=None):
    """Per configuration: the ridge, EF and shortwave parts of the onset-phase shortfall under each ordering of the
    three and their Shapley average (stacked; 90 % on each part), with the ordering-free ridge + shortwave and the
    total of the three."""
    from util.heatwave_history import _line, _lw, _panel_grid, _patch, _shared_legend, _style_panel
    a = acc[acc.source == source]
    orders = [o for o in dict.fromkeys(a.ordering) if o not in ("any",)]
    fig, axes = _panel_grid(1, len(configs), figsize=figsize, sharey=True, dates=False, aspect=0.9)
    for k, c in enumerate(configs):
        ax = axes[0, k]
        d = a[a.config == c]
        for i, o in enumerate(orders):
            bottom = 0.0
            for p in ACCOUNT_PREDICTORS:
                r = d[(d.ordering == o) & (d.predictor == p)].iloc[0]
                ax.bar(i, r.part, bottom=bottom, color=_PRED_COLORS[p], width=0.7, edgecolor="k", lw=_lw(0.5))
                ax.vlines(i + 0.2, bottom + r.lo, bottom + r.hi, color="k", lw=_lw(1.0))
                bottom += r.part
        comb = d[d.predictor == "ridge + shortwave"].iloc[0]
        ax.axhspan(comb.lo, comb.hi, color="#7b3294", alpha=0.12, zorder=0)
        ax.axhline(comb.part, color="#7b3294", ls="--", lw=_lw(1.4))
        err = d[d.predictor.str.startswith("left (amip")]
        if len(err):
            ax.axhline(err.iloc[0].error, color="k", ls=":", lw=_lw(1.6))
        ax.set_xticks(range(len(orders)))
        ax.set_xticklabels([o.replace("shortwave", "SW").replace(" > ", ">") for o in orders], rotation=45, ha="right")
        _style_panel(ax, cfg, f"({chr(97 + k)}) {config_label(c)}", "K" if k == 0 else "", zero=True, dates=False,
                     grid="y")
    handles = [_patch(_PRED_COLORS[p], f"{p} part") for p in ACCOUNT_PREDICTORS]
    handles += [_line("#7b3294", "ridge + shortwave (any ordering), 90 %", ls="--", lw=1.4),
                _line("k", "onset-phase error (AMIP reference)", ls=":", lw=1.6)]
    _shared_legend(fig, handles, title)
    return fig


def plot_seasonal_influence(cfg, scores: pd.DataFrame, infl: pd.DataFrame, labels: dict, *, target: int = 2012,
                            stat: str = "HWF", title=None, figsize=None):
    """(a, b) every year's influence on the HWF ACC per source (ACC with all years minus without the year; the
    target year highlighted); (c) ACC and detrended ACC with all years and without the target year, 90 %."""
    from util.heatwave_history import COLORS, _line, _lw, _marker, _panel_grid, _patch, _shared_legend, _style_panel
    srcs = list(dict.fromkeys(infl.source))
    fig, axes = _panel_grid(1, len(srcs) + 1, figsize=figsize, sharex=False, dates=False, aspect=0.75,
                            width_ratios=[1.4] * len(srcs) + [1])
    for k, s in enumerate(srcs):
        ax = axes[0, k]
        d = infl[(infl.source == s) & (infl.stat == stat)]
        ax.bar(d.year, d.influence, color=["#c51b7d" if y == target else COLORS.get(s, "0.5") for y in d.year],
               width=0.8)
        _style_panel(ax, cfg, f"({chr(97 + k)}) {labels.get(s, s)}: influence of each year on the {stat} ACC",
                     "ACC change" if k == 0 else "", zero=True, dates=False, xlabel="year left out", grid="y")
    ax = axes[0, -1]
    i = 0
    ticks = []
    for s in srcs:
        for sc in ("ACC", "ACC_detrended"):
            for j, yrs in enumerate(("all years", f"without {target}")):
                r = scores[(scores.source == s) & (scores.stat == stat) & (scores.score == sc) & (scores.years == yrs)].iloc[0]
                ax.errorbar(i + 0.18 * (2 * j - 1), r.value, yerr=[[r.value - r.lo], [r.hi - r.value]], fmt="o",
                            color=COLORS.get(s, "k"), mfc="white" if j else COLORS.get(s, "k"), ms=9 * _lw(1.0),
                            mew=_lw(1.4), capsize=3 * _lw(1.0), lw=_lw(1.4))
            ticks.append(f"{labels.get(s, s)}\n{sc.replace('_', ' ')}")
            i += 1
    ax.set_xticks(range(i))
    ax.set_xticklabels(ticks, rotation=40, ha="right")
    _style_panel(ax, cfg, f"({chr(97 + len(srcs))}) {stat} skill", "ACC", zero=True, dates=False, grid="y")
    handles = [_patch(COLORS.get(s, "0.5"), labels.get(s, s)) for s in srcs] + [_patch("#c51b7d", str(target))]
    handles += [_marker("o", "0.3", "all years, 90 %"), _marker("o", "0.3", f"without {target}", mfc="white")]
    _shared_legend(fig, handles, title)
    return fig
