"""The coupled S2S onset sensitivity applied to the 2012 F20TR hindcasts (``jupyter/hind_heatwave_2012`` notebook 15).

The 1980-2018 May-1 coupled hindcasts (``jupyter/s2s_heatwave_history`` notebook 25) share the EAM v3 / ELM physics
with the 2012 F20TR hindcasts. From many member-years on fixed calendar windows they give the model's onset
sensitivity

    T2m(onset phase) = a * ridge / 10 m + b * EF(pre-onset) / 0.1     (anomalies, member departures)

which is used here as an external, independently estimated sensitivity:

* **Bridge 1, expected land effect.** For each initialization contrast and start, the simulated ensemble-mean
  difference of the onset-phase T2m against a * (ridge difference) + b * (EF difference): is the small, undetected
  land effect of notebook 11 the size the model's physics implies for the EF change that DART land produces?
* **Bridge 2, wet-bias and ridge-deficit cost.** For each configuration and start, the onset-phase T2m shortfall
  against ERA5 split into a * (ridge error) + b * (EF error) + residual: how much of the missing warming the model's
  own sensitivity attributes to the too-wet pre-onset surface and how much to the weak ridge.

Same definitions on both sides: regional land means of 35-45N, 105-85W; EF = LH / (LH + SH) of the regional means,
averaged over the pre-onset week; the ridge-box (35-50N, 110-80W) Z500 anomaly and the eddy ridge (box minus the
CONUS map-box mean) over the onset phase (onset day and 7 after). The coefficients are within-model associations
(member departures), not causal effects; applying b to a mean-state EF bias assumes the relation holds across that
range (checked with the EF terciles of the coupled set).
"""
from __future__ import annotations

import zlib

import numpy as np
import pandas as pd

from configs.fcst_init_experiment_config import config_label
from configs.output_paths import workflow_output_dirs
from util.heatwave_history import BRIDGE_TERMS, definition_subdirs, fit_onset_sensitivity

S2S_WORKFLOW = "s2s_heatwave_history"
RIDGE_LABELS = {"ridge": "box ridge", "ridge_eddy": "eddy ridge"}
DRIFT_DOMAINS = ("region", "CONUS land")
DRIFT_CONTROL = "CLIM_BASE"     # E3SM-CLIM/CLIM: states of FREE_CLIM, a branch of v3.LR.amip_0101 (1 Jan 2011)


def _seed(*keys) -> int:
    return zlib.crc32("|".join(map(str, keys)).encode())


def _s2s_data_dir(output_root, definition):
    return workflow_output_dirs(S2S_WORKFLOW, *definition_subdirs(definition), output_root=output_root,
                                create=False)[0]


def s2s_data_dir(output_root, definition: str):
    """Data directory of ``s2s_heatwave_history`` for ``definition`` (the gridded and compatibility products)."""
    return _s2s_data_dir(output_root, definition)


def s2s_coefficients(output_root, definition: str) -> pd.DataFrame:
    """The coefficient table of ``s2s_heatwave_history`` notebook 25 (``history_bridge_coefficients.csv``) for
    the heat wave ``definition`` of the 2012 study (the same event temperature on both sides)."""
    data_dir = _s2s_data_dir(output_root, definition)
    f = data_dir / "history_bridge_coefficients.csv"
    if not f.is_file():
        raise FileNotFoundError(f"{f}: run jupyter/s2s_heatwave_history/25 first")
    return pd.read_csv(f)


def s2s_dependence(output_root, definition: str) -> pd.DataFrame | None:
    data_dir = _s2s_data_dir(output_root, definition)
    f = data_dir / "history_bridge_ef_dependence.csv"
    return pd.read_csv(f) if f.is_file() else None


S2S_WINDOW = "2012 onset window"   # the s2s window at the detected 2012 onset of the definition (as the windows here)


def pick(coefs: pd.DataFrame, *, group="pooled", spec="within", windows=S2S_WINDOW, ridge="ridge_eddy") -> pd.Series:
    r = coefs[(coefs.group == group) & (coefs.spec == spec) & (coefs.windows == windows) & (coefs.ridge_index == ridge)]
    if r.empty:
        raise KeyError((group, spec, windows, ridge))
    return r.iloc[0]


def f20tr_fits(tab: pd.DataFrame, configs, n_boot: int = 1000, window: str = "2012 observed event") -> pd.DataFrame:
    """The same fit on the 2012 members (notebook 14's ``circulation_members``): member departures from their
    configuration-and-start mean, per configuration and pooled, members resampled. ``window``: label of the
    windows used (they follow the observed event of the heat wave definition)."""
    m = tab[tab.config != "ERA5"].copy()
    m["uid"] = np.arange(len(m))
    rows = []
    for name, g in [(c, m[m.config == c]) for c in configs] + [("pooled", m[m.config.isin(configs)])]:
        for ridge in ("ridge", "ridge_eddy"):
            r = fit_onset_sensitivity(g, spec="within", ridge=ridge, by_group=["config", "init"], cluster="uid",
                                      y="onset_phase_anomaly", ef="EF_ATM_pre", n_boot=n_boot,
                                      seed=_seed("f20tr", name, ridge))
            rows.append(dict(group=name, spec="within", windows=window, ridge_index=ridge, **r))
    return pd.DataFrame(rows)


def expected_contrasts(tab: pd.DataFrame, contrasts, coef: pd.Series, *, ridge: str = "ridge_eddy",
                       n_boot: int = 2000) -> pd.DataFrame:
    """Bridge 1. Per contrast a - b and start: the simulated ensemble-mean difference of the onset-phase T2m, the
    differences of EF (pre-onset) and ridge (onset phase), and the parts expected from the coupled-model
    sensitivity: land = b * dEF / 0.1, circulation = a * dridge / 10. Intervals: members resampled within the start
    (simulated) and the coefficient's 5-95 % range (expected land part); ``pooled``: mean of the starts."""
    rc = f"{ridge}_onset"
    m = tab[tab.config != "ERA5"]
    rows = []
    for a, b in contrasts:
        sims, dEFs, dRs, boots, bootEF = [], [], [], [], []
        for init in sorted(m.init.unique()):
            xa, xb = m[(m.config == a) & (m.init == init)], m[(m.config == b) & (m.init == init)]
            if len(xa) < 3 or len(xb) < 3:
                continue
            sim = xa.onset_phase_anomaly.mean() - xb.onset_phase_anomaly.mean()
            dEF = xa.EF_ATM_pre.mean() - xb.EF_ATM_pre.mean()
            dR = xa[rc].mean() - xb[rc].mean()
            rng = np.random.default_rng(_seed(a, b, init, ridge))
            ia, ib = rng.integers(0, len(xa), (n_boot, len(xa))), rng.integers(0, len(xb), (n_boot, len(xb)))
            bt = xa.onset_phase_anomaly.values[ia].mean(1) - xb.onset_phase_anomaly.values[ib].mean(1)
            be = xa.EF_ATM_pre.values[ia].mean(1) - xb.EF_ATM_pre.values[ib].mean(1)
            sims.append(sim); dEFs.append(dEF); dRs.append(dR); boots.append(bt); bootEF.append(be)
            rows.append(_expected_row(a, b, init, sim, dEF, dR, bt, be, coef))
        if sims:
            rows.append(_expected_row(a, b, "pooled", np.mean(sims), np.mean(dEFs), np.mean(dRs),
                                      np.mean(boots, 0), np.mean(bootEF, 0), coef))
    out = pd.DataFrame(rows)
    out.attrs["ridge"] = ridge
    return out


def _expected_row(a, b, init, sim, dEF, dR, bt, be, coef) -> dict:
    land = coef.b * dEF / 0.1
    circ = coef.a * dR / 10.0
    land_range = sorted([coef.b_lo * dEF / 0.1, coef.b_hi * dEF / 0.1])
    return dict(contrast=f"{a} - {b}", a=a, b=b, init=init, simulated=sim, sim_lo=np.quantile(bt, 0.05),
                sim_hi=np.quantile(bt, 0.95), dEF=dEF, dEF_lo=np.quantile(be, 0.05), dEF_hi=np.quantile(be, 0.95),
                dridge=dR, expected_land=land, land_lo=land_range[0], land_hi=land_range[1], expected_circulation=circ,
                expected_total=land + circ, residual=sim - land - circ)


def error_decomposition(tab: pd.DataFrame, obs_ef: float, coef: pd.Series, *, ridge: str = "ridge_eddy",
                        b_wet: float | None = None) -> pd.DataFrame:
    """Bridge 2. Per configuration and start (and the mean of the starts): the ensemble-mean onset-phase T2m error
    against ERA5 split into the ridge part a * (ridge - ridge_ERA5) / 10, the EF part b * (EF - EF_ERA5) / 0.1 and
    the residual. ``b_wet``: an alternative EF coefficient (e.g. the slope of the wettest EF tercile)."""
    rc = f"{ridge}_onset"
    o = tab[tab.config == "ERA5"].iloc[0]
    m = tab[tab.config != "ERA5"]
    rows = []
    for (c, init), g in list(m.groupby(["config", "init"], sort=False)) + [((c, "mean of starts"), m[m.config == c])
                                                                          for c in m.config.unique()]:
        err = g.onset_phase_anomaly.mean() - o.onset_phase_anomaly
        dR, dEF = g[rc].mean() - o[rc], g.EF_ATM_pre.mean() - obs_ef
        ridge_part, ef_part = coef.a * dR / 10.0, coef.b * dEF / 0.1
        row = dict(config=c, init=init, error=err, ridge_error=dR, EF_error=dEF, ridge_part=ridge_part,
                   ridge_part_lo=coef.a_lo * dR / 10.0, ridge_part_hi=coef.a_hi * dR / 10.0,
                   EF_part=ef_part, residual=err - ridge_part - ef_part)
        row["EF_part_lo"], row["EF_part_hi"] = sorted([coef.b_lo * dEF / 0.1, coef.b_hi * dEF / 0.1])
        if b_wet is not None:
            row["EF_part_wet_tercile"] = b_wet * dEF / 0.1
        rows.append(row)
    return pd.DataFrame(rows)


def s2s_compatibility(output_root, definition: str) -> pd.DataFrame:
    """``history_compatibility.csv`` of ``s2s_heatwave_history`` (notebook 00) for ``definition``: the May-1 coupled
    drift D of each source by calendar day (row = lead day - 1 from 1 May) and the AMIP bias B removed here."""
    f = _s2s_data_dir(output_root, definition) / "history_compatibility.csv"
    if not f.is_file():
        raise FileNotFoundError(f"{f}: run jupyter/s2s_heatwave_history/00 first")
    return pd.read_csv(f)


def reference_bracket(dec: pd.DataFrame, compat: pd.DataFrame, onset_phase, *, variable: str = "TREFHT",
                      measured: pd.DataFrame | None = None, control: str = DRIFT_CONTROL) -> pd.DataFrame:
    """The symmetric reference test (``s2s_heatwave_history`` 25, section 5c) applied to bridge 2. The 2012 anomalies
    are against the AMIP climatology (``amip``: the runs assumed to carry the whole AMIP bias B) or the ERA5 one
    (``none``: none of it). The coupled May-1 runs, at the same lead days, carry the excess X = D - B on top of B
    (drift beyond the AMIP bias: interactive ocean, initialization). Per configuration and start (and the mean of the
    starts): B on the onset-phase dates, X at that start's onset-phase lead days (mean of the coupled sources), and
    the bridge-2 error, ridge share and residual with D = 0 (``none``), D = B (``amip``) and D = B + X
    (``coupled-like``: if the runs drifted as the coupled ones do at these leads). Only the T2m anomaly changes; the
    ridge and EF parts are those of ``dec``. With ``measured`` (``drift_excess``): D = B + X of the run itself
    (``control-based``; X = 0 for the drift-free ``control``). X there takes up every onset-phase difference from the
    control that the ridge and EF differences do not explain, so under ``control-based`` every configuration's
    residual equals the control's by construction: it is the end of the range where all of that difference is drift,
    ``amip`` the end where none of it is."""
    B = compat[f"{variable}: AMIP - ERA5 (monthly clim)"].to_numpy(float)
    D = np.nanmean([compat[c].to_numpy(float) for c in compat.columns
                    if c.startswith(f"{variable}: ") and c.endswith(" - ERA5 (daily)")], 0)
    dates = pd.date_range(*onset_phase, freq="D")
    rows_cal = compat.date.isin(dates.strftime("%m-%d")).to_numpy()
    b_on = float(np.nanmean(B[rows_cal]))
    per_start = {}
    for init in dec.init.unique():
        if init == "mean of starts":
            continue
        lead = (dates - pd.Timestamp(init)).days.to_numpy()          # 0-based: row of the coupled lead day
        lead = lead[(lead >= 0) & (lead < len(D))]
        per_start[init] = (int(lead.min()) + 1, int(lead.max()) + 1, float(np.nanmean(D[lead] - B[lead])))
    rows = []
    for r in dec.itertuples():
        if r.init == "mean of starts":
            l0 = min(v[0] for v in per_start.values()); l1 = max(v[1] for v in per_start.values())
            x = float(np.mean([v[2] for v in per_start.values()]))
        else:
            l0, l1, x = per_start[r.init]
        parts = r.ridge_part + r.EF_part
        refs = [("none", b_on), ("amip", 0.0), ("coupled-like", -x)]
        if measured is not None:
            xm = 0.0 if r.config == control else measured.set_index(["config", "init"]).X.get((r.config, r.init), np.nan)
            refs.append(("control-based", -float(xm)))
        for ref, shift in refs:
            err = r.error + shift
            rows.append(dict(config=r.config, init=r.init, onset_leads=f"{l0}-{l1}", B=b_on, X=x, reference=ref,
                             error=err, ridge_part=r.ridge_part, EF_part=r.EF_part, residual=err - parts,
                             ridge_share=r.ridge_part / err if err else np.nan))
    return pd.DataFrame(rows)


def drift_control(case, configs, onset_phase, *, control: str = DRIFT_CONTROL, weeks=range(1, 9)) -> pd.DataFrame:
    """Drift of the 2012 runs measured against a drift-free member of the same set. ``control`` starts from the
    model's own free-running state on the start date (a continuation of the AMIP member ``v3.LR.amip_0101``), so its
    anomaly against the AMIP climatology carries no drift: the AMIP bias B is in it from day 1. A configuration
    started from observed states that still lacked part of B would be colder than the control; 2012 information
    (dry land, the initial circulation) would make it warmer. Per configuration, start and window (lead weeks; the
    onset phase on its calendar days) and domain (the heat wave region; CONUS land of the map box): the ensemble-mean
    anomaly of the definition temperature against the AMIP climatology (``anom_amip``), B and the ERA5 anomaly on
    the same days, and the difference to the control (``minus_control``)."""
    from util.fcst_init_data import region_masks
    from util.heatwave_case import region_mean, region_weights
    cfg, o = case.cfg, case.obs
    T = cfg.temperature_variable
    conus = region_masks([dict(name="CONUS", lat=cfg.map_box["lat"], lon=cfg.map_box["lon"], mask="land")],
                         o.T.lat.values, o.T.lon.values,
                         land_support_dir=cfg.paths.land_support_dir).isel(region=0, drop=True)
    weights = {"region": o.w, "CONUS land": region_weights(conus)}
    B = o.clim.clim_amip - o.clim.clim_obs
    A = o.T - o.clim.clim_obs
    times = pd.DatetimeIndex(o.times)
    rows = []
    for c in configs:
        fld = case.field(c, T)
        for init in case.inits:
            x = case.on_calendar(fld, init).mean("member") - o.clim.clim_amip
            t0 = pd.Timestamp(init)
            wins = [(f"wk {w}", t0 + pd.Timedelta(days=7 * (w - 1)), t0 + pd.Timedelta(days=7 * w - 1)) for w in weeks]
            wins.append(("onset phase", pd.Timestamp(onset_phase[0]), pd.Timestamp(onset_phase[1])))
            for name, a, b in wins:
                if a < times[0] or b > times[-1]:
                    continue
                sl = dict(time=slice(np.datetime64(a, "ns"), np.datetime64(b, "ns")))
                for dom, w in weights.items():
                    rows.append(dict(config=c, init=str(t0.date()), window=name,
                                     leads=f"{(a - t0).days + 1}-{(b - t0).days + 1}", domain=dom,
                                     anom_amip=float(region_mean(x.sel(**sl).mean("time"), w)),
                                     B=float(region_mean(B.sel(**sl).mean("time"), w)),
                                     ERA5_anom=float(region_mean(A.sel(**sl).mean("time"), w))))
    t = pd.DataFrame(rows)
    key = ["init", "window", "domain"]
    ctl = t[t.config == control].set_index(key).anom_amip
    t["minus_control"] = t.anom_amip.to_numpy() - ctl.reindex(pd.MultiIndex.from_frame(t[key])).to_numpy()
    return t


def drift_control_summary(t: pd.DataFrame, *, control: str = DRIFT_CONTROL) -> pd.DataFrame:
    """Mean of the starts per configuration, window and domain, with the number of starts warmer than the control
    and the 2012 information the ``none`` reference would require (B + minus_control: the warming the runs' own
    2012 signal would have to supply for them to carry none of B)."""
    g = t[t.config != control].groupby(["domain", "window", "config"], sort=False)
    out = g.agg(anom_amip=("anom_amip", "mean"), minus_control=("minus_control", "mean"),
                min_start=("minus_control", "min"), max_start=("minus_control", "max"),
                warmer_starts=("minus_control", lambda v: int((v > 0).sum())), n_starts=("minus_control", "size"),
                B=("B", "mean"), ERA5_anom=("ERA5_anom", "mean")).reset_index()
    out["info_needed_for_none"] = out.B + out.minus_control
    return out


def drift_excess(tab: pd.DataFrame, coef: pd.Series, configs, *, control: str = DRIFT_CONTROL, ridge: str = "ridge_eddy",
                 n_boot: int = 1000) -> pd.DataFrame:
    """The 2012 runs' own drift beyond the AMIP bias, X = D - B, on the onset phase over the heat wave region. Against
    the drift-free control (D = B by construction) a configuration's onset-phase anomaly differs by its 2012
    information plus X. The information is taken as what the model's own onset sensitivity (``coef``: a per 10 m of
    ridge, b per 0.1 of pre-onset EF) gives for its ridge and EF differences from the control; X is what is left:

        X = d T(onset phase) - a d ridge / 10 - b d EF / 0.1      (ensemble means, configuration minus control)

    Per configuration and start, and the mean of the starts (starts independent); 5-95 % from resampling the members
    of both ensembles (the coefficient uncertainty is not included). The control's own X is 0. X is an upper
    estimate of the drift excess: it also holds any 2012 information beyond the ridge and EF (e.g. clouds)."""
    rng = np.random.default_rng(_seed("drift_excess", ridge))
    col = f"{ridge}_onset"
    m = tab[tab.config != "ERA5"]
    rows = []
    for c in configs:
        if c == control:
            continue
        boots = []
        for init in sorted(m.init.unique()):
            g, h = m[(m.config == c) & (m.init == init)], m[(m.config == control) & (m.init == init)]
            G = g[["onset_phase_anomaly", col, "EF_ATM_pre"]].to_numpy(float)
            H = h[["onset_phase_anomaly", col, "EF_ATM_pre"]].to_numpy(float)

            def x_of(gm, hm):
                d = gm - hm
                return d[..., 0] - coef.a * d[..., 1] / 10 - coef.b * d[..., 2] / 0.1, d

            x, d = x_of(G.mean(0), H.mean(0))
            bg = G[rng.integers(0, len(G), (n_boot, len(G)))].mean(1)
            bh = H[rng.integers(0, len(H), (n_boot, len(H)))].mean(1)
            xb = x_of(bg, bh)[0]
            boots.append(xb)
            rows.append(dict(config=c, init=init, simulated=d[0], dridge=d[1], dEF=d[2],
                             expected_information=d[0] - x, X=x, X_lo=np.quantile(xb, 0.05), X_hi=np.quantile(xb, 0.95)))
        xs = [r["X"] for r in rows if r["config"] == c]
        mb = np.mean(boots, 0)
        sub = [r for r in rows if r["config"] == c]
        rows.append(dict(config=c, init="mean of starts", simulated=np.mean([r["simulated"] for r in sub]),
                         dridge=np.mean([r["dridge"] for r in sub]), dEF=np.mean([r["dEF"] for r in sub]),
                         expected_information=np.mean([r["expected_information"] for r in sub]), X=float(np.mean(xs)),
                         X_lo=np.quantile(mb, 0.05), X_hi=np.quantile(mb, 0.95)))
    return pd.DataFrame(rows)


def pattern_drift_validation(cfg, coupled: dict, obs: np.ndarray, years, clim: "xr.Dataset", weeks=range(1, 14)):
    """Tested and rejected: a single-year drift estimate from the pattern of the errors. For each coupled May-1 year
    (``coupled``: source -> (year, day, lat, lon) ensemble means; ``obs`` the same for ERA5) and lead week, the
    CONUS-land error map E = model - ERA5 is regressed (no intercept, cos-lat weights) on the AMIP-bias map B and the
    ERA5 anomaly map, and f B over the heat wave region is compared with the coupled drift D there (mean of the
    years). Returns per week: B, D, and the mean and spread over years of the estimate."""
    from util.fcst_init_data import region_masks
    lat, lon = clim.lat.values, clim.lon.values
    land = region_masks([dict(name="CONUS", lat=cfg.map_box["lat"], lon=cfg.map_box["lon"], mask="land")], lat, lon,
                        land_support_dir=cfg.paths.land_support_dir).isel(region=0).values.astype(bool)
    reg = region_masks([dict(cfg.region)], lat, lon,
                       land_support_dir=cfg.paths.land_support_dir).isel(region=0).values.astype(bool)
    w = np.cos(np.deg2rad(lat))[:, None] * np.ones(lon.size)
    Bm = (clim.clim_amip - clim.clim_obs).values
    Co = clim.clim_obs.values
    em = np.mean([v for v in coupled.values()], 0)

    def rm(a, m):
        return float(np.nansum(a * w * m) / np.sum(w * m))

    rows = []
    for wk in weeks:
        d = slice(7 * (wk - 1), 7 * wk)
        Bw = Bm[d].mean(0)
        b_box, d_box = rm(Bw, reg), rm((em[:, d] - obs[:, d]).mean((0, 1)), reg)
        est = []
        for i in range(len(years)):
            E, A = (em[i, d] - obs[i, d]).mean(0), (obs[i, d] - Co[d]).mean(0)
            ok = land & np.isfinite(E) & np.isfinite(A) & np.isfinite(Bw)
            sw = np.sqrt(w[ok])
            f = np.linalg.lstsq(np.column_stack([Bw[ok], A[ok]]) * sw[:, None], E[ok] * sw, rcond=None)[0][0]
            est.append(f * b_box)
        rows.append(dict(week=wk, B=b_box, D=d_box, estimate=float(np.mean(est)), estimate_sd=float(np.std(est, ddof=1)),
                         estimate_minus_D=float(np.mean(est)) - d_box))
    return pd.DataFrame(rows)


def plot_drift_control(cfg, t: pd.DataFrame, configs, styles: dict, *, control: str = DRIFT_CONTROL, title=None,
                       figsize=None):
    """(a, b) Ensemble-mean anomaly against the AMIP climatology by lead week (mean of the starts) over the heat wave
    region and CONUS land: the drift-free control, the configurations started from observed states, the AMIP bias B
    (what the ``none`` reference adds) and ERA5. (c, d) Difference to the control by lead week, each start (small)
    and their mean (large); below zero would mean the runs still lack part of B."""
    from util.heatwave_history import _line, _lw, _marker, _panel_grid, _shared_legend, _style_panel, temperature_name
    fig, axes = _panel_grid(2, 2, figsize=figsize, sharex=True, dates=False, aspect=0.55)
    wk = t[t.window.str.startswith("wk ")]
    for j, dom in enumerate(DRIFT_DOMAINS):
        d = wk[wk.domain == dom].assign(week=lambda f: f.window.str[3:].astype(int))
        ax = axes[0, j]
        m = d.groupby(["config", "week"]).agg(a=("anom_amip", "mean"), B=("B", "mean"), E=("ERA5_anom", "mean"))
        for c in configs:
            if c not in m.index.get_level_values(0):
                continue
            r = m.loc[c]
            col = styles.get(c, {}).get("color", "0.4")
            ax.plot(r.index, r.a, "o-" if c != control else "s--", color=col, lw=_lw(2.4 if c == control else 1.8),
                    ms=8 * _lw(1.0), mec="k", mew=_lw(0.6), zorder=3 + (c == control))
        r = m.loc[control]
        ax.plot(r.index, r.B, "D:", color="0.15", mfc="w", lw=_lw(2.2), ms=8 * _lw(1.0), zorder=5)
        ax.plot(r.index, r.E, "-", color="k", lw=_lw(2.6), zorder=6)
        _style_panel(ax, cfg, f"({'ab'[j]}) {temperature_name(cfg)}, {dom}: anomaly vs AMIP climatology", "K",
                     zero=True, dates=False)
        ax = axes[1, j]
        for c in configs:
            if c == control or c not in set(d.config):
                continue
            col = styles.get(c, {}).get("color", "0.4")
            r = d[d.config == c]
            off = (configs.index(c) - len(configs) / 2) * 0.06
            ax.plot(r.week + off, r.minus_control, ".", color=col, ms=7 * _lw(1.0), alpha=0.7)
            mm = r.groupby("week").minus_control.mean()
            ax.plot(mm.index + off, mm.values, "o-", color=col, lw=_lw(1.8), ms=10 * _lw(1.0), mec="k", mew=_lw(0.6))
        _style_panel(ax, cfg, f"({'cd'[j]}) {dom}: minus the drift-free control", "K", zero=True, dates=False,
                     xlabel="lead week")
        ax.set_xticks(sorted(d.week.unique()))
        ax.set_xticklabels([f"wk {w}" for w in sorted(d.week.unique())])
    handles = [_line(styles.get(c, {}).get("color", "0.4"), config_label(c) + (" (drift-free control)" if c == control else ""),
                     ls="--" if c == control else "-") for c in configs]
    handles += [_line("0.15", "AMIP bias B (added by `none`)", ls=":", lw=2.2), _line("k", "ERA5", lw=2.6),
                _marker("o", "0.4", "mean of starts", ms=10), _marker(".", "0.4", "one start", ms=8)]
    _shared_legend(fig, handles, title)
    return fig


# ---------------------------------------------------------------------------
# Figures (the s2s_heatwave_history style: cfg first, panel grid, lettered panels, one shared legend, no overall
# title unless ``title`` is given)
# ---------------------------------------------------------------------------
LAND_COLOR, RIDGE_COLOR, RESIDUAL_COLOR = "#8c564b", "#1f6fbf", "0.75"


def plot_coefficients(cfg, s2s: pd.DataFrame, f20: pd.DataFrame, configs, styles: dict, *, ridge: str = "ridge_eddy",
                      title=None, figsize=None):
    """a (ridge) and b (EF), 5-95 %: the coupled S2S estimates (within: all windows and the 2012 onset window; ERA5
    total) and the 2012 F20TR estimates per configuration and pooled (within configuration and start); dotted: the
    coupled 2012-onset-window value, the one the bridges use."""
    from util import heatwave_history as H
    from util.fcst_init_plotting import fs
    items = [("coupled S2S, all windows", pick(s2s, windows="all", ridge=ridge), RIDGE_COLOR, "o"),
             ("coupled S2S, 2012 onset window", pick(s2s, ridge=ridge), RIDGE_COLOR, "D"),
             ("ERA5 (total), all windows", pick(s2s, group="ERA5", spec="total", windows="all", ridge=ridge), "k", "o"),
             ("ERA5 (total), 2012 onset window", pick(s2s, group="ERA5", spec="total", ridge=ridge), "k", "D")]
    f = f20[f20.ridge_index == ridge].set_index("group")
    items += [(f"2012 F20TR, {config_label(c)}", f.loc[c], styles.get(c, {}).get("color", "0.4"), "s")
              for c in configs if c in f.index]
    items += [("2012 F20TR, pooled", f.loc["pooled"], "0.2", "s")]
    fig, axes = H._panel_grid(1, 2, figsize=figsize, sharex=False, sharey=True, dates=False, aspect=0.85,
                              panel_width=6.0, legend=False)
    tname = H.temperature_name(cfg)
    for k, (ax, term) in enumerate(zip(axes[0], ("a", "b"))):
        for i, (lab, r, col, mk) in enumerate(items):
            ax.errorbar(r[term], i, xerr=[[r[term] - r[f"{term}_lo"]], [r[f"{term}_hi"] - r[term]]], fmt=mk,
                        color=col, mfc=col, ms=10 * H._lw(1.0), capsize=5 * H._lw(1.0), elinewidth=H._lw(2.2),
                        capthick=H._lw(2.2))
        ax.axvline(0, color="0.55", lw=H._lw(1.0))
        ax.axvline(items[1][1][term], color=RIDGE_COLOR, lw=H._lw(1.2), ls=":")
        unit = f"{tname} (K) per 10 m of {RIDGE_LABELS[ridge]}" if term == "a" else f"{tname} (K) per 0.1 of pre-onset EF"
        H._style_panel(ax, cfg, f"({'ab'[k]}) {'a' if term == 'a' else 'b'}: {'ridge' if term == 'a' else 'EF'} coefficient",
                       "", dates=False, grid="x", xlabel=unit)
        ax.set_yticks(range(len(items)), [x[0] for x in items])
        ax.set_ylim(len(items) - 0.5, -0.5)
    if title:
        fig.suptitle(title, fontsize=fs("suptitle"))
    return fig


def plot_expected_contrasts(cfg, exp: pd.DataFrame, names, *, title=None, figsize=None):
    """Bridge 1: per contrast, the simulated onset-phase temperature difference of each start (grey, 5-95 %) and
    their mean (black), against the expected land part (b x dEF, with the coefficient range) and circulation part
    (a x dridge) of the mean of the starts."""
    from util import heatwave_history as H
    names = [n for n in names if n in set(exp.contrast)]
    fig, axes = H._panel_grid(1, 1, figsize=figsize, dates=False, aspect=0.42, panel_width=max(9.0, 2.6 * len(names)))
    ax = axes[0, 0]
    for i, n in enumerate(names):
        g = exp[exp.contrast == n]
        for j, (_, r) in enumerate(g[g.init != "pooled"].iterrows()):
            ax.errorbar(i - 0.34 + 0.07 * j, r.simulated, yerr=[[r.simulated - r.sim_lo], [r.sim_hi - r.simulated]],
                        fmt="o", color="0.55", ms=6 * H._lw(1.0), capsize=3 * H._lw(1.0), elinewidth=H._lw(1.4))
        p = g[g.init == "pooled"].iloc[0]
        ax.errorbar(i - 0.04, p.simulated, yerr=[[p.simulated - p.sim_lo], [p.sim_hi - p.simulated]], fmt="o",
                    color="k", ms=10 * H._lw(1.0), capsize=5 * H._lw(1.0), elinewidth=H._lw(2.2), capthick=H._lw(2.2))
        fc, ec = H._box_colors(LAND_COLOR)
        ax.bar(i + 0.14, p.expected_land, width=0.15, color=fc, edgecolor=ec, lw=H._lw(1.2))
        ax.plot([i + 0.14] * 2, [p.land_lo, p.land_hi], color="k", lw=H._lw(1.6))
        fc, ec = H._box_colors(RIDGE_COLOR)
        ax.bar(i + 0.31, p.expected_circulation, width=0.15, color=fc, edgecolor=ec, lw=H._lw(1.2))
    H._style_panel(ax, cfg, "", f"onset-phase {H.temperature_name(cfg)} difference (K)", zero=True, dates=False,
                   grid="y")
    ax.set_xticks(range(len(names)), [relabel_contrast(n) for n in names])
    handles = [H._marker("o", "0.55", "simulated, each start (5-95 %)", ms=7),
               H._marker("o", "k", "simulated, mean of the starts"),
               H._patch(H._box_colors(LAND_COLOR)[0], "expected land part (b x dEF; coefficient range)",
                        edgecolor=LAND_COLOR),
               H._patch(H._box_colors(RIDGE_COLOR)[0], "expected circulation part (a x dridge)", edgecolor=RIDGE_COLOR)]
    H._shared_legend(fig, handles, title)
    return fig


def relabel_contrast(n: str) -> str:
    a, b = n.split(" - ")
    return f"{config_label(a)}\n- {config_label(b)}"


def plot_error_decomposition(cfg, dec: pd.DataFrame, configs, *, title=None, figsize=None):
    """Bridge 2: per configuration (mean of the starts) the onset-phase temperature error against ERA5 (black) and
    its ridge part, EF part (with the coefficient range; triangle: wettest-tercile slope) and residual; per-start
    errors as grey dots."""
    from util import heatwave_history as H
    fig, axes = H._panel_grid(1, 1, figsize=figsize, dates=False, aspect=0.42, panel_width=max(9.0, 2.4 * len(configs)))
    ax = axes[0, 0]
    wet = False
    for i, c in enumerate(configs):
        g = dec[dec.config == c]
        p = g[g.init == "mean of starts"]
        if p.empty:
            continue
        p = p.iloc[0]
        for j, (_, r) in enumerate(g[g.init != "mean of starts"].iterrows()):
            ax.plot(i - 0.36 + 0.05 * j, r.error, "o", color="0.55", ms=6 * H._lw(1.0))
        for x, v, col in ((i - 0.12, p.error, "k"), (i + 0.05, p.ridge_part, RIDGE_COLOR),
                          (i + 0.22, p.EF_part, LAND_COLOR), (i + 0.39, p.residual, RESIDUAL_COLOR)):
            fc, ec = H._box_colors(col) if col != "k" else ("0.25", "k")
            ax.bar(x, v, width=0.16, color=fc, edgecolor=ec, lw=H._lw(1.2))
        ax.plot([i + 0.22] * 2, [p.EF_part_lo, p.EF_part_hi], color="k", lw=H._lw(1.6))
        if "EF_part_wet_tercile" in p and np.isfinite(p.EF_part_wet_tercile):
            ax.plot(i + 0.22, p.EF_part_wet_tercile, "v", color=LAND_COLOR, mec="k", ms=10 * H._lw(1.0), zorder=5)
            wet = True
    H._style_panel(ax, cfg, "", f"onset-phase {H.temperature_name(cfg)}, model - ERA5 (K)", zero=True, dates=False,
                   grid="y")
    ax.set_xticks(range(len(configs)), [config_label(c) for c in configs])
    handles = [H._patch("0.25", "error against ERA5", edgecolor="k"),
               H._patch(H._box_colors(RIDGE_COLOR)[0], "ridge part (a x ridge error)", edgecolor=RIDGE_COLOR),
               H._patch(H._box_colors(LAND_COLOR)[0], "EF part (b x EF error; coefficient range)", edgecolor=LAND_COLOR),
               H._patch(H._box_colors(RESIDUAL_COLOR)[0], "residual", edgecolor="0.5"),
               H._marker("o", "0.55", "error, each start", ms=7)]
    if wet:
        handles.append(H._marker("v", LAND_COLOR, "EF part, wettest-tercile slope"))
    H._shared_legend(fig, handles, title)
    return fig


__all__ = ["s2s_data_dir", "drift_excess", "drift_control", "drift_control_summary", "pattern_drift_validation", "plot_drift_control",
           "s2s_coefficients", "s2s_dependence", "pick", "f20tr_fits", "expected_contrasts", "error_decomposition",
           "plot_coefficients", "plot_expected_contrasts", "plot_error_decomposition", "RIDGE_LABELS"]
