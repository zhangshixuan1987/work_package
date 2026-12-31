"""Supplementary checks of the heat-wave paper (``jupyter/heatwave_paper/figS_supplementary_checks.ipynb``), from existing
output only:

1. land: what the DART land changes in Tmax when the initial atmosphere is the same (DA_COUPLED minus CLIMO_LND, paired
   members, six starts), and what the missing dryness of the nudged runs could be worth;
2. events: ERA5's Tmax against what the coupled members give for its ridge on the same dates, for every ERA5 event, with
   the members' own events as the yardstick (an event is hot by selection, in the model as in ERA5);
3. climatology: figure 7 with all anomalies against 2001-2014 without 2012;
4. maps of the 1980, 2011 and 2012 heat waves.

Definitions as in ``util/heatwave_paper.py``. Intervals: 5-95 %.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import xarray as xr

from util import heatwave_paper as P
from util.heatwave_history import loyo_mean
from util.heatwave_precursor import ridge_index

DRY, WET = "DA_COUPLED", "CLIMO_LND"      # DART atmosphere in both; DART land, free-running land
LEADS = {"days 1-7": (0, 7), "days 8-14": (7, 14), "days 15-21": (14, 21)}
EVENTS = (("1980", "07-04"), ("2011", "06-02"), ("2011", "07-17"), ("2012", "06-23"))


# ----------------------------------------------------------------------
# 1. Land
# ----------------------------------------------------------------------
def _june_land(ctx, config: str) -> xr.Dataset:
    """Daily root-zone water (kg m-2), latent and sensible heat of the 4 and 9 June starts of one configuration."""
    from util.heatwave_case import model_box
    from util.heatwave_pathway import region_mean
    case, cfg, p = ctx.case, ctx.cfg, ctx.cfg.paths
    names, days, out = case.members[config], pd.date_range(*cfg.precursor_days), {}
    for v in ("SM_1M", "LHFLX", "SHFLX"):
        x = model_box(config, cfg.season, v, names, cfg.map_box, n_days=40, data_root=p.input_data_root, workers=cfg.workers,
                      land_support_dir=p.land_support_dir, inits=[np.datetime64(i, "D") for i in P.JUNE_STARTS])
        out[v] = xr.concat([region_mean(case.on_calendar(x, i), case.obs.w).reindex(time=days) for i in x.init.values],
                           pd.DatetimeIndex(x.init.values, name="init")).reset_coords(drop=True)
    return xr.Dataset(out)


def june_config(ctx, config: str) -> xr.Dataset:
    """Ridge, Tmax and the land fields of the June starts of ``config`` (cached)."""
    stamp = ctx.case.stamp("amip_cases", "clim_years", "exclude_years", "precursor_box", "map_box", "region", "ridge_box") + f"|{config}|{P.JUNE_STARTS}"
    return P.cached_dataset(ctx.data_dir / f"june_land_{config}.nc", lambda: xr.merge([P.june_series(ctx, config), _june_land(ctx, config)]), stamp,
                            force=ctx.case.force_inputs)


def land_pairs(ctx) -> xr.Dataset:
    """Paired member differences DART land minus free-running land under the DART atmosphere, (init, member, time), for the
    six starts: Tmax (K), ridge (m), root-zone water (s.d.), evaporative fraction (%), and both configurations' root zone."""
    case, d = ctx.case, ctx.case.data_dir
    if list(case.members[DRY]) != list(case.members[WET]):
        raise ValueError("the two configurations have different members")
    ref = pd.read_csv(d / "robustness_land_references.csv", parse_dates=["time"]).set_index("time")
    col = lambda k: xr.DataArray(ref[k].to_numpy(float), dims="time", coords=dict(time=ref.index))
    z = lambda x: (x - col("clim_amip_SM_1M")) / col("sd_amip_SM_1M")
    ef = lambda x: 100 * x.LHFLX / (x.LHFLX + x.SHFLX)
    reg, path, pre = (xr.open_dataset(d / f) for f in ("regional_series.nc", "pathway_series.nc", "precursor_fields.nc"))
    names, out = list(case.members[DRY]), []
    one = {}
    for c in (DRY, WET):
        q = path.sel(config=c)
        may = xr.Dataset(dict(Tmax=reg.anom_amip.sel(config=c), soil=z(q.SM_1M), EF=ef(q))).rename(member_index="member").reset_coords(drop=True).assign_coords(member=names)
        may["ridge"] = ridge_index(ctx.cfg, pre.Z.sel(config=c)).reset_coords(drop=True).assign_coords(member=names).reindex(time=may.time)
        j = june_config(ctx, c)
        j = xr.Dataset(dict(Tmax=j.tmax, soil=z(j.SM_1M), EF=ef(j), ridge=j.ridge)).assign_coords(member=names).reindex(time=may.time)
        one[c] = xr.concat([may.transpose("init", "member", "time"), j.transpose("init", "member", "time")], "init")
    x = one[DRY] - one[WET]
    x["soil_dry"], x["soil_wet"] = one[DRY].soil, one[WET].soil
    return x


def _by_start(x: xr.Dataset, span) -> dict:
    """{variable: (start, member)} means over a lead window (two integers) or calendar days (two dates)."""
    out = {v: [] for v in x.data_vars}
    for i in x.init.values:
        t = (pd.Timestamp(i) + pd.Timedelta(days=span[0]), pd.Timestamp(i) + pd.Timedelta(days=span[1] - 1)) if isinstance(span[0], int) else span
        g = x.sel(init=i).sel(time=slice(*t))
        for v in out:
            out[v].append(g[v].mean("time", skipna=False).values)
    return {v: np.array(a) for v, a in out.items()}


def land_effect(x: xr.Dataset, spans: dict, *, n_boot: int = 4000) -> pd.DataFrame:
    """Mean paired difference by window: every start and the mean of the starts (members resampled within a start)."""
    rows, rng = [], np.random.default_rng(0)
    for name, sp in spans.items():
        g = _by_start(x, sp)
        ns, nm = g["Tmax"].shape
        pick = rng.integers(0, nm, (n_boot, ns, nm))
        for v in ("soil", "EF", "Tmax", "ridge"):
            if not np.isfinite(g[v]).all():          # the ridge starts on 1 June
                continue
            b = np.take_along_axis(g[v][None], pick, 2).mean(2)
            for k, lab in [*enumerate(str(i)[:10] for i in x.init.values), (None, "all starts")]:
                q = b.mean(1) if k is None else b[:, k]
                m = g[v].mean() if k is None else g[v][k].mean()
                rows.append(dict(window=name, start=lab, quantity=v, difference=float(m), lo=np.percentile(q, 5), hi=np.percentile(q, 95)))
    return pd.DataFrame(rows)


def land_sensitivity(x: xr.Dataset, spans: dict, *, n_boot: int = 4000) -> pd.DataFrame:
    """Tmax change per standard deviation of root-zone water (K, negative: drier is warmer): ratio of the mean paired
    differences, over all starts and over the June starts."""
    rows, rng = [], np.random.default_rng(1)
    for name, sp in spans.items():
        g = _by_start(x, sp)
        for lab, k in (("all starts", slice(None)), ("June starts", slice(4, None)), ("9 June", slice(5, None))):
            t, s = g["Tmax"][k], g["soil"][k]
            pick = rng.integers(0, t.shape[1], (n_boot, *t.shape))
            b = np.take_along_axis(t[None], pick, 2).mean((1, 2)) / np.take_along_axis(s[None], pick, 2).mean((1, 2))
            rows.append(dict(window=name, starts=lab, soil_difference=s.mean(), K_per_sd=t.mean() / s.mean(), lo=np.percentile(b, 5), hi=np.percentile(b, 95)))
    return pd.DataFrame(rows)


def _coupled(ctx, period=None) -> dict:
    """{group: Tmax, ridge, soil (s.d.), EF (%) as (year, member, day)}. ``period``: years whose mean becomes the common
    climatology of Tmax and ridge (all groups), instead of leave-one-year-out."""
    hist, cfg = ctx.hist, ctx.s2s
    an, h, out = hist.anomalies(), cfg.half_window, {}
    three = lambda a: a if a.ndim == 3 else a[:, None]
    for g in ("ERA5", *P.SOURCES):
        k = "obs" if g == "ERA5" else g
        z = ridge_index(cfg, xr.open_dataset(hist.data_dir / f"history_precursor_z500_{g}.nc").Z500_eddy)
        z = z.transpose(*[d for d in ("year", "member", "day") if d in z.dims])
        q = dict(Tmax=three(np.asarray(an[k]["TREFHT"])), ridge=three(np.asarray(z)), EF=100 * three(np.asarray(an[k]["EF"])))
        s = np.asarray(xr.open_dataset(hist.data_dir / f"history_land_{k}.nc").ROOTSM)
        s = three(s) - loyo_mean(s, h)[:, None]
        var = np.nanmean(s ** 2, (0, 1))
        q["soil"] = s / np.sqrt(pd.Series(var).rolling(2 * h + 1, center=True, min_periods=1).mean().to_numpy())
        if period is not None:
            sel = np.isin(np.arange(cfg.years[0], cfg.years[0] + q["Tmax"].shape[0]), period)
            for v in ("Tmax", "ridge"):
                c = pd.Series(np.nanmean(q[v][sel], (0, 1))).rolling(2 * h + 1, center=True, min_periods=1).mean().to_numpy()
                q[v] = q[v] - c
        out[g] = q
    return out


def event_table(ctx, period=None) -> pd.DataFrame:
    """As ``heatwave_paper.event_points`` with the root-zone water (s.d.) of the 7 days before; ``fixed`` points of the
    model's own events are not included. The dates of the events never change with ``period``."""
    q, ev, cfg, rows, D = _coupled(ctx, period), ctx.hist.events(), ctx.s2s, [], P.EVENT_DAYS

    def add(kind, g, e, mem):
        k, y = int(e.onset_index), int(e.year) - cfg.years[0]
        if k + D <= cfg.n_days:
            a = q[g]
            rows.append(dict(kind=kind, group=g, year=int(e.year), member=mem, onset=e.onset, onset_index=k, Tmax=a["Tmax"][y, mem, k:k + D].mean(),
                             ridge=a["ridge"][y, mem, k:k + D].mean(), EF=np.nanmean(a["EF"][y, mem, k - 7:k]), soil=np.nanmean(a["soil"][y, mem, k - 7:k])))
    for e in ev[ev.group == "ERA5"].itertuples():
        add("own", "ERA5", e, 0)
        for g in P.SOURCES:
            for m in range(cfg.members):
                add("fixed", g, e, m)
    for e in ev[(ev.threshold == "model") & ev.group.isin(P.SOURCES)].itertuples():
        add("own", e.group, e, int(e.member))
    return pd.DataFrame(rows)


def soil_regression(pts: pd.DataFrame, *, n_boot: int = 2000) -> pd.DataFrame:
    """Tmax on ridge and root-zone water before the dates, coupled members on ERA5's event dates (2012 left out), for all
    members and for the drier and wetter half; years resampled."""
    d = pts[(pts.kind == "fixed") & (pts.year != 2012) & pts.soil.notna()]    # E3SM-FOSIRL has no root zone in 9 years
    cut, rows = d.soil.median(), []
    for name, g in (("all", d), ("drier half", d[d.soil < cut]), ("wetter half", d[d.soil >= cut])):
        X, y, yr = g[["ridge", "soil"]].to_numpy(), g.Tmax.to_numpy(), g.year.to_numpy()
        years, rng, where = np.unique(yr), np.random.default_rng(0), {k: np.flatnonzero(yr == k) for k in np.unique(yr)}
        b = np.array([P._ols(X[i], y[i]) for i in (np.concatenate([where[k] for k in rng.choice(years, len(years))]) for _ in range(n_boot))])
        e = P._ols(X, y)
        for k, v in ((1, "K per m of ridge"), (2, "K per s.d. of root-zone water")):
            rows.append(dict(sample=name, n=len(g), mean_soil=g.soil.mean(), coefficient=v, value=e[k], lo=np.percentile(b[:, k], 5), hi=np.percentile(b[:, k], 95)))
    return pd.DataFrame(rows)


def dryness_value(m, r, sens: dict, spans: dict) -> pd.DataFrame:
    """Heat (K) the missing dryness of the nudged and free runs could be worth: gap in root-zone water (ERA5-Land minus
    run, s.d.) times each sensitivity (K per s.d., lo, hi), beside the Tmax anomaly still missing. A scaling, not a result."""
    rows = []
    for lab, sp in spans.items():
        o = float(P._mean(r.SMz_obs, sp))
        for c in (P.FREE, P.ASIA, P.PAC):
            gap = o - float(P._mean(m.SMz.sel(config=c), sp).mean())
            miss = P._mean(r.TREFHTMX_obs - r.TREFHTMX_clim_obs - (m.TREFHTMX.sel(config=c) - r.TREFHTMX_clim_amip), sp).values
            t, tlo, thi = P.boot_mean(miss)
            for name, (v, lo, hi) in sens.items():
                rows.append(dict(span=lab, run=c, soil_gap=gap, sensitivity=name, heat=gap * v, lo=gap * hi, hi=gap * lo, missing=t, missing_lo=tlo, missing_hi=thi))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------
# 2. Every event
# ----------------------------------------------------------------------
def event_gaps(ctx, *, n_boot: int = 2000) -> tuple[pd.DataFrame, float]:
    """Heat of an event above what the coupled members give for the event's ridge on its dates:

        gap = T_event - [ mean T(members) + b (ridge_event - mean ridge(members)) ],

    ``b`` the common slope within dates and sources. For ERA5's events against the 10 members of each source, then the
    mean of the two; for a member's own event against the other 9 members of its source (``kind`` model)."""
    q, ev, cfg, D = _coupled(ctx), ctx.hist.events(), ctx.s2s, P.EVENT_DAYS
    mean = lambda g, v, y, k: q[g][v][y, :, k:k + D].mean(-1)
    era = ev[(ev.group == "ERA5") & (ev.onset_index + D <= cfg.n_days)]
    T, R = (np.array([[mean(g, v, e.year - cfg.years[0], int(e.onset_index)) for g in P.SOURCES] for e in era.itertuples()]) for v in ("Tmax", "ridge"))
    dT, dR = T - T.mean(-1, keepdims=True), R - R.mean(-1, keepdims=True)
    b = float((dT * dR).sum() / (dR ** 2).sum())
    rows, rng = [], np.random.default_rng(0)
    for i, e in enumerate(era.itertuples()):
        y, k = e.year - cfg.years[0], int(e.onset_index)
        t, z = float(mean("ERA5", "Tmax", y, k)[0]), float(mean("ERA5", "ridge", y, k)[0])
        res = t - b * z - (T[i] - b * R[i])                                 # (source, member)
        bs = np.take_along_axis(res[None], rng.integers(0, 10, (n_boot, *res.shape)), 2).mean((1, 2))
        rows.append(dict(kind="ERA5", group="ERA5", year=int(e.year), onset=e.onset, days=int(e.days), Tmax=t, ridge=z, gap=res.mean(), lo=np.percentile(bs, 5),
                         hi=np.percentile(bs, 95), member_ridge=R[i].mean(), member_Tmax=T[i].mean()))
    own = ev[(ev.threshold == "model") & ev.group.isin(P.SOURCES) & (ev.onset_index + D <= cfg.n_days)]
    for e in own.itertuples():
        y, k, m = e.year - cfg.years[0], int(e.onset_index), int(e.member)
        t, z = mean(e.group, "Tmax", y, k), mean(e.group, "ridge", y, k)
        s, o = t - b * z, np.arange(len(t)) != m
        rows.append(dict(kind="model", group=e.group, year=int(e.year), onset=e.onset, days=int(e.days), Tmax=t[m], ridge=z[m], gap=s[m] - s[o].mean(),
                         member_ridge=z[o].mean(), member_Tmax=t[o].mean()))
    return pd.DataFrame(rows), b


def gap_summary(g: pd.DataFrame, *, n_boot: int = 4000) -> pd.DataFrame:
    """Mean gap of ERA5's events (with and without 2012) and of the members' own events, their difference (years resampled in
    both), and the share of the members' events with a larger gap than ERA5's 23 June 2012."""
    rng, rows = np.random.default_rng(0), []

    def boot(d):
        y = d.year.unique()
        s = d.groupby("year").gap.agg(["sum", "size"]).loc[y]
        i = rng.integers(0, len(y), (n_boot, len(y)))
        return s["sum"].to_numpy()[i].sum(1) / s["size"].to_numpy()[i].sum(1)
    era, mod = g[g.kind == "ERA5"], g[g.kind == "model"]
    bm = boot(mod)
    rows.append(dict(sample="E3SM events", n=len(mod), mean_gap=mod.gap.mean(), lo=np.percentile(bm, 5), hi=np.percentile(bm, 95)))
    for name, d in (("ERA5 events", era), ("ERA5 events without 2012", era[era.year != 2012])):
        be = boot(d)
        rows.append(dict(sample=name, n=len(d), mean_gap=d.gap.mean(), lo=np.percentile(be, 5), hi=np.percentile(be, 95)))
        rows.append(dict(sample=f"{name} minus E3SM events", n=len(d), mean_gap=d.gap.mean() - mod.gap.mean(), lo=np.percentile(be - bm, 5), hi=np.percentile(be - bm, 95)))
    x = era[(era.year == 2012) & (era.onset == "06-23")].gap.iloc[0]
    rows.append(dict(sample="ERA5 23 June 2012; % of E3SM events with a larger gap", n=1, mean_gap=x, share_larger=100 * (mod.gap > x).mean()))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------
# 3. Climatology
# ----------------------------------------------------------------------
def climatology_check(ctx, runs: pd.DataFrame, years) -> pd.DataFrame:
    """Figure 7's numbers with the two climatologies of the coupled hindcasts and ERA5; the 2012 runs do not change."""
    rows = []
    for name, period in (("leave-one-year-out, 1980-2018", None), (f"{min(years)}-{max(years)} without 2012", list(years))):
        p = event_table(ctx, period)
        L = P.ridge_lines(p)
        ranked, dep = P.departures(p, runs, L)
        e = ranked[(ranked.year == 2012) & (ranked.onset == "06-23")].iloc[0]
        row = dict(climatology=name, ERA5_Tmax=e.Tmax, ERA5_ridge=e.ridge, ERA5_excess=e.departure, ERA5_rank=int(e["rank"]), n=int(e.n))
        row.update({f"slope {k}": v[0, 1] for k, v in L.items()})
        for r in dep[dep.line == "E3SM on ERA5's dates"].itertuples():
            row[f"{r.run} above fixed-date line"] = f"{r.departure:.2f} ({r.lo:.2f} to {r.hi:.2f})"
        rows.append(row)
    return pd.DataFrame(rows).set_index("climatology").T


# ----------------------------------------------------------------------
# 4. Maps of the largest summers
# ----------------------------------------------------------------------
def event_maps(ctx, events=EVENTS) -> xr.Dataset:
    """Eddy Z500 and Tmax anomaly (1980-2018, own year left out) of ERA5 over the first ``EVENT_DAYS`` days."""
    d, h = ctx.hist.data_dir, ctx.s2s.half_window
    z = xr.open_dataset(d / "history_precursor_z500_ERA5.nc").Z500_eddy
    T = xr.open_dataset(d / "history_grid_obs.nc")["T"].load()
    c = ((T.sum("year") - T) / (T.sizes["year"] - 1)).rolling(day=2 * h + 1, center=True, min_periods=1).mean()
    Z, A = [], []
    for y, o in events:
        k = (pd.Timestamp(f"{y}-{o}") - pd.Timestamp(f"{y}-05-01")).days
        s = dict(day=slice(k, k + P.EVENT_DAYS))
        Z.append(z.sel(year=int(y)).isel(**s).mean("day").reset_coords(drop=True))
        A.append((T - c).sel(year=int(y)).isel(**s).mean("day").reset_coords(drop=True))
    n = pd.Index([f"{y}-{o}" for y, o in events], name="event")
    return xr.Dataset(dict(Z=xr.concat(Z, n), T=xr.concat(A, n).rename(lat="tlat", lon="tlon")))


# ----------------------------------------------------------------------
# Plots
# ----------------------------------------------------------------------
START_COLORS = ("#c6dbef", "#9ecae1", "#6baed6", "#3182bd", "#fd8d3c", "#a63603")
SENS_COLORS = ("#a63603", "#4a7c59", "#9dbf8c")


def plot_land(x: xr.Dataset, eff: pd.DataFrame, sens: pd.DataFrame, reg: pd.DataFrame, worth: pd.DataFrame, *, figsize=None):
    """(a, b) root-zone and Tmax difference DART land minus free-running land by window, a dot per start and the mean;
    (c) Tmax per s.d. of root-zone water; (d) the heat the missing dryness could be worth beside the heat missing."""
    from util import heatwave_nudging as HN
    fig = P._figure(14.0, 11.0, figsize)
    gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 0.01])
    win = [*LEADS, "23-28 June", "29 June-7 July"]
    tick = [w.replace("days ", "days\n").replace("June-7", "June-\n7") for w in win]
    starts = [str(i)[:10] for i in x.init.values]
    for j, (v, title, unit) in enumerate((("soil", "(a) Root-zone water: DART minus free-running land", "s.d."), ("Tmax", "(b) Tmax: DART minus free-running land", "K"))):
        ax, q = fig.add_subplot(gs[0, j]), eff[eff.quantity == v].set_index(["window", "start"])
        for i, w in enumerate(win):
            for k, s in enumerate(starts):
                ax.plot(i - 0.3 + 0.08 * k, q.loc[(w, s)].difference, "o", color=START_COLORS[k], mec="k", mew=0.6, ms=9)
            z = q.loc[(w, "all starts")]
            P._err(ax, i + 0.3, z.difference, z.lo, z.hi, "k")
        ax.set_xticks(range(len(win))), ax.set_xticklabels(tick, fontsize="small"), ax.set_xlim(-0.6, len(win) - 0.4)
        P._panel(ax, title, unit, zero=True)
    ax = fig.add_subplot(gs[1, 0])
    s = sens[sens.starts == "all starts"].set_index("window")
    r = reg[reg.coefficient.str.startswith("K per s.d.")].set_index("sample")
    bars = [("days 1-7", s.loc["days 1-7"], "K_per_sd", "k"), ("days 8-14", s.loc["days 8-14"], "K_per_sd", "k"),
            ("days 15-21", s.loc["days 15-21"], "K_per_sd", "k"), ("all\nmembers", r.loc["all"], "value", SENS_COLORS[1]),
            ("drier\nhalf", r.loc["drier half"], "value", SENS_COLORS[1]), ("wetter\nhalf", r.loc["wetter half"], "value", SENS_COLORS[1])]
    for i, (_, z, k, c) in enumerate(bars):
        P._err(ax, i, z[k], z.lo, z.hi, c)
    ax.axvline(2.5, color="0.5", lw=1.6, ls="--")
    ax.set_xticks(range(len(bars))), ax.set_xticklabels([b[0].replace("days ", "days\n") for b in bars], fontsize="small"), ax.set_xlim(-0.5, len(bars) - 0.5)
    P._panel(ax, "(c) Tmax per s.d. of root-zone water", "K per s.d.", zero=True)
    ax = fig.add_subplot(gs[1, 1])
    w = worth[worth.span == "23 June-7 July"]
    names = list(dict.fromkeys(w.sensitivity))
    for i, c in enumerate((P.FREE, P.ASIA, P.PAC)):
        g = w[w.run == c]
        P._err(ax, i - 0.3, g.missing.iloc[0], g.missing_lo.iloc[0], g.missing_hi.iloc[0], HN.COLORS[c], marker="D")
        for k, n in enumerate(names):
            z = g[g.sensitivity == n].iloc[0]
            P._err(ax, i - 0.08 + 0.17 * k, z.heat, z.lo, z.hi, SENS_COLORS[k])
    ax.set_xticks(range(3)), ax.set_xticklabels(["free", "Asia\nnudged", "Pacific\nnudged"]), ax.set_xlim(-0.55, 2.55)
    P._panel(ax, "(d) 23 June-7 July: heat missing, and worth of dryness", "K", zero=True)
    H = [P._dot(START_COLORS[k], f"start {pd.Timestamp(s):%-d %b}", mec="k") for k, s in enumerate(starts)] + [P._dot("k", "mean of the starts")]
    P._legend(fig, H + [P._dot("0.5", "Tmax anomaly missing", "D")] + [P._dot(SENS_COLORS[k], n) for k, n in enumerate(names)], 3)
    return fig


def plot_events(g: pd.DataFrame, s: pd.DataFrame, *, figsize=None):
    """(a) heat of every ERA5 event above the coupled members at its ridge; (b) the same for the members' own events."""
    fig = P._figure(14.0, 7.6, figsize)
    gs = fig.add_gridspec(2, 5, height_ratios=[1, 0.01])
    a = fig.add_subplot(gs[0, :3])
    e = g[g.kind == "ERA5"].sort_values("gap", ascending=False).reset_index(drop=True)
    for i, z in e.iterrows():
        P._err(a, i, z.gap, z.lo, z.hi, P.MARKED.get(z.year, "k"), ms=10)
    a.set_xticks(range(len(e))), a.set_xticklabels([f"{pd.Timestamp(f'{z.year}-{z.onset}'):%-d %b %Y}" for z in e.itertuples()], rotation=90, fontsize="x-small")
    a.set_xlim(-0.8, len(e) - 0.2)
    P._panel(a, "(a) ERA5 events: heat above E3SM at the same ridge", "K", zero=True)
    b = fig.add_subplot(gs[0, 3:])
    m, bins = g[g.kind == "model"].gap, np.arange(-2, 8.1, 0.5)
    for v, c in ((m, P.LINE_COLORS["E3SM events"]), (e.gap, "k")):
        h, _ = np.histogram(v, bins)
        b.step(np.r_[bins[0], bins], np.r_[0, 100 * h / h.sum(), 0], where="post", color=c, lw=3.2)
    q, top = s.set_index("sample"), b.get_ylim()[1]
    for k, (n, c) in enumerate((("ERA5 events", "k"), ("E3SM events", P.LINE_COLORS["E3SM events"]))):
        z = q.loc[n]
        b.errorbar(z.mean_gap, top * (1.12 - 0.07 * k), xerr=[[z.mean_gap - z.lo], [z.hi - z.mean_gap]], fmt="v", color=c, ms=13, elinewidth=2.6, capsize=7, capthick=2.6)
    b.axvline(e[(e.year == 2012) & (e.onset == "06-23")].gap.iloc[0], color=P.MARKED[2012], lw=3.2, ls="--")
    b.set_ylim(0, top * 1.22)
    P._panel(b, "(b) All events (triangles: mean)", "Share of events (%)", "K")
    P._legend(fig, [P._dot(c, f"ERA5, {y}") for y, c in P.MARKED.items()] + [P._dot("k", "ERA5, other years"), P._line("k", "ERA5 events"),
              P._line(P.LINE_COLORS["E3SM events"], "E3SM members' own events"), P._line(P.MARKED[2012], "ERA5, 23-28 June 2012", ls="--")], 4)
    return fig


def plot_event_maps(ctx, d: xr.Dataset, tab: pd.DataFrame, *, figsize=None):
    """ERA5's largest events, first 6 days: eddy Z500 (top) and Tmax anomaly (bottom)."""
    import cartopy.crs as ccrs
    from matplotlib.patches import Patch
    pc, n = ccrs.PlateCarree(), d.sizes["event"]
    fig = P._figure(16.0, 7.6, figsize)
    gs = fig.add_gridspec(3, n, height_ratios=[1, 1, 0.01])
    for i, (v, la, lo, ext, lev, unit) in enumerate((("Z", "lat", "lon", [185, 325, 21, 75], [x for x in range(-140, 141, 20) if x], "Eddy Z500 (m)"),
                                                     ("T", "tlat", "tlon", [235, 294, 25, 50], [x for x in range(-10, 11, 2) if x], "Tmax (K)"))):
        axes = []
        for j, ev in enumerate(d.event.values):
            ax = fig.add_subplot(gs[i, j], projection=ccrs.PlateCarree(central_longitude=260))
            im = ax.contourf(d[lo], d[la], d[v].sel(event=ev), levels=lev, cmap="RdBu_r", extend="both", transform=pc)
            ax.coastlines(lw=0.7, color="0.35")
            P._box(ax, ctx.cfg.ridge_box if v == "Z" else ctx.cfg.region, pc, color="k" if v == "Z" else "m", lw=2.6)
            if v == "Z":
                P._box(ax, P.PS.UP_BOX, pc, color="0.35", lw=2.6, ls=(0, (3, 1.2)))
            ax.set_extent(ext, crs=pc), ax.set_aspect("auto"), ax.grid(False)
            t = pd.Timestamp(str(ev))
            ax.set_title(f"({'abcdefgh'[i * n + j]}) {t:%-d}-{t + pd.Timedelta(days=P.EVENT_DAYS - 1):%-d %B %Y}", loc="left", fontsize="medium")
            axes.append(ax)
        cb = fig.colorbar(im, ax=axes, orientation="vertical", pad=0.01, aspect=18)
        cb.set_ticks(lev[::2] if v == "T" else [-120, -80, -40, 40, 80, 120]), cb.set_label(unit)
    P._legend(fig, [Patch(fc="none", ec="k", lw=3, label="ridge box"), Patch(fc="none", ec="0.35", lw=3, ls="--", label="trough box"),
                    Patch(fc="none", ec="m", lw=3, label="Tmax region")], 3)
    return fig


def event_summary(ctx, pts: pd.DataFrame, events=EVENTS) -> pd.DataFrame:
    """Length, Tmax, ridge, upstream trough (first 6 days) and the land before the mapped events, ERA5."""
    u = P.PS.box_series(xr.open_dataset(ctx.hist.data_dir / "history_precursor_z500_ERA5.nc").Z500_eddy, P.PS.UP_BOX)
    e, rows = ctx.hist.events(), []
    for y, o in events:
        q = pts[(pts.kind == "own") & (pts.group == "ERA5") & (pts.year == int(y)) & (pts.onset == o)].iloc[0]
        L = e[(e.group == "ERA5") & (e.year == int(y)) & (e.onset == o)].iloc[0]
        rows.append({"event": f"{y}-{o}", "days": int(L.days), "Tmax (K)": q.Tmax, "ridge (m)": q.ridge,
                     "trough (m)": float(u.sel(year=int(y)).isel(day=slice(int(q.onset_index), int(q.onset_index) + P.EVENT_DAYS)).mean()),
                     "root zone before (s.d.)": q.soil, "evaporative fraction before (%)": q.EF})
    return pd.DataFrame(rows).set_index("event")
