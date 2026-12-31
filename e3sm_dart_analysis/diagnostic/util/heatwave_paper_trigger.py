"""Ridge as trigger or amplifier, and why the June 2012 starts miss it (``jupyter/heatwave_paper/figS_trigger_members.ipynb``),
from existing output only.

1. Members: the 280 members started on 4 and 9 June 2012 (seven experiments, 20 members each). Which earlier error goes
   with a member's later ridge and upstream trough? Everything is a departure from the mean of the member's experiment
   and start, so that differences between experiments do not enter.
2. Trigger or amplifier: order of ridge, soil dryness and heat around the events (ERA5 1980-2018 and the coupled 1 May
   members), Tmax at the same ridge over dry and wet soil, and whether dry soil comes before a stronger ridge.

Associations between members or years, not experiments. Intervals: 5-95 %.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import xarray as xr

from util import heatwave_paper as P
from util import heatwave_paper_checks as K
from util.heatwave_case import _load_member_box, _parallel_map, climatologies, observed_box

BOX = dict(lat=(0.0, 76.0), lon=(40.0, 320.0))
WINDOWS = {"10-12 June": ("2012-06-10", "2012-06-12"), "13-15 June": ("2012-06-13", "2012-06-15"), "16-18 June": ("2012-06-16", "2012-06-18"),
           "19-21 June": ("2012-06-19", "2012-06-21"), "22-24 June": ("2012-06-22", "2012-06-24"), "25-28 June": ("2012-06-25", "2012-06-28")}
FIELDS = ("Z200", "U200", "PRECT")
SECTORS = {"Central Asia, 60-100E": (60, 100), "East Asia, 100-140E": (100, 140), "West Pacific, 140E-180": (140, 180),
           "Central Pacific, 180-150W": (180, 210), "East Pacific, 150-120W": (210, 240)}        # Z200, 30-60N
JET = dict(lat=slice(42, 48), lon=slice(180, 250))              # U200, box of hind notebook 19
RAIN = {"Bay of Bengal rain": dict(lat=slice(10, 22), lon=slice(82, 98)), "West Pacific rain": dict(lat=slice(8, 22), lon=slice(120, 150))}
LAST = "2012-06-28"
TARGETS = {"ridge_mean": "ridge, 23 June-7 July", "trough": "trough, 24 June-6 July", "both": "ridge and trough"}


# ----------------------------------------------------------------------
# 1. Members of the June starts
# ----------------------------------------------------------------------
def _windows(x: xr.DataArray) -> xr.DataArray:
    """2-degree window means of a daily (time, lat, lon) field."""
    x = x.coarsen(lat=2, lon=2, boundary="trim").mean()
    return xr.concat([x.sel(time=slice(*s)).mean("time", skipna=False) for s in WINDOWS.values()], pd.Index(list(WINDOWS), name="window")).astype("float32")


def _job(args):
    x = _load_member_box(args)
    init = pd.Timestamp(args[1])
    return _windows(x.rename(lead="time").assign_coords(time=init + pd.to_timedelta(x.lead.values - 1, "D")).transpose("time", "lat", "lon"))


def june_dataset(ctx, *, workers: int = 8) -> xr.Dataset:
    """``june_fields``, cached."""
    stamp = ctx.case.stamp("amip_cases", "clim_years", "exclude_years") + f"|{P.JUNE_STARTS}|{BOX}|{WINDOWS}|{FIELDS}|seven"
    return P.cached_dataset(ctx.data_dir / "june_members_fields.nc", lambda: june_fields(ctx, workers=workers), stamp, force=ctx.case.force_inputs)


def june_fields(ctx, *, workers: int = 8) -> xr.Dataset:
    """Window means of Z200, U200 and rain for all June members (config, init, member, window, lat, lon), ERA5 (rain:
    GPCP) as ``<v>_obs`` and both climatologies 2001-2014 without 2012."""
    from configs.fcst_init_experiment_config import case_names, select_configs, set_case_names
    configs = select_configs("heatwave_2012_strategy", {})
    set_case_names(configs)
    configs, case, cfg, p = list(configs), ctx.case, ctx.cfg, ctx.cfg.paths
    names = {c: case_names()[c] for c in configs}
    members = {c: june_members(ctx)[lambda d: d.config == c].member.unique().tolist() for c in configs}
    inits = [np.datetime64(i, "D") for i in P.JUNE_STARTS]
    kw = dict(observation_root=p.observation_root, amip_root=p.amip_root, amip_cases=cfg.amip_cases, land_support_dir=p.land_support_dir)
    out = {}
    for v in FIELDS:
        jobs = [(c, i, m, v, 25, BOX, p.input_data_root, p.land_support_dir, {c: names[c]}) for c in configs for i in inits for m in members[c]]
        f = _parallel_map(_job, jobs, workers)
        a = np.stack([x.values for x in f]).reshape(len(configs), len(inits), 20, *f[0].shape)
        if not np.isfinite(a).all():
            raise ValueError(f"{v}: missing values")
        out[v] = (("config", "init", "member", "window", "lat", "lon"), a)
        out[v + "_obs"] = _windows(observed_box(v, "2012-06-10", LAST, BOX, observation_root=p.observation_root)).reset_coords(drop=True)
        c = climatologies(v, *cfg.obs_period, case.years, BOX, **kw)
        for k in ("clim_obs", "clim_amip"):
            out[f"{v}_{k}"] = _windows(c[k]).reset_coords(drop=True)
        print(v, "read", flush=True)
    return xr.Dataset(out, coords=dict(config=configs, init=pd.DatetimeIndex(P.JUNE_STARTS), window=list(WINDOWS), lat=f[0].lat.values, lon=f[0].lon.values))


def june_members(ctx) -> pd.DataFrame:
    """Ridge, trough depth (m, positive: deep) and Tmax of the 280 June members (tables of hind notebook 22), with
    ``group`` = experiment and start; ``both``: mean of the standardized departures of ridge and trough depth."""
    from util.heatwave_starts import member_table
    t = member_table(ctx.case.data_dir.parent / "hind_heatwave_2012_strategy" / "may_june")
    t = t[t.init.isin(P.JUNE_STARTS)].reset_index(drop=True)
    t["trough"], t["group"] = -t.up_mean, t.config + " " + t.init
    z = lambda c: (lambda d: d / d.std())(t[c] - t.groupby("group")[c].transform("mean"))
    t["both"] = 0.5 * (z("ridge_mean") + z("trough"))
    return t


def _anomalies(f: xr.Dataset, v: str) -> tuple[xr.DataArray, xr.DataArray]:
    """Model and ERA5 (rain: GPCP), both minus the reference's climatology: at leads of 1 to 24 days the question is how
    close the simulated state is, not how unusual it is for the model. Z200 without its mean over the box longitudes, which
    removes the offset in global mass of the DART states. Links between members do not depend on the climatology."""
    m, o = f[v] - f[f"{v}_clim_obs"], f[f"{v}_obs"] - f[f"{v}_clim_obs"]
    return (m - m.mean("lon"), o - o.mean("lon")) if v == "Z200" else (m, o)


OBSERVED_ATM = ("ERA5CLIMFILL", "DA_LND_CLIMFILL", "DA_ATM", "DA_COUPLED", "CLIMO_LND")     # observed initial atmosphere
TRAIN = dict(lat=slice(30, 60), lon=slice(60, 240))                                          # wave train upstream of the ridge


def wave_train(f: xr.Dataset, mem: pd.DataFrame, *, good: float = 0.5, n_boot: int = 4000) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(members) pattern correlation of Z200 with ERA5 over ``TRAIN`` by window, with the later ridge and trough;
    (table) by window, for the starts with an observed atmosphere: mean correlation, members at or above ``good`` in that
    window and in every window so far, and the later ridge of the best fifth against the rest (departures from experiment
    and start)."""
    m, o = _anomalies(f, "Z200")
    m, o = m.sel(**TRAIN), o.sel(**TRAIN)
    w = np.cos(np.deg2rad(f.lat)).sel(lat=TRAIN["lat"])
    av = lambda x: x.weighted(w).mean(("lat", "lon"))
    dm, do = m - av(m), o - av(o)
    r = (av(dm * do) / np.sqrt(av(dm ** 2) * av(do ** 2))).transpose("window", "config", "init", "member").values
    ridge, trough = _target(f, mem, "ridge_mean"), _target(f, mem, "trough")
    c, i, k = np.meshgrid(np.arange(r.shape[1]), np.arange(r.shape[2]), np.arange(r.shape[3]), indexing="ij")
    t = pd.DataFrame(dict(config=f.config.values[c.ravel()], init=f.init.values[i.ravel()], member=k.ravel(), ridge=ridge.ravel(), trough=trough.ravel(),
                          **{n: r[j].ravel() for j, n in enumerate(f.window.values)}))
    t["ridge_dep"] = _dep(ridge).ravel()
    rows, rng = [], np.random.default_rng(0)
    for start in f.init.values:
        g, kept = t[t.config.isin(OBSERVED_ATM) & (t.init == start)], True
        for n in f.window.values:
            hit = g[n] >= good
            kept = kept & hit
            top = g[n].rank(pct=True) > 0.8
            x, y = g.ridge_dep[top].to_numpy(), g.ridge_dep[~top].to_numpy()
            b = x[rng.integers(0, len(x), (n_boot, len(x)))].mean(1) - y[rng.integers(0, len(y), (n_boot, len(y)))].mean(1)
            rows.append(dict(start=str(start)[:10], window=n, members=len(g), mean_r=g[n].mean(), good=int(hit.sum()), good_so_far=int(kept.sum()),
                             ridge_gain_best_fifth=x.mean() - y.mean(), lo=np.percentile(b, 5), hi=np.percentile(b, 95)))
    return t, pd.DataFrame(rows)


def member_indices(f: xr.Dataset) -> tuple[pd.DataFrame, xr.DataArray]:
    """One row per index and window with ERA5's value, and the members' values (index, config, init, member). Sectors:
    projection of the member's Z200 anomaly on ERA5's (1: observed pattern and strength, 0: nothing of it)."""
    w = np.cos(np.deg2rad(f.lat))
    rows, val = [], []

    def add(name, unit, m, o):
        for k in f.window.values:
            rows.append(dict(index=name, window=k, unit=unit, observed=float(o.sel(window=k))))
            val.append(m.sel(window=k).transpose("config", "init", "member").values)
    m, o = _anomalies(f, "Z200")
    for s, (a, b) in SECTORS.items():
        c = dict(lat=slice(30, 60), lon=slice(a, b))
        x, y = m.sel(**c), o.sel(**c)
        add(s, "projection", (x * y).weighted(w).mean(("lat", "lon")) / (y * y).weighted(w).mean(("lat", "lon")), xr.ones_like(f.window, dtype=float))
    m, o = _anomalies(f, "U200")
    add("Pacific jet", "m/s", *(x.sel(**JET).weighted(w).mean(("lat", "lon")) for x in (m, o)))
    m, o = _anomalies(f, "PRECT")
    for n, b in RAIN.items():
        add(n, "mm/day", *(x.sel(**b).weighted(w).mean(("lat", "lon")) for x in (m, o)))
    return pd.DataFrame(rows), xr.DataArray(np.array(val), dims=("index", "config", "init", "member"), coords=dict(config=f.config, init=f.init))


def _target(f: xr.Dataset, mem: pd.DataFrame, name: str) -> np.ndarray:
    """(config, init, member) values in the order of the fields."""
    g = mem.set_index("group")[name]
    return np.array([[g.loc[f"{c} {str(i)[:10]}"].to_numpy() for i in f.init.values] for c in f.config.values])


def _dep(x):
    return x - x.mean(-1, keepdims=True)


def index_links(f: xr.Dataset, mem: pd.DataFrame, *, n_boot: int = 4000, seed: int = 0) -> pd.DataFrame:
    """Correlation of every index with the later ridge and trough across members (departures from experiment and start);
    ``implied``: change of the target if the ensemble mean had ERA5's value of the index. ``limit``: 95th percentile of the
    largest |r| of all indices when members are shuffled within their group (the test for many indices)."""
    rows, val = member_indices(f)
    X, rng, out = val.values, np.random.default_rng(seed), []
    dX = _dep(X)
    pick = rng.integers(0, X.shape[-1], (n_boot, *X.shape[1:]))
    for t, label in TARGETS.items():
        y = _target(f, mem, t)
        dy = _dep(y)
        fit = lambda a, b: ((a * b).sum((-3, -2, -1)), (a * a).sum((-3, -2, -1)), (b * b).sum((-3, -2, -1)))
        xy, xx, yy = fit(dX, dy)
        r, slope = xy / np.sqrt(xx * yy), xy / xx
        yb, shuffled = np.take_along_axis(y[None], pick, -1), np.take_along_axis(dy[None], rng.permuted(np.broadcast_to(np.arange(X.shape[-1]), pick.shape), axis=-1), -1)
        null = np.abs(np.einsum("icsm,bcsm->ib", dX, shuffled) / np.sqrt(xx[:, None] * yy))
        limit = float(np.percentile(null.max(0), 95))
        for i, q in rows.iterrows():
            a, b, c = fit(_dep(np.take_along_axis(X[i][None], pick, -1)), _dep(yb))
            gap = q.observed - X[i].mean()
            rb, sb = a / np.sqrt(b * c), a / b
            out.append(dict(target=t, **q, ensemble_mean=X[i].mean(), spread=dX[i].std(), r=r[i], lo=np.percentile(rb, 5), hi=np.percentile(rb, 95), limit=limit,
                            passes=bool(abs(r[i]) > limit), implied=slope[i] * gap, implied_lo=np.percentile(sb * gap, 5), implied_hi=np.percentile(sb * gap, 95)))
    return pd.DataFrame(out)


def link_maps(f: xr.Dataset, mem: pd.DataFrame, target: str = "both", *, n_perm: int = 500, seed: int = 0) -> tuple[xr.Dataset, pd.DataFrame]:
    """Correlation across members of the later ``target`` with Z200 at every point, by window, and the area share (30-70N)
    beyond the 90 % limit of one point, with the 95th percentile of that share in shuffled members (field test)."""
    m, o = _anomalies(f, "Z200")
    x, y = _dep(m.transpose("window", "lat", "lon", "config", "init", "member").values), _dep(_target(f, mem, target))
    x = x / np.sqrt((x ** 2).sum((-3, -2, -1), keepdims=True))
    y = y / np.sqrt((y ** 2).sum())
    r = (x * y).sum((-3, -2, -1))
    dof = y.size - y.shape[0] * y.shape[1] - 1
    lim = 1.65 / np.sqrt(dof + 1.65 ** 2)
    rng, wt = np.random.default_rng(seed), np.cos(np.deg2rad(f.lat.values))[:, None] * np.ones(f.sizes["lon"])
    wt = np.where((f.lat.values[:, None] >= 30) & (f.lat.values[:, None] <= 70), wt, 0)
    share = lambda c: ((np.abs(c) > lim) * wt).sum((-2, -1)) / wt.sum()
    X = x.reshape(*x.shape[:3], -1)
    Y = np.stack([rng.permuted(y, axis=-1).ravel() for _ in range(n_perm)], -1)
    s, null = share(r), share(np.moveaxis(X @ Y, -1, 0))
    ds = xr.Dataset(dict(r=(("window", "lat", "lon"), r), obs=o.transpose("window", "lat", "lon"), mean=m.mean(("config", "init", "member")).transpose("window", "lat", "lon")),
                    coords=dict(window=f.window, lat=f.lat, lon=f.lon), attrs=dict(limit=lim))
    return ds, pd.DataFrame(dict(window=f.window.values, area_share=100 * s, shuffled_95=100 * np.percentile(null, 95, axis=0)))


def reached(f: xr.Dataset, mem: pd.DataFrame, observed_ridge: float) -> pd.DataFrame:
    """Mean of every index (departure from experiment and start) in the members with at least ERA5's ridge and in the rest."""
    rows, val = member_indices(f)
    hit, d = _target(f, mem, "ridge_mean") >= observed_ridge, _dep(val.values)
    return rows.assign(members=int(hit.sum()), reached=[x[hit].mean() for x in d], rest=[x[~hit].mean() for x in d], spread=[x.std() for x in d])


# ----------------------------------------------------------------------
# 2. Trigger or amplifier (ERA5 and coupled members)
# ----------------------------------------------------------------------
LAGS = np.arange(-21, 11)
SETS = {"ERA5": ("ERA5",), "E3SM": P.SOURCES}


def _yboot(years, n, seed=0):
    u, rng = np.unique(years), np.random.default_rng(seed)
    where = {k: np.flatnonzero(years == k) for k in u}
    return [np.concatenate([where[k] for k in rng.choice(u, len(u))]) for _ in range(n)]


def event_order(ctx, q: dict, *, n_boot: int = 2000) -> tuple[pd.DataFrame, xr.Dataset]:
    """Ridge (m), dryness (minus root-zone water, s.d.) and Tmax (K) by day from onset: means of ERA5's events and of the
    coupled members' own, and ERA5's 2012 event."""
    ev, cfg, rows, one = ctx.hist.events(), ctx.s2s, [], {}
    for name, groups in SETS.items():
        e = ev[ev.group.isin(groups) & ((ev.group == "ERA5") | (ev.threshold == "model"))]
        e = e[(e.onset_index + LAGS[-1] < cfg.n_days) & (e.onset_index + LAGS[0] >= 0)]
        for v, sign in (("ridge", 1), ("soil", -1), ("Tmax", 1)):
            x = np.array([sign * q[z.group][v][z.year - cfg.years[0], 0 if z.group == "ERA5" else int(z.member), int(z.onset_index) + LAGS] for z in e.itertuples()])
            ok = np.isfinite(x).all(1)
            x, yr = x[ok], e.year.to_numpy()[ok]
            b = np.array([x[i].mean(0) for i in _yboot(yr, n_boot)])
            lo, hi = np.percentile(b, [5, 95], 0)
            rows += [dict(set=name, quantity=v, lag=int(l), value=m, lo=a, hi=c, n=len(x)) for l, m, a, c in zip(LAGS, x.mean(0), lo, hi)]
            if name == "ERA5":
                one[v] = ("lag", x[np.flatnonzero((yr == 2012) & (e.onset.to_numpy()[ok] == "06-23"))[0]])
    return pd.DataFrame(rows), xr.Dataset(one, coords=dict(lag=LAGS))


def weekly(q: dict, *, first: int = 31, n: int = 8) -> pd.DataFrame:
    """Eight non-overlapping weeks from 1 June: mean ridge and Tmax of the week, dryness (s.d.) of the week before, and the
    ridge and dryness of the week and the next one."""
    out = []
    for name, groups in SETS.items():
        for g in groups:
            a = q[g]
            ny, nm = a["Tmax"].shape[:2]
            y, m = np.meshgrid(np.arange(ny), np.arange(nm), indexing="ij")
            wk = lambda v, k: a[v][:, :, k:k + 7].mean(-1).ravel()
            for i in range(n):
                k = first + 7 * i
                last = i == n - 1
                out.append(pd.DataFrame(dict(set=name, group=g, year=y.ravel() + 1980, member=m.ravel(), week=i, ridge=wk("ridge", k), Tmax=wk("Tmax", k),
                                             dry=-wk("soil", k - 7), ridge_before=wk("ridge", k - 7), dry_now=-wk("soil", k),
                                             ridge_next=np.nan if last else wk("ridge", k + 7))))
    return pd.concat(out, ignore_index=True)


FITS = {"Tmax": (("ridge", "dry", "ridge x dry"), "Tmax"), "ridge from dryness": (("ridge_before", "dry"), "ridge"), "dryness from ridge": (("ridge_before", "dry"), "dry_now")}


def fits(w: pd.DataFrame, *, n_boot: int = 2000) -> pd.DataFrame:
    """Regressions over the weeks (2012 left out, week means removed, years resampled): Tmax on the week's ridge (per 10 m)
    and the dryness before it, with their product; the ridge on ridge and dryness of the week before; and the dryness on
    the same."""
    rows = []
    for s in SETS:
        d = w[(w.set == s) & (w.year != 2012)].dropna(subset=["dry", "dry_now"]).copy()
        for c in ("ridge", "ridge_before", "dry", "dry_now", "Tmax"):
            d[c] = d[c] - d.groupby(["group", "week"])[c].transform("mean")
        for c in ("ridge", "ridge_before"):
            d[c] = d[c] / 10
        d["ridge x dry"] = d.ridge * d.dry
        idx = _yboot(d.year.to_numpy(), n_boot)
        for name, (xs, y) in FITS.items():
            X, Y = d[list(xs)].to_numpy(), d[y].to_numpy()
            b = np.array([P._ols(X[i], Y[i]) for i in idx])
            e = P._ols(X, Y)
            rows += [dict(set=s, fit=name, term=x, n=len(d), value=e[k + 1], lo=np.percentile(b[:, k + 1], 5), hi=np.percentile(b[:, k + 1], 95)) for k, x in enumerate(xs)]
    return pd.DataFrame(rows)


RIDGE_BINS = (-np.inf, -15.0, 0.0, 15.0, 30.0, np.inf)


def heat_by_ridge(w: pd.DataFrame, *, n_boot: int = 2000) -> pd.DataFrame:
    """Mean Tmax of the weeks in bins of the ridge (m) after a dry (> 0.5 s.d.) and a wet (< -0.5 s.d.) week."""
    rows = []
    for s in SETS:
        d = w[(w.set == s) & (w.year != 2012)].dropna(subset=["dry"])
        for lab, sel in (("dry", d.dry > 0.5), ("wet", d.dry < -0.5)):
            for i in range(len(RIDGE_BINS) - 1):
                g = d[sel & (d.ridge > RIDGE_BINS[i]) & (d.ridge <= RIDGE_BINS[i + 1])]
                b = [g.Tmax.to_numpy()[k].mean() for k in _yboot(g.year.to_numpy(), n_boot)]
                rows.append(dict(set=s, soil=lab, bin=i, ridge=g.ridge.mean(), Tmax=g.Tmax.mean(), lo=np.percentile(b, 5), hi=np.percentile(b, 95), n=len(g), years=g.year.nunique()))
    return pd.DataFrame(rows)


def event_2012_parts(ctx, q: dict, w: pd.DataFrame, f: pd.DataFrame, *, n_boot: int = 2000) -> pd.DataFrame:
    """23-28 June 2012 in ERA5: Tmax given by the ridge, by the dryness of the week before and by their product, from the
    regressions of ``fits`` (without 2012), and what is left. The dryness of 2012 lies at the edge of the sample."""
    k = (pd.Timestamp("2012-06-23") - pd.Timestamp("2012-05-01")).days
    a = {v: q["ERA5"][v][2012 - 1980, 0] for v in ("Tmax", "ridge", "soil")}
    r, d, T = a["ridge"][k:k + P.EVENT_DAYS].mean() / 10, -np.nanmean(a["soil"][k - 7:k]), a["Tmax"][k:k + P.EVENT_DAYS].mean()
    rows = []
    for s in SETS:
        c = f[(f.set == s) & (f.fit == "Tmax")].set_index("term")[["value", "lo", "hi"]]
        part = {"ridge": r * c.loc["ridge"], "dryness": d * c.loc["dry"], "ridge x dryness": r * d * c.loc["ridge x dry"]}
        rows += [dict(coefficients=s, part=n, K=v["value"], lo=v["lo"], hi=v["hi"]) for n, v in part.items()]
        rows.append(dict(coefficients=s, part="left", K=T - sum(v["value"] for v in part.values())))
    lim = w[(w.set == "ERA5") & (w.year != 2012)].dry.max()
    out = pd.DataFrame(rows)
    out.attrs.update(Tmax=float(T), ridge=float(10 * r), dryness=float(d), driest_other_week=float(lim))
    return out


# ----------------------------------------------------------------------
# Plots
# ----------------------------------------------------------------------
START_COLORS = {"2012-06-04": "#fd8d3c", "2012-06-09": "#a63603"}
QUANTITY = {"soil": ("dryness of the root zone (s.d.)", "#8c5a2b"), "ridge": ("ridge (10 m)", "#1f6fbf"), "Tmax": ("Tmax (K)", "#d6278f")}
SOIL_COLORS = {"dry": "#b8651b", "wet": "#2a8fa3"}


def _heat(ax, a: np.ndarray, rows, cols, lev, text=None, cmap="RdBu_r"):
    from matplotlib.colors import BoundaryNorm
    import matplotlib.pyplot as plt
    cm = plt.get_cmap(cmap)
    im = ax.pcolormesh(np.arange(len(cols) + 1) - 0.5, np.arange(len(rows) + 1) - 0.5, a, cmap=cm, norm=BoundaryNorm(lev, cm.N, extend="both"), edgecolors="w", lw=1.5)
    for (i, j), v in np.ndenumerate(a):
        ax.text(j, i, text[i][j], ha="center", va="center", fontsize="x-small", color="w" if abs(v) > 0.72 * max(abs(lev[0]), abs(lev[-1])) else "k")
    ax.set_xticks(range(len(cols))), ax.set_xticklabels([c.replace(" June", "\nJune") for c in cols], fontsize="small")
    ax.set_yticks(range(len(rows))), ax.set_yticklabels(rows, fontsize="small"), ax.set_ylim(len(rows) - 0.5, -0.5)
    return im


def plot_members(ctx, f: xr.Dataset, links: pd.DataFrame, train: pd.DataFrame, maps: xr.Dataset, *, figsize=None):
    """(a) how much of ERA5's Z200 pattern the 9 June starts hold, by sector; (b) members that still have the wave train;
    (c) correlation of the later ridge with the earlier state across members; (d-f) the same with Z200 at every point."""
    import cartopy.crs as ccrs
    from matplotlib.patches import Patch
    fig = P._figure(18.0, 16.0, figsize)
    gs = fig.add_gridspec(4, 6, height_ratios=[1, 1.15, 0.8, 0.01])
    win, short = list(WINDOWS), lambda s: s.split(",")[0]
    rows, v = member_indices(f)
    p = v.sel(config=list(OBSERVED_ATM), init="2012-06-09").mean(("config", "member")).values
    a = np.array([[p[((rows["index"] == s) & (rows.window == w)).to_numpy()][0] for w in win] for s in SECTORS])
    ax = fig.add_subplot(gs[0, :3])
    lev = [-1, -0.8, -0.6, -0.4, -0.2, 0.2, 0.4, 0.6, 0.8, 1.0]
    im = _heat(ax, a, [short(s) for s in SECTORS], win, lev, [[f"{x:.1f}" for x in r] for r in a])
    P._panel(ax, "(a) Share of ERA5's Z200 pattern, start 9 June")
    ax.grid(False)
    ax = fig.add_subplot(gs[0, 3:])
    for s, c in START_COLORS.items():
        g = train[train.start == s]
        ax.plot(range(len(win)), g.good, "-o", color=c, lw=3, ms=10)
        ax.plot(range(len(win)), g.good_so_far, "--o", color=c, lw=3, ms=10, mfc="w", mew=2.4)
    ax.set_xticks(range(len(win))), ax.set_xticklabels([w.replace(" June", "\nJune") for w in win], fontsize="small"), ax.set_ylim(-4, 104)
    P._panel(ax, "(b) Members with the observed wave train", "Members of 100")
    ax = fig.add_subplot(gs[1, :])
    L = links[links.target == "ridge_mean"].set_index(["index", "window"])
    names = list(dict.fromkeys(links["index"]))
    b = np.array([[L.loc[(n, w)].r for w in win] for n in names])
    im = _heat(ax, b, [short(n) for n in names], win, [-0.6, -0.5, -0.4, -0.3, -0.2, -0.1, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6],
               [[f"{L.loc[(n, w)].r:.2f}{'*' if L.loc[(n, w)].passes else ''}" for w in win] for n in names])
    ax.axhline(len(SECTORS) - 0.5, color="k", lw=2)
    P._panel(ax, "(c) Correlation across 280 members of the later ridge with the earlier state (*: passes the test for all entries)")
    ax.grid(False)
    pc = ccrs.PlateCarree()
    axes = []
    for j, w in enumerate(("16-18 June", "22-24 June", "25-28 June")):
        ax = fig.add_subplot(gs[2, 2 * j:2 * j + 2], projection=ccrs.PlateCarree(central_longitude=180))
        m = maps.sel(window=w)
        im = ax.contourf(m.lon, m.lat, m.r, levels=[-0.5, -0.4, -0.3, -0.2, -0.1, 0.1, 0.2, 0.3, 0.4, 0.5], cmap="RdBu_r", extend="both", transform=pc)
        ax.contour(m.lon, m.lat, m.obs, levels=[-150, -100, -50, 50, 100, 150], colors="k", linewidths=1.1, transform=pc)
        ax.coastlines(lw=0.7, color="0.35")
        P._box(ax, ctx.cfg.ridge_box, pc, color="m", lw=2.6)
        ax.set_extent([60, 300, 15, 75], crs=pc), ax.set_aspect("auto"), ax.grid(False)
        ax.set_title(f"({'def'[j]}) Z200, {w}", loc="left", fontsize="medium")
        axes.append(ax)
    fig.colorbar(im, ax=axes, orientation="vertical", pad=0.01, aspect=18).set_label("Correlation")
    H = [P._line(c, f"start {pd.Timestamp(s):%-d June}") for s, c in START_COLORS.items()]
    H += [P._line("0.3", "in this window"), P._line("0.3", "in every window so far", ls="--"), P._line("k", "ERA5 anomaly, every 50 m", lw=1.6), Patch(fc="none", ec="m", lw=3, label="ridge box")]
    P._legend(fig, H, 3)
    return fig


def plot_trigger(order: pd.DataFrame, one: xr.Dataset, bins: pd.DataFrame, fit: pd.DataFrame, parts: pd.DataFrame, *, figsize=None):
    """(a-c) ridge, dryness and Tmax from three weeks before the onset; (d) Tmax by ridge over dry and wet soil; (e) what goes
    before a stronger ridge; (f) 23-28 June 2012 from ridge and dryness."""
    fig = P._figure(18.0, 12.0, figsize)
    gs = fig.add_gridspec(3, 3, height_ratios=[1, 1, 0.01])
    first = None
    for j, (s, title) in enumerate((("ERA5", "(a) ERA5, mean of 29 events"), ("E3SM", "(b) E3SM members' events"), ("2012", "(c) ERA5, 23 June 2012"))):
        ax = fig.add_subplot(gs[0, j], sharey=first if j == 1 else None)
        first = first or ax
        for v, (_, c) in QUANTITY.items():
            k = 0.1 if v == "ridge" else 1.0
            if s == "2012":
                ax.plot(one.lag, k * one[v], color=c, lw=3.2)
            else:
                g = order[(order.set == s) & (order.quantity == v)]
                ax.plot(g.lag, k * g["value"], color=c, lw=3.2), ax.fill_between(g.lag, k * g.lo, k * g.hi, color=c, alpha=0.2, lw=0)
        ax.axvline(0, color="0.4", lw=1.8, ls="--"), ax.set_xlim(LAGS[0], LAGS[-1])
        P._panel(ax, title, "10 m, s.d. or K" if j == 0 else "", "Days from onset", zero=True)
    ax = fig.add_subplot(gs[1, 0])
    for s, ls, mk in (("ERA5", "none", "o"), ("E3SM", "-", None)):
        for z, c in SOIL_COLORS.items():
            g = bins[(bins.set == s) & (bins.soil == z)]
            if s == "E3SM":
                ax.plot(g.ridge, g.Tmax, color=c, lw=3), ax.fill_between(g.ridge, g.lo, g.hi, color=c, alpha=0.25, lw=0)
            else:
                ax.errorbar(g.ridge, g.Tmax, yerr=[g.Tmax - g.lo, g.hi - g.Tmax], fmt="o", color=c, mec="k", ms=11, elinewidth=2.4, capsize=6)
    P._panel(ax, "(d) Weekly Tmax by ridge and soil", "K", "Ridge (m)", zero=True)
    ax = fig.add_subplot(gs[1, 1])
    q = fit.set_index(["set", "fit", "term"])
    col = {"ERA5": "k", "E3SM": "#e4572e"}
    items = [("ridge from dryness", "ridge_before", 1, "ridge now\n(10 m)"), ("ridge from dryness", "dry", 1, "dryness now\n(1 s.d.)")]
    for i, (n, t, k, _) in enumerate(items):
        for d, s in ((-0.12, "ERA5"), (0.12, "E3SM")):
            z = q.loc[(s, n, t)] * 10 * k
            P._err(ax, i + d, z["value"], z.lo, z.hi, col[s])
    ax.set_xticks(range(2)), ax.set_xticklabels([x[3] for x in items]), ax.set_xlim(-0.5, 1.5)
    P._panel(ax, "(e) Next week's ridge, change with", "m", zero=True)
    ax = fig.add_subplot(gs[1, 2])
    order_ = ["ridge", "dryness", "ridge x dryness", "left"]
    for i, n in enumerate(order_):
        for d, s in ((-0.12, "ERA5"), (0.12, "E3SM")):
            z = parts[(parts.coefficients == s) & (parts.part == n)].iloc[0]
            P._err(ax, i + d, z.K, z.K if np.isnan(z.lo) else z.lo, z.K if np.isnan(z.hi) else z.hi, col[s])
    ax.set_xticks(range(4)), ax.set_xticklabels(["ridge", "dryness", "their\nproduct", "left"]), ax.set_xlim(-0.5, 3.5)
    P._panel(ax, f"(f) Tmax of 23-28 June 2012: {parts.attrs['Tmax']:.1f} K", "K", zero=True)
    H = [P._line(c, n) for n, c in QUANTITY.values()] + [P._line(SOIL_COLORS["dry"], "E3SM, dry soil before"), P._line(SOIL_COLORS["wet"], "E3SM, wet soil before"),
         P._dot(SOIL_COLORS["dry"], "ERA5, dry soil before", mec="k"), P._dot(SOIL_COLORS["wet"], "ERA5, wet soil before", mec="k"), P._dot("k", "ERA5 regression"), P._dot(col["E3SM"], "E3SM regression")]
    P._legend(fig, H, 3)
    return fig
