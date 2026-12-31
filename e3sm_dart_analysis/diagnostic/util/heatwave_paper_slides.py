"""Simplified figures of the heat-wave paper for slides (``jupyter/heatwave_paper/sample_figure/slide_figures.ipynb``): one
or two panels, large text, drawn at slide size from the saved results of the figure notebooks. Same data, definitions and
colors as the paper figures; nothing is computed anew.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from util import heatwave_nudging as HN
from util import heatwave_paper as P
from util import heatwave_paper_trigger as TR
from util.heatwave_precursor import ridge_index

INK, HOT, GREY = "#22272e", "#d9541e", "0.5"
STYLE = {"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 15, "axes.titlesize": 16, "axes.labelsize": 15,
         "xtick.labelsize": 14, "ytick.labelsize": 14, "legend.fontsize": 14, "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK,
         "ytick.color": INK, "axes.edgecolor": INK, "axes.titlelocation": "left", "axes.grid": True, "grid.color": "0.9", "axes.axisbelow": True}
RUNS = ((P.FREE, "Free"), (P.ASIA, "Asian winds nudged"), (P.PAC, "Pacific winds nudged"))
_DAY0, _DAY1 = (pd.Timestamp(d) for d in P.EVENT)


def _new(width, height, *grid, **k):
    import matplotlib.pyplot as plt
    return plt.subplots(*grid, figsize=(width, height), layout="constrained", **k)


def _bar(ax, x, y, lo, hi, color, **k):
    ax.errorbar(x, y, yerr=[[y - lo], [hi - y]], fmt="o", color=color, **{**dict(ms=12, elinewidth=2.4, capsize=6, capthick=2.4), **k})


def _event_days(ax, days):
    import matplotlib.dates as mdates
    h = pd.Timedelta(hours=12)
    ax.axvspan(_DAY0 - h, _DAY1 + h, color=P.SHADE, alpha=0.7, lw=0)
    ax.xaxis.set_major_locator(mdates.DayLocator(days)), ax.xaxis.set_major_formatter(mdates.DateFormatter("%-d %b"))


def event(ctx):
    """The 2012 event in ERA5 (paper figure 1a)."""
    t = pd.read_csv(ctx.data_dir / "observed_timeline.csv", parse_dates=["time"])
    fig, ax = _new(7.4, 4.6)
    _event_days(ax, [1, 15])
    ax.fill_between(t.time, t.threshold, t.tmax, where=t.tmax > t.threshold, interpolate=True, color=HOT, alpha=0.45, lw=0)
    ax.plot(t.time, t.tmax, color="k", lw=2.6, label="ERA5"), ax.plot(t.time, t.threshold, color=HOT, lw=2.2, ls="--", label="90th percentile")
    ax.set_xlim(t.time.iloc[0], t.time.iloc[-1]), ax.set_ylabel("Tmax (°C)"), ax.legend(loc="lower right")
    ax.text(_DAY0 + (_DAY1 - _DAY0) / 2, t.tmax.min(), "23 June–\n7 July", ha="center", va="bottom", weight="bold")
    return fig


def coupled(ctx):
    """Tmax of summer 2012 in the coupled forecasts from 1 May (deg C, no bias removed): members, ensemble mean and the
    model's own 90th percentile, with ERA5 and its own; percentiles depend on lead and leave 2012 out."""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    h, K = ctx.hist, 273.15
    obs, ref = h.obs()["TREFHT"].sel(year=2012) - K, h.reference().sel(year=2012)
    time = pd.Timestamp(f"2012-{ctx.s2s.init_month:02d}-01") + pd.to_timedelta(np.arange(obs.sizes["day"]), unit="D")
    thr = ref.obs_thr_TREFHT - K
    fig, axes = _new(8.6, 8.4, 2, 1, sharex=True, sharey=True)
    for ax, g, letter in zip(axes, P.SOURCES, "ab"):
        c, x = P.S2S_COLORS[g], h.model()[g]["TREFHT"].sel(year=2012) - K
        x = x.dropna("member", how="all")
        _event_days(ax, [1, 15])
        ax.fill_between(time, thr, obs, where=obs > thr, interpolate=True, color="k", alpha=0.18, lw=0)
        ax.plot(time, x.transpose("day", "member"), color=c, lw=0.9, alpha=0.4)
        ax.plot(time, thr, color="k", lw=2, ls="--"), ax.plot(time, ref.model_thr_TREFHT.sel(source=g) - K, color=c, lw=2.2, ls="--")
        ax.plot(time, x.mean("member"), color=c, lw=3), ax.plot(time, obs, color="k", lw=2.6)
        ax.set_title(f"({letter}) {ctx.labels[g]}"), ax.set_ylabel("Tmax (°C)")
    axes[0].set_xlim(time[0], time[-1])
    line = lambda c, lab, **k: Line2D([], [], color=c, label=lab, **{"lw": 2.6, **k})
    fig.legend(handles=[line("k", "ERA5"), line("k", "ERA5 90th percentile", ls="--", lw=2), Patch(color="k", alpha=0.18, lw=0, label="ERA5 above its 90th percentile"),
                        line(GREY, "E3SM mean (panel color)", lw=3), line(GREY, "E3SM 90th percentile", ls="--", lw=2.2), line(GREY, "E3SM members", lw=0.9)],
               loc="outside lower center", ncols=2, fontsize=12.5, frameon=False)
    return fig


def length(ctx):
    """Length of heat waves (paper figure 2a)."""
    ev, k = ctx.hist.events(), np.arange(3, 15)
    fig, ax = _new(5.8, 4.4)
    for g in ("ERA5", *P.SOURCES):
        d = ev[(ev.group == g) & (ev.threshold == ("observed" if g == "ERA5" else "model"))].days
        ax.plot(k, [100 * (d >= j).mean() for j in k], "-o", color=P.S2S_COLORS[g], lw=2.8, ms=6, label=ctx.labels[g])
    ax.set_xlabel("Lasting at least (days)"), ax.set_ylabel("Share of heat waves (%)"), ax.set_title("Length of heat waves"), ax.legend()
    return fig


def skill(ctx):
    """Correlation of the season's heat-wave days with ERA5 (paper figure 2d)."""
    q = pd.read_csv(ctx.case.data_dir / "robustness_seasonal_influence.csv")
    q = q[(q.stat == "HWF") & (q.score == "ACC")].set_index(["source", "years"])
    fig, ax = _new(5.8, 4.4)
    for i, y in enumerate(("all years", "without 2012")):
        for g, dx in zip(P.SOURCES, (-0.12, 0.12)):
            z = q.loc[(g, y)]
            _bar(ax, i + dx, z.value, z.lo, z.hi, P.S2S_COLORS[g])
    ax.axhline(0, color=INK, lw=1.4), ax.set_xticks([0, 1], ["All 39 summers", "Without 2012"]), ax.set_xlim(-0.5, 1.5), ax.set_ylim(-0.65, 0.65)
    ax.set_ylabel("Correlation with ERA5"), ax.set_title("Heat-wave days, forecast from 1 May")
    return fig


def trough(ctx):
    """Upstream trough of 2012 in the distribution of 13-day means (paper figure 3k), both E3SM sources together."""
    d, t = P.trough_distribution(ctx)
    m, b = np.concatenate([d[g] for g in P.SOURCES]), np.arange(-140, 141, 10)
    fig, ax = _new(7.6, 4.6)
    for v, c, lab in ((d["ERA5"], "k", "ERA5, other summers"), (m, HOT, "E3SM, all members")):
        h, _ = np.histogram(v, b)
        ax.step(np.r_[b[0], b], np.r_[0, 100 * h / len(v), 0], where="post", color=c, lw=2.8, label=lab)
    ax.axvspan(-140, t, color=HOT, alpha=0.12, lw=0), ax.axvline(t, color=INK, lw=2.4, ls="--")
    ax.set_xlim(-130, 130), ax.set_ylim(0, ax.get_ylim()[1] * 1.12)
    ax.annotate("ERA5, 24 June–\n6 July 2012", (t, ax.get_ylim()[1] * 0.88), (-8, 0), textcoords="offset points", ha="right", va="center", weight="bold")
    ax.set_xlabel("Upstream height anomaly, 13-day mean (m)"), ax.set_ylabel("Share (%)"), ax.legend(loc="upper right")
    return fig


def dart(ctx):
    """Share of the Tmax error removed by the DART initial state (paper figure 4)."""
    b = pd.read_csv(ctx.data_dir / "fig4_phase_budget.csv")
    b = b[(b.dart == "both") & (b.quantity == "Tmax")].set_index("phase")
    fig, ax = _new(6.0, 4.5)
    for i, p in enumerate(("10-16 June", "23-28 June", "29 June-7 July")):
        z = b.loc[p]
        _bar(ax, i, z.removed, z.removed_lo, z.removed_hi, HOT if i else GREY)
        ax.text(i + 0.12, z.removed, f"{z.removed:.0f} %", va="center", weight="bold", fontsize=17)
    ax.axhline(0, color=INK, lw=1.4), ax.axhline(100, color="0.5", lw=1.4, ls="--")
    ax.set_xticks(range(3), ["10–16 June", "23–28 June", "29 June–\n7 July"]), ax.set_xlim(-0.4, 2.6)
    ax.set_ylabel("Tmax error removed (%)"), ax.set_title("DART initial state, late-May starts")
    return fig


def starts(ctx):
    """Ridge error at the onset by start date (paper figure 5)."""
    s = pd.read_csv(ctx.data_dir / "fig5_start_means.csv")
    s = s[(s.span == "23-28 June") & (s.measure == "ridge")].sort_values("init").reset_index(drop=True)
    fig, ax = _new(6.0, 4.5)
    for i, z in s.iterrows():
        _bar(ax, i, z["mean"], z["lo"], z["hi"], HOT if i == len(s) - 1 else GREY)
    ax.axhline(0, color=INK, lw=1.4), ax.set_xticks(range(len(s)), [f"{pd.Timestamp(x):%-d %b}" for x in s.init]), ax.set_xlim(-0.5, len(s) - 0.5)
    ax.set_xlabel("Start date"), ax.set_ylabel("Ridge error (m)"), ax.set_title("Ridge error on 23–28 June")
    return fig


def _train(ctx):
    t = pd.read_csv(ctx.data_dir / "figS_ridge_wave_train.csv")
    return t[t.start == "2012-06-09"]


def wave_train(ctx):
    """Members started on 9 June that hold the observed wave train (figure S4b)."""
    t = _train(ctx)
    fig, ax = _new(6.0, 4.5)
    for v, c, ls, lab in (("good", HOT, "-", "in this period"), ("good_so_far", INK, "--", "in every period so far")):
        ax.plot(range(len(t)), t[v], ls, marker="o", color=c, lw=3, ms=10, label=lab)
    for i in (2, 3):
        ax.annotate(f"{t.good.iloc[i]:.0f}", (i, t.good.iloc[i]), (10, 8), textcoords="offset points", weight="bold", fontsize=20, color=HOT)
    ax.set_xticks(range(len(t)), [w.replace(" June", "").replace("-", "–") for w in t.window]), ax.set_ylim(-4, 108)
    ax.set_xlabel("June 2012"), ax.set_ylabel("Members of 100"), ax.set_title("Members holding the observed wave train"), ax.legend(loc="lower left")
    return fig


def sectors(ctx):
    """Share of ERA5's 200 hPa pattern held by the 9 June starts, by sector (figure S4a)."""
    from matplotlib.colors import LinearSegmentedColormap
    f = TR.june_dataset(ctx)
    r, v = TR.member_indices(f)
    p, w = v.sel(config=list(TR.OBSERVED_ATM), init="2012-06-09").mean(("config", "member")).values, list(TR.WINDOWS)
    a = np.array([[p[((r["index"] == s) & (r.window == k)).to_numpy()][0] for k in w] for s in TR.SECTORS])
    fig, ax = _new(6.3, 4.5)
    ax.pcolormesh(np.clip(a, 0, 1), cmap=LinearSegmentedColormap.from_list("heat", ["#f3f4f6", "#f6b48f", HOT, "#7c2408"]), vmin=0, vmax=1.05, edgecolors="w", lw=3)
    for (i, j), x in np.ndenumerate(a):
        ax.text(j + 0.5, i + 0.5, f"{x:.1f}".replace("-", "−").replace("−0.0", "0.0"), ha="center", va="center", color="w" if x > 0.45 else INK)
    ax.grid(False), ax.invert_yaxis(), ax.tick_params(length=0)
    ax.set_xticks(np.arange(len(w)) + 0.5, [k.replace(" June", "").replace("-", "–") for k in w]), ax.set_yticks(np.arange(len(a)) + 0.5, [s.split(",")[0] for s in TR.SECTORS])
    ax.set_xlabel("June 2012"), ax.set_title("Share of the observed pattern in the runs")
    return fig


def nudging_maps(ctx):
    """Height anomaly of ERA5, the free and the two corrected runs (paper figure 6a-d)."""
    import cartopy.crs as ccrs
    n, pc = P.nudged_series(ctx)[2], ccrs.PlateCarree()
    fig, axes = _new(8.4, 5.2, 2, 2, subplot_kw=dict(projection=ccrs.PlateCarree(central_longitude=235)))
    maps = [("ERA5", "k", P._mean(n.obs, P.EVENT))] + [("E3SM, " + lab[0].lower() * (c == P.FREE) + lab[0] * (c != P.FREE) + lab[1:], HN.COLORS[c], P._mean(n.Z.sel(config=c), P.EVENT).mean("member")) for c, lab in RUNS]
    for ax, (title, color, z) in zip(axes.flat, maps):
        im = ax.contourf(z.lon, z.lat, z, levels=[x for x in range(-80, 81, 10) if x], cmap="RdBu_r", extend="both", transform=pc)
        ax.coastlines(lw=0.7, color="0.35"), P._box(ax, ctx.cfg.ridge_box, pc, color="k", lw=2.4)
        ax.set_extent([150, 320, 22, 72], crs=pc), ax.set_aspect("auto"), ax.grid(False), ax.set_title(title, color=color, weight="bold")
    cb = fig.colorbar(im, ax=axes, orientation="horizontal", aspect=45, pad=0.02, shrink=0.8)
    cb.set_ticks([-80, -40, 40, 80]), cb.set_label("500 hPa height anomaly, 23 June–7 July 2012 (m)")
    return fig


def nudging_series(ctx):
    """Daily ridge and Tmax anomaly of the 9 June runs (paper figure 6e, f)."""
    n = P.nudged_series(ctx)[2]
    fig, axes = _new(12.0, 4.7, 1, 2)
    t = n.time.to_index()
    for ax, title, x, o, unit in ((axes[0], "Ridge", ridge_index(ctx.cfg, n.Z), ridge_index(ctx.cfg, n.obs), "m"), (axes[1], "Tmax anomaly", n.tmax, n.tmax_obs, "K")):
        _event_days(ax, [10, 20, 30])
        ax.plot(t, o, color="k", lw=3, label="ERA5"), ax.axhline(0, color=INK, lw=1)
        for c, lab in RUNS:
            ax.plot(t, x.sel(config=c).mean("member"), color=HN.COLORS[c], lw=2.8, label=lab)
        ax.set_title(title), ax.set_ylabel(unit), ax.set_xlim(t[0], t[-1])
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside lower center", ncol=4)
    return fig


def soil(ctx):
    """Weekly Tmax against the ridge over dry and wet soil (figure S5d)."""
    b = pd.read_csv(ctx.data_dir / "figS_ridge_heat_by_ridge.csv")
    fig, ax = _new(6.4, 4.7)
    for z in ("dry", "wet"):
        c, g, o = TR.SOIL_COLORS[z], b[(b.set == "E3SM") & (b.soil == z)], b[(b.set == "ERA5") & (b.soil == z)]
        ax.plot(g.ridge, g.Tmax, color=c, lw=3, label=f"E3SM, {z} soil"), ax.fill_between(g.ridge, g.lo, g.hi, color=c, alpha=0.2, lw=0)
        ax.errorbar(o.ridge, o.Tmax, yerr=[o.Tmax - o.lo, o.hi - o.Tmax], fmt="o", color=c, mec="k", ms=9, elinewidth=1.8, capsize=4, label=f"ERA5, {z} soil")
    ax.axhline(0, color=INK, lw=1), ax.set_xlabel("Ridge (m)"), ax.set_ylabel("Weekly Tmax anomaly (K)"), ax.set_title("June–July weeks, 2012 left out"), ax.legend(fontsize=12.5)
    return fig


def land(ctx):
    """DART minus free-running land in soil water and Tmax (figure S1a, b)."""
    e, names = pd.read_csv(ctx.data_dir / "figS_land_effect.csv"), ["days 1-7", "days 8-14", "days 15-21", "23-28 June", "29 June-7 July"]
    fig, axes = _new(12.0, 4.5, 1, 2)
    for ax, q, title, unit in ((axes[0], "soil", "Root-zone water: DART land minus free land", "Standard deviations"), (axes[1], "Tmax", "Tmax: DART land minus free land", "K")):
        for i, k in enumerate(names):
            g = e[(e.window == k) & (e.quantity == q)]
            o, z = g[g.start != "all starts"].difference, g[g.start == "all starts"].iloc[0]
            ax.plot(np.full(len(o), i - 0.15), o, "o", color="0.7", ms=6), _bar(ax, i + 0.12, z.difference, z.lo, z.hi, HOT)
        ax.axhline(0, color=INK, lw=1.2), ax.set_xticks(range(5), ["Days\n1–7", "Days\n8–14", "Days\n15–21", "23–28\nJune", "29 June–\n7 July"])
        ax.set_title(title), ax.set_ylabel(unit)
    return fig


def regions(ctx):
    """Nudged regions and the ridge and Tmax boxes (paper figure 1c)."""
    import cartopy.crs as ccrs
    import cartopy.feature as cf
    import matplotlib.pyplot as plt
    pc = ccrs.PlateCarree()
    fig, ax = _new(8.4, 3.5, subplot_kw=dict(projection=ccrs.PlateCarree(central_longitude=180)))
    ax.add_feature(cf.LAND, color="0.93"), ax.coastlines(lw=0.7, color="0.45")
    for c, lab in ((P.ASIA, "Asian\nwinds"), (P.PAC, "Pacific\nwinds")):
        (s, n), (w, e) = HN.WINDOWS[c]["lat"], HN.WINDOWS[c]["lon"]
        ax.add_patch(plt.Rectangle((w, s), e - w, n - s, transform=pc, color=HN.COLORS[c], alpha=0.35, lw=0))
        P._box(ax, HN.WINDOWS[c], pc, color=HN.COLORS[c], lw=2.8)
        ax.text((w + e) / 2, (s + n) / 2, lab, transform=pc, ha="center", va="center", weight="bold", fontsize=17)
    P._box(ax, ctx.cfg.ridge_box, pc, color="k", lw=2.6), P._box(ax, ctx.cfg.region, pc, color=HOT, lw=2.6)
    ax.text(265, 52.5, "Ridge", transform=pc, ha="center", va="bottom", weight="bold"), ax.text(265, 32.5, "Tmax", transform=pc, ha="center", va="top", weight="bold", color=HOT)
    ax.set_extent([50, 310, -3, 75], crs=pc), ax.set_aspect("auto"), ax.grid(False)
    return fig


def land_tmax(ctx):
    """DART minus free-running land in Tmax only (figure S1b)."""
    e = pd.read_csv(ctx.data_dir / "figS_land_effect.csv")
    e = e[e.quantity == "Tmax"]
    fig, ax = _new(6.4, 4.7)
    for i, k in enumerate(("days 1-7", "days 8-14", "days 15-21", "23-28 June", "29 June-7 July")):
        g = e[e.window == k]
        o, z = g[g.start != "all starts"].difference, g[g.start == "all starts"].iloc[0]
        ax.plot(np.full(len(o), i - 0.15), o, "o", color="0.7", ms=7, label="one start" if i == 0 else None)
        _bar(ax, i + 0.12, z.difference, z.lo, z.hi, HOT, label="mean of six starts" if i == 0 else None)
    ax.axhline(0, color=INK, lw=1.4), ax.set_xticks(range(5), ["Days\n1–7", "Days\n8–14", "Days\n15–21", "23–28\nJune", "29 June–\n7 July"])
    ax.set_ylabel("Tmax difference (K)"), ax.set_title("DART land minus free-running land"), ax.legend(fontsize=12.5)
    return fig


def events(ctx):
    """Heat of ERA5's 29 events above the coupled members at the same ridge (figure S2a)."""
    g = pd.read_csv(ctx.data_dir / "figS_event_gaps.csv")
    g = g[g.kind == "ERA5"].sort_values("gap", ascending=False).reset_index(drop=True)
    fig, ax = _new(12.0, 4.6)
    for i, z in g.iterrows():
        _bar(ax, i, z.gap, z.lo, z.hi, HOT if z.year == 2012 else GREY, ms=9, elinewidth=2, capsize=4)
    ax.axhline(0, color=INK, lw=1.2), ax.set_xlim(-0.7, len(g) - 0.3), ax.set_ylabel("Heat above E3SM at\nthe same ridge (K)")
    ax.set_xticks(range(len(g)), [f"{pd.Timestamp(f'{z.year}-{z.onset}'):%-d %b %Y}" for z in g.itertuples()], rotation=60, ha="right", fontsize=11.5)
    return fig


def cover(ctx):
    """Map of ERA5's Tmax anomaly during the event, on the dark ground of the title slide."""
    import cartopy.crs as ccrs
    import cartopy.feature as cf
    import matplotlib.pyplot as plt
    T, k = xr.open_dataset(ctx.hist.data_dir / "history_grid_obs.nc")["T"].load(), (_DAY0 - pd.Timestamp("2012-05-01")).days
    a = (T - (T.sum("year") - T) / (T.sizes["year"] - 1)).sel(year=2012).isel(day=slice(k, k + (_DAY1 - _DAY0).days + 1)).mean("day")
    fig, pc = plt.figure(figsize=(6.4, 6.4), facecolor=INK), ccrs.PlateCarree()
    ax = fig.add_axes([0.02, 0.17, 0.96, 0.81], projection=ccrs.LambertConformal(-96, 40))
    ax.set_facecolor(INK), ax.set_extent([-116, -76, 25, 49.5], crs=pc)
    im = ax.contourf(a.lon, a.lat, a, levels=np.arange(0, 9), cmap="YlOrRd", extend="max", transform=pc)
    ax.add_feature(cf.OCEAN, color=INK, zorder=2), ax.coastlines(color="w", lw=0.8, zorder=3), ax.add_feature(cf.STATES, edgecolor="w", lw=0.4, facecolor="none", zorder=3)
    ax.spines["geo"].set_visible(False), ax.grid(False)
    cb = fig.colorbar(im, cax=fig.add_axes([0.2, 0.12, 0.6, 0.022]), orientation="horizontal")
    cb.ax.tick_params(colors="w", labelsize=13), cb.set_label("ERA5 Tmax anomaly, 23 June–7 July 2012 (K)", color="w", fontsize=13)
    return fig


FIGURES = dict(event=event, coupled=coupled, length=length, skill=skill, trough=trough, dart=dart, starts=starts, wave_train=wave_train, sectors=sectors, nudging_maps=nudging_maps,
               nudging_series=nudging_series, soil=soil, land=land, land_tmax=land_tmax, regions=regions, events=events, cover=cover)


def draw(ctx, folder, names=None, *, dpi: int = 200) -> dict:
    """Draw the figures ``names`` (all by default) as ``slide_<name>.png`` in ``folder``; {name: figure}."""
    import matplotlib.pyplot as plt
    plt.rcParams.update(STYLE)
    out = {}
    for n in names or FIGURES:
        out[n] = FIGURES[n](ctx)
        out[n].savefig(Path(folder) / f"slide_{n}.png", dpi=dpi, facecolor=out[n].get_facecolor())
    return out
