"""Local (grid-point) CTX90pct heat waves of ``jupyter/s2s_heatwave_history`` (notebooks 02d, 04, 02g, 09).

The regional event rules (``heatwave_history.event_metrics``) applied to the daily series of every 1-degree cell of
``map_box`` inside the CONUS climate regions or the central-US region, each against the cell's own lead-dependent
leave-one-year-out (LOYO) climatology and ``percentile`` threshold (``half_window`` days): ERA5 against ERA5's, every
model source against its own (member-pooled, the primary model threshold of the regional analysis).

Definitions, kept apart from the regional ones:

* **local event**: a run of at least ``min_event_days`` days of one cell above its threshold. Seasonal indices count
  the events with onset in ``search_window`` and keep the whole event, as the regional events do.
* **local HWN / HWF** of a cell: its number of such events and their days. Their central-US area mean is a mean per
  grid point, **not** a number of region-wide events; distinct regional events are only the regional-mean catalogue
  (``heatwave_history.event_table``). No coverage-defined regional events are built here.
* **coverage**: the central-US (cos-lat, land) area fraction of cells in a local heat wave on a day (any run of at
  least ``min_event_days`` days, whatever its onset date), and the fraction at a local onset.
* **local onset lag**: for every regional event (ERA5; members with the model threshold) and cell, the nearest local
  onset within +- ``local_lag_window`` days of the regional onset, minus it. Local onsets of neighbouring cells are
  not independent events and are never pooled as such.
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import xarray as xr

from util.heatwave_grid_skill import _corr0, _detrend0, loyo_mean_cells, loyo_quantile_cells
from util.heatwave_history import _mmdd_index

LOCAL_STATS = {   # seasonal statistic per cell: label
    "HWN": "local HWN: events per grid point",
    "HWF": "local HWF: heat-wave days per grid point",
    "HWD": "longest local event (days)",
    "mean_duration": "mean local event duration (days)",
    "HWM": "event-mean T anomaly (K)",
    "HWA": "peak anomaly of the highest-mean event (K)",
    "exceedance": "cumulative threshold exceedance (K day)"}
CENTRAL_INDICES = {   # central-US seasonal index (seasonal skill): label
    "LOCAL_HWF": "central-US mean local HWF (days per grid point)",
    "LOCAL_HWN": "central-US mean local HWN (events per grid point, not regional events)",
    "COVERAGE_MAX": "Jun-Jul maximum central-US heat-wave coverage (area fraction)"}
CELL_SKILL_STATS = ("HWF", "HWN")
CELL_SCORES = ("ACC", "ACC detrended", "MSSS")
_VERSION = "|local1"


# ---------------------------------------------------------------------------
# Cells and the shared LOYO reference
# ---------------------------------------------------------------------------
def local_cells(regions: np.ndarray, central: np.ndarray, lat: np.ndarray) -> pd.DataFrame:
    """Cells analysed (flat index into (lat, lon)): inside a CONUS climate region (``regions`` >= 0) or the
    central-US land mask (``central`` > 0), with the central cos-lat weight (0 outside)."""
    flat = np.nonzero((regions.ravel() >= 0) | (central.ravel() > 0))[0]
    i, j = np.divmod(flat, regions.shape[1])
    w = np.cos(np.deg2rad(lat))[:, None] * (central > 0)
    return pd.DataFrame(dict(flat=flat, ilat=i, ilon=j, region=regions.ravel()[flat], weight=w.ravel()[flat]))


def _flat(x: np.ndarray, flat: np.ndarray) -> np.ndarray:
    return x.reshape(x.shape[:-2] + (-1,))[..., flat]


def local_reference(cfg, model: dict, obs: xr.Dataset, regions: np.ndarray, central: np.ndarray) -> xr.Dataset:
    """LOYO climatology and ``percentile`` threshold (year, day, cell) of ERA5 (``obs_*``) and every source
    (``model_*``, member-pooled), the shared reference of the local heat waves and ``heatwave_grid_skill``."""
    h, q = cfg.half_window, cfg.percentile
    cells = local_cells(regions, central, obs.lat.values)
    f = cells.flat.values
    o = _flat(obs["T"].values.astype("float64"), f)[:, None]
    print(f"[COMPUTE] ERA5: LOYO climatology and {q:.0%} threshold on {f.size} cells", flush=True)
    ds = xr.Dataset({"obs_clim": (("year", "day", "cell"), loyo_mean_cells(o, h)),
                     "obs_thr": (("year", "day", "cell"), loyo_quantile_cells(o, q, h))},
                    coords=dict(source=list(model), year=obs.year.values, day=obs.day.values, cell=np.arange(f.size)))
    clim, thr = [], []
    for s, d in model.items():
        print(f"[COMPUTE] {s}: LOYO climatology and {q:.0%} threshold on {f.size} cells", flush=True)
        m = _flat(d["T"].values.astype("float64"), f)
        clim.append(loyo_mean_cells(m, h))
        thr.append(loyo_quantile_cells(m, q, h))
    ds["model_clim"] = (("source", "year", "day", "cell"), np.stack(clim))
    ds["model_thr"] = (("source", "year", "day", "cell"), np.stack(thr))
    for c in cells.columns:
        ds[f"cell_{c}"] = ("cell", cells[c].values)
    ds["cell_lat"] = ("cell", obs.lat.values[cells.ilat.values])
    ds["cell_lon"] = ("cell", obs.lon.values[cells.ilon.values])
    ds.attrs.update(percentile=q, half_window=h, nlat=obs.lat.size, nlon=obs.lon.size,
                    note="row Y: built from the other start years (leave-one-year-out); model: all members pooled")
    return ds


def cell_index(ref: xr.Dataset, regions: np.ndarray) -> np.ndarray:
    """Positions in ``ref.cell`` of the cells with ``regions`` >= 0 (``heatwave_grid_skill.grid_skill``)."""
    return np.nonzero(ref.cell_region.values >= 0)[0]


# ---------------------------------------------------------------------------
# Run detection (vectorised over series)
# ---------------------------------------------------------------------------
def detect(anom: np.ndarray, thr_anom: np.ndarray, k: int, k_lo: int, k_hi: int) -> dict:
    """Events of N daily series at once: ``anom`` and ``thr_anom`` (N, D) anomalies against the same climatology.

    Exceedance is ``anom > thr_anom`` (finite), as ``heatwave_case.series_events``. Returns ``state`` (N, D) int8:
    0 none, 1 a day of an event (run >= ``k``) with onset in [``k_lo``, ``k_hi``], 2 a day of an event with onset
    outside; ``onset`` (N, D) int8: 1 on the first day of every event; per series the seasonal statistics of the
    events with onset in the window (``LOCAL_STATS``; HWM equally averages the event-mean anomalies, HWA is the peak
    anomaly of the highest-mean event, exceedance sums ``anom - thr_anom`` over the events; HWN, HWF and HWD are 0
    and the magnitudes NaN without an event)."""
    n, d = anom.shape
    exc = np.zeros((n, d + 1), bool)
    exc[:, :d] = np.isfinite(anom) & np.isfinite(thr_anom) & (anom > thr_anom)
    flag = exc.ravel()
    start = flag & ~np.concatenate([[False], flag[:-1]])
    rid = np.cumsum(start) * flag                                                  # run id (1..R), 0 outside
    pos = np.nonzero(start)[0]
    length = np.bincount(rid, minlength=pos.size + 1)[1:]
    row, col = np.divmod(pos, d + 1)
    qual = length >= k
    sel = qual & (col >= k_lo) & (col <= k_hi)
    a = np.zeros((n, d + 1))
    a[:, :d] = np.where(exc[:, :d], anom, 0.0)
    a = a.ravel()
    e = np.zeros((n, d + 1))
    e[:, :d] = np.where(exc[:, :d], anom - thr_anom, 0.0)
    e = e.ravel()
    s_a = np.bincount(rid, weights=a, minlength=pos.size + 1)[1:]
    s_e = np.bincount(rid, weights=e, minlength=pos.size + 1)[1:]
    peak = np.maximum.reduceat(np.where(flag, a, -np.inf), pos) if pos.size else np.zeros(0)
    code = np.zeros(pos.size + 1, "int8")
    code[1:][qual] = 2
    code[1:][sel] = 1
    state = code[rid].reshape(n, d + 1)[:, :d]
    onset = np.zeros(n * (d + 1), "int8")
    onset[pos[qual]] = 1
    onset = onset.reshape(n, d + 1)[:, :d]

    r, L, mean = row[sel], length[sel], (s_a / np.maximum(length, 1))[sel]
    hwn = np.bincount(r, minlength=n).astype("float64")
    out = {"HWN": hwn, "HWF": np.bincount(r, weights=L, minlength=n).astype("float64")}
    hwd = np.zeros(n)
    np.maximum.at(hwd, r, L)
    with np.errstate(invalid="ignore", divide="ignore"):
        out["HWD"] = hwd
        out["mean_duration"] = np.where(hwn > 0, out["HWF"] / hwn, np.nan)
        out["HWM"] = np.where(hwn > 0, np.bincount(r, weights=mean, minlength=n) / hwn, np.nan)
        out["exceedance"] = np.where(hwn > 0, np.bincount(r, weights=s_e[sel], minlength=n), np.nan)
    hwa = np.full(n, np.nan)
    if r.size:
        o = np.lexsort((-mean, r))                                                 # per series, highest mean first
        first = o[np.r_[True, r[o][1:] != r[o][:-1]]]
        hwa[r[first]] = peak[sel][first]
    out["HWA"] = hwa
    return {"state": state, "onset": onset, **out}


# ---------------------------------------------------------------------------
# Local heat waves of one group (ERA5 or a source)
# ---------------------------------------------------------------------------
def local_group(cfg, temp: np.ndarray, clim: np.ndarray, thr: np.ndarray, years: np.ndarray,
                members: np.ndarray) -> xr.Dataset:
    """Local heat waves of (year, member, day, cell) temperature ``temp`` against ``clim`` / ``thr``
    (year, day, cell): daily ``state`` and ``onset`` (``detect``) and the seasonal statistics (year, member, cell).
    Members without data are NaN (state and onset 0) and flagged by ``valid``."""
    k = cfg.min_event_days
    k_lo, k_hi = _mmdd_index(cfg, cfg.search_window[0]), _mmdd_index(cfg, cfg.search_window[1])
    ny, nm, nd, nc = temp.shape
    state = np.zeros(temp.shape, "int8")
    onset = np.zeros(temp.shape, "int8")
    stats = {s: np.full((ny, nm, nc), np.nan, "float32") for s in LOCAL_STATS}
    valid = np.isfinite(temp).any((2, 3))
    for i in range(ny):
        a = np.moveaxis(temp[i] - clim[i][None], 1, 2).reshape(-1, nd)            # (member*cell, day)
        t = np.broadcast_to(np.moveaxis(thr[i] - clim[i], 0, 1)[None], (nm, nc, nd)).reshape(-1, nd)
        r = detect(a, t, k, k_lo, k_hi)
        state[i] = np.moveaxis(r["state"].reshape(nm, nc, nd), 2, 1)
        onset[i] = np.moveaxis(r["onset"].reshape(nm, nc, nd), 2, 1)
        for s in LOCAL_STATS:
            stats[s][i] = np.where(valid[i][:, None], r[s].reshape(nm, nc), np.nan)
    ds = xr.Dataset({"state": (("year", "member", "day", "cell"), state),
                     "onset": (("year", "member", "day", "cell"), onset),
                     "valid": (("year", "member"), valid.astype("int8")),
                     **{s: (("year", "member", "cell"), v, dict(long_name=LOCAL_STATS[s])) for s, v in stats.items()}},
                    coords=dict(year=years, member=members, day=np.arange(1, nd + 1), cell=np.arange(nc)))
    ds.attrs.update(state="0 none; 1 event with onset in search_window; 2 event with onset outside it",
                    onset="1 on the first day of every local event (any onset date)",
                    note="seasonal statistics: events with onset in search_window, whole event kept; NaN magnitude "
                         "without an event; HWN/HWF are per grid point, not region-wide events")
    return ds


def group_inputs(model: dict, obs: xr.Dataset, ref: xr.Dataset, group: str):
    """(temperature (year, member, day, cell), climatology, threshold, members) of ``group`` (ERA5 or a source)."""
    f = ref.cell_flat.values
    if group == "ERA5":
        return (_flat(obs["T"].values.astype("float64"), f)[:, None], ref.obs_clim.values, ref.obs_thr.values,
                np.array([-1]))
    r = ref.sel(source=group)
    return (_flat(model[group]["T"].values.astype("float64"), f), r.model_clim.values, r.model_thr.values,
            model[group].member.values)


# ---------------------------------------------------------------------------
# Coverage, central-US seasonal indices, onset lags
# ---------------------------------------------------------------------------
def coverage_table(cfg, local: dict, ref: xr.Dataset) -> pd.DataFrame:
    """Per group, year, member and day: the central-US area fraction in a local heat wave (``coverage``: a run of
    at least ``min_event_days`` days, any onset date) and at a local onset (``onset_coverage``)."""
    w = ref.cell_weight.values
    c = w > 0
    w = w[c] / w[c].sum()
    rows = []
    for g, ds in local.items():
        cov = ((ds.state.values[..., c] > 0) * w).sum(-1)                         # (year, member, day)
        ons = (ds.onset.values[..., c] * w).sum(-1)
        ok = ds.valid.values.astype(bool)
        yy, mm, dd = np.meshgrid(ds.year.values, ds.member.values, ds.day.values, indexing="ij")
        keep = np.broadcast_to(ok[..., None], cov.shape)
        rows.append(pd.DataFrame(dict(group=g, year=yy[keep], member=mm[keep], day=dd[keep],
                                      coverage=cov[keep], onset_coverage=ons[keep])))
    return pd.concat(rows, ignore_index=True)


def central_indices(cfg, local: dict, ref: xr.Dataset, coverage: pd.DataFrame) -> pd.DataFrame:
    """Per season (ERA5 year; source, year, member, threshold ``model``): the central-US area means of the local
    seasonal statistics (``LOCAL_<stat>``; HWN, HWF and HWD with zeros, magnitudes over the cells with an event) and
    ``COVERAGE_MAX``, the largest daily coverage in ``search_window``."""
    w = ref.cell_weight.values
    c = w > 0
    k_lo, k_hi = _mmdd_index(cfg, cfg.search_window[0]), _mmdd_index(cfg, cfg.search_window[1])
    cmax = (coverage[(coverage.day >= k_lo + 1) & (coverage.day <= k_hi + 1)]
            .groupby(["group", "year", "member"]).coverage.max())
    rows = []
    for g, ds in local.items():
        ok = ds.valid.values.astype(bool)
        means = {}
        for s in LOCAL_STATS:
            v = ds[s].values[..., c].astype("float64")
            ww = np.where(np.isfinite(v), w[c], 0.0)
            with np.errstate(invalid="ignore", divide="ignore"):
                means[s] = np.where(ww.sum(-1) > 0, np.nansum(v * ww, -1) / ww.sum(-1), np.nan)
        for i, y in enumerate(ds.year.values):
            for j, m in enumerate(ds.member.values):
                if ok[i, j]:
                    rows.append(dict(group=g, threshold="observed" if g == "ERA5" else "model", year=int(y),
                                     member=int(m), **{f"LOCAL_{s}": means[s][i, j] for s in LOCAL_STATS},
                                     COVERAGE_MAX=float(cmax.get((g, y, m), np.nan))))
    return pd.DataFrame(rows)


def onset_lags(cfg, local: dict, events: pd.DataFrame) -> xr.Dataset:
    """For every regional event (ERA5; members, model threshold) and cell: ``lag``, the nearest local onset within
    +- ``local_lag_window`` days of the regional onset minus it (ties: the earlier; NaN without one), and
    ``participation``, the share of the regional event's days the cell spends in a local heat wave."""
    W = int(cfg.local_lag_window)
    ev = events[((events.group == "ERA5") & (events.threshold == "observed"))
                | ((events.group != "ERA5") & (events.threshold == "model"))].reset_index(drop=True)
    nc = next(iter(local.values())).cell.size
    lag = np.full((len(ev), nc), np.nan, "float32")
    part = np.full((len(ev), nc), np.nan, "float32")
    offsets = np.array(sorted(range(-W, W + 1), key=lambda x: (abs(x), x)))       # nearest first, earlier on ties
    for g, rows in ev.groupby("group"):
        ds = local[g]
        yi = {int(y): i for i, y in enumerate(ds.year.values)}
        mi = {int(m): i for i, m in enumerate(ds.member.values)}
        on, st = ds.onset.values, ds.state.values
        nd = on.shape[2]
        for e, r in rows.iterrows():
            i, j, k0, L = yi[int(r.year)], mi[int(r.member)], int(r.onset_index), int(r.days)
            o = on[i, j]
            ks = k0 + offsets
            ok = (ks >= 0) & (ks < nd)
            hit = o[ks[ok]] > 0                                                    # (offset, cell)
            first = np.argmax(hit, 0)
            lag[e] = np.where(hit.any(0), offsets[ok][first], np.nan)
            part[e] = (st[i, j, k0:k0 + L] > 0).mean(0)
    return xr.Dataset({"lag": (("event", "cell"), lag, dict(units="days", long_name="local minus regional onset")),
                       "participation": (("event", "cell"), part),
                       "group": ("event", np.array(ev.group.tolist(), dtype=str)),
                       **{c: ("event", ev[c].to_numpy("int64")) for c in ("year", "member", "onset_index", "days")}},
                      coords=dict(event=np.arange(len(ev)), cell=np.arange(nc)),
                      attrs=dict(window=W, note="regional events: ERA5 and model-threshold member events"))


# ---------------------------------------------------------------------------
# Per-cell seasonal skill
# ---------------------------------------------------------------------------
def cell_skill(cfg, local: dict) -> xr.Dataset:
    """Per source, statistic (``CELL_SKILL_STATS``), score (``CELL_SCORES``) and cell: the ACC of the member-mean
    local statistic against ERA5 over the start years, the ACC with the linear trend removed from both, and the
    MSSS against ERA5's LOYO mean (the out-of-sample climatological reference)."""
    o_ds = local["ERA5"]
    years = o_ds.year.values.astype(float)
    srcs = [g for g in local if g != "ERA5"]
    out = np.full((len(srcs), len(CELL_SKILL_STATS), len(CELL_SCORES), o_ds.cell.size), np.nan)
    for i, s in enumerate(srcs):
        for j, st in enumerate(CELL_SKILL_STATS):
            o = o_ds[st].values[:, 0].astype("float64")                           # (year, cell)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                f = np.nanmean(local[s][st].values.astype("float64"), 1)
                clim = (np.nansum(o, 0)[None] - o) / (np.isfinite(o).sum(0)[None] - 1)
                out[i, j, 0] = _corr0(f, o)
                out[i, j, 1] = _corr0(_detrend0(f, years), _detrend0(o, years))
                out[i, j, 2] = 1 - np.nanmean((f - o) ** 2, 0) / np.nanmean((clim - o) ** 2, 0)
    return xr.Dataset({"skill": (("source", "stat", "score", "cell"), out)},
                      coords=dict(source=srcs, stat=list(CELL_SKILL_STATS), score=list(CELL_SCORES),
                                  cell=o_ds.cell.values),
                      attrs=dict(note="member-mean local seasonal statistic against ERA5; MSSS reference: ERA5 "
                                      "mean of the other start years"))


# ---------------------------------------------------------------------------
# Summaries for the notebooks: climatology, onset-aligned coverage
# ---------------------------------------------------------------------------
MAP_STATS = ("HWF", "HWN", "HWD", "HWM")


def climatology(local: dict) -> xr.Dataset:
    """Per group and cell, the 1980-2018 mean of every ``LOCAL_STATS`` (all members pooled): HWN and HWF over every
    season (zeros included; HWD too, as the regional HWD), the magnitudes over the seasons with an event; ``event_share``: the share of seasons
    with at least one local event."""
    groups = list(local)
    nc = local[groups[0]].cell.size
    data = {s: np.full((len(groups), nc), np.nan) for s in (*LOCAL_STATS, "event_share")}
    for gi, g in enumerate(groups):
        ds = local[g]
        ok = ds.valid.values.astype(bool)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            for s in LOCAL_STATS:
                data[s][gi] = np.nanmean(ds[s].values[ok].astype("float64"), 0)
            data["event_share"][gi] = (ds.HWN.values[ok] > 0).mean(0)
    return xr.Dataset({s: (("group", "cell"), v) for s, v in data.items()},
                      coords=dict(group=groups, cell=np.arange(nc)))


def coverage_composite(cfg, coverage: pd.DataFrame, events: pd.DataFrame) -> xr.Dataset:
    """Central-US heat-wave coverage and onset coverage around the regional onset of every ERA5 event and every
    model-threshold member event (each series on its own regional onset), mean and year-cluster 5-95 %."""
    from util.heatwave_history import _boot_years, _year_groups
    l0, l1 = cfg.composite_lags
    lags = np.arange(l0, l1 + 1)
    groups = list(dict.fromkeys(["ERA5", *cfg.sources]))
    variables = ("coverage", "onset_coverage")
    out = np.full((len(groups), len(variables), lags.size, 3), np.nan)
    n = np.zeros(len(groups), int)
    for gi, g in enumerate(groups):
        e = events[(events.group == g) & (events.threshold == ("observed" if g == "ERA5" else "model"))]
        if e.empty:
            continue
        cv = coverage[coverage.group == g].set_index(["year", "member", "day"])
        by = _boot_years(e.year, cfg.n_boot, seed=gi)
        gidx = _year_groups(e.year.values)
        for vi, v in enumerate(variables):
            series = cv[v]
            seg = np.full((len(e), lags.size), np.nan)
            for k, r in enumerate(e.itertuples()):
                x = series.loc[(r.year, r.member)].reindex(np.arange(1, cfg.n_days + 1)).values
                idx = r.onset_index + lags
                ok = (idx >= 0) & (idx < x.size)
                seg[k, ok] = x[idx[ok]]
            boot = np.stack([np.nanmean(seg[np.concatenate([gidx[y] for y in ys])], 0) for ys in by])
            out[gi, vi, :, 0] = np.nanmean(seg, 0)
            out[gi, vi, :, 1:] = np.nanquantile(boot, [0.05, 0.95], axis=0).T
        n[gi] = len(e)
    return xr.Dataset(dict(composite=(("group", "variable", "lag", "stat"), out), n_events=(("group",), n)),
                      coords=dict(group=groups, variable=list(variables), lag=lags, stat=["mean", "lo", "hi"]),
                      attrs=dict(note="central-US area fraction; each series aligned to its own regional onset"))


def first_onset(ds: xr.Dataset, year: int, cfg) -> np.ndarray:
    """(member, cell): day index of the first local onset in ``search_window`` of ``year`` (NaN without one)."""
    k_lo, k_hi = _mmdd_index(cfg, cfg.search_window[0]), _mmdd_index(cfg, cfg.search_window[1])
    i = int(np.nonzero(ds.year.values == year)[0][0])
    o = ds.onset.values[i, :, k_lo:k_hi + 1] > 0                                 # (member, day, cell)
    k = np.argmax(o, 1).astype("float64") + k_lo
    k[~o.any(1)] = np.nan
    k[~ds.valid.values[i].astype(bool)] = np.nan
    return k


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------
def grid_coords(ref: xr.Dataset) -> tuple[np.ndarray, np.ndarray]:
    """Longitudes (-180..180) and latitudes of the ``to_map`` grid."""
    il, jl = ref.cell_ilat.values, ref.cell_ilon.values
    dlat = np.polyfit(il, ref.cell_lat.values, 1)
    dlon = np.polyfit(jl, ref.cell_lon.values, 1)
    lat = np.polyval(dlat, np.arange(int(ref.attrs["nlat"])))
    lon = np.polyval(dlon, np.arange(int(ref.attrs["nlon"])))
    return np.where(lon > 180, lon - 360, lon), lat


def _maps(nrow, ncol, figsize):
    import matplotlib.pyplot as plt
    from util.heatwave_grid_skill import _states
    fig, axes = plt.subplots(nrow, ncol, figsize=figsize, squeeze=False, layout="constrained")
    return fig, axes, _states()


def _panel(ax, st, ref, values, cmap, lim, title):
    from util.heatwave_grid_skill import _map
    lon, lat = grid_coords(ref)
    pc = _map(ax, st, lon, lat, to_map(ref, values), cmap, lim)
    ax.set_title(title, fontsize="medium")
    ax.set_xticks([])
    ax.set_yticks([])
    return pc


def _central_outline(ax, ref):
    lon, lat = grid_coords(ref)
    c = to_map(ref, (ref.cell_weight.values > 0).astype(float))
    ax.contour(lon, lat, np.nan_to_num(c), levels=[0.5], colors="m", linewidths=1.2)


def _short(stat: str) -> str:
    """``HWF (days)``: the statistic with the unit of its ``LOCAL_STATS`` label."""
    unit = {"HWN": "events", "HWF": "days"}.get(stat)
    lab = LOCAL_STATS[stat]
    return f"{stat} ({unit or lab[lab.rfind('(') + 1:].rstrip(')')})"


MAP_UNITS = {"HWN": "events", "HWF": "days", "HWD": "days", "mean_duration": "days", "HWM": "K", "HWA": "K",
             "exceedance": "K day"}
MAP_NAMES = {"HWN": "HWN: events per grid point", "HWF": "HWF: heat-wave days per grid point",
             "HWD": "HWD: longest local event", "mean_duration": "mean local event duration",
             "HWM": "HWM: event-mean anomaly", "HWA": "HWA: peak anomaly", "exceedance": "cumulative exceedance"}


def _conus(ax):
    ax.set_xlim(-125.5, -66.5)
    ax.set_ylim(24.0, 50.0)
    ax.set_aspect(1.25)
    ax.set_xticks([])
    ax.set_yticks([])


def _cmean(ref, v):
    """Central-U.S. cos-lat weighted mean of the cell values ``v`` (NaN cells skipped)."""
    w = np.where((ref.cell_weight.values > 0) & np.isfinite(v), np.cos(np.deg2rad(ref.cell_lat.values)), 0.0)
    return float(np.nansum(np.where(w > 0, v, 0) * w) / w.sum()) if w.sum() else np.nan


def _central_note(ax, note):
    from util.fcst_init_plotting import fs
    from util.heatwave_history import _lw
    ax.text(0.02, 0.03, note, transform=ax.transAxes, fontsize=fs("tick") * 0.7, va="bottom",
            bbox=dict(facecolor="white", edgecolor="m", linewidth=_lw(0.8), alpha=0.8, pad=1.2))


def plot_climatology_maps(clim: xr.Dataset, ref: xr.Dataset, labels: dict, *, stats=MAP_STATS, title=None,
                          figsize=None):
    """Rows: ``stats`` (per-grid-point seasonal mean, members pooled); columns: ERA5, each source, each source minus
    ERA5 (each with its own threshold); one colour bar for the values and one for the differences per row. Each
    panel gives its central-U.S. mean (magenta outline)."""
    import matplotlib.pyplot as plt
    from textwrap import fill

    from util.fcst_init_plotting import fs
    from util.heatwave_grid_skill import _map_title, _states
    from util.heatwave_history import _lw
    srcs = [g for g in clim.group.values if g != "ERA5"]
    cols = ["ERA5", *srcs, *[f"d:{g}" for g in srcs]]
    pt = 1 / 72
    mw = 4.3
    mh = mw * 26.0 / 59.0 * 1.25
    width = len(cols) * mw + 2 * (fs("tick") * 3.0 + fs("label") * 1.4) * pt + 0.6
    height = len(stats) * (mh + fs("title") * 1.7 * pt) + 0.6
    fig, axes = plt.subplots(len(stats), len(cols), figsize=figsize or (width, height), squeeze=False,
                             layout="constrained")
    fig.get_layout_engine().set(w_pad=0.04, h_pad=0.04, wspace=0.02, hspace=0.03)
    st = _states()
    lon, lat = grid_coords(ref)
    cen = np.nan_to_num(to_map(ref, (ref.cell_weight.values > 0).astype(float)))
    for r, s in enumerate(stats):
        v = clim[s]
        lo, hi = np.nanquantile(v.values, [0.02, 0.98])
        d = {g: v.sel(group=g).values - v.sel(group="ERA5").values for g in srcs}
        m = float(np.nanquantile(np.abs(np.concatenate(list(d.values()))), 0.98)) or 1.0
        for c, col in enumerate(cols):
            ax = axes[r, c]
            if col.startswith("d:"):
                g = col[2:]
                vals, cmap, lim, name = d[g], "RdBu_r", (-m, m), f"{labels.get(g, g)} − ERA5"
                note = f"central U.S. {_cmean(ref, vals):+.2f}"
            else:
                vals, cmap, lim, name = v.sel(group=col).values, "YlOrRd", (lo, hi), labels.get(col, col)
                note = f"central U.S. {_cmean(ref, vals):.2f}"
            pc = ax.pcolormesh(lon, lat, to_map(ref, vals), cmap=cmap, vmin=lim[0], vmax=lim[1], shading="nearest")
            st.boundary.plot(ax=ax, color="0.55", lw=_lw(0.4))
            ax.contour(lon, lat, cen, levels=[0.5], colors="m", linewidths=_lw(1.6))
            _conus(ax)
            ax.set_title(f"({chr(97 + r)}{c + 1}) {name}", fontsize=fs("title") * 0.8, loc="left")
            ax.set_title(s, fontsize=fs("title") * 0.8, loc="right")
            _central_note(ax, note)
            if c == len(srcs):
                cb = fig.colorbar(pc, ax=axes[r, :len(srcs) + 1].tolist(), shrink=0.9, pad=0.01, aspect=12)
                cb.set_label(fill(f"{MAP_NAMES[s]} ({MAP_UNITS[s]})", width=20), fontsize=fs("label") * 0.75)
                cb.ax.tick_params(labelsize=fs("tick") * 0.75)
            if c == len(cols) - 1:
                cb = fig.colorbar(pc, ax=axes[r, len(srcs) + 1:].tolist(), shrink=0.9, pad=0.01, aspect=12)
                cb.set_label(f"difference ({MAP_UNITS[s]})", fontsize=fs("label") * 0.75)
                cb.ax.tick_params(labelsize=fs("tick") * 0.75)
    _map_title(fig, title)
    return fig


def plot_distributions(cfg, local: dict, ref: xr.Dataset, labels: dict, *, stats=MAP_STATS, title=None,
                       figsize=None):
    """Exceedance curves of the seasonal local statistics over the central-U.S. cells and seasons (members pooled;
    HWM over the cell-seasons with an event): the share of cell-seasons with at least x (log scale for the counts,
    where most cell-seasons have none); dashed: each group's mean. Each source with its own threshold."""
    from util.heatwave_history import COLORS, _line, _lw, _panel_grid, _shared_legend, _style_panel
    c = ref.cell_weight.values > 0
    fig, axes = _panel_grid(1, len(stats), figsize=figsize, sharex=False, panel_width=5.0, aspect=0.8, dates=False)
    for i, s in enumerate(stats):
        ax = axes[0, i]
        disc = s in ("HWN", "HWF", "HWD")
        for g, ds in local.items():
            v = ds[s].values[ds.valid.values.astype(bool)][:, c].ravel()
            v = np.sort(v[np.isfinite(v)])
            if not v.size:
                continue
            x = np.unique(np.round(v, 6)) if not disc else np.arange(0, np.ceil(np.quantile(v, 0.999)) + 1)
            p = 1.0 - np.searchsorted(v, x, side="left") / v.size
            col = COLORS.get(g, "0.4")
            ax.step(x, p, where="post", color=col, lw=_lw(2.4)) if disc else ax.plot(x, p, color=col, lw=_lw(2.4))
            ax.axvline(v.mean(), color=col, ls="--", lw=_lw(1.4))
        if disc:
            ax.set_yscale("log")
            ax.set_ylim(1e-3, 1.05)
        else:
            ax.set_ylim(0, 1.02)
        _style_panel(ax, cfg, f"({chr(97 + i)}) {MAP_NAMES[s]}", "share of cell-seasons ≥ x" if i == 0 else "",
                     dates=False, xlabel=MAP_UNITS[s], grid="both")
    handles = [_line(COLORS.get(g, "0.4"), "ERA5" if g == "ERA5" else labels.get(g, g), lw=2.4) for g in local]
    handles.append(_line("0.35", "mean", ls="--", lw=1.4))
    _shared_legend(fig, handles, title)
    return fig


def plot_coverage_climatology(cfg, coverage: pd.DataFrame, indices: pd.DataFrame, labels: dict, *, title=None,
                              figsize=None):
    """(a) central-U.S. coverage (land fraction in a local heat wave) through the season: mean over seasons (solid)
    and its 95th percentile (dashed); grey: the onset window. (b) the June-July maximum coverage of every season
    (``COVERAGE_MAX``) as box plots (25-75 %, whiskers 5-95 %, black bar the median, white circle the mean; dashed:
    ERA5's median; gold star: ERA5 in the target year)."""
    from matplotlib.lines import Line2D

    from util.heatwave_history import (COLORS, _line, _lw, _marker, _member_box, _panel_grid, _shared_legend,
                                       _style_panel)
    k_lo, k_hi = _mmdd_index(cfg, cfg.search_window[0]), _mmdd_index(cfg, cfg.search_window[1])
    fig, axes = _panel_grid(1, 2, figsize=figsize, sharex=False, panel_width=8.0, aspect=0.5, dates=True,
                            width_ratios=(2.2, 1))
    ax = axes[0, 0]
    ax.axvspan(k_lo + 1, k_hi + 1, color="0.93", lw=0, zorder=0)
    groups = list(dict.fromkeys(coverage.group))
    for g in groups:
        q = coverage[coverage.group == g].groupby("day").coverage.agg(["mean", lambda x: x.quantile(0.95)])
        q.columns = ["mean", "p95"]
        col = COLORS.get(g, "0.4")
        ax.plot(q.index, q["mean"], color=col, lw=_lw(2.6))
        ax.plot(q.index, q["p95"], color=col, lw=_lw(1.6), ls="--")
    ax.set_xlim(1, cfg.n_days)
    ax.set_ylim(bottom=0)
    _style_panel(ax, cfg, "(a) Daily central-U.S. coverage", "area fraction", dates=True)
    ax = axes[0, 1]
    for j, g in enumerate(groups):
        mode = "observed" if g == "ERA5" else "model"
        v = indices.loc[(indices.group == g) & (indices.threshold == mode), "COVERAGE_MAX"].dropna().values
        if not v.size:
            continue
        _member_box(ax, j, v, COLORS.get(g, "0.4") if g != "ERA5" else "0.45", 0.6, whis=(5, 95))
        ax.plot(j, v.mean(), "o", mfc="white", mec="k", mew=_lw(1.6), ms=10 * _lw(1.0), zorder=6)
        if g == "ERA5":
            ax.axhline(np.median(v), color="k", ls="--", lw=_lw(1.2), zorder=1)
            y12 = indices.loc[(indices.group == "ERA5") & (indices.year == cfg.target_year), "COVERAGE_MAX"]
            if not y12.empty:
                ax.plot(j, float(y12.iloc[0]), "*", ms=20 * _lw(1.0), mfc="gold", mec="k", mew=_lw(1.2), zorder=7)
    ax.set_xlim(-0.6, len(groups) - 0.4)
    ax.set_ylim(0, 1.0)
    _style_panel(ax, cfg, "(b) June-July maximum coverage", "area fraction", dates=False, grid="y")
    ax.set_xticks([])
    ax.set_xlabel(" ", fontsize=11)
    handles = [_line(COLORS.get(g, "0.4"), "ERA5" if g == "ERA5" else labels.get(g, g), lw=2.6) for g in groups]
    handles += [_line("0.35", "(a) mean over seasons", lw=2.6), _line("0.35", "(a) 95th percentile", ls="--", lw=1.6),
                Line2D([], [], color="0.93", lw=10, label="(a) onset window"),
                _marker("o", "k", "(b) mean", mfc="white", ms=10, mew=1.6),
                Line2D([], [], ls="none", marker="*", ms=16 * _lw(1.0), mfc="gold", mec="k", mew=_lw(1.2),
                       label=f"(b) ERA5 {cfg.target_year}")]
    _shared_legend(fig, handles, title)
    return fig


def regional_cell_skill(cs: xr.Dataset, ref: xr.Dataset, *, scores=("ACC", "MSSS")) -> xr.DataArray:
    """Cosine-latitude mean cell skill by climate region, using cells valid for every source."""
    from util.heatwave_grid_skill import CLIMATE_REGIONS

    values = cs.skill.sel(cell=ref.cell, score=list(scores)).transpose("source", "stat", "score", "cell")
    region = ref.cell_region.values
    weights = np.cos(np.deg2rad(ref.cell_lat.values))
    if np.any(~np.isfinite(weights)) or np.any(weights <= 0):
        raise ValueError("Climate-region cells must have finite, positive area weights.")
    if np.any(~np.isfinite(region)) or np.any(region != np.floor(region)) or np.any(
            (region < -1) | (region >= len(CLIMATE_REGIONS))):
        raise ValueError("Reference contains an unknown climate-region index.")
    result = np.full((*values.shape[:-1], len(CLIMATE_REGIONS)), np.nan)
    for i in range(len(CLIMATE_REGIONS)):
        for j in range(values.sizes["stat"]):
            for k in range(values.sizes["score"]):
                v = values.values[:, j, k, :]
                valid = (region == i) & np.isfinite(v).all(axis=0)
                if valid.any():
                    result[:, j, k, i] = np.average(v[:, valid], axis=1, weights=weights[valid])
    return xr.DataArray(result, dims=("source", "stat", "score", "region"),
                        coords={"source": values.source, "stat": values.stat, "score": values.score,
                                "region": list(CLIMATE_REGIONS)})


def plot_cell_skill(cs: xr.Dataset, ref: xr.Dataset, labels: dict, *, scores=("ACC", "MSSS"), title=None,
                    figsize=None, regional_summary=False, source_colors=None):
    """Plot cell skill; optionally replace central-U.S. annotations with climate-region summaries."""
    import matplotlib.pyplot as plt
    from util.fcst_init_plotting import fs
    from util.heatwave_grid_skill import _map_title, _region_lines, _states
    from util.heatwave_history import COLORS, _box_colors

    srcs = list(cs.source.values)
    ncol = len(cs.stat) * len(scores)
    if regional_summary:
        summary = regional_cell_skill(cs, ref, scores=scores)
        colors = COLORS if source_colors is None else source_colors
        missing_colors = [s for s in srcs if s not in colors]
        if missing_colors:
            raise ValueError(f"No colors configured for sources: {missing_colors}")
        bar_colors = {s: _box_colors(colors[s]) for s in srcs}
        fig, axes = plt.subplots(len(srcs) + 1, ncol, squeeze=False, layout="constrained",
                                 gridspec_kw={"height_ratios": [1] * len(srcs) + [1]},
                                 figsize=figsize or (4.8 * ncol, 2.8 * len(srcs) + 3.6))
        fig.get_layout_engine().set(w_pad=0.04, h_pad=0.04, wspace=0.02, hspace=0.02)
    else:
        fig, axes = _map_figure(len(srcs), ncol, figsize)
    st = _states()
    boundaries = _region_lines(st) if regional_summary else None
    w = ref.cell_weight.values
    for r, s in enumerate(srcs):
        for i, sc in enumerate(scores):
            for k, stt in enumerate(cs.stat.values):
                v = cs.skill.sel(source=s, stat=stt, score=sc, cell=ref.cell).values
                note = None
                if not regional_summary:
                    cm = np.nansum(v * w) / np.sum(np.where(np.isfinite(v), w, 0))
                    note = f"central U.S. {cm:+.2f}"
                c = i * len(cs.stat) + k
                pc = _map_panel(axes[r, c], st, ref, v, "RdBu_r", (-0.6, 0.6),
                                f"({chr(97 + r)}{c + 1}) {labels.get(s, s)}: {sc}", note,
                                right_title=stt, show_central=not regional_summary, region_boundaries=boundaries)
    cb = fig.colorbar(pc, ax=axes[:len(srcs)].ravel().tolist(), shrink=0.8, pad=0.01, aspect=25)
    colorbar_scale = 1.0 if regional_summary else 0.8
    cb.set_label("skill score", fontsize=fs("label") * colorbar_scale)
    cb.ax.tick_params(labelsize=fs("tick") * colorbar_scale)
    if regional_summary:
        x = np.arange(summary.sizes["region"])
        slot = 0.76 / len(srcs)
        for i, sc in enumerate(scores):
            for k, stt in enumerate(cs.stat.values):
                c = i * len(cs.stat) + k
                ax = axes[-1, c]
                ax.set_box_aspect(axes[0, c].get_data_ratio() * axes[0, c].get_aspect())
                for j, s in enumerate(srcs):
                    v = summary.sel(source=s, stat=stt, score=sc).values
                    offset = (j - (len(srcs) - 1) / 2) * slot
                    face, edge = bar_colors[s]
                    ax.bar(x + offset, v, width=slot * 0.76, color=face, edgecolor=edge, linewidth=0.8,
                           label=labels.get(s, s), zorder=3)
                    for row in np.flatnonzero(~np.isfinite(v)):
                        ax.annotate("n/a", (x[row] + offset, 0), xytext=(0, 3), textcoords="offset points",
                                    ha="center", rotation=90, fontsize=fs("tick") * 0.65)
                ax.axhline(0, color="0.35", lw=0.8, zorder=2)
                ax.set_xticks(x, summary.region.values, rotation=60, ha="right", rotation_mode="anchor")
                ax.set_title(f"({chr(97 + len(srcs))}{c + 1}) {sc}: {stt}",
                             loc="left", fontsize=fs("title") * 0.8)
                ax.set_title("area-weighted mean", loc="right", fontsize=fs("title") * 0.7)
                ax.tick_params(axis="y", labelsize=fs("tick") * 0.9)
                ax.tick_params(axis="x", length=0, pad=5, labelsize=fs("tick") * 0.85)
                ax.set_axisbelow(True)
                ax.grid(axis="y", color="0.88", linewidth=0.6)
            # Keep each score's HWF and HWN panels on the same scale.
            score_axes = axes[-1, i * len(cs.stat):(i + 1) * len(cs.stat)]
            lo = min(ax.get_ylim()[0] for ax in score_axes)
            hi = max(ax.get_ylim()[1] for ax in score_axes)
            if i == 0:
                hi += 0.5 * (hi - lo)
            for ax in score_axes:
                ax.set_ylim(lo, hi)
        axes[-1, 0].legend(loc="upper left", fontsize=fs("legend") * 0.8, framealpha=0.95,
                           handlelength=1.2, borderpad=0.35, labelspacing=0.3)
    _map_title(fig, title)
    return fig


def plot_coverage_composite(cc: xr.Dataset, labels: dict, *, title: str, figsize=None):
    """Central-US coverage (a) and onset coverage (b) around the regional onset, each series on its own onset."""
    import matplotlib.pyplot as plt
    from util.heatwave_history import COLORS
    fig, axes = plt.subplots(1, 2, figsize=figsize or (14, 4.6))
    for ax, v, t in zip(axes, cc.variable.values, ("(a) area fraction in a local heat wave",
                                                   "(b) area fraction at a local onset")):
        for g in cc.group.values:
            d = cc.composite.sel(group=g, variable=v)
            ax.plot(cc.lag, d.sel(stat="mean"), color=COLORS.get(str(g), "0.4"), lw=2,
                    label=f"{labels.get(str(g), g)} (n={int(cc.n_events.sel(group=g))})")
            ax.fill_between(cc.lag, d.sel(stat="lo"), d.sel(stat="hi"), color=COLORS.get(str(g), "0.4"), alpha=0.15)
        ax.axvline(0, color="0.5", ls="--")
        ax.set_xlabel("days from the regional onset")
        ax.set_title(t)
    axes[0].legend(frameon=False)
    fig.suptitle(title)
    fig.tight_layout()
    return fig


def lag_summary(lags: xr.Dataset, min_share: float = 0.3) -> xr.Dataset:
    """Per group and cell: median local-minus-regional onset lag over the events with a local onset (NaN where
    fewer than ``min_share`` of the events have one), that share, and the mean participation."""
    groups = list(dict.fromkeys(lags.group.values.tolist()))
    out = {k: np.full((len(groups), lags.cell.size), np.nan) for k in ("median_lag", "lag_share", "participation")}
    n = np.zeros(len(groups), int)
    for gi, g in enumerate(groups):
        sel = lags.group.values == g
        lg = lags.lag.values[sel].astype("float64")
        share = np.isfinite(lg).mean(0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            med = np.nanmedian(lg, 0)
        out["median_lag"][gi] = np.where(share >= min_share, med, np.nan)
        out["lag_share"][gi] = share
        out["participation"][gi] = np.nanmean(lags.participation.values[sel], 0)
        n[gi] = sel.sum()
    return xr.Dataset({k: (("group", "cell"), v) for k, v in out.items()} | {"n_events": (("group",), n)},
                      coords=dict(group=groups, cell=lags.cell.values), attrs=dict(min_share=min_share))


def plot_lag_maps(ls: xr.Dataset, ref: xr.Dataset, labels: dict, *, title: str, figsize=None, lag_lim: float = 6):
    """Rows: median local-minus-regional onset lag (negative: the cell starts first) and mean participation;
    columns: ERA5 events and each source's model-threshold member events, each on its own regional onset."""
    groups = list(ls.group.values)
    fig, axes, st = _maps(2, len(groups), figsize or (5.0 * len(groups), 6.2))
    for c, g in enumerate(groups):
        n = int(ls.n_events.sel(group=g))
        pc0 = _panel(axes[0, c], st, ref, ls.median_lag.sel(group=g).values, "PuOr_r", (-lag_lim, lag_lim),
                     f"{labels.get(g, g)}: median local - regional onset (n={n})")
        pc1 = _panel(axes[1, c], st, ref, ls.participation.sel(group=g).values, "viridis", (0, 1),
                     f"{labels.get(g, g)}: share of event days in a local heat wave")
        for r in range(2):
            _central_outline(axes[r, c], ref)
    import matplotlib.pyplot as plt
    fig.colorbar(pc0, ax=axes[0].tolist(), shrink=0.8, pad=0.01, label="days (negative: local onset first)")
    fig.colorbar(pc1, ax=axes[1].tolist(), shrink=0.8, pad=0.01, label="participation")
    fig.suptitle(title)
    return fig


def plot_year_local(cfg, local: dict, ref: xr.Dataset, coverage: pd.DataFrame, labels: dict, year: int, *,
                    title: str, figsize=None):
    """One season (e.g. 2012): row 1, the first local onset date in ``search_window`` (ERA5; each source: the
    median over the members with one) and row 2, the local HWF (ERA5; each source: member mean); right, the
    central-US coverage through the season (ERA5 thick, members thin)."""
    import matplotlib.pyplot as plt
    from util.heatwave_grid_skill import _states
    from util.heatwave_history import COLORS, calendar_days
    groups = list(local)
    days = calendar_days(cfg)
    k_lo, k_hi = _mmdd_index(cfg, cfg.search_window[0]), _mmdd_index(cfg, cfg.search_window[1])
    import matplotlib.dates as mdates
    fig = plt.figure(figsize=figsize or (5 * len(groups) + 7, 6.4), layout="constrained")
    fig.get_layout_engine().set(rect=(0, 0.03, 1, 0.97))   # room for the definition note under the date axis
    gs = fig.add_gridspec(2, len(groups) + 1, width_ratios=[1] * len(groups) + [1.3])
    st = _states()
    rows = ([], [])
    for c, g in enumerate(groups):
        ds = local[g]
        k = first_onset(ds, year, cfg)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            med = np.nanmedian(k, 0)
            i = int(np.nonzero(ds.year.values == year)[0][0])
            hwf = np.nanmean(np.where(ds.valid.values[i].astype(bool)[:, None], ds.HWF.values[i], np.nan), 0)
        ax = fig.add_subplot(gs[0, c])
        pc0 = _panel(ax, st, ref, med, "plasma", (k_lo, k_hi), f"{labels.get(g, g)}: first local onset"
                     + ("" if g == "ERA5" else " (member median)"))
        _central_outline(ax, ref)
        rows[0].append(ax)
        ax = fig.add_subplot(gs[1, c])
        pc1 = _panel(ax, st, ref, hwf, "YlOrRd", (0, 30), f"{labels.get(g, g)}: local HWF"
                     + ("" if g == "ERA5" else " (member mean)"))
        _central_outline(ax, ref)
        rows[1].append(ax)
    ticks = [_mmdd_index(cfg, d) for d in ("06-01", "06-15", "07-01", "07-15", "07-31")]
    cb = fig.colorbar(pc0, ax=rows[0], shrink=0.85, pad=0.01, ticks=ticks)
    cb.ax.set_yticklabels([days[t].strftime("%d %b") for t in ticks])
    fig.colorbar(pc1, ax=rows[1], shrink=0.85, pad=0.01, label="days")
    ax = fig.add_subplot(gs[:, -1])
    for g, d in coverage[coverage.year == year].groupby("group", sort=False):
        for m, dm in d.groupby("member"):
            ax.plot(days[dm.day.values - 1], dm.coverage, color=COLORS.get(g, "0.4"),
                    lw=2.4 if g == "ERA5" else 0.7, alpha=1 if g == "ERA5" else 0.5,
                    label=labels.get(g, g) if m == dm.member.iloc[0] and (g == "ERA5" or m == d.member.min()) else None)
    ax.axvspan(days[k_lo], days[k_hi], color="0.92", zorder=0)
    ax.set_ylabel("central-US area fraction in a local heat wave")
    ax.set_title(f"{year} coverage (ERA5 thick, members thin)")
    ax.legend(frameon=False)
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
    fig.suptitle(title)
    return fig


# ---------------------------------------------------------------------------
# Onset-aligned spatial evolution (notebook 20): the overlap rule, area, track, timing and maps
# ---------------------------------------------------------------------------
EVOLUTION_MAP_LAGS = (-10, -5, 0, 5)     # days from the regional onset of the onset-aligned maps
BUILDUP_COVERAGE = 0.10                  # central-U.S. coverage that starts the build-up of an event
EVOLUTION_SERIES = {   # onset-aligned series per event: (label, unit)
    "coverage": ("central-U.S. area in a local heat wave", "area fraction"),
    "onset_coverage": ("central-U.S. area at a local onset", "area fraction"),
    "conus_area": ("CONUS area in a local heat wave", "area fraction"),
    "heated_anomaly": ("mean T anomaly of the CONUS heat-wave area", "K"),
    "centroid_lon": ("longitude of the CONUS heat-wave area", "°E"),
    "centroid_lat": ("latitude of the CONUS heat-wave area", "°N")}
EVOLUTION_TIMING = {   # per-event timing: (label, unit)
    "buildup_start": ("start of the build-up", "days from onset"),
    "lead_lag": ("first linked local onsets (10 % of the area)", "days from onset"),
    "median_lag": ("median linked local onset", "days from onset"),
    "linked_share": ("central-U.S. area with a linked local heat wave", "area fraction"),
    "peak_coverage": ("largest central-U.S. coverage", "area fraction"),
    "peak_day": ("day of the largest coverage", "days from onset")}
_EVOLUTION_VERSION = "|evo1"


def _weighted_quantile(v: np.ndarray, w: np.ndarray, q: float) -> float:
    ok = np.isfinite(v) & (w > 0)
    if not ok.any():
        return np.nan
    o = np.argsort(v[ok])
    c = np.cumsum(w[ok][o])
    return float(v[ok][o][np.searchsorted(c, q * c[-1])])


def onset_evolution(cfg, local: dict, ref: xr.Dataset, events: pd.DataFrame, inputs) -> xr.Dataset:
    """The spatial evolution of every regional event (ERA5; members with the model threshold) around its regional
    onset, from the local heat waves of the same definition (``local``) on the cells of ``ref``. ``inputs(group)``:
    ``group_inputs`` of the group (temperature and climatology of the anomalies).

    *Overlap rule*: a cell's local heat wave is linked to the regional event when it covers at least one day of the
    event; ``local_lag`` is the onset of the first linked local heat wave minus the regional onset (NaN: none),
    ``participation`` the share of the event's days the cell is in a local heat wave. Per event and day from
    onset (``composite_lags``): ``EVOLUTION_SERIES`` (central-U.S. land fraction in a local heat wave and at a local
    onset; CONUS (all cells, cos-lat) area fraction, the cos-lat centre of that area and its mean T anomaly against
    the group's own climatology). Per event, ``EVOLUTION_TIMING``: the build-up is the run of central-U.S. coverage
    >= ``BUILDUP_COVERAGE`` containing the onset day (its first day; NaN when the onset day is below), its largest
    coverage and that day; the area-weighted 10th and 50th percentile of the linked lags over the central-U.S. cells
    with one and their area share. Maps at ``EVOLUTION_MAP_LAGS``: local heat-wave state and T anomaly per cell."""
    l0, l1 = cfg.composite_lags
    lags = np.arange(l0, l1 + 1)
    mlags = np.array(EVOLUTION_MAP_LAGS)
    ev = events[((events.group == "ERA5") & (events.threshold == "observed"))
                | ((events.group != "ERA5") & (events.threshold == "model"))].reset_index(drop=True)
    nc = ref.cell.size
    wc = ref.cell_weight.values > 0
    wcen = np.where(wc, ref.cell_weight.values, 0.0)
    wcen = wcen / wcen.sum()
    wcon = np.cos(np.deg2rad(ref.cell_lat.values))
    lon = np.where(ref.cell_lon.values > 180, ref.cell_lon.values - 360, ref.cell_lon.values)
    lat = ref.cell_lat.values
    ne, nl = len(ev), lags.size
    out = {k: np.full((ne, nl), np.nan, "float32") for k in EVOLUTION_SERIES}
    tim = {k: np.full(ne, np.nan) for k in EVOLUTION_TIMING}
    llag = np.full((ne, nc), np.nan, "float32")
    part = np.full((ne, nc), np.nan, "float32")
    mhw = np.zeros((ne, mlags.size, nc), "int8")
    man = np.full((ne, mlags.size, nc), np.nan, "float32")
    for g, rows in ev.groupby("group", sort=False):
        ds = local[g]
        temp, clim, _, members = inputs(g)
        yi = {int(y): i for i, y in enumerate(ds.year.values)}
        mi = {int(m): i for i, m in enumerate(members)}
        st_all, on_all = ds.state.values, ds.onset.values
        nd = st_all.shape[2]
        days = np.arange(nd)
        print(f"[COMPUTE] {g}: onset evolution of {len(rows)} events", flush=True)
        for e, r in rows.iterrows():
            i, j, k0, L = yi[int(r.year)], mi[int(r.member)], int(r.onset_index), int(r.days)
            st = st_all[i, j] > 0                                                  # (day, cell)
            an = (temp[i, j] - clim[i]).astype("float32")                          # (day, cell)
            k1 = min(k0 + L, nd)
            hit = st[k0:k1]
            linked = hit.any(0)
            first = k0 + np.argmax(hit, 0)
            last_start = np.maximum.accumulate(np.where(on_all[i, j] > 0, days[:, None], -1), axis=0)
            llag[e] = np.where(linked, last_start[first, np.arange(nc)] - k0, np.nan)
            part[e] = hit.mean(0)
            idx = k0 + lags
            ok = (idx >= 0) & (idx < nd)
            s = st[idx[ok]]
            a = an[idx[ok]]
            cov = (s[:, wc] * wcen[wc]).sum(-1)
            out["coverage"][e, ok] = cov
            out["onset_coverage"][e, ok] = ((on_all[i, j][idx[ok]][:, wc] > 0) * wcen[wc]).sum(-1)
            w = s * wcon
            sw = w.sum(-1)
            with np.errstate(invalid="ignore", divide="ignore"):
                out["conus_area"][e, ok] = sw / wcon.sum()
                out["centroid_lon"][e, ok] = np.where(sw > 0, (w * lon).sum(-1) / sw, np.nan)
                out["centroid_lat"][e, ok] = np.where(sw > 0, (w * lat).sum(-1) / sw, np.nan)
                out["heated_anomaly"][e, ok] = np.where(sw > 0, np.nansum(w * a, -1) / sw, np.nan)
            mi_ = k0 + mlags
            mok = (mi_ >= 0) & (mi_ < nd)
            mhw[e, mok] = st[mi_[mok]]
            man[e, mok] = an[mi_[mok]]
            cfull = (st[:, wc] * wcen[wc]).sum(-1)                                 # whole-season coverage
            if cfull[k0] >= BUILDUP_COVERAGE:
                a0 = k0
                while a0 > 0 and cfull[a0 - 1] >= BUILDUP_COVERAGE:
                    a0 -= 1
                b0 = k0
                while b0 < nd - 1 and cfull[b0 + 1] >= BUILDUP_COVERAGE:
                    b0 += 1
                tim["buildup_start"][e] = a0 - k0
                p = a0 + int(np.argmax(cfull[a0:b0 + 1]))
                tim["peak_coverage"][e], tim["peak_day"][e] = cfull[p], p - k0
            lc = llag[e].astype("float64")
            tim["linked_share"][e] = float(wcen[wc & linked].sum())
            tim["lead_lag"][e] = _weighted_quantile(np.where(wc, lc, np.nan), wcen, 0.10)
            tim["median_lag"][e] = _weighted_quantile(np.where(wc, lc, np.nan), wcen, 0.50)
    data = {k: (("event", "lag"), v, dict(long_name=EVOLUTION_SERIES[k][0], units=EVOLUTION_SERIES[k][1]))
            for k, v in out.items()}
    data |= {k: ("event", v, dict(long_name=EVOLUTION_TIMING[k][0], units=EVOLUTION_TIMING[k][1]))
             for k, v in tim.items()}
    data |= {"local_lag": (("event", "cell"), llag, dict(units="days",
                                                          long_name="onset of the first linked local heat wave "
                                                                    "minus the regional onset")),
             "participation": (("event", "cell"), part),
             "map_hw": (("event", "map_lag", "cell"), mhw), "map_anomaly": (("event", "map_lag", "cell"), man),
             "group": ("event", np.array(ev.group.tolist(), dtype=str))}
    data |= {c: ("event", ev[c].to_numpy("int64")) for c in ("year", "member", "onset_index", "days")}
    return xr.Dataset(data, coords=dict(event=np.arange(ne), lag=lags, map_lag=mlags, cell=np.arange(nc)),
                      attrs=dict(rule="overlap: a local heat wave covering at least one day of the regional event",
                                 buildup_coverage=BUILDUP_COVERAGE,
                                 note="all regional events (ERA5; model-threshold members); select the onset sample "
                                      "with evolution_select"))


def evolution_select(evo: xr.Dataset, events: pd.DataFrame) -> xr.Dataset:
    """The events of ``evo`` that are in ``events`` (e.g. ``heatwave_history.onset_sample``), matched on group,
    year, member and onset."""
    key = lambda g, y, m, k: f"{g}|{int(y)}|{int(m)}|{int(k)}"
    want = {key(*r) for r in events[["group", "year", "member", "onset_index"]].itertuples(index=False)}
    have = [key(*r) for r in zip(evo.group.values, evo.year.values, evo.member.values, evo.onset_index.values)]
    return evo.isel(event=np.array([h in want for h in have]))


def evolution_composite(cfg, evo: xr.Dataset) -> xr.Dataset:
    """Per group, ``EVOLUTION_SERIES`` and day from onset: the mean over the events of ``evo`` and its year-cluster
    5-95 % interval; ``n_events``."""
    from util.heatwave_history import _boot_years, _year_groups
    groups = list(dict.fromkeys(evo.group.values.tolist()))
    var = list(EVOLUTION_SERIES)
    out = np.full((len(groups), len(var), evo.lag.size, 3), np.nan)
    n = np.zeros(len(groups), int)
    for gi, g in enumerate(groups):
        sel = evo.group.values == g
        yrs = evo.year.values[sel]
        by = _boot_years(yrs, cfg.n_boot, seed=gi)
        gidx = _year_groups(yrs)
        for vi, v in enumerate(var):
            seg = evo[v].values[sel].astype("float64")
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                boot = np.stack([np.nanmean(seg[np.concatenate([gidx[y] for y in ys])], 0) for ys in by])
                out[gi, vi, :, 0] = np.nanmean(seg, 0)
                out[gi, vi, :, 1:] = np.nanquantile(boot, [0.05, 0.95], axis=0).T
        n[gi] = sel.sum()
    return xr.Dataset(dict(composite=(("group", "variable", "lag", "stat"), out), n_events=(("group",), n)),
                      coords=dict(group=groups, variable=var, lag=evo.lag.values, stat=["mean", "lo", "hi"]))


def evolution_maps(evo: xr.Dataset) -> xr.Dataset:
    """Per group, map lag and cell: ``hw_share``, the share of the events with the cell in a local heat wave, and
    ``anomaly``, the mean T anomaly (own climatology), over the events of ``evo``."""
    groups = list(dict.fromkeys(evo.group.values.tolist()))
    hw = np.stack([evo.map_hw.values[evo.group.values == g].mean(0) for g in groups])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        an = np.stack([np.nanmean(evo.map_anomaly.values[evo.group.values == g], 0) for g in groups])
    return xr.Dataset(dict(hw_share=(("group", "map_lag", "cell"), hw), anomaly=(("group", "map_lag", "cell"), an)),
                      coords=dict(group=groups, map_lag=evo.map_lag.values, cell=evo.cell.values))


def evolution_lags(evo: xr.Dataset) -> xr.Dataset:
    """``lag_summary`` input from the overlap-rule lags of ``evo``."""
    return xr.Dataset({"lag": evo.local_lag, "participation": evo.participation, "group": evo.group})


def evolution_timing(evo: xr.Dataset) -> pd.DataFrame:
    """One row per event of ``evo``: group, year, member, onset_index, days and ``EVOLUTION_TIMING``, plus the
    ``EVOLUTION_SERIES`` at the onset day (``<series>_0``)."""
    d = {c: evo[c].values for c in ("group", "year", "member", "onset_index", "days", *EVOLUTION_TIMING)}
    d |= {f"{v}_0": evo[v].sel(lag=0).values for v in EVOLUTION_SERIES}
    return pd.DataFrame(d)


EVOLUTION_SUMMARY = {   # per-event value: (statistic, label); means throughout: the day counts are too coarse for medians
    "coverage_0": (np.mean, "central-U.S. coverage at onset"), "peak_coverage": (np.mean, "largest coverage"),
    "peak_day": (np.mean, "day of the largest coverage"), "buildup_start": (np.mean, "start of the build-up"),
    "lead_lag": (np.mean, "first linked local onsets"), "median_lag": (np.mean, "median linked local onset"),
    "linked_share": (np.mean, "area with a linked local heat wave"),
    "heated_anomaly_0": (np.mean, "heat-wave-area T anomaly at onset"),
    "centroid_lon_0": (np.mean, "centre longitude at onset")}


def evolution_summary(cfg, timing: pd.DataFrame, years=None) -> pd.DataFrame:
    """``EVOLUTION_SUMMARY`` of ``timing`` (``evolution_timing``) per group with year-cluster 5-95 % intervals, and
    each source minus ERA5 on the same resampled years."""
    from util.heatwave_history import _boot_years, cluster_stat
    by = _boot_years(years if years is not None else np.arange(cfg.years[0], cfg.years[1] + 1), cfg.n_boot)
    rows = []
    for metric, (stat, label) in EVOLUTION_SUMMARY.items():
        ob = None
        for g in dict.fromkeys(["ERA5", *timing.group]):
            t = timing[timing.group == g]
            est, lo, hi, boot = cluster_stat(t[metric].values, t.year.values, stat, n_boot=cfg.n_boot, boot_years=by)
            row = dict(metric=metric, label=label, group=g, n=int(t[metric].notna().sum()), value=est, lo=lo, hi=hi)
            if g == "ERA5":
                ob = (est, boot)
            elif ob is not None:
                d = boot - ob[1]
                row.update(vs_era5=est - ob[0], vs_lo=float(np.nanquantile(d, 0.05)),
                           vs_hi=float(np.nanquantile(d, 0.95)))
            rows.append(row)
    return pd.DataFrame(rows)


def evolution_robustness(cfg, evo: xr.Dataset, variants: dict, skip=("1-day gaps bridged",)) -> pd.DataFrame:
    """``evolution_summary`` in every onset variant ({name: events}, ``heatwave_history.onset_variant_events``)
    but ``skip`` (the gap-bridged events: their onsets and days differ from those ``evo`` is built on), with
    ``robust``: the variant's verdict (model minus ERA5 interval excluding 0 with the same sign, or including it)
    is the main sample's."""
    rows = []
    for name, ev in variants.items():
        if name in skip:
            continue
        sub = evolution_select(evo, ev)
        if sub.event.size == 0:
            continue
        rows.append(evolution_summary(cfg, evolution_timing(sub)).assign(variant=name))
    out = pd.concat(rows, ignore_index=True)
    m = out[out.group != "ERA5"].copy()
    m["excludes_null"] = (m.vs_lo > 0) | (m.vs_hi < 0)
    m["sign"] = np.sign(m.vs_era5)
    ref = m[m.variant == "main"].set_index(["metric", "group"])[["excludes_null", "sign"]]
    j = m.join(ref, on=["metric", "group"], rsuffix="_main")
    m["robust"] = (j.excludes_null == j.excludes_null_main) & (~j.excludes_null_main | (j.sign == j.sign_main))
    out = pd.concat([out[out.group == "ERA5"], m.drop(columns="sign")], ignore_index=True)
    return out[["variant", *[c for c in out if c != "variant"]]]


def _group_handles(groups, labels, n: dict, members: int, lw=2.6):
    from util.heatwave_history import COLORS, _line
    return [_line(COLORS.get(g, "0.4"), f"ERA5 ({n[g]} events)" if g == "ERA5" else
                  f"{labels.get(g, g)} ({n[g] / members:.1f} events per member)", lw=lw) for g in groups]


def plot_onset_buildup(cfg, comp: xr.Dataset, labels: dict, *, variables=tuple(EVOLUTION_SERIES), title=None,
                       figsize=None):
    """``EVOLUTION_SERIES`` around the regional onset (each event on its own onset; mean and year-cluster 5-95 %):
    one panel each."""
    from util.heatwave_history import COLORS, _line, _lw, _panel_grid, _shared_legend, _style_panel
    ncol = 3
    nrow = int(np.ceil(len(variables) / ncol))
    fig, axes = _panel_grid(nrow, ncol, figsize=figsize, sharex=True, panel_width=6.2, aspect=0.62, dates=False)
    groups = list(comp.group.values)
    for i, v in enumerate(variables):
        ax = axes.flat[i]
        for g in groups:
            d = comp.composite.sel(group=g, variable=v)
            col = COLORS.get(g, "0.4")
            ax.fill_between(comp.lag, d.sel(stat="lo"), d.sel(stat="hi"), color=col, alpha=0.15, lw=0)
            ax.plot(comp.lag, d.sel(stat="mean"), color=col, lw=_lw(2.6))
        ax.axvline(0, color="0.45", ls="--", lw=_lw(1.2))
        label, unit = EVOLUTION_SERIES[v]
        _style_panel(ax, cfg, f"({chr(97 + i)}) {label[0].upper() + label[1:]}", unit, dates=False,
                     xlabel="days from the regional onset" if i >= len(variables) - ncol else "")
    for ax in axes.flat[len(variables):]:
        ax.set_visible(False)
    n = {g: int(comp.n_events.sel(group=g)) for g in groups}
    handles = _group_handles(groups, labels, n, cfg.members)
    handles.append(_line("0.45", "regional onset", ls="--", lw=1.2))
    _shared_legend(fig, handles, title)
    return fig


def plot_onset_timing(cfg, timing: pd.DataFrame, labels: dict, *, metrics=tuple(EVOLUTION_TIMING), reference=None,
                      title=None, figsize=None):
    """Box plots of the per-event timing (``EVOLUTION_TIMING``; 25-75 %, whiskers 5-95 %, black bar the median,
    white circle the mean; dashed: ERA5's median); gold star: ``reference`` (``evolution_timing`` row of the ERA5
    target event, which may lie outside the sample)."""
    from util.heatwave_history import (COLORS, _line, _lw, _marker, _member_box, _panel_grid, _shared_legend,
                                       _style_panel)
    from matplotlib.lines import Line2D
    ncol = 3
    nrow = int(np.ceil(len(metrics) / ncol))
    fig, axes = _panel_grid(nrow, ncol, figsize=figsize, sharex=False, panel_width=5.0, aspect=0.8, dates=False)
    groups = list(dict.fromkeys(["ERA5", *timing.group]))
    for i, m in enumerate(metrics):
        ax = axes.flat[i]
        for j, g in enumerate(groups):
            v = timing.loc[timing.group == g, m].dropna().values
            if not v.size:
                continue
            _member_box(ax, j, v, COLORS.get(g, "0.4") if g != "ERA5" else "0.45", 0.6, whis=(5, 95))
            ax.plot(j, v.mean(), "o", mfc="white", mec="k", mew=_lw(1.6), ms=10 * _lw(1.0), zorder=6)
            if g == "ERA5":
                ax.axhline(np.median(v), color="k", ls="--", lw=_lw(1.2), zorder=1)
                y = reference[m].dropna() if reference is not None else pd.Series(dtype=float)
                if not y.empty:
                    ax.plot(j, float(y.iloc[0]), "*", ms=20 * _lw(1.0), mfc="gold", mec="k", mew=_lw(1.2), zorder=7)
        if "lag" in m or "day" in m or "start" in m:
            ax.axhline(0, color="0.55", lw=_lw(1.0), zorder=1)
        ax.set_xlim(-0.6, len(groups) - 0.4)
        label, unit = EVOLUTION_TIMING[m]
        _style_panel(ax, cfg, f"({chr(97 + i)}) {label[0].upper() + label[1:]}", unit, dates=False, grid="y")
        ax.set_xticks([])
    for ax in axes.flat[len(metrics):]:
        ax.set_visible(False)
    axes.flat[len(metrics) - 1].set_xlabel(" ", fontsize=11)
    n = {g: int((timing.group == g).sum()) for g in groups}
    handles = _group_handles(groups, labels, n, cfg.members)
    handles[0].set_color("0.45")
    handles += [_marker("o", "k", "mean", mfc="white", ms=10, mew=1.6),
                Line2D([], [], ls="none", marker="*", ms=16 * _lw(1.0), mfc="gold", mec="k", mew=_lw(1.2),
                       label=f"ERA5 {cfg.target_year}")]
    _shared_legend(fig, handles, title)
    return fig


def _map_figure(nrow, ncol, figsize, *, map_width=4.3, extra_height=0.0):
    """Constrained-layout map grid with room for a colour bar and optional ``extra_height``."""
    import matplotlib.pyplot as plt
    from util.fcst_init_plotting import fs
    pt = 1 / 72
    mw = map_width
    mh = mw * 26.0 / 59.0 * 1.25
    width = ncol * mw + (fs("tick") * 3.0 + fs("label") * 1.4) * pt + fs("label") * 2.0 * pt + 0.6
    height = nrow * (mh + fs("title") * 1.7 * pt) + 0.6 + extra_height
    from util.heatwave_history import _host_subplots
    hosted = _host_subplots(nrow, ncol)          # a block of a composed figure
    if hosted:
        return hosted
    fig, axes = plt.subplots(nrow, ncol, figsize=figsize or (width, height), squeeze=False, layout="constrained")
    fig.get_layout_engine().set(w_pad=0.04, h_pad=0.04, wspace=0.02, hspace=0.03)
    return fig, axes


def _map_panel(ax, st, ref, vals, cmap, lim, title, note, *, right_title="", show_central=True,
               region_boundaries=None):
    from util.fcst_init_plotting import fs
    from util.heatwave_history import _lw
    lon, lat = grid_coords(ref)
    pc = ax.pcolormesh(lon, lat, to_map(ref, vals), cmap=cmap, vmin=lim[0], vmax=lim[1], shading="nearest")
    st.boundary.plot(ax=ax, color="0.55", lw=_lw(0.4))
    for boundary in region_boundaries or ():
        boundary.plot(ax=ax, color="0.15", lw=_lw(0.9))
    if show_central:
        cen = np.nan_to_num(to_map(ref, (ref.cell_weight.values > 0).astype(float)))
        ax.contour(lon, lat, cen, levels=[0.5], colors="m", linewidths=_lw(1.6))
    _conus(ax)
    ax.set_title(title, fontsize=fs("title") * 0.8, loc="left")
    ax.set_title(right_title, fontsize=fs("title") * 0.8, loc="right")
    if note:
        _central_note(ax, note)
    return pc


def plot_onset_maps(maps: xr.Dataset, ref: xr.Dataset, labels: dict, *, variable="hw_share", lim=None, title=None,
                    figsize=None):
    """Rows: ERA5 and each source; columns: days from the regional onset (``EVOLUTION_MAP_LAGS``); ``variable``
    ``hw_share`` (share of the events with the cell in a local heat wave) or ``anomaly`` (mean T anomaly, own
    climatology). Each panel gives its central-U.S. mean (magenta outline)."""
    from util.fcst_init_plotting import fs
    from util.heatwave_grid_skill import _map_title, _states
    groups, ml = list(maps.group.values), list(maps.map_lag.values)
    fig, axes = _map_figure(len(groups), len(ml), figsize)
    st = _states()
    v = maps[variable]
    if variable == "hw_share":
        cmap, lim, unit = "YlOrRd", lim or (0, float(np.ceil(np.nanmax(v.values) * 10) / 10)), "share of events"
    else:
        m = lim or float(np.ceil(np.nanquantile(np.abs(v.values), 0.99)))
        cmap, lim, unit = "RdBu_r", (-m, m) if np.isscalar(m) else m, "T anomaly (K)"
    for r, g in enumerate(groups):
        for c, k in enumerate(ml):
            vals = v.sel(group=g, map_lag=k).values
            pc = _map_panel(axes[r, c], st, ref, vals, cmap, lim,
                            f"({chr(97 + r)}{c + 1}) day {int(k):+d}" if k else f"({chr(97 + r)}{c + 1}) onset day",
                            f"central U.S. {_cmean(ref, vals):.2f}",
                            right_title="ERA5" if g == "ERA5" else labels.get(g, g))
    cb = fig.colorbar(pc, ax=axes.ravel().tolist(), shrink=0.8, pad=0.01, aspect=25)
    cb.set_label(unit, fontsize=fs("label") * 0.8)
    cb.ax.tick_params(labelsize=fs("tick") * 0.8)
    _map_title(fig, title)
    return fig


def plot_onset_lag_maps(ls: xr.Dataset, ref: xr.Dataset, labels: dict, *, lag_lim: float = 6, title=None,
                        figsize=None):
    """Rows: median overlap-rule lag (local minus regional onset; negative: the cell starts first; shown where at
    least ``ls.min_share`` of the events have a linked local heat wave) and mean participation; columns: ERA5 and
    each source."""
    from util.fcst_init_plotting import fs
    from util.heatwave_grid_skill import _map_title, _states
    groups = list(ls.group.values)
    fig, axes = _map_figure(2, len(groups), figsize)
    st = _states()
    rows = (("median_lag", "PuOr_r", (-lag_lim, lag_lim), "median lag (days)", "{:+.1f} d", "local − regional onset"),
            ("participation", "viridis", (0, 1), "share of event days in a local heat wave", "{:.2f}", "participation"))
    for r, (v, cmap, lim, unit, fmt, row_label) in enumerate(rows):
        for c, g in enumerate(groups):
            vals = ls[v].sel(group=g).values
            pc = _map_panel(axes[r, c], st, ref, vals, cmap, lim,
                            f"({chr(97 + r)}{c + 1}) {'ERA5' if g == 'ERA5' else labels.get(g, g)}",
                            "central U.S. " + fmt.format(_cmean(ref, vals)), right_title=row_label)
        cb = fig.colorbar(pc, ax=axes[r].tolist(), shrink=0.9, pad=0.01, aspect=12)
        cb.set_label(unit, fontsize=fs("label") * 0.75)
        cb.ax.tick_params(labelsize=fs("tick") * 0.75)
    _map_title(fig, title)
    return fig


def to_map(ref: xr.Dataset, values: np.ndarray) -> np.ndarray:
    """(..., cell) -> (..., lat, lon), NaN outside the analysed cells."""
    out = np.full(values.shape[:-1] + (int(ref.attrs["nlat"]) * int(ref.attrs["nlon"]),), np.nan)
    out[..., ref.cell_flat.values] = values
    return out.reshape(values.shape[:-1] + (int(ref.attrs["nlat"]), int(ref.attrs["nlon"])))


__all__ = ["LOCAL_STATS", "CENTRAL_INDICES", "CELL_SKILL_STATS", "CELL_SCORES", "local_cells", "local_reference",
           "cell_index", "detect", "local_group", "group_inputs", "coverage_table", "central_indices", "onset_lags",
           "cell_skill", "to_map", "MAP_STATS", "climatology", "coverage_composite", "first_onset", "grid_coords",
           "plot_climatology_maps", "plot_distributions", "plot_coverage_climatology", "plot_cell_skill",
           "plot_coverage_composite", "lag_summary", "plot_lag_maps", "plot_year_local", "EVOLUTION_MAP_LAGS",
           "BUILDUP_COVERAGE", "EVOLUTION_SERIES", "EVOLUTION_TIMING", "EVOLUTION_SUMMARY", "onset_evolution",
           "evolution_select", "evolution_composite", "evolution_maps", "evolution_lags", "evolution_timing",
           "evolution_summary", "evolution_robustness", "plot_onset_buildup", "plot_onset_timing", "plot_onset_maps",
           "plot_onset_lag_maps"]
