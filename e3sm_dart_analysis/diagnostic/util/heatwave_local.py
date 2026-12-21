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


def plot_climatology_maps(clim: xr.Dataset, ref: xr.Dataset, labels: dict, *, stats=MAP_STATS, title=None,
                          figsize=None):
    """Rows: ``stats`` (per-grid-point seasonal mean, members pooled); columns: ERA5, each source, each source minus
    ERA5 (each with its own threshold); one colour bar for the values and one for the differences per row. Each
    panel gives its central-U.S. mean (magenta outline)."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    from util.fcst_init_plotting import fs
    from util.heatwave_grid_skill import _states
    from util.heatwave_history import _lw, _shared_legend
    srcs = [g for g in clim.group.values if g != "ERA5"]
    cols = ["ERA5", *srcs, *[f"d:{g}" for g in srcs]]
    pt = 1 / 72
    mw = 4.3
    mh = mw * 26.0 / 59.0 * 1.25
    width = len(cols) * mw + 2 * (fs("tick") * 3.0 + fs("label") * 1.4) * pt + 0.6
    height = len(stats) * (mh + fs("title") * 1.7 * pt) + fs("legend") * 2.4 * pt + 0.6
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
            ax.text(0.02, 0.03, note, transform=ax.transAxes, fontsize=fs("tick") * 0.7, va="bottom",
                    bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=1.2))
            if c == len(srcs):
                cb = fig.colorbar(pc, ax=axes[r, :len(srcs) + 1].tolist(), shrink=0.9, pad=0.01, aspect=12)
                cb.set_label(f"{MAP_NAMES[s].split(':')[0]} ({MAP_UNITS[s]})", fontsize=fs("label") * 0.75)
                cb.ax.tick_params(labelsize=fs("tick") * 0.75)
            if c == len(cols) - 1:
                cb = fig.colorbar(pc, ax=axes[r, len(srcs) + 1:].tolist(), shrink=0.9, pad=0.01, aspect=12)
                cb.set_label(f"difference ({MAP_UNITS[s]})", fontsize=fs("label") * 0.75)
                cb.ax.tick_params(labelsize=fs("tick") * 0.75)
        axes[r, 0].set_ylabel(MAP_NAMES[s].replace(": ", ":\n"), fontsize=fs("label") * 0.8)
    _shared_legend(fig, [Line2D([], [], color="m", lw=_lw(2.2), label="central-U.S. region")], title)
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


def plot_cell_skill(cs: xr.Dataset, ref: xr.Dataset, labels: dict, *, scores=("ACC", "MSSS"), title: str,
                    figsize=None):
    """Rows: local HWF and HWN; columns: each source and score. Stippling-free; the magenta line outlines the
    central-US region; the panel title gives the central-US mean."""
    srcs = list(cs.source.values)
    ncol = len(srcs) * len(scores)
    fig, axes, st = _maps(len(cs.stat), ncol, figsize or (4.6 * ncol, 3.0 * len(cs.stat)))
    w = ref.cell_weight.values
    for r, stt in enumerate(cs.stat.values):
        for i, s in enumerate(srcs):
            for k, sc in enumerate(scores):
                v = cs.skill.sel(source=s, stat=stt, score=sc).values
                cm = np.nansum(v * w) / np.sum(np.where(np.isfinite(v), w, 0))
                ax = axes[r, i * len(scores) + k]
                pc = _panel(ax, st, ref, v, "RdBu_r", (-0.6, 0.6),
                            f"{labels.get(s, s)}: local {stt} {sc} (central US {cm:+.2f})")
                _central_outline(ax, ref)
    fig.colorbar(pc, ax=axes.ravel().tolist(), shrink=0.6, pad=0.01, label="score")
    fig.suptitle(title)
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


def to_map(ref: xr.Dataset, values: np.ndarray) -> np.ndarray:
    """(..., cell) -> (..., lat, lon), NaN outside the analysed cells."""
    out = np.full(values.shape[:-1] + (int(ref.attrs["nlat"]) * int(ref.attrs["nlon"]),), np.nan)
    out[..., ref.cell_flat.values] = values
    return out.reshape(values.shape[:-1] + (int(ref.attrs["nlat"]), int(ref.attrs["nlon"])))


__all__ = ["LOCAL_STATS", "CENTRAL_INDICES", "CELL_SKILL_STATS", "CELL_SCORES", "local_cells", "local_reference",
           "cell_index", "detect", "local_group", "group_inputs", "coverage_table", "central_indices", "onset_lags",
           "cell_skill", "to_map", "MAP_STATS", "climatology", "coverage_composite", "first_onset", "grid_coords",
           "plot_climatology_maps", "plot_distributions", "plot_coverage_climatology", "plot_cell_skill",
           "plot_coverage_composite", "lag_summary", "plot_lag_maps", "plot_year_local"]
