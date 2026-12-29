"""Circulation before central U.S. heat waves: lagged eddy Z500 over the North Pacific-North America sector.

Two questions, kept apart:

* **Representation** (``jupyter/s2s_heatwave_history`` 33): does E3SMv3 generate its heat waves through an
  observed-like circulation evolution? ERA5 and each source are aligned on their OWN onsets (the isolated-onset
  sample of notebook 20, model events on the model threshold) and the model events are reweighted to ERA5's onset
  calendar (``calendar_weights``, as ``heatwave_history.calendar_matched_summary``). This says how the model makes
  heat waves, not whether it predicts the observed ones.
* **2012 prediction** (``jupyter/hind_heatwave_2012`` 18): the same measures on the fixed observed dates of 2012.

Fields. Daily Z500 of ERA5 and every member on ``precursor_box``, averaged over ``precursor_coarsen`` x
``precursor_coarsen`` one-degree cells; anomalies against each dataset's own leave-one-year-out daily climatology
(members pooled, smoothed over +- ``half_window`` days), so the coupled model's lead-dependent drift is removed;
then the **eddy Z500**: the anomaly minus its cos-lat mean over ``precursor_box`` on the same day, so a domain-wide
height change (the thickness of a warmer column) does not pass for a wave. The regional ridge measures use the
paper's eddy ridge (ridge box minus CONUS mean; ``heatwave_history.add_eddy_anomalies``).

Per event (``event_fields``): eddy Z500 averaged over each window of ``precursor_windows`` (days from the onset),
and the longitude-lag section averaged over the ridge-box latitudes (Hovmoller). Per event scores
(``pattern_scores``): the centred, cos-lat weighted pattern correlation over ``upstream_box`` in
``precursor_score_window`` with (i) the event's own dataset composite with the event's year left out (is the
composite pattern common, or carried by a few events?), (ii) ERA5's composite, the year left out (is the model's
precursor observed-like?) and (iii) ERA5's 2012 pattern on the same lags from 23 June (is the 2012 pathway common?).
Ridge build-up (``ridge_metrics``): the eddy ridge from day -20 to +10, its pre-onset and onset-window means and the
run of days at or above ``ridge_persist_sd`` SD (of each dataset's June-July days) that holds the onset.

Intervals resample start years (members and events of a year kept together); the calendar weights are recomputed
in every resample. All are composites and associations, not causal pathways.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from configs.hind_lead_eval_cases import HEATWAVE_PRECURSOR_WINDOWS as HIND_WINDOWS   # 2012: the windows from 23 June
from util.fcst_init_data import _ERA5_DAILY, _convert, _normalize
from util.fcst_init_plotting import fs
from util.heatwave_case import _parallel_map
from util.heatwave_history import (COLORS, PRIMARY_THRESHOLD, _boot_years, _line, _lw, _mmdd_index, _panel_title,
                                   _patch, _shared_legend, calendar_days, onset_sample)

GROUPS_ERA5 = "ERA5"


# ---------------------------------------------------------------------------
# Reading: eddy Z500 anomalies of every year and member
# ---------------------------------------------------------------------------
def _coarsen(a: np.ndarray, k: int) -> np.ndarray:
    """Mean of k x k blocks of the last two axes (cells beyond a whole block dropped)."""
    if k <= 1:
        return a
    *lead, ny, nx = a.shape
    a = a[..., : ny // k * k, : nx // k * k].reshape(*lead, ny // k, k, nx // k, k)
    with np.errstate(invalid="ignore"):
        return np.nanmean(a, axis=(-3, -1))


def _box(da: xr.DataArray, box: dict) -> xr.DataArray:
    return da.sel(lat=slice(*box["lat"]), lon=slice(*box["lon"]))


def _coarse_coords(lat, lon, k):
    """Block-centre coordinates of ``_coarsen``."""
    if k <= 1:
        return lat, lon
    return lat[: lat.size // k * k].reshape(-1, k).mean(1), lon[: lon.size // k * k].reshape(-1, k).mean(1)


def _read_member_z(job):
    """Coarsened (day, lat, lon) Z500 of one member, or None when its file is missing or short."""
    from util.heatwave_member_fields import _model_field_path
    cfg, source, year, member = job
    path = _model_field_path(cfg, source, year, member, "Z500")
    if not Path(path).is_file():
        return None
    with xr.open_dataset(path, decode_times=False) as ds:
        a = _box(ds["Z500"], cfg.precursor_box).values[: cfg.n_days].astype("float32")
    return _coarsen(a, cfg.precursor_coarsen).astype("float32") if a.shape[0] == cfg.n_days else None


def _read_era5_z(job):
    cfg, observation_root, year = job
    days = pd.date_range(f"{year}-{cfg.init_month:02d}-01", periods=cfg.n_days, freq="D")
    with xr.open_dataset(Path(observation_root) / _ERA5_DAILY.format(name="Z500", year=int(year))) as ds:
        da = _normalize(ds["Z500"])
        da = da.assign_coords(time=da.time.dt.floor("D")).reindex(time=days.values)
        da = _convert(_box(da, cfg.precursor_box).load(), "Z500")
    lat, lon = _coarse_coords(da.lat.values, da.lon.values, cfg.precursor_coarsen)
    return _coarsen(da.values.astype("float32"), cfg.precursor_coarsen).astype("float32"), lat, lon


def _smooth_days(x: np.ndarray, half: int, axis: int) -> np.ndarray:
    x = np.moveaxis(x, axis, 0)
    c = np.concatenate([np.zeros((1,) + x.shape[1:]), np.nancumsum(x, 0)], 0)
    n = x.shape[0]
    lo, hi = np.maximum(np.arange(n) - half, 0), np.minimum(np.arange(n) + half + 1, n)
    return np.moveaxis((c[hi] - c[lo]) / (hi - lo).reshape((-1,) + (1,) * (x.ndim - 1)), 0, axis)


def eddy(z: np.ndarray, lat: np.ndarray) -> np.ndarray:
    """(..., lat, lon) minus its cos-lat mean over the whole field."""
    w = np.cos(np.deg2rad(lat))[:, None] * np.ones(z.shape[-1])
    ok = np.isfinite(z)
    dom = np.nansum(z * w, (-2, -1)) / np.sum(w * ok, (-2, -1))
    return z - dom[..., None, None]


def _loyo_anomaly(z: np.ndarray, half: int) -> np.ndarray:
    """``z`` (year, [member,] day, lat, lon) minus the leave-one-year-out daily mean (members pooled), smoothed."""
    zz = z if z.ndim == 5 else z[:, None]
    s = np.nansum(zz, 1)                                  # (year, day, lat, lon)
    n = np.sum(np.isfinite(zz), 1)
    S, N = s.sum(0), n.sum(0)
    out = np.empty_like(zz)
    for i in range(zz.shape[0]):
        with np.errstate(invalid="ignore", divide="ignore"):
            clim = (S - s[i]) / (N - n[i])
        out[i] = zz[i] - _smooth_days(clim, half, 0)[None]
    return out if z.ndim == 5 else out[:, 0]


def read_fields(cfg, group: str, observation_root=None) -> xr.Dataset:
    """Eddy Z500 anomalies: ERA5 (``group`` "ERA5") as (year, day, lat, lon) or a source as (year, member, day, lat,
    lon); see the module notes."""
    years = list(range(int(cfg.years[0]), int(cfg.years[1]) + 1))
    if group == GROUPS_ERA5:
        print(f"[READ] ERA5 Z500 {years[0]}-{years[-1]} on {cfg.precursor_box}", flush=True)
        res = _parallel_map(_read_era5_z, [(cfg, observation_root, y) for y in years], min(cfg.workers, 8))
        lat, lon = res[0][1], res[0][2]
        z = np.stack([r[0] for r in res])
        dims = ("year", "day", "lat", "lon")
    else:
        print(f"[READ] {group}: Z500 of {len(years)} years x {cfg.members} members ({cfg.workers} workers)", flush=True)
        jobs = [(cfg, group, y, m) for y in years for m in range(cfg.members)]
        res = _parallel_map(_read_member_z, jobs, cfg.workers)
        shape = next(r.shape for r in res if r is not None)
        z = np.full((len(years), cfg.members) + shape, np.nan, dtype="float32")
        for (_, _, y, m), r in zip(jobs, res):
            if r is not None:
                z[years.index(y), m] = r
        with xr.open_dataset(Path(observation_root) / _ERA5_DAILY.format(name="Z500", year=years[0])) as ds:
            da = _box(_normalize(ds["Z500"]), cfg.precursor_box)
            lat, lon = _coarse_coords(da.lat.values, da.lon.values, cfg.precursor_coarsen)
        dims = ("year", "member", "day", "lat", "lon")
        print(f"[READ] {group}: {int(np.isfinite(z[..., 0, 0, 0]).sum())} member-seasons", flush=True)
    a = eddy(_loyo_anomaly(z, cfg.half_window), lat).astype("float32")
    return xr.Dataset({"Z500_eddy": (dims, a)},
                      coords=dict(year=years, day=np.arange(cfg.n_days), lat=lat, lon=lon,
                                  **({"member": np.arange(cfg.members)} if len(dims) == 5 else {})),
                      attrs=dict(note="eddy Z500: anomaly (own LOYO climatology) minus its precursor_box mean, m"))


# ---------------------------------------------------------------------------
# Events: fields at the windows and the Hovmoller section
# ---------------------------------------------------------------------------
def events_table(cfg, events: pd.DataFrame) -> pd.DataFrame:
    """Every onset of ERA5 and of each source (model threshold), with the isolated flag, in ``search_window``."""
    ev = events[(events.group == GROUPS_ERA5) | (events.threshold == PRIMARY_THRESHOLD)]
    ev = ev[[c for c in ("group", "year", "member", "onset", "onset_index", "days", "event_mean_anomaly", "isolated")
             if c in ev]].reset_index(drop=True)
    return ev.assign(member=ev.member.astype(int), event=np.arange(len(ev)))


def reference_onset(cfg, events: pd.DataFrame) -> pd.Series:
    """ERA5's target-year event: the longest ERA5 event of ``target_year`` (2012: the sustained heat wave)."""
    e = events[(events.group == GROUPS_ERA5) & (events.year == cfg.target_year)]
    return e.sort_values("days").iloc[-1]


def _lags(cfg) -> np.ndarray:
    return np.arange(int(cfg.composite_lags[0]), int(cfg.composite_lags[1]) + 1)


def _series(fields: dict, group: str, year: int, member: int) -> np.ndarray:
    ds = fields[group]
    yi = int(year) - int(ds.year.values[0])
    a = ds.Z500_eddy.values
    return a[yi] if group == GROUPS_ERA5 else a[yi, int(member)]


def _window_stack(x: np.ndarray, k0: int, lags: np.ndarray) -> np.ndarray:
    """``x`` (day, ...) at days k0 + lags; NaN outside the simulated days."""
    idx = k0 + lags
    out = np.full((lags.size,) + x.shape[1:], np.nan, dtype="float32")
    ok = (idx >= 0) & (idx < x.shape[0])
    out[ok] = x[idx[ok]]
    return out


def event_fields(cfg, fields: dict, ev: pd.DataFrame) -> xr.Dataset:
    """Per event: ``maps`` (event, window, lat, lon) window means of eddy Z500 and ``hov`` (event, lag, lon) over
    the ridge-box latitudes. ``fields``: {group: read_fields(...)}."""
    lags = _lags(cfg)
    any_ds = fields[GROUPS_ERA5]
    lat, lon = any_ds.lat.values, any_ds.lon.values
    band = (lat >= cfg.ridge_box["lat"][0]) & (lat <= cfg.ridge_box["lat"][1])
    wb = np.cos(np.deg2rad(lat[band]))
    names = [w[0] for w in cfg.precursor_windows]
    maps = np.full((len(ev), len(names), lat.size, lon.size), np.nan, dtype="float32")
    hov = np.full((len(ev), lags.size, lon.size), np.nan, dtype="float32")
    for i, e in enumerate(ev.itertuples()):
        x = _window_stack(_series(fields, e.group, e.year, e.member), int(e.onset_index), lags)
        with np.errstate(invalid="ignore"):
            for j, (_, a, b) in enumerate(cfg.precursor_windows):
                maps[i, j] = np.nanmean(x[(lags >= a) & (lags <= b)], 0)
            hov[i] = np.nansum(x[:, band] * wb[None, :, None], 1) / wb.sum()
    return xr.Dataset({"maps": (("event", "window", "lat", "lon"), maps), "hov": (("event", "lag", "lon"), hov)},
                      coords=dict(event=ev.event.values, window=names, lag=lags, lat=lat, lon=lon))


def reference_fields(cfg, fields: dict, ref: pd.Series) -> xr.Dataset:
    """The same products for ERA5's target-year event (a reference outside the sample)."""
    one = pd.DataFrame([dict(group=GROUPS_ERA5, year=int(ref.year), member=-1, onset_index=int(ref.onset_index),
                             event=0)])
    out = event_fields(cfg, fields, one).isel(event=0, drop=True)
    out.attrs.update(onset=str(ref.onset), year=int(ref.year))
    return out


# ---------------------------------------------------------------------------
# Calendar weights and year-resampled weighted means
# ---------------------------------------------------------------------------
def _bins(cfg, ev: pd.DataFrame) -> np.ndarray:
    k_lo = _mmdd_index(cfg, cfg.search_window[0])
    return ((ev.onset_index.to_numpy() - k_lo) // int(cfg.precursor_bin_days)).clip(min=0).astype(int)


def _boot_counts(ev: pd.DataFrame, boot_years) -> np.ndarray:
    """(n_boot + 1, n_event) number of times each event's year is drawn; row 0 the full sample (all ones)."""
    years = ev.year.to_numpy().astype(int)
    uniq = np.unique(years)
    pos = {y: i for i, y in enumerate(uniq)}
    yi = np.array([pos[y] for y in years])
    rows = [np.ones(uniq.size)]
    for ys in boot_years:
        c = np.zeros(uniq.size)
        for y in ys:
            if int(y) in pos:
                c[pos[int(y)]] += 1
        rows.append(c)
    return np.asarray(rows)[:, yi]


def weight_matrix(cfg, ev: pd.DataFrame, counts: np.ndarray, matched: bool = True) -> np.ndarray:
    """(n_boot + 1, n_event) coefficients: resample counts x calendar weights recomputed in each resample (each
    model event p_ERA5(bin) / p_source(bin) of its onset bin; ERA5 events 1)."""
    if not matched:
        return counts
    b = _bins(cfg, ev)
    nb = int(b.max()) + 1
    onehot = np.eye(nb)[b]
    g = ev.group.to_numpy()
    era = g == GROUPS_ERA5
    pe = counts[:, era] @ onehot[era]
    pe = pe / np.maximum(pe.sum(1, keepdims=True), 1e-12)
    out = counts.copy()
    for s in np.unique(g[~era]):
        m = g == s
        pm = counts[:, m] @ onehot[m]
        pm = pm / np.maximum(pm.sum(1, keepdims=True), 1e-12)
        with np.errstate(invalid="ignore", divide="ignore"):
            r = np.where(pm > 0, pe / pm, 0.0)
        out[:, m] = counts[:, m] * r[:, b[m]]
    return out


def weighted_means(coef: np.ndarray, ev: pd.DataFrame, x: np.ndarray, groups) -> dict:
    """{group: (n_boot + 1, ...) weighted mean of ``x`` (event, ...) over that group's events} (NaN-aware)."""
    flat = x.reshape(x.shape[0], -1).astype("float64")
    ok = np.isfinite(flat)
    f0 = np.where(ok, flat, 0.0)
    out = {}
    for g in groups:
        m = (ev.group == g).to_numpy()
        c = coef[:, m]
        with np.errstate(invalid="ignore", divide="ignore"):
            out[g] = ((c @ f0[m]) / (c @ ok[m])).reshape((coef.shape[0],) + x.shape[1:])
    return out


def _interval(b: np.ndarray, ci=(0.05, 0.95)):
    with np.errstate(invalid="ignore"):
        return b[0], np.nanquantile(b[1:], ci[0], 0), np.nanquantile(b[1:], ci[1], 0)


def composites(cfg, ev: pd.DataFrame, ef: xr.Dataset, *, sample: str | None = None, matched: bool = True,
               drop_strong: bool = False, seed: int = 0) -> xr.Dataset:
    """Calendar-weighted composites of ``maps`` and ``hov`` per group with 5-95 % year-resampled intervals, and
    each source minus ERA5 (same resamples). ``sample``: the onset sample (default ``cfg.onset_sample``);
    ``drop_strong``: leave out each group's strongest ``precursor_strong_share`` of events (event-mean anomaly)."""
    e = _sample(cfg, ev, sample)
    if drop_strong:
        e = e[~_strongest(cfg, e)]
    groups = [GROUPS_ERA5, *cfg.sources]
    coef = weight_matrix(cfg, e, _boot_counts(e, _boot_years(e.year, cfg.n_boot, seed)), matched)
    out = {}
    for var in ("maps", "hov"):
        x = ef[var].sel(event=e.event.values).values
        wm = weighted_means(coef, e, x, groups)
        dims = ef[var].dims[1:]
        stack = np.stack([wm[g] for g in groups])                   # (group, boot, ...)
        est, lo, hi = _interval(np.moveaxis(stack, 1, 0))
        out[var] = (("group",) + dims, est)
        out[f"{var}_lo"] = (("group",) + dims, lo)
        out[f"{var}_hi"] = (("group",) + dims, hi)
        diff = np.stack([wm[s] - wm[GROUPS_ERA5] for s in cfg.sources])
        d_est, d_lo, d_hi = _interval(np.moveaxis(diff, 1, 0))
        out[f"{var}_diff"] = (("source",) + dims, d_est)
        out[f"{var}_diff_lo"] = (("source",) + dims, d_lo)
        out[f"{var}_diff_hi"] = (("source",) + dims, d_hi)
    n = {g: int((e.group == g).sum()) for g in groups}
    return xr.Dataset(out, coords=dict(group=groups, source=list(cfg.sources), **{k: ef[k] for k in
                                                                                    ("window", "lag", "lat", "lon")}),
                      attrs=dict(sample=sample or cfg.onset_sample, matched=int(matched), drop_strong=int(drop_strong),
                                 **{f"n_{g}": v for g, v in n.items()}))


def _sample(cfg, ev: pd.DataFrame, sample: str | None) -> pd.DataFrame:
    sample = sample or cfg.onset_sample
    return ev[ev.isolated.astype(bool)] if sample == "isolated" else ev


def _strongest(cfg, ev: pd.DataFrame) -> np.ndarray:
    q = ev.groupby("group").event_mean_anomaly.transform(lambda v: v.quantile(1 - cfg.precursor_strong_share))
    return (ev.event_mean_anomaly >= q).to_numpy()


# ---------------------------------------------------------------------------
# Pattern scores and ridge build-up
# ---------------------------------------------------------------------------
def _box_weights(lat, lon, box) -> np.ndarray:
    sel = ((lat[:, None] >= box["lat"][0]) & (lat[:, None] <= box["lat"][1])
           & (lon[None, :] >= box["lon"][0]) & (lon[None, :] <= box["lon"][1]))
    return np.cos(np.deg2rad(lat))[:, None] * sel


def pattern_r(a: np.ndarray, b: np.ndarray, w: np.ndarray) -> float:
    """Centred, weighted pattern correlation of two maps over the cells with weight > 0."""
    ok = (w > 0) & np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 3:
        return np.nan
    ww, x, y = w[ok], a[ok], b[ok]
    x, y = x - np.average(x, weights=ww), y - np.average(y, weights=ww)
    den = np.sqrt(np.average(x * x, weights=ww) * np.average(y * y, weights=ww))
    return float(np.average(x * y, weights=ww) / den) if den > 0 else np.nan


def pattern_amplitude(a: np.ndarray, ref: np.ndarray, w: np.ndarray) -> float:
    """Projection of ``a`` on ``ref`` relative to ``ref`` (1 = ``ref``'s amplitude)."""
    ok = (w > 0) & np.isfinite(a) & np.isfinite(ref)
    den = np.sum(w[ok] * ref[ok] ** 2)
    return float(np.sum(w[ok] * a[ok] * ref[ok]) / den) if den > 0 else np.nan


def pattern_scores(cfg, ev: pd.DataFrame, ef: xr.Dataset, ref_fields: xr.Dataset, *, sample: str | None = None)\
        -> pd.DataFrame:
    """Per event of the sample: ``r_own`` (own dataset composite, the event's year left out), ``r_era5`` and
    ``amp_era5`` (ERA5's composite, the year left out) and ``r_2012`` (ERA5's target-year pattern on the same
    lags), over ``upstream_box`` in ``precursor_score_window``; and ``r_sector_era5`` over the whole box."""
    e = _sample(cfg, ev, sample)
    lat, lon = ef.lat.values, ef.lon.values
    wu = _box_weights(lat, lon, cfg.upstream_box)
    ws = np.cos(np.deg2rad(lat))[:, None] * np.ones(lon.size)
    x = ef.maps.sel(event=e.event.values, window=cfg.precursor_score_window).values
    groups = e.group.to_numpy()
    years = e.year.to_numpy()
    coef = weight_matrix(cfg, e, np.ones((1, len(e))))[0]
    t2012 = ref_fields.maps.sel(window=cfg.precursor_score_window).values

    def comp(mask):
        c = coef[mask]
        v = x[mask]
        ok = np.isfinite(v)
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.nansum(np.where(ok, v, 0) * c[:, None, None], 0) / np.sum(ok * c[:, None, None], 0)

    era = groups == GROUPS_ERA5
    rows = []
    for i in range(len(e)):
        other = years != years[i]
        own = comp((groups == groups[i]) & other)
        obs = comp(era & other)
        rows.append(dict(r_own=pattern_r(x[i], own, wu), r_era5=pattern_r(x[i], obs, wu),
                         amp_era5=pattern_amplitude(x[i], obs, wu), r_2012=pattern_r(x[i], t2012, wu),
                         r_sector_era5=pattern_r(x[i], obs, ws)))
    out = pd.concat([e.reset_index(drop=True), pd.DataFrame(rows)], axis=1)
    return out.assign(weight=coef)


def ridge_metrics(cfg, ev: pd.DataFrame, an: dict) -> tuple[pd.DataFrame, np.ndarray]:
    """Per event (all onsets): the regional eddy ridge (``an``'s ``Z500_eddy``) at days ``composite_lags`` from the
    onset, ``ridge_pre`` (days -7 to -1), ``ridge_onset`` (days 0 to +5), and the run of days at or above
    ``ridge_persist_sd`` SD (of the dataset's June-July daily eddy ridge) holding the onset (or starting within the
    first 3 days after it): ``persist_days`` (0 without one) and ``buildup_lag`` (its first day). Returns the table
    and the (event, lag) curves."""
    lags = _lags(cfg)
    k_lo, k_hi = _mmdd_index(cfg, "06-01"), _mmdd_index(cfg, "07-31")
    sd = {}
    for g, key in [(GROUPS_ERA5, "obs")] + [(s, s) for s in cfg.sources]:
        sd[g] = float(np.nanstd(an[key]["Z500_eddy"][..., k_lo: k_hi + 1]))
    curves = np.full((len(ev), lags.size), np.nan)
    rows = []
    y0 = int(cfg.years[0])
    for i, e in enumerate(ev.itertuples()):
        a = an["obs" if e.group == GROUPS_ERA5 else e.group]["Z500_eddy"]
        x = a[int(e.year) - y0] if e.group == GROUPS_ERA5 else a[int(e.year) - y0, int(e.member)]
        c = _window_stack(np.asarray(x, "float64"), int(e.onset_index), lags)
        curves[i] = c
        on = c >= cfg.ridge_persist_sd * sd[e.group]
        k0 = int(np.nonzero(lags == 0)[0][0])
        start = next((k for k in range(k0, min(k0 + 3, lags.size)) if on[k]), None)
        if start is None:
            persist, lag0 = 0, np.nan
        else:
            a0 = start
            while a0 > 0 and on[a0 - 1]:
                a0 -= 1
            b0 = start
            while b0 < lags.size - 1 and on[b0 + 1]:
                b0 += 1
            persist, lag0 = b0 - a0 + 1, float(lags[a0])
        with np.errstate(invalid="ignore"):
            rows.append(dict(event=e.event, ridge_pre=np.nanmean(c[(lags >= -7) & (lags <= -1)]),
                             ridge_onset=np.nanmean(c[(lags >= 0) & (lags <= 5)]), persist_days=persist,
                             buildup_lag=lag0, ridge_sd=sd[e.group]))
    return ev.merge(pd.DataFrame(rows), on="event"), curves


SUMMARY_METRICS = {   # column: description
    "r_own": "upstream r with own composite", "has_own": f"share with r_own >= threshold",
    "r_era5": "upstream r with ERA5 composite", "has_era5": "share with r_era5 >= threshold",
    "amp_era5": "amplitude along ERA5 composite", "r_2012": "upstream r with ERA5 2012",
    "has_2012": "share with r_2012 >= threshold", "ridge_pre": "eddy ridge, days -7 to -1 (m)",
    "ridge_onset": "eddy ridge, days 0 to +5 (m)", "persist_days": "ridge persistence (days)",
    "buildup_lag": "ridge build-up start (day)"}


def summary(cfg, table: pd.DataFrame, *, matched: bool = True, seed: int = 0) -> pd.DataFrame:
    """Weighted means of ``SUMMARY_METRICS`` per group with 5-95 % intervals and each source minus ERA5."""
    t = table.assign(has_own=(table.r_own >= cfg.precursor_pattern_r).astype(float),
                     has_era5=(table.r_era5 >= cfg.precursor_pattern_r).astype(float),
                     has_2012=(table.r_2012 >= cfg.precursor_pattern_r).astype(float))
    t.loc[t.r_own.isna(), "has_own"] = np.nan
    t.loc[t.r_era5.isna(), "has_era5"] = np.nan
    t.loc[t.r_2012.isna(), "has_2012"] = np.nan
    cols = [c for c in SUMMARY_METRICS if c in t]
    groups = [GROUPS_ERA5, *cfg.sources]
    coef = weight_matrix(cfg, t, _boot_counts(t, _boot_years(t.year, cfg.n_boot, seed)), matched)
    wm = weighted_means(coef, t, t[cols].to_numpy(float), groups)
    rows = []
    for k, c in enumerate(cols):
        for g in groups:
            est, lo, hi = _interval(wm[g][:, k])
            row = dict(metric=c, group=g, value=est, lo=lo, hi=hi, n=int((t.group == g).sum()))
            if g != GROUPS_ERA5:
                d_est, d_lo, d_hi = _interval(wm[g][:, k] - wm[GROUPS_ERA5][:, k])
                row.update(diff=d_est, diff_lo=d_lo, diff_hi=d_hi)
            rows.append(row)
    return pd.DataFrame(rows).assign(matched=int(matched))


def composite_pattern_check(cfg, comps: dict) -> pd.DataFrame:
    """Each composite of ``comps`` ({name: composites(...)}) against the main one: pattern r over the upstream box
    and the whole box per group and window (does the composite rest on the strongest events or the sample?)."""
    base = comps["main"]
    lat, lon = base.lat.values, base.lon.values
    wu = _box_weights(lat, lon, cfg.upstream_box)
    ws = np.cos(np.deg2rad(lat))[:, None] * np.ones(lon.size)
    rows = []
    for name, c in comps.items():
        for g in c.group.values:
            for w in c.window.values:
                a, b = c.maps.sel(group=g, window=w).values, base.maps.sel(group=g, window=w).values
                o = base.maps.sel(group=GROUPS_ERA5, window=w).values
                rows.append(dict(variant=name, group=g, window=w, r_main_upstream=pattern_r(a, b, wu),
                                 r_main_sector=pattern_r(a, b, ws), r_era5_upstream=pattern_r(a, o, wu),
                                 r_era5_sector=pattern_r(a, o, ws), n=int(c.attrs.get(f"n_{g}", -1))))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def _map_axes(nrow, ncol, figsize=None, panel=(6.2, 2.5)):
    import cartopy.crs as ccrs
    from util.heatwave_history import _host_subplots
    proj = ccrs.PlateCarree(central_longitude=235)
    hosted = _host_subplots(nrow, ncol, subplot_kw=dict(projection=proj))
    if hosted:
        return hosted
    fig, axes = plt.subplots(nrow, ncol, figsize=figsize or (panel[0] * ncol + 0.6, panel[1] * nrow + 1.8),
                             subplot_kw=dict(projection=proj), squeeze=False, layout="constrained")
    return fig, axes


def _draw_map(ax, cfg, lat, lon, a, lev, sig=None, contour=None):
    import cartopy.crs as ccrs
    pc = ccrs.PlateCarree()
    cf = ax.contourf(lon, lat, a, levels=lev, cmap="RdBu_r", extend="both", transform=pc)
    if sig is not None:
        yy, xx = np.meshgrid(lat, lon, indexing="ij")
        ax.scatter(xx[sig], yy[sig], s=1.2, c="k", marker=".", lw=0, transform=pc)
    if contour is not None:
        ax.contour(lon, lat, contour, levels=[-60, -40, -20, 20, 40, 60], colors="k", linewidths=_lw(0.7),
                   transform=pc)
    ax.coastlines(lw=0.5)
    for box, ls in ((cfg.ridge_box, "-"), (cfg.upstream_box, "--")):
        (a0, a1), (o0, o1) = box["lat"], box["lon"]
        ax.plot([o0, o1, o1, o0, o0], [a0, a0, a1, a1, a0], ls, color="g", lw=_lw(1.3), transform=pc)
    ax.set_extent([float(lon.min()), float(lon.max()), float(lat.min()), float(lat.max())], pc)
    return cf


def plot_maps(cfg, comp: xr.Dataset, ref_fields: xr.Dataset, labels: dict, *, kind: str = "composite",
              vmax: float = 60.0, title=None, figsize=None):
    """Rows: ERA5, each source and ERA5's target-year event (``kind`` "composite"), or each source minus ERA5
    (``kind`` "difference"); columns: the windows. Dots: the 5-95 % interval excludes zero."""
    lat, lon = comp.lat.values, comp.lon.values
    wins = list(comp.window.values)
    if kind == "composite":
        rows = [(labels.get(g, g) + f" ({comp.attrs.get(f'n_{g}', '')} events)", comp.maps.sel(group=g),
                 comp.maps_lo.sel(group=g), comp.maps_hi.sel(group=g)) for g in comp.group.values]
        rows.append((f"ERA5 {cfg.target_year} (onset {ref_fields.attrs.get('onset', '')})", ref_fields.maps, None, None))
    else:
        rows = [(f"{labels.get(s, s)} minus ERA5", comp.maps_diff.sel(source=s), comp.maps_diff_lo.sel(source=s),
                 comp.maps_diff_hi.sel(source=s)) for s in comp.source.values]
    fig, axes = _map_axes(len(rows), len(wins), figsize)
    lev = np.linspace(-vmax, vmax, 13)
    cf, k = None, 0
    for i, (name, est, lo, hi) in enumerate(rows):
        for j, w in enumerate(wins):
            ax = axes[i, j]
            a = est.sel(window=w).values
            sig = None if lo is None else ((lo.sel(window=w).values > 0) | (hi.sel(window=w).values < 0))
            cf = _draw_map(ax, cfg, lat, lon, a, lev, sig)
            ax.set_title(_panel_title(f"({chr(97 + k)}) {name}, {w}"), loc="left", fontsize=fs("title") * 0.8)
            k += 1
    cb = fig.colorbar(cf, ax=axes.ravel().tolist(), orientation="horizontal", shrink=0.5, pad=0.02)
    lab = "eddy Z500" + (" difference" if kind != "composite" else "") + \
        " (m), days from the onset; dots: 5-95 % excludes zero; solid box: ridge box; dashed: upstream box"
    cb.set_label(lab, fontsize=fs("label"))
    cb.ax.tick_params(labelsize=fs("tick"))
    if title:
        fig.suptitle(title, fontsize=fs("suptitle"))
    return fig


def plot_hovmoller(cfg, comp: xr.Dataset, ref_fields: xr.Dataset, labels: dict, *, vmax: float = 60.0,
                   title=None, figsize=None):
    """Eddy Z500 over the ridge-box latitudes, longitude against days from the onset: ERA5, each source and
    ERA5's target-year event; dots where the 5-95 % interval excludes zero; vertical lines: the ridge box."""
    from util.heatwave_history import _panel_grid
    panels = [(labels.get(g, g), comp.hov.sel(group=g), comp.hov_lo.sel(group=g), comp.hov_hi.sel(group=g))
              for g in comp.group.values] + [(f"ERA5 {cfg.target_year}", ref_fields.hov, None, None)]
    fig, axes = _panel_grid(1, len(panels), figsize=figsize, sharex=True, sharey=True, dates=False, aspect=1.25,
                            panel_width=4.6, legend=False)
    lon, lag = comp.lon.values, comp.lag.values
    lev = np.linspace(-vmax, vmax, 13)
    cf = None
    for k, (ax, (name, est, lo, hi)) in enumerate(zip(axes.flat, panels)):
        cf = ax.contourf(lon, lag, est.values, levels=lev, cmap="RdBu_r", extend="both")
        if lo is not None:
            sig = (lo.values > 0) | (hi.values < 0)
            xx, yy = np.meshgrid(lon, lag)
            ax.scatter(xx[sig], yy[sig], s=1.5, c="k", marker=".", lw=0)
        for x in cfg.ridge_box["lon"]:
            ax.axvline(x, color="g", lw=_lw(1.3))
        ax.axhline(0, color="k", lw=_lw(1.0))
        ax.set_xticks([150, 180, 210, 240, 270, 300, 330])
        ax.set_xticklabels(["150E", "180", "150W", "120W", "90W", "60W", "30W"])
        ax.set_title(_panel_title(f"({chr(97 + k)}) {name}"), loc="left", fontsize=fs("title"))
        ax.tick_params(labelsize=fs("tick"))
        if k == 0:
            ax.set_ylabel("days from the onset", fontsize=fs("label"))
    cb = fig.colorbar(cf, ax=axes.ravel().tolist(), orientation="horizontal", shrink=0.5)
    cb.set_label(f"eddy Z500 (m), {cfg.ridge_box['lat'][0]:.0f}-{cfg.ridge_box['lat'][1]:.0f}N; "
                 "dots: 5-95 % excludes zero; green: ridge box", fontsize=fs("label"))
    cb.ax.tick_params(labelsize=fs("tick"))
    if title:
        fig.suptitle(title, fontsize=fs("suptitle"))
    return fig


def ridge_curves(cfg, table: pd.DataFrame, curves: np.ndarray, *, matched: bool = True, seed: int = 0) -> xr.Dataset:
    """Weighted mean eddy-ridge curve per group with 5-95 % intervals (the sample of ``table``)."""
    groups = [GROUPS_ERA5, *cfg.sources]
    coef = weight_matrix(cfg, table, _boot_counts(table, _boot_years(table.year, cfg.n_boot, seed)), matched)
    wm = weighted_means(coef, table, curves, groups)
    est, lo, hi = (np.stack(v) for v in zip(*[_interval(wm[g]) for g in groups]))
    return xr.Dataset({"ridge": (("group", "lag"), est), "lo": (("group", "lag"), lo), "hi": (("group", "lag"), hi)},
                      coords=dict(group=groups, lag=_lags(cfg)))


def plot_ridge(cfg, rc: xr.Dataset, table: pd.DataFrame, ref_curve: np.ndarray, labels: dict, *, title=None,
               figsize=None):
    """(a) the eddy ridge around the onset (weighted mean, 5-95 %), ERA5's target-year event dashed; (b) ridge
    persistence and (c) build-up start of each event (box 25-75 %, whiskers 5-95 %, white circle the weighted mean;
    gold star: ERA5's target-year event)."""
    from util.heatwave_history import _panel_grid
    fig, axes = _panel_grid(1, 3, figsize=figsize, sharex=False, dates=False, aspect=0.8, panel_width=5.6)
    ax = axes[0, 0]
    for g in rc.group.values:
        c = COLORS.get(g, "k")
        ax.fill_between(rc.lag, rc.lo.sel(group=g), rc.hi.sel(group=g), color=c, alpha=0.18, lw=0)
        ax.plot(rc.lag, rc.ridge.sel(group=g), color=c, lw=_lw(2.4))
    ax.plot(rc.lag, ref_curve, "--", color="#d4a017", lw=_lw(2.4))
    ax.axhline(0, color="0.5", lw=_lw(0.8))
    ax.axvline(0, color="0.5", lw=_lw(0.8))
    ax.set_xlabel("days from the onset", fontsize=fs("label"))
    ax.set_ylabel("eddy ridge (m)", fontsize=fs("label"))
    ax.set_title(_panel_title("(a) eddy ridge around the onset"), loc="left", fontsize=fs("title"))
    groups = list(rc.group.values)
    for ax, col, lab, letter in ((axes[0, 1], "persist_days", "ridge persistence (days)", "b"),
                                 (axes[0, 2], "buildup_lag", "build-up start (day)", "c")):
        data = [table.loc[table.group == g, col].dropna().to_numpy() for g in groups]
        bp = ax.boxplot(data, whis=(5, 95), showfliers=False, patch_artist=True, widths=0.55,
                        medianprops=dict(color="k", lw=_lw(1.6)))
        for p, g in zip(bp["boxes"], groups):
            p.set_facecolor(COLORS.get(g, "0.7"))
            p.set_alpha(0.45)
        for i, g in enumerate(groups):
            d = table[(table.group == g) & table[col].notna()]
            if len(d):
                ax.plot(i + 1, np.average(d[col], weights=d.weight), "o", mfc="w", mec="k", ms=9)
        ax.set_xticks(range(1, len(groups) + 1))
        ax.set_xticklabels([labels.get(g, g) for g in groups], rotation=20, ha="right")
        ax.set_ylabel(lab, fontsize=fs("label"))
        ax.set_title(_panel_title(f"({letter}) {lab}"), loc="left", fontsize=fs("title"))
    for ax in axes.flat:
        ax.tick_params(labelsize=fs("tick"))
    handles = [_line(COLORS.get(g, "k"), labels.get(g, g), lw=_lw(2.4)) for g in groups] + \
        [_line("#d4a017", f"ERA5 {cfg.target_year} event", ls="--", lw=_lw(2.4)), _patch("0.8", "5-95 %, years resampled")]
    _shared_legend(fig, handles, title=title)
    return fig


def plot_pattern_scores(cfg, table: pd.DataFrame, summ: pd.DataFrame, labels: dict, *, ref_scores: dict | None = None,
                        title=None, figsize=None):
    """Distributions of the upstream pattern correlations: (a) with the own composite, (b) with ERA5's composite,
    (c) with ERA5's target-year pattern; box 25-75 %, whiskers 5-95 %; the weighted share at or above
    ``precursor_pattern_r`` printed above each box (5-95 %); gold star: ERA5's target-year event in (a, b)."""
    from util.heatwave_history import _panel_grid
    groups = [GROUPS_ERA5, *cfg.sources]
    fig, axes = _panel_grid(1, 3, figsize=figsize, sharex=False, sharey=True, dates=False, aspect=0.85, panel_width=5.0)
    for ax, (col, has, name) in zip(axes.flat, (("r_own", "has_own", "own composite"),
                                                ("r_era5", "has_era5", "ERA5 composite"),
                                                ("r_2012", "has_2012", f"ERA5 {cfg.target_year}"))):
        data = [table.loc[table.group == g, col].dropna().to_numpy() for g in groups]
        bp = ax.boxplot(data, whis=(5, 95), showfliers=False, patch_artist=True, widths=0.55,
                        medianprops=dict(color="k", lw=_lw(1.6)))
        for p, g in zip(bp["boxes"], groups):
            p.set_facecolor(COLORS.get(g, "0.7"))
            p.set_alpha(0.45)
        for i, g in enumerate(groups):
            s = summ[(summ.metric == has) & (summ.group == g)]
            if len(s):
                s = s.iloc[0]
                ax.text(i + 1, 1.02, f"{s.value:.2f}\n({s.lo:.2f}-{s.hi:.2f})", ha="center", va="bottom",
                        fontsize=fs("tick") * 0.8)
            if ref_scores and col in ref_scores and g == GROUPS_ERA5:
                ax.plot(i + 1, ref_scores[col], "*", color="#d4a017", mec="k", ms=16)
        ax.axhline(cfg.precursor_pattern_r, color="0.4", ls=":", lw=_lw(1.2))
        ax.axhline(0, color="0.6", lw=_lw(0.8))
        ax.set_ylim(-1, 1.32)
        ax.set_xticks(range(1, len(groups) + 1))
        ax.set_xticklabels([labels.get(g, g) for g in groups], rotation=20, ha="right")
        ax.set_title(_panel_title(f"({chr(97 + list(axes.flat).index(ax))}) r with {name}"), loc="left",
                     fontsize=fs("title"))
        ax.tick_params(labelsize=fs("tick"))
    axes[0, 0].set_ylabel(f"upstream pattern r, {cfg.precursor_score_window}", fontsize=fs("label"))
    handles = [_patch(COLORS.get(g, "0.7"), labels.get(g, g), alpha=0.45) for g in groups] + \
        [_line("0.4", f"r = {cfg.precursor_pattern_r} (share above it printed)", ls=":")]
    if ref_scores:
        from util.heatwave_history import _marker
        handles.append(_marker("*", "#d4a017", f"ERA5 {cfg.target_year} event", ms=14, mew=1.0))
    _shared_legend(fig, handles, title=title)
    return fig


# ---------------------------------------------------------------------------
# Cache
# ---------------------------------------------------------------------------
def cached_fields(hist, *, force: bool = False) -> dict:
    """{group: read_fields(...)} cached as ``history_precursor_z500_<group>.nc`` in the workflow's main data
    directory (the fields do not depend on the heat wave definition, so the CTM90 run reads the same files)."""
    from configs.output_paths import workflow_output_dirs
    from util.hind_case_io import cached_dataset
    cfg, p = hist.cfg, hist.cfg.paths
    data_dir, _ = workflow_output_dirs(p.workflow_name, output_root=p.diagnostic_output_root)
    stamp = cfg.stamp("years", "members", "n_days", "init_month", "half_window", "precursor_box",
                      "precursor_coarsen", "case_template", "sources") + "|precursor1"
    return {g: cached_dataset(data_dir / f"history_precursor_z500_{g}.nc",
                              lambda g=g: read_fields(cfg, g, p.observation_root), stamp, force=force)
            for g in [GROUPS_ERA5, *cfg.sources]}


# ---------------------------------------------------------------------------
# 2012 on the observed dates (hind_heatwave_2012 18)
# ---------------------------------------------------------------------------
def hind_fields(case, configs) -> xr.Dataset:
    """Eddy Z500 on the sector and the calendar days ``precursor_days`` (``case``: a ``HeatwaveCase``): ``Z``
    (config, init, member, time, lat, lon) of ``configs`` against the AMIP climatology (NaN before a start) and
    ``obs`` (time, lat, lon) of ERA5 against its own, both minus their sector mean each day (which also removes the
    DART-atmosphere height offset). The sector fields are cached per configuration (``box_<c>_<season>_Z500_
    sector.nc``)."""
    from util.heatwave_case import climatologies, model_box, observed_box
    cfg = case.cfg
    p = cfg.paths
    box, k = cfg.precursor_box, cfg.precursor_coarsen
    days = pd.date_range(*cfg.precursor_days, freq="D").values.astype("datetime64[ns]")
    clim = climatologies("Z500", *cfg.obs_period, case.years, box, observation_root=p.observation_root,
                         amip_root=p.amip_root, amip_cases=cfg.amip_cases, land_support_dir=p.land_support_dir)
    obs = observed_box("Z500", *cfg.obs_period, box, observation_root=p.observation_root)
    lat, lon = _coarse_coords(obs.lat.values, obs.lon.values, k)
    out_obs = eddy(_coarsen((obs - clim.clim_obs).sel(time=days).values, k), lat)
    clim_m = clim.clim_amip.sel(time=days)
    nmem = max(len(case.members[c]) for c in configs)
    Z = np.full((len(configs), len(case.inits), nmem, days.size, lat.size, lon.size), np.nan, dtype="float32")
    for ci, c in enumerate(configs):
        cache = case.data_dir / f"box_{c}_{cfg.season}_Z500_sector.nc"
        if case.force_inputs or not cache.exists():
            case.runs   # every configuration must be post-processed before a read
        da = model_box(c, cfg.season, "Z500", case.members[c], box, n_days=cfg.n_days, cache=cache,
                       force=case.force_inputs, workers=cfg.workers, data_root=p.input_data_root,
                       land_support_dir=p.land_support_dir, inits=case.inits)
        if not (np.allclose(da.lat, obs.lat) and np.allclose(da.lon, obs.lon)):
            raise ValueError(f"model ({c} Z500) and ERA5 grids differ on the sector")
        print(f"[MODEL] {c} Z500 sector: {dict(da.sizes)}", flush=True)
        for ii, init in enumerate(case.inits):
            x = case.on_calendar(da, init).reindex(time=days)
            a = (x - clim_m.values[None]).values
            Z[ci, ii, : a.shape[0]] = eddy(_coarsen(a, k), lat)
    return xr.Dataset({"Z": (("config", "init", "member", "time", "lat", "lon"), Z),
                       "obs": (("time", "lat", "lon"), out_obs.astype("float32"))},
                      coords=dict(config=list(configs), init=np.array(case.inits, dtype="datetime64[ns]"),
                                  member=np.arange(nmem), time=days, lat=lat, lon=lon),
                      attrs=dict(note="eddy Z500 (m): models against the AMIP climatology, ERA5 against its own, "
                                      "minus the sector mean"))


def s2s_target_fields(s2s_fields: dict, year: int, days, init_month: int = 5) -> xr.Dataset:
    """Year ``year`` of the May-1 coupled members (``s2s_fields`` {source: dataset of ``cached_fields``, i.e.
    ``history_precursor_z500_<source>.nc``}) on the calendar ``days``: ``Z`` (source, member, time, lat, lon),
    each against its own leave-one-year-out climatology, minus the sector mean."""
    days = pd.DatetimeIndex(days)
    k = (days - pd.Timestamp(f"{year}-{init_month:02d}-01")).days.to_numpy()
    out = [ds.Z500_eddy.sel(year=year).values[:, k] for ds in s2s_fields.values()]
    ref = next(iter(s2s_fields.values()))
    return xr.Dataset({"Z": (("source", "member", "time", "lat", "lon"), np.stack(out))},
                      coords=dict(source=list(s2s_fields), member=np.arange(out[0].shape[0]),
                                  time=days.values.astype("datetime64[ns]"), lat=ref.lat.values, lon=ref.lon.values))


def _mean_days(x: xr.DataArray, span) -> xr.DataArray:
    return x.sel(time=slice(np.datetime64(span[0], "ns"), np.datetime64(span[1], "ns"))).mean("time")


def hovmoller(cfg, z: xr.DataArray) -> xr.DataArray:
    """Mean over the ridge-box latitudes (cos-lat weights) of ``z`` (..., lat, lon)."""
    band = z.sel(lat=slice(*cfg.ridge_box["lat"]))
    w = np.cos(np.deg2rad(band.lat))
    return (band * w).sum("lat") / w.sum()


def window_maps(hf: xr.Dataset, windows: dict, s2s: xr.Dataset | None = None) -> xr.Dataset:
    """Window means: ERA5, each configuration's ensemble mean over starts and members, and (``s2s``) each source's
    target-year ensemble mean."""
    idx = pd.Index(list(windows), name="window")
    out = {"obs": xr.concat([_mean_days(hf.obs, windows[w]) for w in windows], idx),
           "Z": xr.concat([_mean_days(hf.Z, windows[w]).mean(("init", "member")) for w in windows], idx)}
    if s2s is not None:
        out["s2s"] = xr.concat([_mean_days(s2s.Z, windows[w]).mean("member") for w in windows], idx)
    return xr.Dataset(out)


def _placement(z: np.ndarray, cfg, lat, lon, lon_range=(230.0, 300.0)) -> float:
    """Longitude of the maximum of ``z`` (lat, lon) averaged over the ridge-box latitudes, within ``lon_range``."""
    sel = (lat >= cfg.ridge_box["lat"][0]) & (lat <= cfg.ridge_box["lat"][1])
    w = np.cos(np.deg2rad(lat[sel]))
    band = (z[sel] * w[:, None]).sum(0) / w.sum()
    ok = (lon >= lon_range[0]) & (lon <= lon_range[1]) & np.isfinite(band)
    return float(lon[ok][np.argmax(band[ok])]) if ok.any() else np.nan


def member_scores(cfg, hf: xr.Dataset, windows: dict, names: dict, s2s: xr.Dataset | None = None,
                  templates: dict | None = None) -> pd.DataFrame:
    """Per member and window: ``r_up_<w>``, ``amp_up_<w>`` (pattern correlation with and amplitude along ERA5's eddy
    Z500 over ``upstream_box``), ``r_sector_<w>`` (the whole sector) and ``lon_<w>`` (ridge placement: longitude of
    the band maximum over the ridge-box latitudes, 130-60W); rows of the F20TR members (config, init, member; ``names``
    {config: member names}), ERA5 (config "ERA5") and, with ``s2s``, the target-year May-1 members (config =
    source, init "05-01"). ``templates`` {name: {window: (lat, lon) map}} adds ``r_<name>_<w>``, the upstream-box
    correlation with another reference (e.g. the historical composite precursor)."""
    lat, lon = hf.lat.values, hf.lon.values
    templates = templates or {}
    wu = _box_weights(lat, lon, cfg.upstream_box)
    ws = np.cos(np.deg2rad(lat))[:, None] * np.ones(lon.size)
    obs = {w: _mean_days(hf.obs, windows[w]).values for w in windows}
    rows = []

    def score(x, row):
        for w, o in obs.items():
            row.update({f"r_up_{w}": pattern_r(x[w], o, wu), f"amp_up_{w}": pattern_amplitude(x[w], o, wu),
                        f"r_sector_{w}": pattern_r(x[w], o, ws), f"lon_{w}": _placement(x[w], cfg, lat, lon)})
        for name, tw in templates.items():
            row.update({f"r_{name}_{w}": pattern_r(x[w], np.asarray(m), wu) for w, m in tw.items() if w in x})
        return row

    rows.append(score(obs, dict(config="ERA5", init="", member="")))
    means = {w: _mean_days(hf.Z, windows[w]).values for w in windows}
    for ci, c in enumerate(hf.config.values):
        for ii, init in enumerate(hf.init.values):
            for mi, name in enumerate(names[str(c)]):
                x = {w: means[w][ci, ii, mi] for w in windows}
                if not all(np.isfinite(v).any() for v in x.values()):
                    continue
                rows.append(score(x, dict(config=str(c), init=str(init)[:10], member=name)))
    if s2s is not None:
        sm = {w: _mean_days(s2s.Z, windows[w]).values for w in windows}
        for si, src in enumerate(s2s.source.values):
            for mi in s2s.member.values:
                rows.append(score({w: sm[w][si, mi] for w in windows},
                                  dict(config=str(src), init="05-01", member=f"EN{mi + 1:02d}")))
    return pd.DataFrame(rows)


def ridge_index(cfg, z: xr.DataArray) -> xr.DataArray:
    """Ridge-box mean (cos-lat weights) of eddy Z500 ``z`` (..., lat, lon)."""
    b = z.sel(lat=slice(*cfg.ridge_box["lat"]), lon=slice(*cfg.ridge_box["lon"]))
    w = np.cos(np.deg2rad(b.lat))
    return (b * w).sum("lat").mean("lon") / w.sum()


def _run_stats(x: np.ndarray, thr: float) -> dict:
    flag = np.isfinite(x) & (x >= thr)
    run = best = 0
    for f in flag:
        run = run + 1 if f else 0
        best = max(best, run)
    return dict(ridge_days=int(flag.sum()), ridge_run=int(best), ridge_mean=float(np.nanmean(x)))


def ridge_days(cfg, hf: xr.Dataset, names: dict, span, s2s: xr.Dataset | None = None) -> pd.DataFrame:
    """Per member and ERA5: days in ``span`` with the ridge-box eddy Z500 (``ridge_index`` of the sector fields) >=
    ``ridge_day_m`` (``ridge_days``), the longest such run (``ridge_run``) and the span mean (``ridge_mean``)."""
    sel = dict(time=slice(*(np.datetime64(d, "ns") for d in span)))
    thr = cfg.ridge_day_m
    rows = [dict(config="ERA5", init="", member="", **_run_stats(ridge_index(cfg, hf.obs).sel(**sel).values, thr))]
    rm = ridge_index(cfg, hf.Z).sel(**sel)
    for c in rm.config.values:
        for init in rm.init.values:
            for j, name in enumerate(names[str(c)]):
                x = rm.sel(config=c, init=init).isel(member=j).values
                if np.isfinite(x).any():
                    rows.append(dict(config=str(c), init=str(init)[:10], member=name, **_run_stats(x, thr)))
    if s2s is not None:
        rs = ridge_index(cfg, s2s.Z).sel(**sel)
        for src in rs.source.values:
            for j in rs.member.values:
                rows.append(dict(config=str(src), init="05-01", member=f"EN{j + 1:02d}",
                                 **_run_stats(rs.sel(source=src, member=j).values, thr)))
    return pd.DataFrame(rows)


def score_ridge_links(table: pd.DataFrame, x: str, ys, configs) -> pd.DataFrame:
    """Within-group correlation of member departures (configuration and start means removed) of ``x`` with each of
    ``ys``, pooled over ``configs``, with a 5-95 % interval from resampling members within each group."""
    m = table[table.config.isin(configs)].copy()
    rows = []
    rng = np.random.default_rng(0)
    groups = [g.index.values for _, g in m.groupby(["config", "init"])]
    for y in ys:
        d = m[[x, y]] - m.groupby(["config", "init"])[[x, y]].transform("mean")
        r = float(d[x].corr(d[y]))
        bs = []
        for _ in range(1000):
            idx = np.concatenate([rng.choice(g, g.size) for g in groups])
            dd = m.loc[idx, [x, y]].reset_index(drop=True)
            key = m.loc[idx, ["config", "init"]].reset_index(drop=True)
            dd = dd - dd.groupby([key.config, key.init]).transform("mean")
            bs.append(dd[x].corr(dd[y]))
        lo, hi = np.nanpercentile(bs, [5, 95])
        rows.append(dict(x=x, y=y, r=r, lo=lo, hi=hi, n=len(m)))
    return pd.DataFrame(rows)


def plot_hovmoller_2012(cfg, hov: dict, *, order, labels: dict, onset: str, period: tuple, vmax: float = 60.0,
                        title=None, figsize=None, ncol: int = 4):
    """Eddy Z500 over the ridge-box latitudes against calendar day: ERA5 and each ensemble mean (``hov``
    {name: (time, lon)}, drawn in ``order``); horizontal lines: the period and the onset; green: the ridge box."""
    from util.heatwave_history import _panel_grid
    nrow = -(-len(order) // ncol)
    fig, axes = _panel_grid(nrow, ncol, figsize=figsize, sharex=True, sharey=True, dates=False, aspect=1.25,
                            panel_width=4.4, legend=False)
    lev = np.linspace(-vmax, vmax, 13)
    cf = None
    for k, (ax, name) in enumerate(zip(axes.flat, order)):
        h = hov[name]
        t = pd.DatetimeIndex(h.time.values)
        y = (t - pd.Timestamp(onset)).days
        cf = ax.contourf(h.lon.values, y, h.values, levels=lev, cmap="RdBu_r", extend="both")
        for x in cfg.ridge_box["lon"]:
            ax.axvline(x, color="g", lw=_lw(1.3))
        ax.axhline(0, color="k", lw=_lw(1.2))
        for d in period:
            ax.axhline((pd.Timestamp(d) - pd.Timestamp(onset)).days, color="k", ls=":", lw=_lw(1.0))
        ax.set_xticks([150, 180, 210, 240, 270, 300, 330])
        ax.set_xticklabels(["150E", "180", "150W", "120W", "90W", "60W", "30W"], rotation=30)
        ax.set_title(_panel_title(f"({chr(97 + k)}) {labels.get(name, name)}"), loc="left", fontsize=fs("title"))
        ax.tick_params(labelsize=fs("tick"))
    for ax in list(axes.flat)[len(order):]:
        ax.set_visible(False)
    for ax in axes[:, 0]:
        ax.set_ylabel(f"days from {pd.Timestamp(onset):%-d %B}", fontsize=fs("label"))
    cb = fig.colorbar(cf, ax=axes.ravel().tolist(), orientation="horizontal", shrink=0.5)
    cb.set_label(f"eddy Z500 (m), {cfg.ridge_box['lat'][0]:.0f}-{cfg.ridge_box['lat'][1]:.0f}N; "
                 "dotted: the study period; green: ridge box", fontsize=fs("label"))
    cb.ax.tick_params(labelsize=fs("tick"))
    if title:
        fig.suptitle(title, fontsize=fs("suptitle"))
    return fig


def plot_window_maps_2012(cfg, wm: xr.Dataset, *, order, labels: dict, windows, vmax: float = 60.0, title=None,
                          figsize=None):
    """Rows: ERA5 and each ensemble mean (``order``: "ERA5", configuration keys or s2s sources); columns: the
    windows (panels lettered by row, numbered by column); ERA5's +-20/40/60 m contours on every panel; pattern r with
    ERA5 over the upstream box in the title."""
    lat, lon = wm.lat.values, wm.lon.values
    wu = _box_weights(lat, lon, cfg.upstream_box)
    fig, axes = _map_axes(len(order), len(windows), figsize, panel=(5.4, 2.2))
    lev = np.linspace(-vmax, vmax, 13)
    cf = None
    for i, name in enumerate(order):
        for j, w in enumerate(windows):
            o = wm.obs.sel(window=w).values
            if name == "ERA5":
                a = o
            elif "s2s" in wm and name in wm.source.values:
                a = wm.s2s.sel(source=name, window=w).values
            else:
                a = wm.Z.sel(config=name, window=w).values
            cf = _draw_map(axes[i, j], cfg, lat, lon, a, lev, contour=None if name == "ERA5" else o)
            r = "" if name == "ERA5" else f", r = {pattern_r(a, o, wu):+.2f}"
            axes[i, j].set_title(_panel_title(f"({chr(97 + i)}{j + 1}) {labels.get(name, name)}, {w}{r}"),
                                 loc="left", fontsize=fs("title") * 0.72)
    cb = fig.colorbar(cf, ax=axes.ravel().tolist(), orientation="horizontal", shrink=0.5, pad=0.02)
    cb.set_label("eddy Z500 (m); contours: ERA5 +-20/40/60 m; r: pattern correlation with ERA5 over the upstream box "
                 "(dashed)", fontsize=fs("label"))
    cb.ax.tick_params(labelsize=fs("tick"))
    if title:
        fig.suptitle(title, fontsize=fs("suptitle"))
    return fig


def ensemble_scores(cfg, wm: xr.Dataset) -> pd.DataFrame:
    """Pattern correlation (upstream box, sector) and amplitude along ERA5 of each ensemble-mean window map
    (``window_maps``: configurations pooled over starts, May-1 sources)."""
    lat, lon = wm.lat.values, wm.lon.values
    wu = _box_weights(lat, lon, cfg.upstream_box)
    ws = np.cos(np.deg2rad(lat))[:, None] * np.ones(lon.size)
    rows = []
    sets = [("Z", "config")] + ([("s2s", "source")] if "s2s" in wm else [])
    for var, dim in sets:
        for name in wm[dim].values:
            for w in wm.window.values:
                a, o = wm[var].sel({dim: name, "window": w}).values, wm.obs.sel(window=w).values
                rows.append(dict(config=str(name), window=str(w), r_up=pattern_r(a, o, wu),
                                 amp_up=pattern_amplitude(a, o, wu), r_sector=pattern_r(a, o, ws)))
    return pd.DataFrame(rows)


def plot_member_scores_2012(cfg, table: pd.DataFrame, links: pd.DataFrame, *, order, labels: dict, styles: dict,
                            metrics, x: str, y: str, title=None, figsize=None):
    """Box plots of the member ``metrics`` ((column, label)) per configuration and May-1 source (``order``), ERA5
    as a horizontal line; last panel: ``y`` against ``x`` for every member, with the pooled within-group r
    (``links``)."""
    from util.heatwave_history import _panel_grid
    n = len(metrics) + 1
    fig, axes = _panel_grid(1, n, figsize=figsize, sharex=False, dates=False, aspect=0.9, panel_width=5.0,
                            legend=True)
    era5 = table[table.config == "ERA5"].iloc[0]
    for k, (col, lab) in enumerate(metrics):
        ax = axes.flat[k]
        data = [table.loc[table.config == c, col].dropna().values for c in order]
        bp = ax.boxplot(data, widths=0.6, patch_artist=True, whis=(5, 95), showfliers=False,
                        medianprops=dict(color="k", lw=_lw(1.5)))
        for patch, c in zip(bp["boxes"], order):
            patch.set_facecolor(styles.get(c, {}).get("color", "0.7"))
            patch.set_alpha(0.75)
        for i, d in enumerate(data, 1):
            ax.plot(i, np.mean(d), "o", ms=8, mfc="w", mec="k", zorder=5)
        ax.axhline(era5[col], color="k", ls="--", lw=_lw(1.5))
        ax.set_xticks(range(1, len(order) + 1))
        ax.set_xticklabels([labels.get(c, c) for c in order], rotation=35, ha="right", fontsize=fs("tick") * 0.85)
        ax.set_ylabel(lab, fontsize=fs("label"))
        ax.set_title(_panel_title(f"({chr(97 + k)}) {lab}"), loc="left", fontsize=fs("title"))
    ax = axes.flat[n - 1]
    for c in order:
        m = table[table.config == c]
        ax.scatter(m[x], m[y], s=40, color=styles.get(c, {}).get("color", "0.5"), alpha=0.7, lw=0,
                   label=labels.get(c, c))
    ax.scatter([era5[x]], [era5[y]], marker="*", s=300, color="gold", ec="k", zorder=6, label="ERA5 2012")
    r = links[(links.x == x) & (links.y == y)]
    if len(r):
        r = r.iloc[0]
        ax.text(0.03, 0.97, f"within-group r = {r.r:+.2f} ({r.lo:+.2f} to {r.hi:+.2f})", transform=ax.transAxes,
                va="top", fontsize=fs("legend") * 0.85)
    ax.set_xlabel(dict(metrics).get(x, x), fontsize=fs("label"))
    ax.set_ylabel(dict(metrics).get(y, y), fontsize=fs("label"))
    ax.set_title(_panel_title(f"({chr(97 + n - 1)}) member by member"), loc="left", fontsize=fs("title"))
    from util.heatwave_history import _shared_legend
    h = ax.get_legend_handles_labels()[0] + [plt.Line2D([], [], color="k", ls="--", label="ERA5 2012 (box panels)")]
    _shared_legend(fig, h, title=title, ncol=min(len(h), 5))
    return fig
