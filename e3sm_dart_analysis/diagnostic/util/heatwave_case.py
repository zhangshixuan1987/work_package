"""Case study of the summer 2012 central U.S. heat wave in the F20TR hindcasts (``jupyter/hind_heatwave_2012``, notebooks 01-09).

Steps: the simulation coverage of the observed event, the event defined from observations
(calendar-day percentile of daily-mean 2-m temperature), regional daily series of every member
against the observations, heat metrics of every member on the observed event window
(event-centred), ensemble scores (CRPS) on standard S2S lead windows (lead-centred), event
probabilities, and unpaired ensemble contrasts between configurations.

Fields are kept on a map box (e.g. CONUS) as (init, member, lead, lat, lon) and cached once per
configuration and variable; regional means are cos(lat)-weighted over the land points of the
region. Calendar dates of a start's leads are ``init + lead - 1`` (lead 1 = the start date).
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool
from pathlib import Path

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from configs.fcst_init_experiment_config import (case_attrs, case_current, case_names, config_label, init_dates, relabel,
                                                set_case_names)
from util.fcst_init_data import (_reference_series, _convert, model_climatology,
                                 open_member_daily, reference_climatology, spec)
from util.fcst_init_plotting import LEGEND_BOX, fig_size, fs, lead_label, readable

_DAY = np.timedelta64(1, "D")


# ---------------------------------------------------------------------------
# Boxes, masks and regional means
# ---------------------------------------------------------------------------
def to_box(da: xr.DataArray, box: dict) -> xr.DataArray:
    """``da`` on the lat/lon box ``box`` (``lat``, ``lon`` ranges in degrees north / east 0-360)."""
    return da.sel(lat=slice(*box["lat"]), lon=slice(*box["lon"]))


def _week_span(first: int, last: int) -> str:
    """Weeks covered by lead days ``first``-``last`` (1 = start date), e.g. "wk 3-5" or "wk 4"."""
    a, b = lead_label(first), lead_label(last)
    return a if a == b else f"{a}-{b[3:]}"


def region_weights(mask: xr.DataArray) -> xr.DataArray:
    """cos(lat) weights on the region's points, zero elsewhere."""
    return (np.cos(np.deg2rad(mask.lat)) * mask).astype("float64")


def region_mean(da: xr.DataArray, weights: xr.DataArray) -> xr.DataArray:
    """Weighted mean over lat/lon with ``weights`` (``region_weights``) on ``da``'s grid."""
    w = weights.reindex_like(da.isel({d: 0 for d in da.dims if d not in ("lat", "lon")}, drop=True))
    return (da * w).sum(("lat", "lon")) / w.sum()


def calendar(init, lead) -> np.ndarray:
    """Calendar day of each lead (lead 1 = the start date)."""
    return np.datetime64(pd.Timestamp(init), "D") + (np.asarray(lead) - 1) * _DAY


def coverage_table(inits, n_days: int, window: tuple[str, str]) -> pd.DataFrame:
    """Start, last simulated day and the lead days of the event window for each start."""
    w0, w1 = (np.datetime64(pd.Timestamp(x), "D") for x in window)
    rows = []
    for i in inits:
        i = np.datetime64(pd.Timestamp(i), "D")
        last = i + (n_days - 1) * _DAY
        rows.append(dict(init=str(i), last_day=str(last), lead_at_onset=int((w0 - i) / _DAY) + 1,
                         lead_at_end=int((w1 - i) / _DAY) + 1,
                         window_covered="full" if last >= w1 else ("onset only" if last >= w0 else "no")))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Model and observed fields (cached)
# ---------------------------------------------------------------------------
def _load_member_box(args):
    """One (start, member) daily field on the box, loaded: (lead, lat, lon) (a process-pool task)."""
    config, init, member, variable, n_days, box, data_root, land_support_dir, names = args
    set_case_names(names)   # the caller's case names, whatever the worker start method
    from util.land_atm import open_member_field   # catalog, derived (e.g. SM_1M) and soil-layer variables
    da = open_member_field(config, init, member, variable, max_lead=n_days, data_root=data_root,
                           land_support_dir=land_support_dir, box=box)
    return to_box(da, box).drop_vars("time", errors="ignore").load()


def _parallel_map(func, jobs, workers):
    """``[func(j) for j in jobs]`` over ``workers`` processes; if a worker dies (e.g. a login-node
    memory or process limit), the unfinished jobs are rerun serially in this process."""
    jobs = list(jobs)
    if workers <= 1 or len(jobs) <= 1:
        return [func(j) for j in jobs]
    results, done = [None] * len(jobs), [False] * len(jobs)
    try:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            for i, r in enumerate(pool.map(func, jobs)):
                results[i], done[i] = r, True
    except (BrokenProcessPool, OSError) as err:     # a worker killed, or the pool could not start
        todo = [i for i, d in enumerate(done) if not d]
        print(f"[WARN] reader pool failed ({type(err).__name__}); reading the remaining {len(todo)} files serially", flush=True)
        for i in todo:
            results[i] = func(jobs[i])
    return results


def model_box(config: str, season: str, variable: str, members, box: dict, *, n_days: int, data_root,
              land_support_dir, cache: Path | None = None, force: bool = False, workers: int = 4,
              inits=None) -> xr.DataArray:
    """(init, member, lead, lat, lon) daily field of ``members`` on ``box``; cached in ``cache``.
    ``inits``: start dates (default: those of ``season``).

    Each (start, member) file is cut to the box before the daily averaging (``open_member_daily(box=)``)
    and the files are read by ``workers`` processes (``workers=1``: serially in this process). On a login
    node keep ``workers`` small (memory is limited per user); on a compute node it can be much larger.
    """
    key = ",".join(members)
    inits = [np.datetime64(i, "D") for i in (init_dates([season])[season] if inits is None else inits)]
    if cache is not None and cache.exists() and not force:
        da = xr.load_dataarray(cache)
        if (list(da.init.values.astype("datetime64[D]")) == inits and da.attrs.get("members") == key and da.attrs.get("box") == str(box) and da.sizes["lead"] == n_days
                and case_current(da.attrs, config)):
            return da
    members = list(members)
    names = {config: case_names()[config]}
    jobs = [(config, i, m, variable, n_days, box, data_root, land_support_dir, names) for i in inits for m in members]
    fields = _parallel_map(_load_member_box, jobs, workers)
    units = fields[0].attrs.get("units", "")
    per_init = [xr.concat(fields[k * len(members):(k + 1) * len(members)], pd.Index(members, name="member"),
                          coords="minimal", compat="override") for k in range(len(inits))]
    out = xr.concat(per_init, pd.Index(np.array(inits, dtype="datetime64[ns]"), name="init"), coords="minimal",
                    compat="override").transpose("init", "member", "lead", "lat", "lon")
    out = out.astype("float32").rename(variable).assign_attrs(config=config, season=season, members=key, box=str(box),
                                                              units=units, **case_attrs(config))
    if cache is not None:
        out.to_netcdf(cache)
    return out


def observed_box(variable: str, start: str, end: str, box: dict, *, observation_root) -> xr.DataArray:
    """(time, lat, lon) daily observations (the variable's reference product) on ``box``. A ``00z`` variable (pressure
    levels) is the 00Z state ending each day, labelled by that day, as ``model_box`` labels its lead days."""
    days = pd.date_range(start, end, freq="D")
    shift = pd.Timedelta(days=1 if spec(variable).sampling == "00z" else 0)
    series = _reference_series(variable, days[0] + shift, days[-1] + shift, observation_root)
    series = series.reindex(time=(days + shift).values).assign_coords(time=days.values)
    out = _convert(to_box(series, box).load(), variable).rename(variable)
    return out


def climatologies(variable: str, start: str, end: str, years, box: dict, *, observation_root, amip_root,
                  amip_cases, land_support_dir) -> xr.Dataset:
    """Observed and AMIP climatologies (``clim_obs``, ``clim_amip``) on the calendar days start..end."""
    days = pd.date_range(start, end, freq="D")
    inits = [np.datetime64(days[0], "D")]
    kw = dict(max_lead=len(days))
    obs = reference_climatology(variable, inits, years, observation_root=observation_root, **kw)
    mod = model_climatology(variable, inits, years, amip_root=amip_root, cases=amip_cases,
                            land_support_dir=land_support_dir, **kw)
    out = xr.Dataset({n: to_box(d.isel(init=0, drop=True), box).drop_vars("time", errors="ignore")
                      .rename(lead="time").assign_coords(time=days.values).load()
                      for n, d in (("clim_obs", obs), ("clim_amip", mod))})
    out.attrs.update(clim_obs=obs.attrs.get("climatology_source", ""), clim_amip=mod.attrs.get("climatology_source", ""))
    return out


def percentile_threshold(variable: str, start: str, end: str, years, box: dict, weights: xr.DataArray, *,
                         q: float = 0.9, half_window: int = 7, observation_root) -> xr.Dataset:
    """Calendar-day ``q`` quantile over ``years`` and +-``half_window`` days, per grid point and of the
    regional mean, on the calendar days start..end of the event year (``thr_grid``, ``thr_region``)."""
    days = pd.date_range(start, end, freq="D")
    ref_year = days[0].year
    grid, region = [], []
    for y in years:
        a = days[0] - pd.Timedelta(days=half_window) + pd.DateOffset(years=y - ref_year)
        b = days[-1] + pd.Timedelta(days=half_window) + pd.DateOffset(years=y - ref_year)
        s = observed_box(variable, str(a.date()), str(b.date()), box, observation_root=observation_root)
        grid.append(s)
        region.append(region_mean(s, weights))
    def stack(series_list):
        windows = []
        for s in series_list:
            v = s.values
            n = len(days)
            windows.append(np.stack([v[k:k + n] for k in range(2 * half_window + 1)]))  # (window, day, ...)
        return np.concatenate(windows)                                                 # (sample, day, ...)
    g = np.nanquantile(stack(grid), q, axis=0)
    r = np.nanquantile(stack(region), q, axis=0)
    lat, lon = grid[0].lat, grid[0].lon
    return xr.Dataset(dict(thr_grid=(("time", "lat", "lon"), g), thr_region=(("time",), r)),
                      coords=dict(time=days.values, lat=lat, lon=lon),
                      attrs=dict(quantile=q, half_window=half_window, years=f"{min(years)}-{max(years)}"))


# ---------------------------------------------------------------------------
# Events and metrics
# ---------------------------------------------------------------------------
def runs(flag: np.ndarray) -> list[tuple[int, int]]:
    """(first, last) index of each run of True values."""
    out, k, n = [], 0, len(flag)
    while k < n:
        if flag[k]:
            j = k
            while j + 1 < n and flag[j + 1]:
                j += 1
            out.append((k, j))
            k = j + 1
        else:
            k += 1
    return out


def observed_events(series: xr.DataArray, threshold: xr.DataArray, anomaly: xr.DataArray,
                    min_days: int = 3) -> pd.DataFrame:
    """Runs of at least ``min_days`` days with ``series`` above ``threshold`` (regional means)."""
    flag = (series > threshold).values
    t = pd.DatetimeIndex(series.time.values)
    rows = []
    for a, b in runs(flag):
        if b - a + 1 < min_days:
            continue
        seg = anomaly.isel(time=slice(a, b + 1))
        k = int(np.argmax(seg.values))
        rows.append(dict(onset=t[a].date(), end=t[b].date(), days=b - a + 1, peak_date=t[a + k].date(),
                         peak_anomaly=float(seg.max()), mean_anomaly=float(seg.mean()),
                         accumulated_exceedance=float((series - threshold).isel(time=slice(a, b + 1)).sum())))
    return pd.DataFrame(rows)


def heat_metrics(anom: np.ndarray, times, thr_anom: np.ndarray, area: np.ndarray, window, obs_peak,
                 tolerance_days: int = 7) -> dict:
    """Metrics of one regional anomaly series ``anom`` (same calendar days ``times`` as ``thr_anom``,
    the observed threshold minus climatology, and ``area``, the fraction of region points above their
    threshold) on the event ``window``.

    Primary (exact dates, the observed window): event-mean anomaly, peak anomaly and its date error,
    exceedance days, longest run, accumulated exceedance (K day), mean area fraction. Secondary
    (timing-tolerant, the window widened by +-``tolerance_days``): ``peak_anomaly_tol`` and its date
    error, ``longest_run_tol_days`` (the longest run of hot days the model produces near the event).
    The peak is that of the anomaly series, searched by the same rules for observations and models.
    """
    t = pd.DatetimeIndex(times)
    w0, w1 = pd.Timestamp(window[0]), pd.Timestamp(window[1])
    inw = (t >= w0) & (t <= w1)
    tol = (t >= w0 - pd.Timedelta(days=tolerance_days)) & (t <= w1 + pd.Timedelta(days=tolerance_days))
    if not inw.any() or np.isnan(anom[inw]).all():
        return {}
    a, th = anom[inw], thr_anom[inw]
    exceed = a > th
    longest = max((b - c + 1 for c, b in runs(exceed)), default=0)
    longest_tol = max((b - c + 1 for c, b in runs(tol & (anom > thr_anom))), default=0)

    def peak(sel):
        k = int(np.argmax(np.where(sel & np.isfinite(anom), anom, -np.inf)))
        return float(anom[k]), int((t[k] - pd.Timestamp(obs_peak)) / pd.Timedelta(days=1))

    pk, pk_err = peak(inw)
    pt, pt_err = peak(tol)
    return dict(event_mean_anomaly=float(np.nanmean(a)), peak_anomaly=pk, peak_date_error_days=pk_err,
                exceedance_days=int(exceed.sum()), longest_run_days=int(longest),
                accumulated_exceedance=float(np.nansum(np.clip(a - th, 0, None))),
                area_fraction_mean=float(np.nanmean(area[inw])), window_days_covered=int(np.isfinite(a).sum()),
                peak_anomaly_tol=pt, peak_date_error_tol_days=pt_err, longest_run_tol_days=int(longest_tol))


# ---------------------------------------------------------------------------
# Onset: events of each member against the observed onset
# ---------------------------------------------------------------------------
def bridge_gaps(flag: np.ndarray, gap_days: int) -> np.ndarray:
    """``flag`` with every run of at most ``gap_days`` False days between two True days set True."""
    if gap_days <= 0:
        return flag
    out = flag.copy()
    for a, b in runs(~flag):
        if a > 0 and b < flag.size - 1 and b - a + 1 <= gap_days:
            out[a:b + 1] = True
    return out


def series_events(anom: np.ndarray, times, thr_anom: np.ndarray, min_days: int = 3, gap_days: int = 0) -> list[dict]:
    """Runs of at least ``min_days`` days with ``anom`` above ``thr_anom`` (the observed event definition applied
    to any regional anomaly series): onset, end, length, peak anomaly and date. ``gap_days``: cool spells of at most
    this many days inside a run are bridged (0: none, the CTX90 rule)."""
    t = pd.DatetimeIndex(times)
    flag = bridge_gaps(np.isfinite(anom) & (anom > thr_anom), gap_days)
    out = []
    for a, b in runs(flag):
        if b - a + 1 >= min_days:
            k = a + int(np.nanargmax(anom[a:b + 1]))
            out.append(dict(onset=t[a], end=t[b], days=b - a + 1, peak=t[k], peak_anomaly=float(anom[k])))
    return out


def onset_metrics(anom: np.ndarray, times, thr_anom: np.ndarray, window, peak, obs_events: pd.DataFrame, *,
                  min_days: int = 3, tolerance_days: int = 7, pre_days: int = 7, skip_days: int = 7,
                  periods: dict | None = None, episode=None) -> dict:
    """Onset diagnostics of one regional anomaly series against the observed event ``window`` (onset, end)
    and ``peak``.

    Events are found as for the observations (``series_events``). An event **matches** when it overlaps the
    observed window widened by ``tolerance_days`` on each side; of several, the one sharing most days with the
    observed window (then the one with the closest onset). ``onset_error_days`` = matched onset - observed onset
    (NaN when missed). **Early events** end before the widened window; an early event is **false** when it
    overlaps no observed event (``obs_events``). Continuous (no event needed): the mean anomaly of the onset
    phase (observed onset to observed peak) and of the ``pre_days`` before the onset, and their difference
    (the warming across the onset, the early intensification).

    ``chance_match``: the matched rate this series would have by chance. The widened window is slid one day at a
    time over the series' days from day ``skip_days`` + 1 on (the first week is close to the initial state), and
    ``chance_match`` is the fraction of positions that hold an event: the base rate given how often the series
    is above the threshold. ``matched`` - ``chance_match`` is the timing information.

    ``periods`` ({name: (first, last day)}, the study period, its weeks and the week before it): the mean anomaly
    over each is added as ``<name>_anomaly`` (continuous targets, no event matching).

    ``episode`` ((first, last day), the earlier heat episode before the sustained event, 17-20 June in CTX90): the
    same matching, verified separately (``episode_*``), with the tolerance cut to the below-threshold break between
    the two (so the widened episode window cannot reach the sustained onset), and the episode structure:
    ``separate_episodes`` (the episode and the sustained event matched by two different member events, the second
    sharing days with the observed window), ``merged_episodes`` (one member event spans from the episode to the
    sustained onset: heat without the observed interruption), ``break_below_days`` (break days below the threshold;
    ERA5 2 of 2 in CTX90) and ``break_interrupted`` (at least one).
    """
    t = pd.DatetimeIndex(times)
    w0, w1, pk = pd.Timestamp(window[0]), pd.Timestamp(window[1]), pd.Timestamp(peak)
    tol = pd.Timedelta(days=tolerance_days)
    ev = series_events(anom, times, thr_anom, min_days)
    cand = [e for e in ev if e["end"] >= w0 - tol and e["onset"] <= w1 + tol]

    def shared(e):
        return max(0, (min(e["end"], w1) - max(e["onset"], w0)).days + 1)

    match = (sorted(cand, key=lambda e: (-shared(e), abs((e["onset"] - w0).days)))[0] if cand else None)
    obs_spans = [(pd.Timestamp(r.onset), pd.Timestamp(r.end)) for r in obs_events.itertuples()]
    early = [e for e in ev if e["end"] < w0 - tol]
    false_early = [e for e in early if not any(e["onset"] <= b and e["end"] >= a for a, b in obs_spans)]

    def mean_over(a, b):
        sel = (t >= a) & (t <= b)
        return float(np.nanmean(anom[sel])) if sel.any() and np.isfinite(anom[sel]).any() else np.nan

    span0, span1 = t[0] + pd.Timedelta(days=skip_days), t[-1]

    def chance_of(lo, hi):
        hits, n_pos = 0, 0
        for d in range((span0 - lo).days, (span1 - hi).days + 1):
            a, b = lo + pd.Timedelta(days=d), hi + pd.Timedelta(days=d)
            n_pos += 1
            hits += any(e["end"] >= a and e["onset"] <= b for e in ev)
        return hits / n_pos if n_pos else np.nan
    chance = chance_of(w0 - tol, w1 + tol)
    phase = mean_over(w0, pk)
    pre = mean_over(w0 - pd.Timedelta(days=pre_days), w0 - pd.Timedelta(days=1))
    extra = {f"{n}_anomaly": mean_over(pd.Timestamp(a), pd.Timestamp(b)) for n, (a, b) in (periods or {}).items()}
    if episode is not None:
        e0, e1 = pd.Timestamp(episode[0]), pd.Timestamp(episode[1])
        gap = max((w0 - e1).days - 1, 0)                                 # below-threshold break days
        etol = pd.Timedelta(days=min(tolerance_days, gap))
        ecand = [e for e in ev if e["end"] >= e0 - etol and e["onset"] <= e1 + etol]

        def eshared(e):
            return max(0, (min(e["end"], e1) - max(e["onset"], e0)).days + 1)
        em = (sorted(ecand, key=lambda e: (-eshared(e), abs((e["onset"] - e0).days)))[0] if ecand else None)
        sel = (t > e1) & (t < w0)
        below = int(np.sum(anom[sel] < thr_anom[sel])) if sel.any() else 0
        extra.update(episode_matched=int(em is not None), episode_chance_match=chance_of(e0 - etol, e1 + etol),
                     episode_onset_error_days=float((em["onset"] - e0).days) if em else np.nan,
                     episode_matched_days=float(em["days"]) if em else np.nan,
                     episode_matched_peak_anomaly=em["peak_anomaly"] if em else np.nan,
                     separate_episodes=int(em is not None and match is not None and match is not em
                                           and shared(match) > 0),
                     merged_episodes=int(any(e["onset"] <= e1 and e["end"] >= w0 for e in ev)),
                     break_below_days=float(below) if sel.any() else np.nan,
                     break_interrupted=int(below > 0) if sel.any() else np.nan)
    return dict(matched=int(match is not None), chance_match=chance,
                onset_error_days=float((match["onset"] - w0).days) if match else np.nan,
                end_error_days=float((match["end"] - w1).days) if match else np.nan,
                matched_days=float(match["days"]) if match else np.nan,
                matched_peak_anomaly=match["peak_anomaly"] if match else np.nan,
                matched_onset=str(match["onset"].date()) if match else "",
                n_events=len(ev), n_early_events=len(early), n_false_early_events=len(false_early),
                onset_phase_anomaly=phase, pre_onset_anomaly=pre, onset_warming=phase - pre, **extra)


def exceedance_probability(anoms: np.ndarray, thr_anom: np.ndarray) -> np.ndarray:
    """Fraction of members (axis 0) above the threshold on each day (NaN where no member has a value)."""
    ok = np.isfinite(anoms)
    n = ok.sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(n > 0, ((anoms > thr_anom) & ok).sum(axis=0) / n, np.nan)


# ---------------------------------------------------------------------------
# Ensemble scores: CRPS, S2S lead windows, unpaired contrasts
# ---------------------------------------------------------------------------
def crps_ensemble(members, obs: float) -> float:
    """CRPS of the ensemble ``members`` (1-D; NaN dropped) against ``obs``:
    mean|F_m - O| - 1/(2 M^2) sum_m sum_n |F_m - F_n| (the empirical-distribution form)."""
    f = np.asarray(members, dtype="float64")
    f = f[np.isfinite(f)]
    if f.size == 0 or not np.isfinite(obs):
        return np.nan
    return float(np.mean(np.abs(f - obs)) - 0.5 * np.mean(np.abs(f[:, None] - f[None, :])))


def lead_window_scores(fc: xr.DataArray, obs: xr.DataArray, init, windows: dict) -> list[dict]:
    """Scores of one start's regional series ``fc`` (member, time; calendar days) against ``obs`` (time)
    on lead windows ``windows`` ({name: (first lead, last lead)}, lead 1 = the start date): the
    window means of observations and members, ensemble-mean error, member spread (s.d.) and CRPS.
    A window not fully simulated is skipped."""
    i = np.datetime64(pd.Timestamp(init), "D")
    lead = ((fc.time.values.astype("datetime64[D]") - i) / _DAY).astype(int) + 1
    rows = []
    for name, (l0, l1) in windows.items():
        sel = (lead >= l0) & (lead <= l1)
        if sel.sum() < l1 - l0 + 1:
            continue
        days = fc.time.values[sel]
        f = fc.sel(time=days).mean("time").values
        o = float(obs.sel(time=days).mean())
        rows.append(dict(window=name, lead_first=l0, lead_last=l1, date_first=str(days[0])[:10],
                         date_last=str(days[-1])[:10], obs=o, ens_mean=float(np.mean(f)),
                         ens_mean_error=float(np.mean(f) - o), spread=float(np.std(f, ddof=1)),
                         crps=crps_ensemble(f, o)))
    return rows


def bootstrap_contrast(a, b, stat=np.mean, *, n_boot: int = 2000, ci=(0.05, 0.95), seed: int = 0) -> dict:
    """``stat(a) - stat(b)`` of two unpaired ensembles (1-D member values) and its bootstrap interval,
    resampling the members of each ensemble independently (no member pairing is assumed)."""
    a, b = np.asarray(a, dtype="float64"), np.asarray(b, dtype="float64")
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    rng = np.random.default_rng(seed)
    boot = np.array([stat(rng.choice(a, a.size)) - stat(rng.choice(b, b.size)) for _ in range(n_boot)])
    lo, hi = np.quantile(boot, ci)
    return dict(diff=float(stat(a) - stat(b)), lo=float(lo), hi=float(hi))


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def _date_axis(ax):
    ax.xaxis.set_major_locator(mdates.WeekdayLocator(byweekday=mdates.MO, interval=2))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))


def _hw_style():
    """The figure helpers of every heat-wave figure (``util.heatwave_history``: panel grid, panel style, shared legend);
    imported on use, since that module imports this one."""
    from util import heatwave_history as H
    return H


def _half_month_axis(ax):
    """Calendar ticks on the 1st and 16th of each month of a datetime axis ("16 Jun")."""
    ax.xaxis.set_major_locator(mdates.DayLocator(bymonthday=(1, 16)))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%-d %b"))


def plot_coverage(cfg, cov: pd.DataFrame, window, obs_series: xr.DataArray, threshold: xr.DataArray, *, spell=None,
                  cool_break=None, period=None, title=None, figsize=None):
    """(a) ERA5 regional anomaly of the definition temperature with the threshold height, its exceedances, the event
    window and its peak; (b) each start's simulated days and the lead weeks of the event (wk 1 = days 1-7).
    ``spell`` (onset, end): the first heat episode before the sustained event (``case.obs.spell``), shaded; ``cool_break``: the below-threshold days
    between it and the onset, shaded; ``period`` (first, last day): the study period, whose lead weeks per start
    are added in (b)."""
    H = _hw_style()
    hb = 1.7 * max(len(cov), 4) / 4      # (b) grows with more than four starts; (a) keeps its height
    fig, axes = H._panel_grid(2, 1, figsize=figsize, sharex=True, dates=False, panel_width=14.0,
                              aspect=0.3 * (3 + hb) / 4.7, height_ratios=(3, hb))
    ax, bx = axes[0, 0], axes[1, 0]
    t = pd.DatetimeIndex(obs_series.time.values)
    half = pd.Timedelta(hours=12)        # daily values are stamped at their day: each day spans +-12 h
    w0, w1 = pd.Timestamp(window[0]), pd.Timestamp(window[1])
    orange, orange_dark, blue = "#fdd0a2", "#e6550d", "#c6dbef"
    s0 = s1 = None
    if spell is not None:
        s0, s1 = pd.Timestamp(spell[0]), pd.Timestamp(spell[1])
    for a in (ax, bx):
        a.axvspan(w0 - half, w1 + half, color="0.88", zorder=0, lw=0)
        if s0 is not None:
            a.axvspan(s0 - half, s1 + half, color=orange, zorder=0, lw=0)
        if cool_break is not None:
            a.axvspan(pd.Timestamp(cool_break[0]) - half, pd.Timestamp(cool_break[1]) + half, color=blue, zorder=0, lw=0)
    red = "#b2182b"
    ax.fill_between(t, threshold, obs_series, where=obs_series > threshold, interpolate=True, color=red, alpha=0.3, lw=0)
    ax.plot(t, threshold, color=red, lw=H._lw(1.8), ls="--")
    ax.plot(t, obs_series, color="k", lw=H._lw(2.4))
    seg = obs_series.sel(time=slice(w0, w1))
    k = int(np.nanargmax(seg.values))
    tp, vp = pd.Timestamp(seg.time.values[k]), float(seg.values[k])
    ax.plot(tp, vp, "o", color=red, mec="k", ms=12 * H._lw(1.0), mew=H._lw(1.4), zorder=5)
    ax.annotate(f"peak {tp:%-d %b}: {vp:+.1f} K", (tp, vp), xytext=(18, 0), textcoords="offset points",
                fontsize=fs("legend") * 0.9, va="center", ha="left")
    ax.text(pd.Timestamp((w0.value + w1.value) // 2), 0.04, f"sustained episode\n{w0:%-d %b}-{w1:%-d %b}",
            transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=fs("legend") * 0.9)
    if s0 is not None:
        ax.text(s0 - pd.Timedelta(days=1), 0.04, f"first episode\n{s0:%-d}-{s1:%-d %b}", transform=ax.get_xaxis_transform(),
                ha="right", va="bottom", fontsize=fs("legend") * 0.9)
    lo, hi = float(np.nanmin(obs_series)), float(np.nanmax(obs_series))
    ax.set_ylim(lo - 0.08 * (hi - lo), hi + 0.15 * (hi - lo))                 # room for the peak label
    tname = H.temperature_name(cfg)
    H._style_panel(ax, cfg, f"(a) ERA5 regional-mean {tname} anomaly and the {cfg.percentile:.0%} threshold",
                   "anomaly (K)", zero=True, dates=False)

    purple, light = "#6a3d9a", "#cab2d6"
    for i, r in cov.reset_index(drop=True).iterrows():
        i0, i1 = pd.Timestamp(r.init), pd.Timestamp(r.last_day)
        bx.plot([i0 - half, i1 + half], [i, i], lw=H._lw(9), color=light, solid_capstyle="butt")
        bx.plot([w0 - half, w1 + half], [i, i], lw=H._lw(9), color=purple, solid_capstyle="butt")
        bx.plot(i0 - half, i, ">", color=purple, ms=12 * H._lw(1.0), mec="k", mew=H._lw(1.2))
        lead_pk = int((tp - i0) / pd.Timedelta(days=1)) + 1
        txt = f"event in {_week_span(r.lead_at_onset, r.lead_at_end)} (peak {lead_label(lead_pk)})"
        parts = []
        if period is not None:
            l0, l1 = (int((pd.Timestamp(x) - i0) / pd.Timedelta(days=1)) + 1 for x in period)
            parts.append(f"period {_week_span(l0, l1)}")
        if s0 is not None:
            bx.plot([s0 - half, s1 + half], [i, i], lw=H._lw(9), color=orange_dark, solid_capstyle="butt")
            l0, l1 = (int((x - i0) / pd.Timedelta(days=1)) + 1 for x in (s0, s1))
            parts.append(f"first episode {_week_span(l0, l1)}")
        if parts:
            txt = ": ".join([parts[0], ", ".join(parts[1:] + [f"sustained {_week_span(r.lead_at_onset, r.lead_at_end)}, "
                                                                 f"peak {lead_label(lead_pk)}"])])
        if period is None and s0 is None:
            bx.text(w0 - pd.Timedelta(days=1.5), i + 0.36, txt, ha="right", va="center", fontsize=fs("legend") * 0.85)
        else:   # longer label: from the start of the run
            bx.text(i0, i + 0.38, txt, ha="left", va="center", fontsize=fs("legend") * 0.8)
    n = len(cov)
    bx.set_yticks(range(n), [f"{pd.Timestamp(r.init):%-d %b}" for _, r in cov.iterrows()])
    bx.set_ylim(-0.5, n - 0.2)
    H._style_panel(bx, cfg, "(b) simulated days of each start (wk 1 = days 1-7 from the start)", "start", dates=False,
                   grid="x")
    x0 = min(t[0], pd.Timestamp(cov.init.min())) - pd.Timedelta(days=1)
    x1 = max(t[-1], pd.Timestamp(cov.last_day.max())) + pd.Timedelta(days=2)
    bx.set_xlim(x0, x1)
    _half_month_axis(bx)
    handles = [H._line("k", "ERA5", lw=2.4), H._line(red, f"{cfg.percentile:.0%} threshold minus climatology", lw=1.8, ls="--"),
               H._patch(red, "above the threshold", alpha=0.3), H._patch("0.88", "observed sustained episode" if s0 is not None else "observed event"),
               H._line(light, "simulated days", lw=9), H._line(purple, "simulated days in the sustained episode" if s0 is not None else "simulated days in the event", lw=9)]
    if cool_break is not None:
        handles[4:4] = [H._patch(blue, "below-threshold break")]
    if s0 is not None:
        handles[4:4] = [H._patch(orange, "observed first episode")]
        handles.append(H._line(orange_dark, "simulated days in the first episode", lw=9))
    H._shared_legend(fig, handles, title)
    return fig


METRIC_NAMES = dict(
    onset_error_days="onset error", end_error_days="end error", onset_phase_anomaly="onset-phase anomaly",
    pre_onset_anomaly="anomaly in the week before the sustained episode", period_anomaly="study-period anomaly",
    preperiod_anomaly="anomaly in the week before the study period", spell_anomaly="first-episode anomaly",
    break_anomaly="below-threshold-break anomaly", late_anomaly="sustained-heat anomaly",
    episode_onset_error_days="first-episode onset error", episode_matched_days="first-episode matched days",
    episode_matched_peak_anomaly="first-episode matched peak anomaly", break_below_days="break days below the threshold", onset_warming="warming across the onset", matched_days="matched days",
    matched_peak_anomaly="matched peak anomaly", event_mean_T_error="event-mean error",
    event_mean_anomaly="event-mean anomaly", peak_anomaly="peak anomaly", peak_date_error_days="peak-date error",
    exceedance_days="days above the threshold", longest_run_days="longest run",
    accumulated_exceedance="accumulated exceedance", area_fraction_mean="area fraction above the threshold",
    event_precip_mm="event precipitation", peak_anomaly_tol="peak anomaly (tolerant)",
    peak_date_error_tol_days="peak-date error (tolerant)", longest_run_tol_days="longest run (tolerant)",
    crps_event_mean="CRPS of the event mean")
START_MARKERS = "osD^vP"


def _metric_title(m: str, units: dict | None) -> str:
    """Readable panel title of a metric column with its unit."""
    u = (units or {}).get(m, "")
    return METRIC_NAMES.get(m, m.replace("_", " ")) + (f" ({u})" if u else "")


def _letter(k: int) -> str:
    """Panel letter: (a) ... (z), then (aa), (ab), ..."""
    return f"({'' if k < 26 else chr(96 + k // 26)}{chr(97 + k % 26)})"


def _start_label(init) -> str:
    return f"{pd.Timestamp(init):%-d %b}"


def _hide_spare(axes, n: int):
    for ax in list(axes.flat)[n:]:
        ax.set_visible(False)


def _config_handles(H, configs, styles, flagged=(), *, kind="line"):
    out = []
    for c in configs:
        col = styles.get(c, {}).get("color", "0.3")
        lab = config_label(c) + (" (IC defect)" if c in flagged else "")
        out.append(H._line(col, lab, ls="--" if c in flagged else "-") if kind == "line" else H._marker("o", col, lab))
    return out


SERIES_NAMES = {"PRECT": "precipitation"}


def plot_series(cfg, panels: dict, obs: dict, window, styles: dict, flagged=(), *, ylabels: dict, spread=(0.1, 0.9),
                title=None, figsize=None):
    """Rows: starts; columns: variables. ``panels[var][init][config]`` is (member, time) on calendar days, drawn as
    the ensemble mean and the ``spread`` member range; ``obs[var]`` the observed series (time), or ``{init: series}``
    when it depends on the start (precipitation accumulated from the start); grey, the observed event."""
    H = _hw_style()
    variables = list(panels)
    inits = list(panels[variables[0]])
    fig, axes = H._panel_grid(len(inits), len(variables), figsize=figsize, sharex=True, dates=False, aspect=0.4)
    names = {"TREFHT": f"{H.temperature_name(cfg)} anomaly", **SERIES_NAMES}
    half = pd.Timedelta(hours=12)
    k = 0
    for i, init in enumerate(inits):
        for j, v in enumerate(variables):
            ax = axes[i, j]
            ax.axvspan(pd.Timestamp(window[0]) - half, pd.Timestamp(window[1]) + half, color="0.9", zorder=0, lw=0)
            for c, da in panels[v][init].items():
                col = styles.get(c, {}).get("color", "0.3")
                t = pd.DatetimeIndex(da.time.values)
                lo, hi = (da.quantile(q, "member") for q in spread)
                ax.fill_between(t, lo, hi, color=col, alpha=0.12, lw=0)
                ax.plot(t, da.mean("member"), color=col, lw=H._lw(2.0), ls="--" if c in flagged else "-",
                        zorder=styles.get(c, {}).get("zorder", 3))
            o = obs[v][init] if isinstance(obs[v], dict) else obs[v].sel(time=slice(pd.Timestamp(init), None))
            ax.plot(pd.DatetimeIndex(o.time.values), o, color="k", lw=H._lw(2.4), zorder=6)
            H._style_panel(ax, cfg, f"{_letter(k)} {names.get(v, v)}, start {_start_label(init)}", ylabels[v],
                           zero=v == "TREFHT", dates=False)
            _half_month_axis(ax)
            k += 1
    handles = _config_handles(H, list(panels[variables[0]][inits[0]]), styles, flagged)
    handles += [H._line("k", "ERA5 (temperature), GPCP (precipitation)", lw=2.4), H._patch("0.9", "observed event"),
                H._patch("tab:blue", f"{int(spread[0] * 100)}-{int(spread[1] * 100)} % of members (in the line colour)",
                         alpha=0.15)]
    H._shared_legend(fig, handles, title)
    return fig


def plot_by_start(cfg, table: pd.DataFrame, obs_metrics: dict, metrics: list[str], configs: list[str], styles: dict, *,
                  units: dict | None = None, spread=(0.1, 0.9), title=None, figsize=None):
    """Start-resolved metrics, one panel per metric: for each start (x) and configuration the member median (marker)
    and the ``spread`` member quantiles (whiskers); ERA5's value as a black line."""
    H = _hw_style()
    inits = sorted(table.init.unique())
    ncol = min(2, len(metrics))
    nrow = int(np.ceil(len(metrics) / ncol))
    fig, axes = H._panel_grid(nrow, ncol, figsize=figsize, sharex=True, dates=False, aspect=0.45)
    w = 0.8 / max(len(configs), 1)
    for k, (ax, m) in enumerate(zip(axes.flat, metrics)):
        for j, c in enumerate(configs):
            col = styles.get(c, {}).get("color", "0.3")
            off = (j - (len(configs) - 1) / 2) * w
            for x, init in enumerate(inits):
                v = table[(table.config == c) & (table.init == init)][m].dropna()
                if v.empty:
                    continue
                med = v.median()
                ax.errorbar(x + off, med, yerr=[[med - v.quantile(spread[0])], [v.quantile(spread[1]) - med]], fmt="o",
                            color=col, ms=10 * H._lw(1.0), capsize=5 * H._lw(1.0), elinewidth=H._lw(2.2),
                            capthick=H._lw(2.2), zorder=3)
        if m in obs_metrics and np.isfinite(obs_metrics[m]):
            ax.axhline(obs_metrics[m], color="k", lw=H._lw(2.0), zorder=2)
        H._style_panel(ax, cfg, f"{_letter(k)} {_metric_title(m, units)}", "", dates=False, grid="y",
                       xlabel="start" if k + ncol >= len(metrics) else "")
        ax.set_xticks(range(len(inits)), [_start_label(i) for i in inits])
        ax.set_xlim(-0.6, len(inits) - 0.4)
    _hide_spare(axes, len(metrics))
    for k in range(len(metrics)):
        if k + ncol >= len(metrics):
            axes.flat[k].tick_params(labelbottom=True)
    handles = _config_handles(H, configs, styles, kind="marker")
    handles += [H._line("k", "ERA5", lw=2.0),
                H._line("0.4", f"member median, {int(spread[0] * 100)}-{int(spread[1] * 100)} %", lw=2.2)]
    H._shared_legend(fig, handles, title)
    return fig


def plot_lead_scores(cfg, scores: pd.DataFrame, configs: list[str], styles: dict, columns: dict, *,
                     event_leads: dict | None = None, title=None, figsize=None):
    """Rows: scores (``columns``: {column: y label}); columns: starts; x: lead windows. Windows that overlap the
    observed event's leads of a start (``event_leads[init] = (first, last)``) are shaded."""
    H = _hw_style()
    inits = sorted(scores.init.unique())
    wins = list(dict.fromkeys(scores.sort_values("lead_first").window))
    fig, axes = H._panel_grid(len(columns), len(inits), figsize=figsize, sharex=True, sharey="row", dates=False,
                              aspect=0.75, panel_width=4.8)
    k = 0
    for i, (col, ylab) in enumerate(columns.items()):
        for j, init in enumerate(inits):
            ax = axes[i, j]
            s = scores[scores.init == init]
            if event_leads and init in event_leads:
                e0, e1 = event_leads[init]
                for x, w in enumerate(wins):
                    r = s[s.window == w]
                    if not r.empty and r.lead_first.iloc[0] <= e1 and r.lead_last.iloc[0] >= e0:
                        ax.axvspan(x - 0.5, x + 0.5, color="0.9", zorder=0, lw=0)
            for c in configs:
                r = s[s.config == c].set_index("window").reindex(wins)
                ax.plot(range(len(wins)), r[col], marker="o", ms=7 * H._lw(1.0), lw=H._lw(2.0),
                        color=styles.get(c, {}).get("color", "0.3"))
            H._style_panel(ax, cfg, f"{_letter(k)} start {_start_label(init)}", ylab if j == 0 else "",
                           zero=col == "ens_mean_error", dates=False, grid="y")
            ax.set_xticks(range(len(wins)), [str(w).replace("weeks", "wk").replace("week", "wk") for w in wins],
                          rotation=40, ha="right")
            k += 1
    handles = _config_handles(H, configs, styles) + [H._patch("0.9", "windows with event days")]
    H._shared_legend(fig, handles, title)
    return fig


def plot_event_probability(cfg, prob: pd.DataFrame, configs: list[str], styles: dict, *, title=None, figsize=None):
    """Grouped bars: the member fraction with the event (``p_event``) per start and configuration; the Brier score of
    each bar above it."""
    H = _hw_style()
    inits = sorted(prob.init.unique())
    fig, axes = H._panel_grid(1, 1, figsize=figsize, dates=False, aspect=0.4, panel_width=14.0)
    ax = axes[0, 0]
    width = 0.8 / len(configs)
    for k, c in enumerate(configs):
        r = prob[prob.config == c].set_index("init").reindex(inits)
        x = np.arange(len(inits)) + (k - (len(configs) - 1) / 2) * width
        fc, ec = H._box_colors(styles.get(c, {}).get("color", "0.3"))
        ax.bar(x, r.p_event, width * 0.9, color=fc, edgecolor=ec, lw=H._lw(1.4))
        for xi, (p, bs) in zip(x, zip(r.p_event, r.brier)):
            if np.isfinite(p):
                ax.text(xi, p + 0.02, f"{bs:.2f}", ha="center", va="bottom", fontsize=fs("cell"), rotation=90)
    ax.set_ylim(0, 1.18)
    H._style_panel(ax, cfg, "member fraction with the event (numbers: Brier score)", "fraction", dates=False,
                   grid="y", xlabel="start")
    ax.set_xticks(range(len(inits)), [_start_label(i) for i in inits])
    handles = [H._patch(H._box_colors(styles.get(c, {}).get("color", "0.3"))[0], config_label(c)) for c in configs]
    H._shared_legend(fig, handles, title)
    return fig


def plot_exceedance_probability(cfg, prob: xr.DataArray, obs_flag: xr.DataArray, configs: list[str], styles: dict,
                                window, *, days_before: int = 21, days_after: int = 10, title=None, figsize=None):
    """One panel per start: the daily fraction of members above the threshold (``prob``: config, init, time), the
    observed hot days (black ticks at the top), the observed event (grey) and its onset (dashed)."""
    H = _hw_style()
    inits = list(prob.init.values)
    w0, w1 = pd.Timestamp(window[0]), pd.Timestamp(window[1])
    x0, x1 = w0 - pd.Timedelta(days=days_before), w1 + pd.Timedelta(days=days_after)
    ncol = 2
    nrow = int(np.ceil(len(inits) / ncol))
    fig, axes = H._panel_grid(nrow, ncol, figsize=figsize, sharex=True, sharey=True, dates=False, aspect=0.42)
    for k, (ax, init) in enumerate(zip(axes.flat, inits)):
        ax.axvspan(w0 - pd.Timedelta(hours=12), w1 + pd.Timedelta(hours=12), color="0.9", zorder=0, lw=0)
        ax.axvline(w0, color="k", ls="--", lw=H._lw(1.2))
        for c in configs:
            p = prob.sel(config=c, init=init).sel(time=slice(x0, x1))
            ax.plot(pd.DatetimeIndex(p.time.values), p, color=styles.get(c, {}).get("color", "0.3"), lw=H._lw(2.0))
        of = obs_flag.sel(time=slice(x0, x1))
        hot = pd.DatetimeIndex(of.time.values)[of.values.astype(bool)]
        ax.plot(hot, np.full(len(hot), 1.04), "|", color="k", ms=12 * H._lw(1.0), mew=H._lw(2.4), clip_on=False)
        i0 = pd.Timestamp(init)
        ax.set_xlim(x0, x1)
        ax.set_ylim(0, 1.09)
        H._style_panel(ax, cfg, f"{_letter(k)} start {i0:%-d %b} (onset in {lead_label((w0 - i0).days + 1)})",
                       "member fraction" if k % ncol == 0 else "", dates=False)
        ax.xaxis.set_major_locator(mdates.WeekdayLocator(byweekday=mdates.MO))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%-d %b"))
    _hide_spare(axes, len(inits))
    handles = _config_handles(H, configs, styles)
    handles += [H._marker("|", "k", "ERA5 hot day", ms=12), H._patch("0.9", "observed event"),
                H._line("k", "observed onset", ls="--", lw=1.2)]
    H._shared_legend(fig, handles, title)
    return fig


def plot_onset_outcomes(cfg, members: pd.DataFrame, configs: list[str], styles: dict, *, tolerance_days: int,
                        title=None, figsize=None):
    """Per start and configuration: (a) member fraction with an event matching the observed one (black: the chance
    rate), (b) onset error of the matched members (median, 10-90 %, member dots), (c) early false events per member."""
    H = _hw_style()
    inits = sorted(members.init.unique())
    fig, axes = H._panel_grid(1, 3, figsize=figsize, sharex=False, dates=False, aspect=0.8, panel_width=6.0)
    axes = axes[0]
    width = 0.8 / max(len(configs), 1)
    for k, c in enumerate(configs):
        fc, ec = H._box_colors(styles.get(c, {}).get("color", "0.3"))
        col = styles.get(c, {}).get("color", "0.3")
        off = (k - (len(configs) - 1) / 2) * width
        for x, init in enumerate(inits):
            g = members[(members.config == c) & (members.init == init)]
            if g.empty:
                continue
            axes[0].bar(x + off, g.matched.mean(), width, color=fc, edgecolor=ec, lw=H._lw(1.2))
            axes[0].plot([x + off - width / 2, x + off + width / 2], [g.chance_match.mean()] * 2, color="k",
                         lw=H._lw(2.6))
            e = g.onset_error_days.dropna()
            if not e.empty:
                axes[1].plot(np.full(len(e), x + off), e, ".", color=col, alpha=0.35, ms=7 * H._lw(1.0))
                axes[1].errorbar(x + off, e.median(), yerr=[[e.median() - e.quantile(0.1)],
                                                            [e.quantile(0.9) - e.median()]],
                                 fmt="o", color=col, mec="k", ms=10 * H._lw(1.0), capsize=4 * H._lw(1.0),
                                 elinewidth=H._lw(2.0), capthick=H._lw(2.0), zorder=4)
            axes[2].bar(x + off, g.n_false_early_events.mean(), width, color=fc, edgecolor=ec, lw=H._lw(1.2))
    axes[0].set_ylim(0, 1)
    axes[1].axhspan(-tolerance_days, tolerance_days, color="0.93", zorder=0)
    titles = [(f"(a) matched event (±{tolerance_days} d)", "member fraction", False),
              ("(b) onset error of matched members", "days (member - ERA5)", True),
              ("(c) early false events", "events per member", False)]
    for ax, (t, y, z) in zip(axes, titles):
        H._style_panel(ax, cfg, t, y, zero=z, dates=False, grid="y", xlabel="start")
        ax.set_xticks(range(len(inits)), [_start_label(i) for i in inits])
    handles = [H._patch(H._box_colors(styles.get(c, {}).get("color", "0.3"))[0], config_label(c)) for c in configs]
    handles += [H._line("k", "chance rate", lw=2.6), H._patch("0.93", f"±{tolerance_days} d")]
    H._shared_legend(fig, handles, title)
    return fig


def plot_episode_structure(cfg, members: pd.DataFrame, configs: list[str], styles: dict, obs: dict, *,
                           title=None, figsize=None):
    """The two observed episodes verified separately and the break between them, per start and configuration:
    (a) member fraction with an event matching the first episode, (b) the same for the sustained episode (black: the
    chance rates), (c) member fraction with the two episodes as separate events (bars) and with one merged event,
    no interruption (black diamonds), (d) break days below the threshold per member (dashed: ERA5). ``obs``: the
    ERA5 onset diagnostics (``case.obs_onset``)."""
    H = _hw_style()
    inits = sorted(members.init.unique())
    fig, axes = H._panel_grid(1, 4, figsize=figsize, sharex=False, dates=False, aspect=0.8, panel_width=5.0)
    axes = axes[0]
    width = 0.8 / max(len(configs), 1)
    for k, c in enumerate(configs):
        fc, ec = H._box_colors(styles.get(c, {}).get("color", "0.3"))
        off = (k - (len(configs) - 1) / 2) * width
        for x, init in enumerate(inits):
            g = members[(members.config == c) & (members.init == init)]
            if g.empty:
                continue
            xx = x + off
            for ax, (m, ch) in zip(axes[:2], (("episode_matched", "episode_chance_match"), ("matched", "chance_match"))):
                ax.bar(xx, g[m].mean(), width, color=fc, edgecolor=ec, lw=H._lw(1.2))
                ax.plot([xx - width / 2, xx + width / 2], [g[ch].mean()] * 2, color="k", lw=H._lw(2.6))
            axes[2].bar(xx, g.separate_episodes.mean(), width, color=fc, edgecolor=ec, lw=H._lw(1.2))
            axes[2].plot(xx, g.merged_episodes.mean(), "D", color="k", ms=7 * H._lw(1.0))
            axes[3].bar(xx, g.break_below_days.mean(), width, color=fc, edgecolor=ec, lw=H._lw(1.2))
    for ax in axes[:3]:
        ax.set_ylim(0, 1)
    nb = obs.get("break_below_days", np.nan)
    if np.isfinite(nb):
        axes[3].axhline(nb, color="k", ls="--", lw=H._lw(2.0))
        axes[3].set_ylim(0, max(nb, 1) * 1.15)
    titles = [("(a) first episode matched", "member fraction"), ("(b) sustained episode matched", "member fraction"),
              ("(c) two separate episodes", "member fraction"), ("(d) break days below the threshold", "days per member")]
    for ax, (t, y) in zip(axes, titles):
        H._style_panel(ax, cfg, t, y, dates=False, grid="y", xlabel="start")
        ax.set_xticks(range(len(inits)), [_start_label(i) for i in inits])
    handles = [H._patch(H._box_colors(styles.get(c, {}).get("color", "0.3"))[0], config_label(c)) for c in configs]
    handles += [H._line("k", "chance rate", lw=2.6), H._marker("D", "k", "one merged event (no interruption)"),
                H._line("k", "ERA5", lw=2.0, ls="--")]
    H._shared_legend(fig, handles, title)
    return fig


def plot_contrasts(cfg, table: pd.DataFrame, metrics: list[str], *, units: dict | None = None, title=None,
                   figsize=None):
    """One panel per metric: each contrast a - b (y) and start (marker), the difference with its bootstrap interval;
    dashed lines where the reference b changes."""
    H = _hw_style()
    contrasts = list(dict.fromkeys(table.contrast))
    inits = sorted(table.init.unique())
    markers = dict(zip(inits, START_MARKERS))
    ncol = min(2, len(metrics))
    nrow = int(np.ceil(len(metrics) / ncol))
    fig, axes = H._panel_grid(nrow, ncol, figsize=figsize, sharex=False, sharey=True, dates=False,
                              aspect=max(0.5, 0.075 * len(contrasts)), panel_width=6.5)
    for k, (ax, m) in enumerate(zip(axes.flat, metrics)):
        for y, con in enumerate(contrasts):
            for j, init in enumerate(inits):
                r = table[(table.contrast == con) & (table.init == init) & (table.metric == m)]
                if r.empty:
                    continue
                yy = y + (j - (len(inits) - 1) / 2) * 0.17
                d, lo, hi = r["diff"].iloc[0], r.lo.iloc[0], r.hi.iloc[0]
                sig = lo > 0 or hi < 0
                ax.errorbar(d, yy, xerr=[[d - lo], [hi - d]], fmt=markers[init], color="#1f6fbf",
                            mfc="#1f6fbf" if sig else "white", ms=8 * H._lw(1.0), elinewidth=H._lw(1.6),
                            capsize=3 * H._lw(1.0), mew=H._lw(1.6), zorder=3)
        ax.axvline(0, color="k", lw=H._lw(1.0))
        for y in range(1, len(contrasts)):
            if str(contrasts[y]).split(" - ")[-1] != str(contrasts[y - 1]).split(" - ")[-1]:
                ax.axhline(y - 0.5, color="0.5", lw=H._lw(0.9), ls="--")
        H._style_panel(ax, cfg, f"{_letter(k)} {_metric_title(m, units)}", "", dates=False, grid="x")
    axes[0, 0].set_yticks(range(len(contrasts)), [relabel(str(c)) for c in contrasts])
    axes[0, 0].set_ylim(len(contrasts) - 0.5, -0.5)
    _hide_spare(axes, len(metrics))
    handles = [H._marker(markers[i], "#1f6fbf", f"start {_start_label(i)}") for i in inits]
    handles += [H._marker("o", "#1f6fbf", "90 % interval excludes 0 (filled)"),
                H._marker("o", "#1f6fbf", "includes 0 (open)", mfc="white")]
    H._shared_legend(fig, handles, title)
    return fig


def plot_metrics(cfg, table: pd.DataFrame, obs_metrics: dict, metrics: list[str], configs: list[str], styles: dict,
                 flagged=(), *, units: dict | None = None, title=None, figsize=None):
    """Member values of each metric pooled over the starts (one marker per start), the median of all members (bar)
    and ERA5's value (black line)."""
    H = _hw_style()
    inits = sorted(table.init.unique())
    markers = dict(zip(inits, START_MARKERS))
    ncol = min(3, len(metrics))
    nrow = int(np.ceil(len(metrics) / ncol))
    fig, axes = H._panel_grid(nrow, ncol, figsize=figsize, sharex=True, dates=False, aspect=0.6, panel_width=6.0)
    for k, (ax, m) in enumerate(zip(axes.flat, metrics)):
        for x, c in enumerate(configs):
            col = styles.get(c, {}).get("color", "0.3")
            for j, init in enumerate(inits):
                v = table[(table.config == c) & (table.init == init)][m].values
                ax.scatter(np.full(v.size, x + (j - (len(inits) - 1) / 2) * 0.13), v, s=22 * H._lw(1.0), color=col,
                           marker=markers[init], alpha=0.5, lw=0)
            ax.hlines(table[table.config == c][m].median(), x - 0.34, x + 0.34, color=col, lw=H._lw(3.0), zorder=4)
        if m in obs_metrics and np.isfinite(obs_metrics[m]):
            ax.axhline(obs_metrics[m], color="k", lw=H._lw(2.0))
        H._style_panel(ax, cfg, f"{_letter(k)} {_metric_title(m, units)}", "", dates=False, grid="y")
        ax.set_xticks(range(len(configs)), [config_label(c) + ("*" if c in flagged else "") for c in configs],
                      rotation=35, ha="right")
    _hide_spare(axes, len(metrics))
    for k in range(len(metrics)):
        if k + ncol >= len(metrics):
            axes.flat[k].tick_params(labelbottom=True)
    handles = [H._marker(markers[i], "0.4", f"start {_start_label(i)}") for i in inits]
    handles += [H._line("0.4", "median of all members", lw=3.0), H._line("k", "ERA5 / GPCP", lw=2.0)]
    H._shared_legend(fig, handles, title)
    return fig


def _map_panel(ax, f, region, vmax, *, cmap="RdBu_r"):
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
    im = ax.pcolormesh(f.lon, f.lat, f, transform=ccrs.PlateCarree(), cmap=cmap, vmin=-vmax, vmax=vmax,
                       shading="auto", rasterized=True)
    ax.coastlines(lw=0.6)
    ax.add_feature(cfeature.STATES, lw=0.35, edgecolor="0.5")
    (a0, a1), (o0, o1) = region["lat"], region["lon"]
    ax.plot([o0, o1, o1, o0, o0], [a0, a0, a1, a1, a0], color="k", lw=1.4, transform=ccrs.PlateCarree())
    ax.set_extent([float(f.lon.min()), float(f.lon.max()), float(f.lat.min()), float(f.lat.max())], ccrs.PlateCarree())
    return im


def _map_grid(nrow, ncol, figsize, panel=(5.2, 3.3)):
    import cartopy.crs as ccrs
    from util.heatwave_history import _host_subplots
    proj = ccrs.LambertConformal(central_longitude=-97, standard_parallels=(33, 45))
    hosted = _host_subplots(nrow, ncol, subplot_kw=dict(projection=proj))   # a block of a composed figure
    if hosted:
        return hosted
    fig, axes = plt.subplots(nrow, ncol, figsize=figsize or (panel[0] * ncol + 0.8, panel[1] * nrow + 1.6),
                             subplot_kw=dict(projection=proj), squeeze=False, layout="constrained")
    return fig, axes


def plot_maps(cfg, obs_map: xr.DataArray, model_maps: dict, region: dict, flagged=(), *, vmax: float = 6.0,
              units: str = "K", title=None, figsize=None):
    """Event-window mean anomaly: ERA5 and each configuration's ensemble mean; the region boxed."""
    names = ["ERA5", *model_maps]
    fields = [obs_map, *model_maps.values()]
    ncol = 3
    nrow = int(np.ceil(len(names) / ncol))
    fig, axes = _map_grid(nrow, ncol, figsize)
    im = None
    for k, (ax, n, f) in enumerate(zip(axes.flat, names, fields)):
        im = _map_panel(ax, f, region, vmax)
        ax.set_title(f"{_letter(k)} " + (n if n == "ERA5" else config_label(n) + (" (IC defect)" if n in flagged else "")),
                     loc="left", fontsize=fs("title"))
    _hide_spare(axes, len(names))
    cb = fig.colorbar(im, ax=axes.ravel().tolist(), orientation="horizontal", shrink=0.5, extend="both")
    cb.set_label(f"anomaly ({units})", fontsize=fs("label"))
    if title:
        fig.suptitle(title, fontsize=fs("suptitle"))
    return fig


def plot_maps_by_start(cfg, obs_map: xr.DataArray, maps: dict, region: dict, *, vmax: float = 6.0, units: str = "K",
                       title=None, figsize=None):
    """Rows: starts; columns: ERA5 (first row only) and each configuration's ensemble-mean map
    (``maps[init][config]``); the region boxed."""
    inits = list(maps)
    configs = list(maps[inits[0]])
    ncol = len(configs) + 1
    fig, axes = _map_grid(len(inits), ncol, figsize, panel=(4.4, 2.9))
    im, k = None, 0
    for i, init in enumerate(inits):
        for j, (n, f) in enumerate([("ERA5", obs_map if i == 0 else None), *maps[init].items()]):
            ax = axes[i, j]
            if f is None:
                ax.set_visible(False)
                continue
            im = _map_panel(ax, f, region, vmax)
            ax.set_title(f"{_letter(k)} " + (n if n == "ERA5" else f"{config_label(n)}, {_start_label(init)}"),
                         loc="left", fontsize=fs("legend"))
            k += 1
    cb = fig.colorbar(im, ax=axes.ravel().tolist(), orientation="horizontal", shrink=0.45, extend="both")
    cb.set_label(f"{_hw_style().temperature_name(cfg)} anomaly ({units})", fontsize=fs("label"))
    if title:
        fig.suptitle(title, fontsize=fs("suptitle"))
    return fig


def plot_threshold_sensitivity(cfg, p_event: pd.DataFrame, configs: list[str], inits, *, title=None, figsize=None):
    """Event probability per start for every threshold choice (``p_event``: index (reference, threshold), columns
    (config, init)): one row per anomaly reference, one column per configuration; ERA5 thresholds coloured by choice,
    the coupled model's own threshold height in black."""
    H = _hw_style()
    refs = list(dict.fromkeys(p_event.index.get_level_values("reference")))
    labels = list(dict.fromkeys(p_event.index.get_level_values("threshold")))
    era5 = [lab for lab in labels if not lab.startswith("model")]
    colors = dict(zip(era5, plt.cm.viridis(np.linspace(0, 0.85, max(len(era5), 1)))))
    fig, axes = H._panel_grid(len(refs), len(configs), figsize=figsize, sharex=True, sharey=True, dates=False,
                              aspect=0.8, panel_width=4.4)
    k = 0
    for r, ref in enumerate(refs):
        for j, c in enumerate(configs):
            ax = axes[r, j]
            for lab, row in p_event.loc[ref][c].iterrows():
                model = lab.startswith("model")
                ax.plot(range(len(row)), row.values, marker="s" if model else "o", color="k" if model else colors[lab],
                        lw=H._lw(2.6 if model else 1.6), ms=(8 if model else 6) * H._lw(1.0), zorder=4 if model else 3)
            H._style_panel(ax, cfg, f"{_letter(k)} {config_label(c)}, {ref}", "event probability" if j == 0 else "",
                           dates=False, grid="y", xlabel="start" if r == len(refs) - 1 else "")
            ax.set_xticks(range(len(inits)), [_start_label(i) for i in inits], rotation=30, ha="right")
            ax.set_ylim(-0.05, 1.05)
            k += 1
    handles = [H._line(colors[lab], f"ERA5 threshold {lab}", marker="o", lw=1.6) for lab in era5]
    handles += [H._line("k", "coupled model's own threshold height", marker="s", lw=2.6)]
    H._shared_legend(fig, handles, title)
    return fig


# --------------------------------------------------------------------------
# Antecedent precipitation and root-zone soil water of the target year (notebook 01)
# --------------------------------------------------------------------------
ANTECEDENT_GPCP = "GPCPv3.3/1x1/daily/PRECT.daily.{year}.nc"      # mm/day, relative to the observation root
ANTECEDENT_ERA5LAND = "ERA5_LND/1x1/monthly/{var}_*.nc"           # monthly volumetric soil water, m3 m-3
ROOT_ZONE_LAYERS = {"swvl1": 0.07, "swvl2": 0.21, "swvl3": 0.72}   # ERA5-Land layer thicknesses (m), 0-100 cm


def antecedent_conditions(observation_root, land_support_dir, region: dict, periods: dict, *, years=(1998, 2025),
                          clim_years=(2001, 2014), exclude_years=(2012,), target: int = 2012,
                          months=(3, 4, 5, 6, 7)) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Precipitation and root-zone soil water over ``region`` (land, area-weighted) before the target year's onset.

    ``precip``: for each of ``periods`` ({name: (MM-DD, MM-DD)}, the same calendar window in every year) the GPCP V3.3
    daily total of the target year, its climatology (``clim_years`` without ``exclude_years``), anomaly, percent of
    normal, standardized anomaly and rank (1 = driest of ``years``). ``soil``: ERA5-Land root-zone (0-100 cm) water
    of each of ``months`` (kg m-2, layers 1-3 weighted by thickness) with the same statistics. GPCP measures the
    precipitation deficit; the soil-water state is ERA5-Land's (a land model forced by ERA5), not an observation."""
    from pathlib import Path
    from util.fcst_init_data import region_masks
    root = Path(observation_root)
    base = [y for y in range(clim_years[0], clim_years[1] + 1) if y not in exclude_years]
    yrs = range(years[0], years[1] + 1)

    def weights(ds):
        return region_weights(region_masks([region], ds.lat.values, ds.lon.values,
                                           land_support_dir=land_support_dir).isel(region=0, drop=True))

    def stats(s: pd.Series) -> dict:
        clim, sd = s[base].mean(), s[base].std()
        return dict(value=s[target], climatology=clim, anomaly=s[target] - clim, pct_normal=100 * s[target] / clim,
                    z=(s[target] - clim) / sd, rank_driest=int((s <= s[target]).sum()), n_years=int(s.notna().sum()))

    w, parts = None, []
    for y in yrs:
        with xr.open_dataset(root / ANTECEDENT_GPCP.format(year=y)) as ds:
            w = weights(ds) if w is None else w
            parts.append(region_mean(ds["PRECT"], w).load().to_series())
    pr = pd.concat(parts)
    pr.index = pd.DatetimeIndex(pr.index)
    precip = pd.DataFrame([dict(period=n, start=a, end=b, **stats(pd.Series(
        {y: pr.loc[f"{y}-{a}":f"{y}-{b}"].sum() for y in yrs}))) for n, (a, b) in periods.items()])
    layers = {}
    for v, dz in ROOT_ZONE_LAYERS.items():
        f = sorted(root.glob(ANTECEDENT_ERA5LAND.format(var=v)))[0]
        with xr.open_dataset(f) as ds:
            layers[v] = region_mean(ds[v], weights(ds)).load().to_series() * dz * 1000.0
    rz = pd.DataFrame(layers).sum(axis=1)
    rz.index = pd.DatetimeIndex(rz.index)
    rows = []
    for m in months:
        s = rz[rz.index.month == m]
        s.index = s.index.year
        rows.append(dict(month=m, **stats(s.loc[years[0]:years[1]])))
    return precip, pd.DataFrame(rows)


__all__ = ["to_box", "region_weights", "region_mean", "calendar", "coverage_table", "model_box", "observed_box",
           "climatologies", "percentile_threshold", "runs", "observed_events", "heat_metrics", "crps_ensemble",
           "lead_window_scores", "bootstrap_contrast", "plot_coverage", "plot_series", "plot_metrics", "plot_by_start",
           "plot_lead_scores", "plot_event_probability", "plot_contrasts", "plot_threshold_sensitivity", "plot_maps",
           "plot_maps_by_start", "antecedent_conditions"]
