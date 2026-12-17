"""ENSO event catalogue: phases, episodes, multi-year events, phase at issuance and sustained termination.

Definitions (docs/decisions.md, "Event catalogue"; configs/catalogue.yaml), applied identically to observations and
to each forecast member:

* seasons: centred 3-month running mean of the monthly anomaly (the season of month t covers t-1, t, t+1);
* phase: +1 (El Nino) if the seasonal value >= +threshold, -1 (La Nina) if <= -threshold, else 0;
* episode: at least ``min_seasons`` consecutive seasons in the same non-zero phase;
* multi-year event: same-sign episodes separated by at most ``merge_gap`` seasons;
* phase at issuance of a start in month m: the phase of the season centred two months before m (the last season
  complete before the start); established when that season and the ``established_seasons`` seasons before it share
  the same non-zero phase;
* sustained termination, for a phase sign s: the first season t with s * value < threshold for ``sustain`` consecutive
  seasons (a reversal also qualifies); censored when no such run fits inside the available seasons.

Series are pandas Series indexed by pandas monthly Periods; forecast trajectories are arrays by lead.
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def monthly_anomaly(series, base=(1981, 2010)):
    """Anomaly from the monthly climatology of the base years (inclusive)."""
    yr = series.index.year
    clim = series[(yr >= base[0]) & (yr <= base[1])].groupby(series[(yr >= base[0]) & (yr <= base[1])].index.month).mean()
    return series - clim.reindex(series.index.month).to_numpy()


def relative_index(n34_anom, tropics_anom, base=(1981, 2010)):
    """Relative Nino3.4: anomaly minus the tropical-mean anomaly, rescaled to the standard deviation of the Nino3.4
    anomaly over the base years (as the CPC RONI; the scaling is computed on monthly values)."""
    rel = n34_anom - tropics_anom
    yr = n34_anom.index.year
    sel = (yr >= base[0]) & (yr <= base[1])
    return rel * (n34_anom[sel].std() / rel[sel].std())


def seasonal(series):
    """Centred 3-month running mean; NaN where a neighbour is missing."""
    return series.rolling(3, center=True, min_periods=3).mean()


def phase(values, threshold=0.5):
    v = np.asarray(values, dtype=float)
    out = np.where(v >= threshold, 1, np.where(v <= -threshold, -1, 0))
    return np.where(np.isnan(v), 0, out)


def episodes(seasons, threshold=0.5, min_seasons=5):
    """Episodes of a seasonal series: one row per run of >= min_seasons seasons in the same phase."""
    ph = phase(seasons.to_numpy(), threshold)
    rows, i, n = [], 0, len(ph)
    while i < n:
        if ph[i] == 0:
            i += 1
            continue
        j = i
        while j + 1 < n and ph[j + 1] == ph[i]:
            j += 1
        if j - i + 1 >= min_seasons:
            seg = seasons.iloc[i:j + 1]
            k = int(np.argmax(np.abs(seg.to_numpy())))
            rows.append({"phase": "El Nino" if ph[i] > 0 else "La Nina", "sign": int(ph[i]),
                         "onset": seasons.index[i], "end": seasons.index[j], "seasons": j - i + 1,
                         "peak": seasons.index[i + k], "peak_value": float(seg.iloc[k]),
                         "truncated": bool(i == 0 or j == n - 1 or np.isnan(seasons.iloc[min(j + 1, n - 1)]))})
        i = j + 1
    return pd.DataFrame(rows, columns=["phase", "sign", "onset", "end", "seasons", "peak", "peak_value", "truncated"])


def multiyear_events(eps, merge_gap=2):
    """Group same-sign episodes separated by at most merge_gap seasons into events (event id per episode)."""
    eps = eps.sort_values("onset").reset_index(drop=True).copy()
    ev, cur = [], -1
    for k, r in eps.iterrows():
        if k > 0 and r.sign == eps.sign[k - 1] and (r.onset - eps.end[k - 1]).n - 1 <= merge_gap:
            ev.append(cur)
        else:
            cur += 1
            ev.append(cur)
    eps["event"] = ev
    g = eps.groupby("event")
    events = pd.DataFrame({"phase": g.phase.first(), "onset": g.onset.min(), "end": g.end.max(),
                           "episodes": g.size(), "peak_value": g.peak_value.apply(lambda x: x.iloc[np.argmax(np.abs(x.to_numpy()))])})
    events["months"] = [(e - o).n + 1 for o, e in zip(events.onset, events.end)]
    # multi-year: the event spans the January-centred (DJF) season of two or more winters
    events["winters"] = [sum(1 for y in range(o.year, e.year + 1) if o <= pd.Period(f"{y}-01", "M") <= e)
                         for o, e in zip(events.onset, events.end)]
    events["multi_year"] = events.winters >= 2
    return eps, events.reset_index()


def issuance_phase(seasons, year, month, threshold=0.5, established_seasons=3):
    """(phase, value, established) at a start: the season centred two months before the start month."""
    p0 = pd.Period(f"{year}-{month:02d}", "M") - 2
    vals = [seasons.get(p0 - k, np.nan) for k in range(established_seasons + 1)]
    ph = phase(vals, threshold)
    est = bool(ph[0] != 0 and np.all(ph == ph[0]) and not np.isnan(vals).any())
    return int(ph[0]), float(vals[0]), est


def termination(values, sign, threshold=0.5, sustain=3, first=0):
    """Index of the first season (>= first) that starts ``sustain`` consecutive seasons with sign*value < threshold.

    ``values`` are seasons in order (NaN allowed at the ends). Returns (index, censored): index is None and censored is
    True when no such run fits inside the non-NaN seasons.
    """
    v = np.asarray(values, dtype=float)
    below = (sign * v < threshold) & ~np.isnan(v)
    for t in range(first, len(v) - sustain + 1):
        if below[t:t + sustain].all():
            return t, False
    return None, True


def forecast_seasons(traj):
    """Centred 3-month means of a forecast trajectory by lead (lead 0 = start month). Element L is the season centred
    on lead L; leads 0 and the last are NaN (no neighbour inside the forecast)."""
    x = np.asarray(traj, dtype=float)
    out = np.full_like(x, np.nan)
    out[1:-1] = (x[:-2] + x[1:-1] + x[2:]) / 3.0
    return out
