"""Synthetic tests of util/enso_catalogue.py (event catalogue definitions)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from util import enso_catalogue as ec  # noqa: E402


def series(vals, start="2000-01"):
    return pd.Series(np.asarray(vals, float), index=pd.period_range(start, periods=len(vals), freq="M"))


def test_anomaly_removes_base_climatology():
    idx = pd.period_range("1981-01", "2010-12", freq="M")
    s = pd.Series(np.tile(np.arange(12.0), 30), index=idx)
    assert np.allclose(ec.monthly_anomaly(s, (1981, 2010)), 0.0)


def test_seasonal_is_centred():
    s = ec.seasonal(series([0, 3, 6, 9]))
    assert np.isnan(s.iloc[0]) and s.iloc[1] == 3 and s.iloc[2] == 6 and np.isnan(s.iloc[3])


def test_phase_thresholds_inclusive():
    assert list(ec.phase([0.5, 0.49, -0.5, -0.49, np.nan])) == [1, 0, -1, 0, 0]


def test_episode_needs_min_seasons():
    s = series([0] * 3 + [1] * 4 + [0] * 3 + [-1] * 5 + [0] * 3)
    e = ec.episodes(s, 0.5, 5)
    assert len(e) == 1 and e.phase[0] == "La Nina" and e.seasons[0] == 5
    assert str(e.onset[0]) == "2000-11" and str(e.end[0]) == "2001-03"


def test_peak_and_truncation():
    s = series([1, 2, 3, 2, 1, 0, 0])
    e = ec.episodes(s, 0.5, 5)
    assert e.peak_value[0] == 3 and bool(e.truncated[0])      # starts at the first value


def test_multiyear_merge_gap():
    s = series([0] + [-1] * 6 + [0, 0] + [-1] * 6 + [0] * 4 + [-1] * 5 + [0])
    e, ev = ec.multiyear_events(ec.episodes(s, 0.5, 5), merge_gap=2)
    assert list(e.event) == [0, 0, 1]                           # gap 2 merges, gap 4 does not
    assert ev.episodes.tolist() == [2, 1]


def test_issuance_phase_and_established():
    # season centred two months before a May start is March
    vals = {"2000-12": 1.0, "2001-01": 1.0, "2001-02": 0.2, "2001-03": 1.0}
    s = pd.Series({pd.Period(k, "M"): v for k, v in vals.items()})
    ph, v, est = ec.issuance_phase(s, 2001, 5, 0.5, 3)
    assert ph == 1 and v == 1.0 and not est                      # February breaks the run
    ph, v, est = ec.issuance_phase(s, 2001, 5, 0.5, 0)
    assert est


def test_termination_sustained_and_censored():
    v = [np.nan, 1.0, 0.2, 0.8, 0.3, 0.1, -0.9, 0.0, np.nan]
    t, c = ec.termination(v, 1, 0.5, 3, first=1)
    assert t == 4 and not c                                      # 0.2 at 2 is not sustained
    t, c = ec.termination([np.nan, 1, 1, 0.2, 0.1, np.nan], 1, 0.5, 3, first=1)
    assert t is None and c                                       # the run does not fit
    t, _ = ec.termination([np.nan, -1, -0.2, -0.1, 0.0], -1, 0.5, 3, first=1)
    assert t == 2                                                # works for La Nina


def test_forecast_seasons():
    f = ec.forecast_seasons([0, 3, 6, 9, 12])
    assert np.isnan(f[0]) and np.isnan(f[-1]) and list(f[1:4]) == [3, 6, 9]


def test_relative_index_scaling():
    rng = np.random.default_rng(0)
    idx = pd.period_range("1981-01", "2010-12", freq="M")
    n = pd.Series(rng.normal(0, 1, len(idx)), index=idx)
    t = pd.Series(rng.normal(0, 0.3, len(idx)), index=idx)
    r = ec.relative_index(n, t, (1981, 2010))
    assert np.isclose(r.std(), n.std())
