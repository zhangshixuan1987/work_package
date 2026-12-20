"""Tests of the local (grid-point) heat waves (``util.heatwave_local``).

Run from ``e3sm_dart_analysis/diagnostic``: ``python -m pytest tests``."""
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from util import heatwave_local as L                                                # noqa: E402
from util.heatwave_case import series_events                                       # noqa: E402

K, K_LO, K_HI = 3, 31, 91


def cfg(**kw):
    return SimpleNamespace(min_event_days=K, search_window=("06-01", "07-31"), init_month=5, n_days=92,
                           local_lag_window=15, **kw)


def regional_stats(a, t):
    """The regional rules (``heatwave_history.event_metrics`` / ``heatwave_aspects``) on one series."""
    days = pd.date_range("2001-05-01", periods=a.size)
    ev = [e for e in series_events(a, days, t, K) if K_LO <= (e["onset"] - days[0]).days <= K_HI]
    if not ev:
        return dict(HWN=0, HWF=0, HWD=0)
    seg = [(int((e["onset"] - days[0]).days), e["days"]) for e in ev]
    means = [a[k:k + d].mean() for k, d in seg]
    hot = int(np.argmax(means))
    return dict(HWN=len(ev), HWF=sum(d for _, d in seg), HWD=max(d for _, d in seg), HWM=np.mean(means),
                HWA=a[seg[hot][0]:seg[hot][0] + seg[hot][1]].max(),
                exceedance=sum((a[k:k + d] - t[k:k + d]).sum() for k, d in seg))


def test_detect_matches_regional_rules():
    rng = np.random.default_rng(1)
    a = rng.normal(0, 1, (400, 92)).cumsum(1) * 0.3
    t = np.full((400, 92), 0.8) + rng.normal(0, 0.1, 92)
    a[5, :10] = np.nan
    r = L.detect(a, t, K, K_LO, K_HI)
    assert (r["HWN"] > 1).any() and (r["HWN"] == 0).any()
    for n in range(a.shape[0]):
        ref = regional_stats(a[n], t[n])
        for s, v in ref.items():
            assert r[s][n] == pytest.approx(v), (n, s)
        if ref["HWN"] == 0:
            assert np.isnan(r["HWM"][n]) and np.isnan(r["HWA"][n]) and np.isnan(r["exceedance"][n])


def test_detect_onset_window_and_state():
    a = np.zeros((1, 92))
    t = np.full((1, 92), 0.5)
    a[0, 28:34] = 1.0          # onset 29 May: outside the window, kept as state 2
    a[0, 40:42] = 1.0          # 2 days: no event
    a[0, 89:92] = 2.0          # onset 29 Jul, runs to the last day: in the window
    r = L.detect(a, t, K, K_LO, K_HI)
    assert r["HWN"][0] == 1 and r["HWF"][0] == 3 and r["HWA"][0] == 2.0
    assert set(np.unique(r["state"][0, 28:34])) == {2}
    assert not r["state"][0, 40:42].any()
    assert set(np.unique(r["state"][0, 89:92])) == {1}
    assert list(np.nonzero(r["onset"][0])[0]) == [28, 89]
    a[0, 31] = 0.0             # runs 29-31 May (onset outside) and 2-3 Jun (too short)
    r = L.detect(a, t, K, K_LO, K_HI)
    assert r["HWN"][0] == 1 and list(np.nonzero(r["onset"][0])[0]) == [28, 89]


def _local(onset_days, state_days, nd=92, nc=2):
    st = np.zeros((1, 1, nd, nc), "int8")
    on = np.zeros((1, 1, nd, nc), "int8")
    for c, ks in onset_days.items():
        on[0, 0, ks, c] = 1
    for c, ks in state_days.items():
        st[0, 0, ks, c] = 1
    return xr.Dataset({"state": (("year", "member", "day", "cell"), st), "onset": (("year", "member", "day", "cell"), on),
                       "valid": (("year", "member"), np.ones((1, 1), "int8"))},
                      coords=dict(year=[2012], member=[-1], day=np.arange(1, nd + 1), cell=np.arange(nc)))


def test_onset_lags_nearest_earlier_on_ties_and_window():
    loc = {"ERA5": _local({0: [44, 56], 1: [10]}, {0: list(range(50, 53))})}
    ev = pd.DataFrame(dict(group=["ERA5"], threshold=["observed"], year=[2012], member=[-1], onset_index=[50], days=[4]))
    out = L.onset_lags(cfg(), loc, ev)
    assert out.lag.values[0, 0] == -6           # 44 and 56 equally near: the earlier
    assert np.isnan(out.lag.values[0, 1])       # 40 days away: outside +- 15
    assert out.participation.values[0, 0] == pytest.approx(0.75)


def test_coverage_uses_central_weights_only():
    loc = {"ERA5": _local({1: [40]}, {0: [40], 1: [40, 41], 2: [40]}, nc=3)}
    ref = xr.Dataset({"cell_weight": ("cell", np.array([1.0, 3.0, 0.0]))})
    cov = L.coverage_table(cfg(), loc, ref).set_index("day")
    assert cov.coverage[41] == pytest.approx(1.0) and cov.coverage[42] == pytest.approx(0.75)
    assert cov.onset_coverage[41] == pytest.approx(0.75) and cov.coverage[1] == 0


def test_soil_common_sample_excludes_missing_years():
    """The common sample drops years missing in any group from both the events and the LOYO climatology; the full
    sample keeps every year with data and never fills the gaps."""
    from util import heatwave_history as HH
    ny, nm, nd = 4, 2, 92
    c = SimpleNamespace(years=(2000, 2003), sources=("A", "B"), composite_lags=(-3, 3), half_window=0, n_days=nd,
                        n_boot=20)
    era = np.zeros((ny, nd))
    a = np.zeros((ny, nm, nd))
    b = np.zeros((ny, nm, nd))
    b[1] = np.nan                       # source B misses 2001 (all members)
    a[1] = 100.0                        # A's 2001 would shift A's common-sample climatology if it were kept
    series = {g: {v: x.copy() for v in HH.SOIL_VARS} for g, x in (("ERA5", era), ("A", a), ("B", b))}
    np.testing.assert_array_equal(HH.soil_common_years(c, series), [2000, 2002, 2003])
    ev = pd.DataFrame(dict(group=["ERA5", "A", "A", "B"], threshold=["observed", "model", "model", "model"],
                           year=[2001, 2001, 2002, 2002], member=[-1, 0, 1, 0], onset_index=[40, 40, 40, 40]))
    ds, tab = HH.soil_composites(c, ev, series)
    n = ds.n_events.sel(variable="ROOTSM").to_pandas()
    assert n.loc["full"].tolist() == [1, 2, 1] and n.loc["common"].tolist() == [0, 1, 1]
    t = tab[(tab.variable == "ROOTSM") & (tab.group == "A") & (tab.year == 2002)].set_index("sample")
    assert t.loc["common", "pre_anomaly"] == 0.0                        # 2001 excluded from A's climatology
    assert t.loc["full", "pre_anomaly"] == pytest.approx(-100.0 / 3)    # 2001 kept in the full sample
    assert t.loc["common", "pool_size"] == 2 * nm                       # other common years, all members


def test_onset_forecast_status_and_calendar_chance():
    """Members are matched (onset within +-W), mistimed (onset in Jun-Jul but not within +-W) or no event; the
    chance is the share of other-year member series of the source with an onset in the same dates +-W."""
    from util import heatwave_history as HH
    nd = 92
    c = SimpleNamespace(years=(2000, 2001), search_window=("06-01", "07-31"), init_month=5, n_days=nd,
                        min_event_days=3, onset_windows=(3, 7))
    a = np.zeros((2, 3, nd))
    for j, k in ((0, 45), (1, 60)):             # 2000: member 0 onset at 45, member 1 at 60, member 2 none
        a[0, j, k:k + 3] = 2.0
    a[1, 0, 46:49] = 2.0                         # 2001: member 0 onset at 46 (the chance pool of 2000)
    an = {"S": {"TREFHT": a}, ("S", "thr_model"): np.ones((2, nd))}
    ev = pd.DataFrame(dict(group=["ERA5"], year=[2000], onset=["06-11"], onset_index=[41], days=[5]))
    of = HH.onset_forecast(c, {"S": None}, ev, an).set_index(["window", "member"])
    assert of.loc[(3, 0), "status"] == "mistimed" and of.loc[(7, 0), "status"] == "matched"
    assert of.loc[(7, 1), "status"] == "mistimed" and of.loc[(7, 2), "status"] == "no event"
    assert of.loc[(7, 0), "onset_error"] == 4 and np.isnan(of.loc[(7, 2), "onset_error"])
    assert of.loc[(3, 0), "chance"] == 0.0 and of.loc[(7, 0), "chance"] == pytest.approx(1 / 3)
