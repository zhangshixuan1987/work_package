"""Tests of util/enso_cv.py (synthetic data).  Run from diagnostic/: python -m pytest tests/enso_study -q"""

import sys
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from util import enso_cv as cv  # noqa: E402

YEARS = list(range(1980, 2019))
CASES = cv.cases_table(["FOSIR", "Reanalysis"], [5, 11], YEARS)


@pytest.fixture(scope="module")
def primary():
    return cv.fold_membership(CASES, exclude_radius=1, purge_target_overlap=True)


@pytest.fixture(scope="module")
def loyo():
    return cv.fold_membership(CASES, exclude_radius=0, purge_target_overlap=False)


def roles(table, fold, strategy="FOSIR"):
    g = table[(table.fold_year == fold) & (table.strategy == strategy)]
    return {(r.init_year, r.init_month): r.role for r in g.itertuples()}


def test_target_interval_24_months():
    a, b = cv.target_interval(1997, 5, 0, 23)
    assert (a // 12, a % 12 + 1) == (1997, 5) and (b // 12, b % 12 + 1) == (1999, 4)


def test_interior_fold(primary):
    r = roles(primary, 1999)
    assert r[(1999, 5)] == r[(1999, 11)] == "verify"
    for y in (1998, 2000):
        assert r[(y, 5)] == r[(y, 11)] == "excluded"
    # held-out targets: May 1999 - Oct 2001. Nov 1997 (Nov 1997 - Oct 1999) and May 2001
    # (May 2001 - Apr 2003) overlap them; May 1997 (to Apr 1999) and Nov 2001 (from Nov 2001) do not.
    assert r[(1997, 11)] == "excluded" and r[(2001, 5)] == "excluded"
    assert r[(1997, 5)] == "train" and r[(2001, 11)] == "train"
    assert r[(1996, 11)] == r[(2002, 5)] == "train"


def test_boundary_folds_do_not_wrap(primary):
    r = roles(primary, 1980)
    assert r[(1981, 5)] == r[(1981, 11)] == "excluded"
    assert r[(1982, 5)] == "excluded"          # target overlap with Nov 1980 (Nov 1980 - Oct 1982)
    assert r[(1982, 11)] == "train"
    assert r[(2018, 5)] == r[(2018, 11)] == "train"   # no wrap
    r = roles(primary, 2018)
    assert r[(2017, 5)] == r[(2017, 11)] == "excluded"
    assert r[(2016, 11)] == "excluded" and r[(2016, 5)] == "train"
    assert r[(1980, 5)] == "train"


def test_strategies_and_months_grouped(primary):
    f = primary[primary.fold_year == 2005]
    for (s, m), g in f.groupby(["strategy", "init_month"]):
        assert g[g.init_year == 2005].role.item() == "verify"
    # Same roles for both strategies
    assert roles(primary, 2005, "FOSIR") == roles(primary, 2005, "Reanalysis")


def test_membership_checks_pass(primary, loyo):
    assert cv.check_membership(primary, CASES) == []
    assert cv.check_membership(loyo, CASES, exclude_radius=0, purge=False) == []


def test_reasons_recorded(primary):
    ex = primary[primary.role == "excluded"]
    assert ex.reason.str.len().gt(0).all()
    assert ex.reason.str.contains("target overlap").any() and ex.reason.str.contains("within 1").any()


def test_loyo(loyo):
    r = roles(loyo, 1999)
    assert r[(1998, 5)] == "train" and r[(2000, 11)] == "train" and r[(1999, 5)] == "verify"


def test_identical_folds_hash(primary):
    again = cv.fold_membership(CASES, exclude_radius=1, purge_target_overlap=True)
    assert cv.membership_hash(again) == cv.membership_hash(primary)


def test_training_counts(primary):
    n = {fy: len(cv.training_years(primary, fy, "FOSIR", 5)) for fy in (1980, 1999, 2018)}
    assert n == {1980: 37 - 1, 1999: 36 - 1, 2018: 37}
    # 1980: drop 1980, 1981, May 1982; 1999: drop 1998-2000 and May 2001; 2018: drop 2017-2018 (Nov 2016 is a Nov start)


def test_model_climatology_excludes_held_out():
    years = [1980, 1981, 1982]
    x = xr.DataArray(np.array([[[1.0, 2.0]], [[3.0, 4.0]], [[100.0, 100.0]]]).repeat(2, axis=1),
                     dims=("init_year", "member", "lead"), coords={"init_year": years})
    clim = cv.model_climatology(x, [1980, 1981])
    assert clim.values.tolist() == [2.0, 3.0]


def test_obs_climatology_uses_training_valid_months():
    months = [(y, m) for y in range(1980, 1985) for m in range(1, 13)]
    obs = xr.DataArray([float(y * 100 + m) for y, m in months], dims="t",
                       coords={"obs_year": ("t", [y for y, _ in months]), "obs_month": ("t", [m for _, m in months])})
    clim = cv.obs_climatology(obs, [1980, 1982], 11, [0, 2])
    # lead 0: Nov 1980, Nov 1982; lead 2: Jan 1981, Jan 1983
    assert clim.values.tolist() == [(198011 + 198211) / 2, (198101 + 198301) / 2]


def test_terciles_and_categories():
    lo, hi = cv.terciles(np.arange(1.0, 10.0))
    assert (lo, hi) == pytest.approx((np.quantile(np.arange(1.0, 10.0), 1 / 3), np.quantile(np.arange(1.0, 10.0), 2 / 3)))
    assert cv.category(np.array([0.0, 5.0, 9.5, np.nan]), (lo, hi)).tolist()[:3] == [-1, 0, 1]


def _synthetic(primary, seed=1):
    rng = np.random.default_rng(seed)
    years = sorted(primary.init_year.unique())
    coords = {"strategy": ["FOSIR", "Reanalysis"], "init_month": [5, 11], "init_year": years,
              "member": range(10), "region": ["A", "B"]}
    model = xr.DataArray(rng.normal(size=(2, 2, len(years), 10, 2)), dims=list(coords), coords=coords)
    obs = xr.DataArray(rng.normal(size=(2, len(years), 2)), dims=("init_month", "init_year", "region"),
                       coords={k: coords[k] for k in ("init_month", "init_year", "region")})
    return model, obs


def test_cv_anomalies_no_leakage(primary):
    model, obs = _synthetic(primary)
    ma, oa, ntr = cv.cv_anomalies(model, obs, primary)
    # a huge value in 1999 changes neither fold 1998 nor fold 2000 (excluded) nor 2001 (May: purged)
    m2, o2 = model.copy(), obs.copy()
    m2.loc[dict(init_year=1999)] += 1e6
    o2.loc[dict(init_year=1999)] += 1e6
    mb, ob, _ = cv.cv_anomalies(m2, o2, primary)
    for fy in (1998, 2000):
        xr.testing.assert_allclose(ma.sel(init_year=fy), mb.sel(init_year=fy))
        xr.testing.assert_allclose(oa.sel(init_year=fy), ob.sel(init_year=fy))
    # fold 2001 purges 1999-11 (target to 2001-10 overlaps the held-out 2001-05 start) but trains on 1999-05
    m3 = model.copy()
    m3.loc[dict(init_year=1999, init_month=11)] += 1e6
    mc, _, _ = cv.cv_anomalies(m3, obs, primary)
    xr.testing.assert_allclose(mc.sel(init_year=2001), ma.sel(init_year=2001))
    # but it does enter an ordinary fold's training climatology
    assert float(abs(mb.sel(init_year=1990) - ma.sel(init_year=1990)).max()) > 1e4
    assert int(ntr.min()) >= 35
    # observed anomalies are the same for both strategies (identical folds)
    xr.testing.assert_equal(oa.sel(strategy="FOSIR", drop=True), oa.sel(strategy="Reanalysis", drop=True))


def test_tercile_probabilities(primary):
    model, obs = _synthetic(primary)
    prob, ocat, bounds = cv.cv_tercile_probabilities(model, obs, primary)
    np.testing.assert_allclose(prob.sum("category"), 1.0)
    assert set(np.unique(ocat.values)) <= {-1.0, 0.0, 1.0}
    assert bool((bounds.sel(bound="lower") <= bounds.sel(bound="upper")).all())
    # thresholds of fold 1999 come from its training starts only
    yrs = cv.training_years(primary, 1999, "FOSIR", 5)
    lo, hi = cv.terciles(model.sel(strategy="FOSIR", init_month=5, region="A", init_year=yrs).values.ravel())
    np.testing.assert_allclose(bounds.sel(source="model", strategy="FOSIR", init_month=5, region="A", init_year=1999), [lo, hi])


def test_rps_values():
    cat = [-1, 0, 1]
    ocat = xr.DataArray([0.0, -1.0, 1.0], dims="case")
    perfect = xr.DataArray([[0, 1, 0], [1, 0, 0], [0, 0, 1]], dims=("case", "category"), coords={"category": cat}).astype(float)
    np.testing.assert_allclose(cv.rps(perfect, ocat), 0.0)
    np.testing.assert_allclose(cv.climatology_rps(ocat), [2 / 9, 5 / 9, 5 / 9])


def test_acc():
    f = xr.DataArray([1.0, -2.0, 0.5], dims="init_year")
    assert float(cv.acc(f, f)) == pytest.approx(1.0)
    assert float(cv.acc(f, -f)) == pytest.approx(-1.0)
