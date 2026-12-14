"""Tests of util/enso_cv.py (synthetic data).  Run from diagnostic/: python -m pytest tests -q"""

import sys
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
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


# -----------------------------------------------------------------------------
# Detrended sensitivity, regression benchmarks, CRPS, block bootstrap
# -----------------------------------------------------------------------------
def test_fold_level():
    yrs = [1980, 1981, 1983, 1990]
    v = np.array([[2.0 * (y - 1980) + 1.0, 5.0] for y in yrs])
    lev, lev0 = cv.fold_level(yrs, v, 2000, detrend=False)
    np.testing.assert_allclose(lev0, v.mean(0))
    lev, lev0 = cv.fold_level(yrs, v, 2000, detrend=True)
    np.testing.assert_allclose(lev, v)  # exact line and a constant are reproduced
    np.testing.assert_allclose(lev0, [41.0, 5.0])


def test_cv_anomalies_detrended(primary):
    model, obs = _synthetic(primary)
    trend = xr.DataArray(0.3 * (np.array(YEARS) - 1999.0), dims="init_year", coords={"init_year": YEARS})
    ma, oa, _ = cv.cv_anomalies(model + 100 * trend, obs + 50 * trend, primary, detrend=True)
    mb, ob, _ = cv.cv_anomalies(model, obs, primary, detrend=True)
    # a linear trend in start year is removed exactly, at every fold including the end years
    xr.testing.assert_allclose(ma, mb)
    xr.testing.assert_allclose(oa, ob)
    # without detrending the trend leaks into the end-year anomalies
    mc, _, _ = cv.cv_anomalies(model + 100 * trend, obs, primary)
    assert float(mc.sel(init_year=2018).mean()) > 400
    # still training-only: a huge 1999 value leaves folds 1998 and 2000 unchanged
    m2 = model.copy()
    m2.loc[dict(init_year=1999)] += 1e6
    md, _, _ = cv.cv_anomalies(m2, obs, primary, detrend=True)
    for fy in (1998, 2000):
        xr.testing.assert_allclose(md.sel(init_year=fy), mb.sel(init_year=fy))


def test_tercile_probabilities_detrended(primary):
    model, obs = _synthetic(primary)
    trend = xr.DataArray(0.3 * (np.array(YEARS) - 1999.0), dims="init_year", coords={"init_year": YEARS})
    p0, c0, b0 = cv.cv_tercile_probabilities(model, obs, primary, detrend=True)
    p1, c1, b1 = cv.cv_tercile_probabilities(model + 100 * trend, obs + 50 * trend, primary, detrend=True)
    xr.testing.assert_allclose(p0, p1)
    xr.testing.assert_allclose(c0, c1)
    np.testing.assert_allclose(p0.sum("category"), 1.0)
    # default (no detrend) is unchanged by the option: same as calling without it
    pa, ca, ba = cv.cv_tercile_probabilities(model, obs, primary)
    pb, cb, bb = cv.cv_tercile_probabilities(model, obs, primary, detrend=False)
    xr.testing.assert_equal(pa, pb)
    xr.testing.assert_equal(ba, bb)


def _predictors_target(primary, seed=1):
    rng = np.random.default_rng(seed)
    s0 = rng.normal(size=(2, len(YEARS)))
    h0 = rng.normal(size=(2, len(YEARS)))
    X = xr.DataArray(np.stack([s0, h0], -1), dims=("init_month", "init_year", "predictor"),
                     coords={"init_month": [5, 11], "init_year": YEARS, "predictor": ["S0", "H0"]})
    return X, rng


def test_cv_regression_recovers_and_no_leakage(primary):
    X, rng = _predictors_target(primary)
    y = 0.8 * X.sel(predictor="S0") + 0.5 * X.sel(predictor="H0") + 0.01 * rng.normal(size=(2, len(YEARS)))
    Y = y.expand_dims(target=["L07-09"], axis=-1)
    r = cv.cv_regression(X, Y, primary, "FOSIR")
    np.testing.assert_allclose(r["coef"].sel(predictor="S0"), 0.8, atol=0.02)
    np.testing.assert_allclose(r["coef"].sel(predictor="H0"), 0.5, atol=0.02)
    np.testing.assert_allclose(r["mean"], r["obs_anom"], atol=0.05)
    assert float(r["sd"].max()) < 0.03
    # SST-only fit: the prediction is the first coefficient times the S0 anomaly
    rs = cv.cv_regression(X.sel(predictor=["S0"]), Y, primary, "FOSIR")
    np.testing.assert_allclose(rs["mean"], rs["coef"].isel(predictor=0) * rs["persistence"])
    # the held-out year never enters its own fit
    Y2 = Y.copy()
    Y2.loc[dict(init_year=1999)] += 1e6
    r2 = cv.cv_regression(X, Y2, primary, "FOSIR")
    for fy in (1998, 1999, 2000):
        xr.testing.assert_allclose(r2["coef"].sel(init_year=fy), r["coef"].sel(init_year=fy))
        xr.testing.assert_allclose(r2["sd"].sel(init_year=fy), r["sd"].sel(init_year=fy))
    assert float(abs(r2["coef"].sel(init_year=1990) - r["coef"].sel(init_year=1990)).max()) > 1
    # climatological ensemble = training anomalies of the target (35-37 starts)
    n = r["clim_ens"].notnull().sum("clim_member")
    assert int(n.min()) >= 35 and int(n.max()) <= 37
    np.testing.assert_allclose(r["clim_ens"].mean("clim_member", skipna=True), 0.0, atol=1e-12)


def test_cv_regression_matches_cv_anomalies(primary):
    """The regression's observed anomalies are the cv_anomalies observed anomalies (same folds)."""
    model, obs = _synthetic(primary)
    o = obs.rename(region="target")
    X, _ = _predictors_target(primary)
    for det in (False, True):
        r = cv.cv_regression(X, o, primary, "FOSIR", detrend=det)
        _, oa, _ = cv.cv_anomalies(model.rename(region="target"), o, primary, detrend=det)
        np.testing.assert_allclose(r["obs_anom"], oa.sel(strategy="FOSIR").transpose(*r["obs_anom"].dims), atol=1e-12)


def test_fair_crps_values():
    ens = xr.DataArray([0.0, 2.0, 4.0], dims="member")
    assert float(cv.fair_crps(ens, 1.0)) == pytest.approx(5 / 3 - 16 / 12)
    assert float(cv.fair_crps(xr.DataArray([0.0, 1.0], dims="member"), 0.0)) == pytest.approx(0.0)
    # NaN members are left out
    padded = xr.DataArray([0.0, 2.0, np.nan, 4.0], dims="member")
    assert float(cv.fair_crps(padded, 1.0)) == pytest.approx(5 / 3 - 16 / 12)
    # large ensemble -> Gaussian CRPS
    rng = np.random.default_rng(0)
    big = xr.DataArray(rng.normal(0.0, 1.0, 4000), dims="member")
    assert float(cv.fair_crps(big, 0.7)) == pytest.approx(float(cv.crps_gaussian(0.0, 1.0, 0.7)), abs=0.02)


def test_fair_crps_is_unbiased_for_small_ensembles():
    rng = np.random.default_rng(3)
    y = rng.normal(size=20000)
    ens = xr.DataArray(rng.normal(size=(20000, 3)), dims=("case", "member"))
    fair = float(cv.fair_crps(ens, xr.DataArray(y, dims="case")).mean())
    assert fair == pytest.approx(float(np.mean(cv.crps_gaussian(0.0, 1.0, y))), abs=0.01)


def test_crps_gaussian_value():
    assert float(cv.crps_gaussian(0.0, 1.0, 0.0)) == pytest.approx(np.sqrt(2 / np.pi) - 1 / np.sqrt(np.pi))


def test_block_bootstrap_indices():
    idx = cv.block_bootstrap_indices(39, 3, 500, seed=0)
    assert idx.shape == (500, 39)
    assert idx.min() >= 0 and idx.max() <= 38
    # positions inside a block are consecutive
    blocks = idx[:, :36].reshape(500, 12, 3)
    assert (np.diff(blocks, axis=-1) == 1).all()
    one = cv.block_bootstrap_indices(39, 1, 200, seed=0)
    assert one.shape == (200, 39) and one.max() <= 38


def test_iid_indices_match_existing_draws():
    rng = np.random.default_rng(0)
    ref = np.array([rng.integers(0, 39, 39) for _ in range(5)])
    np.testing.assert_array_equal(cv.iid_bootstrap_indices(39, 5, seed=0), ref)


def test_fold_level_split():
    yrs = [1990, 1995, 2000, 2005]
    v = np.array([1.0, 3.0, 10.0, 14.0])
    lev, lev0 = cv.fold_level(yrs, v, 1998, split=1999)
    np.testing.assert_allclose(lev, [2.0, 2.0, 12.0, 12.0])
    assert lev0 == pytest.approx(2.0)
    assert cv.fold_level(yrs, v, 2010, split=1999)[1] == pytest.approx(12.0)
    with pytest.raises(ValueError):
        cv.fold_level(yrs, v, 2010, split=1980)


def test_cv_anomalies_split_removes_step(primary):
    model, obs = _synthetic(primary)
    step = xr.DataArray((np.array(YEARS) >= 1999) * 5.0, dims="init_year", coords={"init_year": YEARS})
    ma, oa, _ = cv.cv_anomalies(model + 10 * step, obs + 3 * step, primary, split=1999)
    mb, ob, _ = cv.cv_anomalies(model, obs, primary, split=1999)
    xr.testing.assert_allclose(ma, mb)
    xr.testing.assert_allclose(oa, ob)
    p0, c0, _ = cv.cv_tercile_probabilities(model, obs, primary, split=1999)
    p1, c1, _ = cv.cv_tercile_probabilities(model + 10 * step, obs + 3 * step, primary, split=1999)
    xr.testing.assert_allclose(p0, p1)
    xr.testing.assert_allclose(c0, c1)
    X, _ = _predictors_target(primary)
    o = obs.rename(region="target")
    r = cv.cv_regression(X, o + 3 * step, primary, "FOSIR", split=1999)
    np.testing.assert_allclose(r["obs_anom"], ob.sel(strategy="FOSIR").rename(region="target").transpose(*r["obs_anom"].dims), atol=1e-12)
