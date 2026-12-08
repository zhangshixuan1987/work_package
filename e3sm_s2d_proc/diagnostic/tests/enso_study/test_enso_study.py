"""Unit tests of util/enso_study.py on synthetic data (no file system access to model data).

Run from diagnostic/:  python -m pytest tests/enso_study -q
"""

import sys
from pathlib import Path

import cftime
import numpy as np
import pytest
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # diagnostic/
from util import enso_study as es  # noqa: E402


# --- leads and calendars -----------------------------------------------------------------------
@pytest.mark.parametrize("init,lead,expected", [(5, 0, (1997, 5)), (5, 7, (1997, 12)), (5, 8, (1998, 1)),
                                                (11, 1, (1997, 12)), (11, 23, (1999, 10))])
def test_valid_month(init, lead, expected):
    assert es.valid_month(1997, init, lead) == expected


@pytest.mark.parametrize("init,leads", [(5, (7, 8, 9)), (11, (1, 2, 3)), (2, (10, 11, 12)), (12, (0, 1, 2))])
def test_first_winter_leads(init, leads):
    assert es.season_leads(init) == leads


def test_season_must_be_consecutive():
    with pytest.raises(ValueError):
        es.season_leads(5, (12, 2))


def test_days_in_month_calendars():
    assert es.days_in_month(2000, 2, "noleap") == 28
    assert es.days_in_month(2000, 2, "standard") == 29
    assert es.days_in_month(1998, 2, "proleptic_gregorian") == 28
    with pytest.raises(ValueError):
        es.days_in_month(2000, 2, "360_day")


def test_season_total_uses_calendar():
    rate = xr.DataArray([1.0, 1.0, 1.0], dims="lead")
    assert float(es.season_total(rate, [1999, 2000, 2000], [12, 1, 2], "noleap")) == 31 + 31 + 28
    assert float(es.season_total(rate, [1999, 2000, 2000], [12, 1, 2], "standard")) == 31 + 31 + 29


def test_season_total_propagates_missing_month():
    rate = xr.DataArray([1.0, np.nan, 1.0], dims="lead")
    assert np.isnan(float(es.season_total(rate, [1997, 1998, 1998], [12, 1, 2], "noleap")))


# --- month metadata ------------------------------------------------------------------------------
def test_months_from_bounds_uses_lower_bound():
    # EAM stamps the end of the month; the lower bound is the month itself.
    lower = [cftime.DatetimeNoLeap(1997, m, 1) for m in (5, 6)]
    upper = [cftime.DatetimeNoLeap(1997, m, 1) for m in (6, 7)]
    ds = xr.Dataset({"time_bnds": (("time", "nbnd"), np.array([lower, upper]).T)},
                    coords={"time": ("time", upper, {"bounds": "time_bnds"})})
    assert es.months_from_bounds(ds) == [(1997, 5), (1997, 6)]


def test_months_from_xtime_ignores_irregular_stamps():
    # MPAS-O: record 2 of a May start is stamped May 31 but xtime_startMonthly says June.
    xt = np.array([b"1997-05-01_00:45:00", b"1997-06-01_00:30:00", b"1997-07-01_00:00:00"])
    ds = xr.Dataset({"xtime_startMonthly": ("time", xt)})
    assert es.months_from_xtime(ds) == [(1997, 5), (1997, 6), (1997, 7)]


def test_check_consecutive():
    good = [es.valid_month(1997, 11, lead) for lead in range(24)]
    assert es.check_consecutive(good, 1997, 11, 24) == []
    bad = list(good)
    bad[1] = (1997, 11)  # a duplicated month, as a stamp-based reading of MPAS would give
    assert es.check_consecutive(bad, 1997, 11, 24)
    assert es.check_consecutive(good[:12], 1997, 11, 24)


# --- area means ----------------------------------------------------------------------------------
def _grid(values):
    lat = np.arange(-89.5, 90.0, 1.0)
    lon = np.arange(0.5, 360.0, 1.0)
    return xr.DataArray(values(lat[:, None], lon[None, :]) * np.ones((lat.size, lon.size)),
                        coords={"lat": lat, "lon": lon}, dims=("lat", "lon"))


def test_masked_mean_uniform_and_counts():
    da = _grid(lambda la, lo: 27.0)
    mean, info = es.masked_mean(da, lonlat=[190.0, 240.0, -5.0, 5.0])
    assert float(mean) == pytest.approx(27.0)
    assert info["n_cells"] == 50 * 10 and info["n_missing"] == 0


def test_masked_mean_cos_lat_weighting():
    da = _grid(lambda la, lo: np.where(la > 0, 1.0, 0.0))
    mean, _ = es.masked_mean(da, lonlat=[0.0, 360.0, -60.0, 60.0])
    assert float(mean) == pytest.approx(0.5)  # symmetric weights
    da = _grid(lambda la, lo: la)
    mean, _ = es.masked_mean(da, lonlat=[0.0, 360.0, 0.0, 60.0])
    lat = np.arange(0.5, 60.0, 1.0)
    assert float(mean) == pytest.approx((lat * np.cos(np.deg2rad(lat))).sum() / np.cos(np.deg2rad(lat)).sum())


def test_masked_mean_mask_and_missing():
    da = _grid(lambda la, lo: 1.0)
    mask = _grid(lambda la, lo: lo < 200.0).astype(bool)
    da = da.where(~((da.lat == 0.5) & (da.lon == 190.5)))
    mean, info = es.masked_mean(da, mask=mask, lonlat=[190.0, 240.0, -5.0, 5.0])
    assert float(mean) == pytest.approx(1.0)
    assert info["n_cells"] == 10 * 10 and info["n_missing"] == 1


def test_wind_stress_sign_in_config():
    var = es.load_config("variables")
    assert var["TAUX"]["sign"] == -1 and var["TAUY"]["sign"] == -1
    assert var["TS"]["offset"] == -273.15 and var["PRECT"]["scale"] == 86400000.0


# --- ocean column integral -----------------------------------------------------------------------
def test_column_integral_partial_layer_and_bottom():
    h = np.array([[100.0, 100.0, 200.0, 400.0]] * 2)
    t = np.array([[20.0, 15.0, 10.0, 5.0]] * 2)
    max_level = np.array([4, 2])  # second column has two active levels (200 m deep)
    tint, dz = es.column_integral(t, h, max_level, 300.0)
    assert dz[0] == pytest.approx(300.0)
    assert tint[0] == pytest.approx(20 * 100 + 15 * 100 + 10 * 100)
    assert dz[1] == pytest.approx(200.0)  # shallow column: reported, not extrapolated
    tint, dz = es.column_integral(t, h, max_level, 700.0)
    assert tint[0] == pytest.approx(2000 + 1500 + 2000 + 5 * 300)


def test_regions_config_is_consistent():
    reg = es.load_config("regions")
    assert es.check_region_membership(reg["us_regions"], reg["conus"]) == []
    states = [s for v in reg["us_regions"].values() for s in v["states"]]
    assert not set(states) & {"AK", "HI", "DC", "PR"}
    assert sorted(v["code"] for v in reg["us_regions"].values()) == list(range(101, 110))


def test_membership_check_catches_errors():
    reg = es.load_config("regions")
    bad = {k: dict(v, states=list(v["states"])) for k, v in reg["us_regions"].items()}
    bad["West"]["states"].append("OR")          # duplicate
    bad["Northwest"]["states"].append("AK")     # excluded
    problems = es.check_region_membership(bad, reg["conus"])
    assert any("more than one" in p for p in problems) and any("excluded" in p for p in problems)


def test_overlap_area_fractions():
    import shapely
    lat = np.arange(-89.5, 90.0, 1.0)
    lon = np.arange(0.5, 360.0, 1.0)
    # a polygon covering cells 100-102W x 40-41N fully and half of 99-100W
    geom = shapely.box(-102.0, 40.0, -99.5, 41.0)
    area, cell = es.overlap_area(geom, lat, lon)
    frac = area / cell
    j = lambda w: int(np.flatnonzero(lon == 360.0 - w)[0])
    i = int(np.flatnonzero(lat == 40.5)[0])
    assert frac[i, j(101.5)] == pytest.approx(1.0) and frac[i, j(100.5)] == pytest.approx(1.0)
    assert frac[i, j(99.5)] == pytest.approx(0.5)
    assert frac.sum() == pytest.approx(2.5)
    # spherical cell area: 2*pi*R^2*(sin(lat1)-sin(lat0))/360
    R = 6371000.0
    assert cell[i, 0] == pytest.approx(2 * np.pi * R**2 * (np.sin(np.deg2rad(41)) - np.sin(np.deg2rad(40))) / 360)


def test_region_mean_weights_and_missing():
    lat = np.array([40.5, 41.5]); lon = np.array([260.5, 261.5])
    da = xr.DataArray([[1.0, 3.0], [np.nan, 5.0]], coords={"lat": lat, "lon": lon}, dims=("lat", "lon"))
    w = xr.DataArray([[1.0, 1.0], [2.0, 0.0]], coords={"lat": lat, "lon": lon}, dims=("lat", "lon"))
    mean, info = es.region_mean(da, w)
    assert float(mean) == pytest.approx(2.0)          # (1*1 + 3*1) / 2; the NaN cell is left out
    assert info["n_cells"] == 3 and info["n_missing"] == 1
    assert info["weight_fraction_with_data"] == pytest.approx(0.5)


def test_masked_mean_keeps_lead_coordinates():
    da = _grid(lambda la, lo: 1.0).expand_dims(lead=3).copy()
    da = da.assign_coords(valid_year=("lead", [1997, 1997, 1998]), valid_month=("lead", [11, 12, 1]))
    mean, _ = es.masked_mean(da, mask=da.isel(lead=0) > 0, lonlat=[190.0, 240.0, -5.0, 5.0])
    assert mean.dims == ("lead",)
    assert mean["valid_year"].values.tolist() == [1997, 1997, 1998]
    assert mean["valid_month"].values.tolist() == [11, 12, 1]
