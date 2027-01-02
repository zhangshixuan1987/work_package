"""Tests for central-U.S. paper diagnostics."""
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from util import heatwave_grid_skill as G  # noqa: E402
from util import heatwave_paper_central as C  # noqa: E402


@pytest.fixture
def reference():
    return xr.Dataset(
        {"cell_weight": ("cell", [1., 1., 1., 1., 1., 0.]),
         "cell_ilat": ("cell", [0, 0, 0, 1, 1, 1]),
         "cell_ilon": ("cell", [0, 1, 2, 0, 1, 2]),
         "cell_lat": ("cell", [35., 35., 35., 40., 40., 40.]),
         "cell_lon": ("cell", [255., 260., 265., 255., 260., 265.]),
         "obs_clim": (("year", "day", "cell"), np.full((1, 2, 6), 4.)),
         "model_clim": (("source", "year", "day", "cell"), np.full((1, 1, 2, 6), 10.))},
        coords={"cell": np.arange(6), "year": [2012], "day": [54, 55], "source": ["A"]},
    )


def test_observed_terciles_are_ranked_only_within_central_cells(reference):
    values = np.array([3., 1., 5., 2., 4., 100.]).reshape(1, 2, 3)
    coupling = xr.Dataset(
        {"ef_t": (("source", "lat", "lon"), values), "tci": (("source", "lat", "lon"), -values)},
        coords={"source": ["ERA5"], "lat": [35., 40.], "lon": [255., 260., 265.]},
    )
    result = C.coupling_groups(reference, coupling).set_index("cell")
    assert result.index.tolist() == [0, 1, 2, 3, 4]
    assert result.loc[2, "ef_t"] == "Strong"
    assert result.loc[2, "tci"] == "Weak"
    assert result.loc[1, "ef_t"] == "Weak"


def test_event_anomalies_and_errors_use_same_cells_and_own_climatology(reference, tmp_path):
    coords = {"year": [2012], "day": [54, 55], "lat": [35., 40.], "lon": [255., 260., 265.]}
    stamp = "input" + G._INPUT_VERSION
    obs = xr.Dataset({"T": (("year", "day", "lat", "lon"), np.full((1, 2, 2, 3), 10.))},
                     coords=coords, attrs={"stamp": stamp})
    model = xr.Dataset({"T": (("year", "member", "day", "lat", "lon"),
                              np.stack([np.full((1, 2, 2, 3), 20.),
                                        np.full((1, 2, 2, 3), 24.)], axis=1))},
                       coords={**coords, "member": [0, 1]}, attrs={"stamp": stamp})
    obs.to_netcdf(tmp_path / "history_grid_obs.nc")
    model.to_netcdf(tmp_path / "history_grid_T_A.nc")
    cfg = SimpleNamespace(init_month=5, n_days=92, sources=("A",), stamp=lambda name: "")
    hist = SimpleNamespace(cfg=cfg, input_stamp="input", data_dir=tmp_path)
    result = C.event_anomalies(hist, reference, "2012-06-23", "2012-06-24")
    np.testing.assert_allclose(result[result.source == "ERA5"].value, 6.)
    np.testing.assert_allclose(result[result.source == "A"].value, 12.)
    errors = C.anomaly_errors(result)
    assert errors.cell.tolist() == [0, 1, 2, 3, 4]
    np.testing.assert_allclose(errors.value, 6.)
    with pytest.raises(ValueError, match="within the hindcast period"):
        C.event_anomalies(hist, reference, "2012-04-30", "2012-05-01")


def test_error_requires_paired_observation():
    values = pd.DataFrame({"cell": [1, 2], "source": ["ERA5", "A"], "value": [1., 2.]})
    with pytest.raises(ValueError, match="no matching ERA5"):
        C.anomaly_errors(values)


def test_historical_skill_uses_acc_and_central_cells(reference):
    skill = xr.Dataset(
        {"skill": (("source", "stat", "score", "cell"), np.arange(24.).reshape(1, 2, 2, 6))},
        coords={"source": ["A"], "stat": ["HWF", "HWN"], "score": ["MSSS", "ACC"], "cell": np.arange(6)},
    )
    result = C.historical_skill(reference, skill, ("HWN", "HWF"))
    assert set(result.cell) == {0, 1, 2, 3, 4}
    assert result.loc[(result.stat == "HWN") & (result.cell == 1), "value"].item() == 19.


def test_f20tr_starts_use_amip_reference_and_paired_era5(reference):
    dates = pd.date_range("2012-06-23", "2012-06-24")
    coords = {"time": dates, "lat": [35., 40.], "lon": [255., 260., 265.]}
    obs = xr.DataArray(np.full((2, 2, 3), 10.), dims=("time", "lat", "lon"), coords=coords)
    climatology = xr.Dataset({"clim_obs": xr.full_like(obs, 4.), "clim_amip": xr.full_like(obs, 10.)})
    mask = xr.DataArray([[1, 1, 1], [1, 1, 0]], dims=("lat", "lon"),
                        coords={"lat": coords["lat"], "lon": coords["lon"]})
    starts = ("2012-05-16", "2012-05-31")
    values = np.stack([np.full((2, 2, 2, 3), 20.), np.full((2, 2, 2, 3), 25.)])
    model = xr.DataArray(values, dims=("init", "member", "time", "lat", "lon"),
                         coords={**coords, "init": list(starts), "member": [1, 2]})
    case = SimpleNamespace(obs=SimpleNamespace(T=obs, clim=climatology, mask=mask),
                           cfg=SimpleNamespace(temperature_variable="TREFHTMX"),
                           field=lambda config, variable: model,
                           on_calendar=lambda data, init: data.sel(init=init))
    result = C.f20tr_anomalies(case, reference, ("A",), starts, "2012-06-23", "2012-06-24")
    np.testing.assert_allclose(result[result.source == "ERA5"].value, 6.)
    errors = C.anomaly_errors(result)
    np.testing.assert_allclose(errors[errors.init == starts[0]].value, 4.)
    np.testing.assert_allclose(errors[errors.init == starts[1]].value, 9.)
    with pytest.raises(ValueError, match="observed period"):
        C.f20tr_anomalies(case, reference, ("A",), starts, "2012-06-22", "2012-06-24")
