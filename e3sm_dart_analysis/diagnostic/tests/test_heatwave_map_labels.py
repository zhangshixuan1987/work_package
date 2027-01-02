"""Tests for row labels on heatwave map panels."""
import sys
from pathlib import Path
from types import SimpleNamespace

import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
import numpy as np
import pytest
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from util import heatwave_grid_skill as G  # noqa: E402
from util import heatwave_history as H  # noqa: E402
from util import heatwave_local as L  # noqa: E402
from util import heatwave_member_fields as MF  # noqa: E402


@pytest.fixture
def map_inputs(monkeypatch):
    states = SimpleNamespace(boundary=SimpleNamespace(plot=lambda **kwargs: None))
    monkeypatch.setattr(G, "_states", lambda: states)
    ilat, ilon = np.indices((4, 4))
    ref = xr.Dataset(
        {"cell_ilat": ("cell", ilat.ravel()), "cell_ilon": ("cell", ilon.ravel()),
         "cell_lat": ("cell", (30 + ilat * 5).ravel()), "cell_lon": ("cell", (250 + ilon * 5).ravel()),
         "cell_flat": ("cell", np.arange(16)),
         "cell_weight": ("cell", ((ilat == 1) & (ilon == 1)).ravel().astype(float))},
        attrs={"nlat": 4, "nlon": 4},
    )
    return ref, {"ERA5": "ERA5", "A": "Model A"}


@pytest.mark.parametrize("kind", ["climatology", "cell_skill", "onset", "lag"])
def test_local_map_row_labels_are_on_every_panel(map_inputs, kind):
    ref, labels = map_inputs
    groups = ["ERA5", "A"]
    if kind == "climatology":
        clim = xr.Dataset({"HWF": (("group", "cell"), np.arange(32).reshape(2, 16) / 10)},
                          coords={"group": groups})
        fig = L.plot_climatology_maps(clim, ref, labels, stats=("HWF",), title="Map title")
        expected = ["HWF"] * 3
    elif kind == "cell_skill":
        values = np.broadcast_to(np.arange(8).reshape(2, 2, 2, 1) / 10, (2, 2, 2, 16))
        cs = xr.Dataset({"skill": (("source", "stat", "score", "cell"), values)},
                        coords={"source": ["A", "B"], "stat": ["HWF", "HWN"], "score": ["ACC", "MSSS"]})
        fig = L.plot_cell_skill(cs, ref, {**labels, "B": "Model B"}, title="Map title")
        expected = ["HWF", "HWN", "HWF", "HWN"] * 2
    elif kind == "onset":
        maps = xr.Dataset({"hw_share": (("group", "map_lag", "cell"), np.full((2, 2, 16), 0.2))},
                          coords={"group": groups, "map_lag": [-1, 0]})
        fig = L.plot_onset_maps(maps, ref, labels, title="Map title")
        expected = ["ERA5", "ERA5", "Model A", "Model A"]
    else:
        lags = xr.Dataset({"median_lag": (("group", "cell"), np.zeros((2, 16))),
                           "participation": (("group", "cell"), np.full((2, 16), 0.5))},
                          coords={"group": groups})
        fig = L.plot_onset_lag_maps(lags, ref, labels, title="Map title")
        expected = ["local − regional onset"] * 2 + ["participation"] * 2
    try:
        axes = fig.axes[:len(expected)]
        assert [ax.get_title(loc="right") for ax in axes] == expected
        if kind == "cell_skill":
            assert [ax.get_title(loc="left") for ax in axes] == [
                f"({row}{col + 1}) Model {source}: {score}"
                for row, source in [("a", "A"), ("b", "B")]
                for col, score in enumerate(["ACC", "ACC", "MSSS", "MSSS"])
            ]
            for ax, value in zip(axes, np.array([0, 2, 1, 3, 4, 6, 5, 7]) / 10):
                np.testing.assert_allclose(ax.collections[0].get_array(), value)
        assert all(not ax.get_ylabel() for ax in axes)
        assert not fig.legends
        assert fig._suptitle.get_text() == "Map title"
        assert all(any(text.get_text().startswith("central U.S.") and
                       text.get_bbox_patch().get_edgecolor()[:3] == to_rgba("m")[:3]
                       for text in ax.texts) for ax in axes)
    finally:
        plt.close(fig)


def test_member_map_group_labels_are_on_every_panel():
    rng = np.random.default_rng(42)
    shape = (2, 25, 5, 6)
    fields = xr.Dataset({name: (("series", "day", "lat", "lon"), rng.normal(size=shape) * scale)
                         for name, scale in (("TREFHT", 1), ("Z500_eddy", 50), ("U850", 1), ("V850", 1))},
                        coords={"lat": np.linspace(25, 55, 5), "lon": np.linspace(230, 300, 6)})
    cfg = SimpleNamespace(init_month=5, n_days=25, pre_onset_days=3,
                          ridge_box={"lat": (35, 45), "lon": (250, 280)},
                          map_box={"lat": (25, 50), "lon": (235, 295)})
    groups = [("ERA5", np.array([0])), ("Model A", np.array([1]))]
    fig = MF.plot_maps(cfg, fields, groups, {"w0": 8, "w1": 12, "e": 18}, title="Member maps")
    try:
        axes = fig.axes[:6]
        assert [ax.get_title(loc="right") for ax in axes] == ["ERA5"] * 3 + ["Model A"] * 3
        assert all(not ax.texts or not any(t.get_rotation() == 90 for t in ax.texts) for ax in axes)
        assert all(ax.get_title(loc="left") for ax in axes[:3])
    finally:
        plt.close(fig)


def test_regional_cell_skill_uses_area_weights_and_common_valid_cells():
    ref = xr.Dataset(
        {"cell_lat": ("cell", [0.0, 60.0, 30.0, 30.0]),
         "cell_region": ("cell", [0, 0, 1, -1])},
        coords={"cell": [10, 20, 30, 40]},
    )
    values = np.array([[[[0, 1, 5, 50], [0.2, 0.8, 0.3, 50]]],
                       [[[2, np.nan, 6, 50], [0.4, 0.4, 0.7, 50]]]])
    cs = xr.Dataset({"skill": (("source", "stat", "score", "cell"), values)},
                    coords={"source": ["A", "B"], "stat": ["HWF"], "score": ["ACC", "MSSS"],
                            "cell": [10, 20, 30, 40]}).isel(cell=slice(None, None, -1))

    summary = L.regional_cell_skill(cs, ref)
    np.testing.assert_allclose(summary.sel(region="Northwest", stat="HWF", score="ACC"), [0, 2])
    np.testing.assert_allclose(summary.sel(region="Northwest", stat="HWF", score="MSSS"), [0.4, 0.4])
    np.testing.assert_allclose(summary.sel(region="N. Rockies & Plains", stat="HWF", score="ACC"), [5, 6])
    assert np.isnan(summary.sel(region="West")).all()


def test_cell_skill_regional_bars_replace_central_annotations(map_inputs, monkeypatch):
    ref, labels = map_inputs
    ref["cell_region"] = ("cell", np.arange(16) % len(G.CLIMATE_REGIONS))
    monkeypatch.setattr(G, "_region_lines", lambda states: [])
    values = np.broadcast_to(np.array([0.1, 0.3])[:, None, None, None], (2, 2, 2, 16))
    cs = xr.Dataset({"skill": (("source", "stat", "score", "cell"), values)},
                    coords={"source": ["A", "B"], "stat": ["HWF", "HWN"], "score": ["ACC", "MSSS"]})
    fig = L.plot_cell_skill(cs, ref, {**labels, "A": "E3SM-Reanalysis", "B": "E3SM-FOSIRL"}, regional_summary=True,
                            source_colors={"A": "red", "B": "blue"})
    try:
        maps, bars = fig.axes[:8], fig.axes[8:12]
        assert all(not ax.texts and len(ax.collections) == 1 for ax in maps)
        assert [ax.get_title(loc="left") for ax in bars] == [
            "(c1) ACC: HWF", "(c2) ACC: HWN", "(c3) MSSS: HWF", "(c4) MSSS: HWN"
        ]
        assert all(ax.get_title(loc="right") == "area-weighted mean" for ax in bars)
        assert [text.get_text() for text in bars[0].get_legend().get_texts()] == [
            "E3SM-Reanalysis", "E3SM-FOSIRL"
        ]
        assert all(ax.get_legend() is None for ax in bars[1:])
        assert not fig.legends
        assert all([tick.get_text() for tick in ax.get_xticklabels()] == list(G.CLIMATE_REGIONS)
                   for ax in bars)
        assert all(all(spine.get_visible() for spine in ax.spines.values()) for ax in bars)
        assert all(len(ax.patches) == 18 for ax in bars)
        np.testing.assert_allclose([patch.get_height() for patch in bars[0].patches], [0.1] * 9 + [0.3] * 9)
        for patch, color in zip((bars[0].patches[0], bars[0].patches[9]), ("red", "blue")):
            face, edge = H._box_colors(color)
            np.testing.assert_allclose(patch.get_facecolor(), to_rgba(face))
            np.testing.assert_allclose(patch.get_edgecolor(), to_rgba(edge))
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        legend_box = bars[0].get_legend().get_window_extent(renderer)
        assert not any(legend_box.overlaps(patch.get_window_extent(renderer))
                       for patch in bars[0].patches if patch.get_height())
        np.testing.assert_allclose([ax.get_position().height for ax in bars],
                                   [ax.get_position().height for ax in maps[:4]], rtol=0.03)
        assert bars[0].get_ylim() == bars[1].get_ylim()
        assert bars[2].get_ylim() == bars[3].get_ylim()
    finally:
        plt.close(fig)
