"""Tests for gridded climate-region map presentation."""
import sys
from pathlib import Path
from types import SimpleNamespace

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from util import heatwave_grid_skill as G  # noqa: E402


def _without_geography(monkeypatch):
    states = SimpleNamespace(boundary=SimpleNamespace(plot=lambda **kwargs: None))
    monkeypatch.setattr(G, "_states", lambda: states)
    monkeypatch.setattr(G, "_region_lines", lambda states: [])


def test_skill_map_source_titles_and_no_shared_legend(monkeypatch):
    _without_geography(monkeypatch)
    sources = ["A", "B"]
    gs = xr.Dataset(
        {"acc": (("source", "target", "trend", "lat", "lon"), np.full((2, 1, 2, 2, 2), 0.2)),
         "region": (("lat", "lon"), np.zeros((2, 2), dtype=int))},
        coords={"source": sources, "target": ["hot_days"], "trend": ["raw", "detrended"],
                "lat": [30, 40], "lon": [250, 260]},
    )
    fig = G.plot_grid_maps(SimpleNamespace(sources=sources), gs, {"A": "Model A", "B": "Model B"}, title="Skill")
    try:
        axes = fig.axes[:4]
        assert [ax.get_title(loc="right") for ax in axes] == ["Model A", "Model A", "Model B", "Model B"]
        assert all(not ax.get_ylabel() for ax in axes)
        assert not fig.legends
        assert fig._suptitle.get_text() == "Skill"
    finally:
        plt.close(fig)


def test_coupling_map_source_titles_and_no_shared_legend(monkeypatch):
    _without_geography(monkeypatch)
    sources = ["ERA5", "A"]
    cpl = xr.Dataset(
        {"ef_t": (("source", "lat", "lon"), np.full((2, 2, 2), 0.2)),
         "tci": (("source", "lat", "lon"), np.full((2, 2, 2), 1.0)),
         "region": (("lat", "lon"), np.zeros((2, 2), dtype=int))},
        coords={"source": sources, "lat": [30, 40], "lon": [250, 260]},
    )
    summ = pd.DataFrame([{"coupling": coupling, "region": "CONUS", "source": source, "mean": 0.2,
                          "pattern_r": 0.3, "bias": 0.1}
                         for coupling in G.COUPLING for source in sources])
    fig = G.plot_coupling_maps(cpl, summ, {"A": "Model A"}, title="Coupling")
    try:
        axes = fig.axes[:4]
        assert [ax.get_title(loc="right") for ax in axes] == [
            "ERA5 / ERA5-Land", "ERA5 / ERA5-Land", "Model A (member mean)", "Model A (member mean)"
        ]
        assert all(not ax.get_ylabel() for ax in axes)
        assert not fig.legends
        assert fig._suptitle.get_text() == "Coupling"
    finally:
        plt.close(fig)
