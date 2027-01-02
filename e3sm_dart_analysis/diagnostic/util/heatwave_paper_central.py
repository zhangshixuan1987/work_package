"""Central-U.S. cell distributions for the 2012 heat-wave paper."""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.patches import Patch

from util import heatwave_grid_skill as G
from util.fcst_init_plotting import fs


def _central_indices(ref: xr.Dataset) -> np.ndarray:
    indices = np.flatnonzero(ref.cell_weight.values > 0)
    if not indices.size:
        raise ValueError("The reference contains no central-U.S. land cells.")
    return indices


def _cells_on_grid(field: xr.DataArray, ref: xr.Dataset, indices: np.ndarray) -> xr.DataArray:
    """Select reference cells by position, checking that the grids coincide."""
    i = xr.DataArray(ref.cell_ilat.values[indices], dims="cell")
    j = xr.DataArray(ref.cell_ilon.values[indices], dims="cell")
    cells = field.isel(lat=i, lon=j)
    if not (np.allclose(cells.lat.values, ref.cell_lat.values[indices])
            and np.allclose(cells.lon.values, ref.cell_lon.values[indices])):
        raise ValueError("The gridded data and local reference have different coordinates.")
    return cells.assign_coords(cell=ref.cell.values[indices])


def coupling_groups(ref: xr.Dataset, coupling: xr.Dataset) -> pd.DataFrame:
    """Observed coupling terciles ranked across central-U.S. cells, separately for each index."""
    indices = _central_indices(ref)
    groups = pd.DataFrame({"cell": ref.cell.values[indices]})
    for metric in G.COUPLING:
        values = _cells_on_grid(coupling[metric].sel(source="ERA5"), ref, indices).values
        groups[metric] = G._terciles(pd.Series(values), pd.Series("central", index=groups.index))
    return groups


def _grid_temperature(path: Path, stamp: str, ref: xr.Dataset, indices: np.ndarray,
                      year: int, days: np.ndarray) -> xr.DataArray:
    if not path.is_file():
        raise FileNotFoundError(f"Missing grid cache {path}; build it with the s2s_heatwave_history workflow.")
    with xr.open_dataset(path) as ds:
        if ds.attrs.get("stamp") != stamp:
            raise ValueError(f"Stale grid cache {path}; rebuild it with the s2s_heatwave_history workflow.")
        return _cells_on_grid(ds["T"].sel(year=year, day=days), ref, indices).load()


def event_anomalies(hist, ref: xr.Dataset, start: str, end: str) -> pd.DataFrame:
    """Event-mean Tmax anomalies using each source's 2012-excluded, lead-dependent climatology."""
    start, end = pd.Timestamp(start), pd.Timestamp(end)
    if start.year != end.year or end < start:
        raise ValueError("The event must be an ordered date range within one year.")
    first = pd.Timestamp(start.year, hist.cfg.init_month, 1)
    days = np.arange((start - first).days + 1, (end - first).days + 2)
    if days[0] < 1 or days[-1] > hist.cfg.n_days:
        raise ValueError("The event dates must fall within the hindcast period.")
    indices = _central_indices(ref)
    baseline = ref.isel(cell=indices).sel(year=start.year, day=days)
    stamp = hist.input_stamp + hist.cfg.stamp("map_box") + G._INPUT_VERSION
    inputs = [("ERA5", hist.data_dir / "history_grid_obs.nc", baseline.obs_clim)]
    inputs += [(source, hist.data_dir / f"history_grid_T_{source}.nc",
                baseline.model_clim.sel(source=source)) for source in hist.cfg.sources]
    rows = []
    for source, path, climatology in inputs:
        t = _grid_temperature(path, stamp, ref, indices, start.year, days)
        if "member" in t.dims:
            t = t.mean("member", skipna=True)
        values = (t - climatology).mean("day", skipna=False).values
        rows.append(pd.DataFrame({"cell": ref.cell.values[indices], "source": source, "value": values}))
    return pd.concat(rows, ignore_index=True)


def anomaly_errors(anomalies: pd.DataFrame) -> pd.DataFrame:
    """Model anomaly minus ERA5 anomaly for the same cell and event period."""
    keys = ["cell"] + (["init"] if "init" in anomalies else [])
    obs = anomalies.loc[anomalies.source == "ERA5", [*keys, "value"]].rename(columns={"value": "observed"})
    model = anomalies.loc[anomalies.source != "ERA5"].merge(
        obs, on=keys, how="left", validate="many_to_one", indicator=True)
    if (model["_merge"] != "both").any():
        raise ValueError("Some model cells have no matching ERA5 cell.")
    model["value"] = model["value"] - model["observed"]
    return model.drop(columns=["observed", "_merge"])


def f20tr_anomalies(case, ref: xr.Dataset, configs: tuple[str, ...], starts: tuple[str, ...],
                    start: str, end: str) -> pd.DataFrame:
    """F20TR event Tmax anomalies per cell and start, relative to AMIP; ERA5 uses its own climatology."""
    first, last = pd.Timestamp(start), pd.Timestamp(end)
    if first.year != last.year or last < first:
        raise ValueError("The event must be an ordered date range within one year.")
    days = pd.date_range(first, last)
    indices = _central_indices(ref)
    observed = case.obs
    mask = _cells_on_grid(observed.mask, ref, indices).values
    if not np.all(mask) or np.count_nonzero(observed.mask.values) != len(indices):
        raise ValueError("F20TR and historical central-U.S. land masks differ.")
    if not np.isin(days.values, observed.T.time.values).all():
        raise ValueError("The event extends beyond the available observed period.")
    obs = _cells_on_grid((observed.T - observed.clim.clim_obs).sel(time=days), ref, indices)
    obs = obs.mean("time", skipna=False).values
    cells = ref.cell.values[indices]
    rows = []
    for init in starts:
        rows.append(pd.DataFrame({"cell": cells, "source": "ERA5", "init": init, "value": obs}))
    for config in configs:
        field = case.field(config, case.cfg.temperature_variable)
        for init in starts:
            daily = case.on_calendar(field, init)
            if not np.isin(days.values, daily.time.values).all():
                raise ValueError(f"{config} start {init} does not cover the full event.")
            model = (daily.sel(time=days) - observed.clim.clim_amip.sel(time=days))
            model = _cells_on_grid(model, ref, indices).mean("time", skipna=False).mean("member", skipna=True)
            rows.append(pd.DataFrame({"cell": cells, "source": config, "init": init, "value": model.values}))
    return pd.concat(rows, ignore_index=True)


def historical_skill(ref: xr.Dataset, skill: xr.Dataset, stats: tuple[str, ...]) -> pd.DataFrame:
    """Per-cell historical ACC of local seasonal heat-wave statistics."""
    indices = _central_indices(ref)
    cells = ref.cell.values[indices]
    return (skill["skill"].sel(cell=cells, stat=list(stats), score="ACC")
            .to_dataframe(name="value").reset_index()[["cell", "source", "stat", "value"]])


def plot_distributions(values: pd.DataFrame, groups: pd.DataFrame, labels: dict, *,
                       sources: tuple[str, ...], metrics: tuple[str, ...], ylabel: str,
                       title: str, colors: dict[str, str], figsize=None):
    """Unweighted cell distributions by observed coupling tercile; no independence test is implied."""
    from util.heatwave_grid_skill import COUPLING_SHORT, TERCILES

    data = values.merge(groups, on="cell", how="left", validate="many_to_one", indicator=True)
    if (data["_merge"] != "both").any():
        raise ValueError("Some diagnostic cells have no coupling group.")
    columns = ("ef_t", "tci")
    fig, axes = plt.subplots(len(metrics), len(columns), squeeze=False, sharey=True,
                             figsize=figsize or (13, 4.8 * len(metrics)), layout="constrained")
    rng = np.random.default_rng(42)
    for r, metric in enumerate(metrics):
        subset = data if "stat" not in data.columns else data[data.stat == metric]
        for c, coupling in enumerate(columns):
            ax = axes[r, c]
            for x, group in enumerate(TERCILES):
                for i, source in enumerate(sources):
                    v = subset.loc[(subset[coupling] == group) & (subset.source == source), "value"].to_numpy()
                    v = v[np.isfinite(v)]
                    if not len(v):
                        raise ValueError(f"No finite values for {metric or ylabel}, {coupling}, {group}, {source}.")
                    pos = x + (i - (len(sources) - 1) / 2) * 0.23
                    color = colors[source]
                    if len(v) >= 2 and np.ptp(v) > 0:
                        body = ax.violinplot(v, positions=[pos], widths=0.21, showextrema=False)["bodies"][0]
                        body.set_facecolor(color)
                        body.set_edgecolor(color)
                        body.set_alpha(0.35)
                    ax.scatter(pos + rng.uniform(-0.035, 0.035, len(v)), v, s=8, color=color, alpha=0.5)
                    ax.plot([pos - 0.07, pos + 0.07], [np.median(v)] * 2, color=color, lw=2)
            ax.axhline(0, color="0.5", lw=0.8)
            ax.set_xticks(range(3), ["Strong", "Moderate", "Weak"])
            ax.set_xlabel("Observed coupling within central U.S.", fontsize=fs("label") * 0.8)
            ax.set_ylabel(ylabel, fontsize=fs("label") * 0.8)
            ax.set_title(f"({chr(97 + r * len(columns) + c)}) {COUPLING_SHORT[coupling]}",
                         loc="left", fontsize=fs("title") * 0.8)
            if metric:
                ax.set_title(metric, loc="right", fontsize=fs("title") * 0.8)
            ax.tick_params(labelsize=fs("tick") * 0.8)
            ax.grid(axis="y", alpha=0.25)
            ax.legend(handles=[Patch(facecolor=colors[s], alpha=0.5, label=labels.get(s, s)) for s in sources],
                      loc="best", frameon=True, fontsize=fs("legend") * 0.65)
    fig.suptitle(title, fontsize=fs("suptitle"))
    return fig


def plot_f20tr(anomalies: pd.DataFrame, errors: pd.DataFrame, groups: pd.DataFrame, labels: dict, *,
               configs: tuple[str, ...], init: str, coupling: str, colors: dict[str, str],
               title: str, figsize=None, anomaly_limits=None, error_limits=None):
    """Per-configuration event anomaly and anomaly-error distributions for one F20TR start."""
    from util.heatwave_grid_skill import COUPLING_SHORT, TERCILES

    if coupling not in COUPLING_SHORT:
        raise ValueError(f"Unknown coupling index: {coupling}")
    a = anomalies[anomalies.init == init].merge(groups, on="cell", how="left", validate="many_to_one", indicator=True)
    e = errors[errors.init == init].merge(groups, on="cell", how="left", validate="many_to_one", indicator=True)
    if (a["_merge"] != "both").any() or (e["_merge"] != "both").any():
        raise ValueError("Some diagnostic cells have no coupling group.")
    limits = []
    for data, requested in ((anomalies, anomaly_limits), (errors, error_limits)):
        finite = data.value.to_numpy()
        finite = finite[np.isfinite(finite)]
        if not len(finite):
            raise ValueError("No finite values are available for the requested F20TR diagnostic.")
        lo, hi = min(0., finite.min()), max(0., finite.max())
        pad = max((hi - lo) * 0.05, 0.1)
        limits.append(requested if requested is not None else (lo - pad, hi + pad))
    fig, axes = plt.subplots(len(configs), 2, squeeze=False, sharey="col",
                             figsize=figsize or (12, 3.2 * len(configs)), layout="constrained")
    rng = np.random.default_rng(42)
    for r, config in enumerate(configs):
        for c, (data, sources) in enumerate(((a, ("ERA5", config)), (e, (config,)))):
            ax = axes[r, c]
            for x, group in enumerate(TERCILES):
                for source in sources:
                    v = data.loc[(data[coupling] == group) & (data.source == source), "value"].to_numpy()
                    v = v[np.isfinite(v)]
                    if not len(v):
                        raise ValueError(f"No finite values for {init}, {config}, {coupling}, {group}, {source}.")
                    color = colors[group]
                    side = "low" if c == 0 and source == "ERA5" else "high" if c == 0 else "both"
                    if len(v) >= 2 and np.ptp(v) > 0:
                        body = ax.violinplot(v, positions=[x], widths=0.7, showextrema=False, side=side)["bodies"][0]
                        body.set_facecolor(color)
                        body.set_edgecolor(color)
                        body.set_alpha(0.5 if source == "ERA5" else 0.3)
                        if c == 0 and source == config:
                            body.set_hatch("///")
                    offset = -1 if side == "low" else 1 if side == "high" else 0
                    jitter = rng.uniform(0.03, 0.2, len(v)) * offset if offset else rng.uniform(-0.15, 0.15, len(v))
                    ax.scatter(x + jitter, v, s=6, color=color, alpha=0.65)
                    lo, hi = ((x - 0.28, x - 0.02) if side == "low" else
                              (x + 0.02, x + 0.28) if side == "high" else (x - 0.14, x + 0.14))
                    ax.plot([lo, hi], [np.median(v)] * 2, color="k", lw=1.5)
            ax.axhline(0, color="0.5", lw=0.8)
            ax.set_ylim(*limits[c])
            ax.set_xticks(range(3), ["Strong", "Moderate", "Weak"])
            ax.tick_params(labelsize=fs("tick") * 0.75)
            ax.grid(axis="y", alpha=0.25)
            ax.set_title(f"({chr(97 + r * 2 + c)}) {'Tmax anomaly' if c == 0 else 'Anomaly error'}",
                         loc="left", fontsize=fs("title") * 0.8)
            ax.set_title(labels.get(config, config), loc="right", fontsize=fs("title") * 0.8)
            ax.set_ylabel("K", fontsize=fs("label") * 0.8)
            if r == len(configs) - 1:
                ax.set_xlabel("Observed coupling within central U.S.", fontsize=fs("label") * 0.75)
    axes[0, 0].legend(handles=[Patch(facecolor="0.65", alpha=0.5, label="ERA5 (left)"),
                                Patch(facecolor="0.65", alpha=0.3, hatch="///", label="F20TR (right)")],
                      loc="best", fontsize=fs("legend") * 0.65)
    fig.suptitle(f"{title} | {COUPLING_SHORT[coupling]} | initialized {init}", fontsize=fs("suptitle"))
    return fig
