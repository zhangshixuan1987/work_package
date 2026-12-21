"""Land-atmosphere initialization diagnostics of the F20TR hindcasts (``hind_lead_eval`` 01, 02, 04, 05).

How the two initialization strategies, ERA5 interpolated onto the model grid (ERA5CLIMFILL: ERA5 atmosphere +
DATM-forced land) and the EAM-DART ensemble analyses (DA_COUPLED), differ in the coupled land-atmosphere state
and how that difference evolves: initial state (01), early adjustment (02), surface energy and water exchanges
(04) and land-atmosphere coupling (05). The mixed experiments DA_ATM (DART atmosphere + DATM land) and
DA_LND_CLIMFILL (ERA5 atmosphere + DART land) split the difference into atmosphere, land and interaction parts.

Variables
---------
Every variable is read per member as a (lead, lat, lon) daily field (``open_member_field``): the catalog
variables of ``util.fcst_init_data.VARIABLES`` and the ``DERIVED`` ones below, computed member by member from
their inputs. ``<H2OSOI|TSOI>_L<k>`` is soil layer k (1 = top). Derived variables with ERA5 inputs are verified
against the same formula applied to ERA5 (``open_reference_field``).

Contrasts
---------
A contrast is a weighted sum of configurations, {config: weight}: a - b is {a: 1, b: -1}; the
land-atmosphere interaction of the 2 x 2 design is {E11: 1, E10: -1, E01: -1, E00: 1}. ``combo_stats`` gives the
difference of the ensemble means averaged over the starts, its standard error (members unpaired and exchangeable,
starts independent: sqrt(sum over starts and configurations of w^2 var_c / n_c) / n_starts), the member spread
(sqrt of the mean member variance of the configurations involved) and z, as ``util.tracer_init.contrast_stats``.

Coupling (05)
-------------
Ensemble-based indices at each point and lead week over the members x starts of a season (Dirmeyer 2011;
Guo et al. 2006 for the ensemble form). Weekly means of each member are taken as departures from their start's
ensemble mean (``within_start=True``: the spread that the initialization and the model generate, free of the
start-to-start weather) or from the mean over all members and starts (as notebook 03b). For a pair (x, y):
r, slope dy/dx, and the coupling index sigma_x x slope = cov(x, y) / sigma_x (units of y): the terrestrial leg
SM -> LH (W m-2), the atmospheric leg LH -> LCL (m), and the two-legged SM -> LCL (m). Memory is
r(SM week 1, SM week w).
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import numpy as np
import pandas as pd
import xarray as xr

from configs.fcst_init_experiment_config import config_label, set_case_names
from util.fcst_init_data import (MAX_LEAD, VARIABLES, VarSpec, _subset_box, open_member_daily, open_reference,
                                 spec)

# ---------------------------------------------------------------------------
# Derived variables
# ---------------------------------------------------------------------------
EF_MIN_FLUX = 20.0       # W m-2: evaporative fraction only where LH + SH exceeds this (daily mean)
ET_MIN = 0.2             # mm day-1: transpiration fraction only where ET exceeds this
ROOT_DEPTH_M = 1.0       # SM_1M: soil water of the layers whose bottom lies within this depth


def _ratio(num, den, minimum):
    return (num / den).where(den > minimum)


def _dewpoint(q_gkg, ps_hpa):
    """Dew point (K) from specific humidity (g kg-1) and surface pressure (hPa), Magnus formula over water."""
    q = q_gkg * 1e-3
    e = (q * ps_hpa / (0.622 + 0.378 * q)).clip(min=1e-3)     # vapour pressure, hPa
    x = np.log(e / 6.1094)
    return 243.04 * x / (17.625 - x) + 273.15


def _lcl(t, q_gkg, ps_hpa):
    """Lifting condensation level height (m): 125 m K-1 x the 2-m dew-point depression (Lawrence 2005), the
    dew point from the 2-m specific humidity and surface pressure. Daily values use daily-mean T and q, as the
    ERA5 reference uses daily-mean T and dew point (daily-mean RH would bias the model LCL low)."""
    return 125.0 * (t - _dewpoint(q_gkg, ps_hpa))


def _lcl_td(t, td):
    return 125.0 * (t - td)


@dataclass(frozen=True)
class Derived:
    inputs: tuple                    # model inputs (catalog variables)
    func: Callable                   # func(dict of input fields) -> field
    units: str
    long_name: str
    ref_inputs: tuple = ()           # reference inputs (catalog variables with a reference); () = not verified
    ref_func: Callable | None = None  # default: func


DERIVED: dict[str, Derived] = {
    "RNET_ATM": Derived(("FSNS", "FLNS"), lambda d: d["FSNS"] - d["FLNS"], "W m-2",
                        "surface net radiation (EAM)", ("FSNS", "FLNS")),
    "EF_ATM": Derived(("LHFLX", "SHFLX"), lambda d: _ratio(d["LHFLX"], d["LHFLX"] + d["SHFLX"], EF_MIN_FLUX), "1",
                      "evaporative fraction LH / (LH + SH) (EAM)", ("LHFLX", "SHFLX")),
    "LCL": Derived(("TREFHT", "QREFHT", "PS"), lambda d: _lcl(d["TREFHT"], d["QREFHT"], d["PS"]), "m",
                   "lifting condensation level (daily-mean T2m and dew point)", ("TREFHT", "TD2"),
                   lambda d: _lcl_td(d["TREFHT"], d["TD2"])),
    "RNET_LND": Derived(("FSA", "FIRA"), lambda d: d["FSA"] - d["FIRA"], "W m-2", "land net radiation"),
    "GFLX": Derived(("FSA", "FIRA", "FSH", "EFLX_LH_TOT"),
                    lambda d: d["FSA"] - d["FIRA"] - d["FSH"] - d["EFLX_LH_TOT"], "W m-2",
                    "ground heat flux + snow melt + storage (land energy residual)"),
    "EF": Derived(("FSH", "EFLX_LH_TOT"), lambda d: _ratio(d["EFLX_LH_TOT"], d["EFLX_LH_TOT"] + d["FSH"],
                                                           EF_MIN_FLUX), "1", "evaporative fraction (ELM)"),
    "ET": Derived(("QVEGT", "QVEGE", "QSOIL"), lambda d: d["QVEGT"] + d["QVEGE"] + d["QSOIL"], "mm day-1",
                  "evapotranspiration"),
    "TFRAC": Derived(("QVEGT", "QVEGE", "QSOIL"),
                     lambda d: _ratio(d["QVEGT"], d["QVEGT"] + d["QVEGE"] + d["QSOIL"], ET_MIN), "1",
                     "transpiration / ET"),
    "PRECIP_LND": Derived(("RAIN", "SNOW"), lambda d: d["RAIN"] + d["SNOW"], "mm day-1", "precipitation (ELM)"),
    "DTWS": Derived(("TWS",), lambda d: d["TWS"].diff("lead", label="upper").reindex(lead=d["TWS"].lead),
                    "mm day-1", "change of terrestrial water storage"),
    "WB_RESID": Derived(("RAIN", "SNOW", "QVEGT", "QVEGE", "QSOIL", "QRUNOFF", "TWS"),
                        lambda d: (d["RAIN"] + d["SNOW"] - d["QVEGT"] - d["QVEGE"] - d["QSOIL"] - d["QRUNOFF"]
                                   - d["TWS"].diff("lead", label="upper").reindex(lead=d["TWS"].lead)),
                        "mm day-1", "P - ET - R - dTWS/dt (land water-budget residual)"),
    "SKIN_AIR": Derived(("TG", "TSA"), lambda d: d["TG"] - d["TSA"], "K", "ground minus 2-m air temperature"),
    "SM_1M": Derived(("SOILLIQ", "SOILICE"), None, "kg m-2", f"soil water of the top {ROOT_DEPTH_M:g} m"),
}
# reference-only catalog entry: ERA5 2-m dew point (daily mean) for the LCL
VARIABLES.setdefault("TD2", VarSpec("atm", "TD2", "6hourly", "daily_mean", "ERA5", "TD2", "K"))

_LAYER = re.compile(r"^(H2OSOI|TSOI)_L(\d+)$")


def is_known(variable: str) -> bool:
    return variable in DERIVED or bool(_LAYER.match(variable)) or variable in VARIABLES


def units(variable: str) -> str:
    if variable in DERIVED:
        return DERIVED[variable].units
    m = _LAYER.match(variable)
    if m:
        return spec(m.group(1)).units
    return spec(variable).units


def long_name(variable: str) -> str:
    if variable in DERIVED:
        return DERIVED[variable].long_name
    m = _LAYER.match(variable)
    if m:
        return f"{m.group(1)} layer {m.group(2)}"
    return variable


def verifiable(variable: str) -> bool:
    if variable in DERIVED:
        return bool(DERIVED[variable].ref_inputs)
    if _LAYER.match(variable):
        return False
    return bool(spec(variable).reference)


def inputs(variable: str) -> tuple:
    """Catalog variables a variable is computed from (itself for a catalog variable)."""
    if variable in DERIVED:
        return DERIVED[variable].inputs
    m = _LAYER.match(variable)
    return (m.group(1),) if m else (variable,)


def streams(variables) -> tuple:
    """(component, stream) pairs the variables are read from (for ``readiness``)."""
    out = []
    for v in variables:
        for i in inputs(v):
            s = spec(i)
            out.append((s.component, s.stream))
    return tuple(dict.fromkeys(out))


_root_layers: dict[str, xr.DataArray] = {}


def root_zone_weights(land_support_dir, depth_m: float = ROOT_DEPTH_M) -> xr.DataArray:
    """(levgrnd, lat, lon) 1 for the ELM layers whose bottom lies within ``depth_m``, else 0."""
    key = f"{land_support_dir}:{depth_m}"
    if key not in _root_layers:
        with xr.open_dataset(Path(land_support_dir) / "dzsoi_elm.nc") as ds:
            dz = ds["DZSOI"].load()
        w = (dz.cumsum("levgrnd") <= depth_m + 1e-6).astype("float32").where(dz.notnull())
        _root_layers[key] = w
    return _root_layers[key]


def open_member_field(config: str, init, member: str, variable: str, *, max_lead: int = MAX_LEAD, data_root,
                      land_support_dir, box: dict | None = None) -> xr.DataArray:
    """(lead, lat, lon) daily field of one member: a catalog, derived or soil-layer variable."""
    kw = dict(max_lead=max_lead, data_root=data_root, land_support_dir=land_support_dir, box=box)
    m = _LAYER.match(variable)
    if m:
        f = open_member_daily(config, init, member, m.group(1), **kw)
        return f.isel(levgrnd=int(m.group(2)) - 1, drop=True).rename(variable).assign_attrs(units=units(variable))
    if variable == "SM_1M":
        liq = open_member_daily(config, init, member, "SOILLIQ", **kw)
        ice = open_member_daily(config, init, member, "SOILICE", **kw)
        w = root_zone_weights(land_support_dir)
        w = _subset_box(w.to_dataset(name="w"), box)["w"] if box is not None else w
        from util.fcst_init_data import _normalize
        w = _normalize(w).reindex(lat=liq.lat, lon=liq.lon, method="nearest", tolerance=0.01)
        n = int(w.sizes["levgrnd"])
        total = (liq + ice).isel(levgrnd=slice(0, n))
        out = (total * w.assign_coords(levgrnd=total.levgrnd).values[None]).sum("levgrnd", min_count=1)
        return out.rename(variable).assign_attrs(units=units(variable))
    if variable in DERIVED:
        d = DERIVED[variable]
        fields = {i: open_member_daily(config, init, member, i, **kw) for i in d.inputs}
        return d.func(fields).astype("float32").rename(variable).assign_attrs(units=d.units)
    return open_member_daily(config, init, member, variable, **kw)


def open_reference_field(variable: str, inits, *, max_lead: int = MAX_LEAD, observation_root) -> xr.DataArray:
    """(init, lead, lat, lon) reference of a catalog or derived variable."""
    if variable not in DERIVED:
        return open_reference(variable, inits, max_lead=max_lead, observation_root=observation_root)
    d = DERIVED[variable]
    if not d.ref_inputs:
        raise ValueError(f"{variable} has no reference")
    fields = {i: open_reference(i, inits, max_lead=max_lead, observation_root=observation_root)
              for i in d.ref_inputs}
    out = (d.ref_func or d.func)(fields)
    return out.astype("float32").rename(variable).assign_attrs(units=d.units)


def load_member(args):
    """One (start, member) field, loaded: (lead, lat, lon) (a process-pool task)."""
    config, init, member, variable, n_days, box, data_root, land_support_dir, names = args
    set_case_names(names)
    da = open_member_field(config, init, member, variable, max_lead=n_days, data_root=data_root,
                           land_support_dir=land_support_dir, box=box)
    return da.drop_vars("time", errors="ignore").load()


# ---------------------------------------------------------------------------
# 6-hourly series of the first days (02)
# ---------------------------------------------------------------------------
SIXHOURLY_DERIVED = {
    "RNET_ATM": (("FSNS", "FLNS"), lambda d: d["FSNS"] - d["FLNS"], "W m-2"),
    "EF_ATM": (("LHFLX", "SHFLX"), lambda d: _ratio(d["LHFLX"], d["LHFLX"] + d["SHFLX"], EF_MIN_FLUX), "1"),
    "LCL": (("TREFHT", "QREFHT", "PS"), lambda d: _lcl(d["TREFHT"], d["QREFHT"], d["PS"]), "m"),
    "BOWEN": (("SHFLX", "LHFLX"), lambda d: _ratio(d["SHFLX"], d["LHFLX"], 5.0), "1"),
}
_6H_UNITS = {"PRECT": ("mm day-1", 86400.0 * 1000.0), "QREFHT": ("g kg-1", 1000.0), "CLDLOW": ("1", 1.0),
             "PS": ("hPa", 0.01)}


def open_member_6hourly(config: str, init, member: str, variable: str, *, n_days: int, data_root,
                        box: dict | None = None) -> xr.DataArray:
    """(lead, lat, lon) 6-hour means of the first ``n_days`` days of one member; ``lead`` in days since the
    start at the interval centre (0.125, 0.375, ...). Values as written by EAM, except PRECT (mm day-1) and
    QREFHT (g kg-1); derived ones from ``SIXHOURLY_DERIVED``."""
    from configs.fcst_init_experiment_config import ts_file
    from util.time_labels import label_by_interval_start

    if variable in SIXHOURLY_DERIVED:
        names, func, u = SIXHOURLY_DERIVED[variable]
        fields = {n: open_member_6hourly(config, init, member, n, n_days=n_days, data_root=data_root, box=box)
                  for n in names}
        return func(fields).astype("float32").rename(variable).assign_attrs(units=u)
    path = ts_file(config, init, member, variable, "atm", "6hourly", data_root)
    ds = _subset_box(xr.open_dataset(path), box)
    field = label_by_interval_start(ds, ds[variable])        # stamped at each interval's start
    t0 = np.datetime64(pd.Timestamp(np.datetime64(init, "D")))
    hours = (field.time.values - t0) / np.timedelta64(1, "h")
    keep = (hours >= 0) & (hours < 24 * n_days)
    field = field.isel(time=np.flatnonzero(keep))
    lead = (hours[keep] + 3.0) / 24.0
    from util.fcst_init_data import _normalize
    field = _normalize(field.assign_coords(time=lead).rename(time="lead"))
    u, factor = _6H_UNITS.get(variable, (ds[variable].attrs.get("units", ""), 1.0))
    out = (field * factor).astype("float32") if factor != 1.0 else field.astype("float32")
    return out.rename(variable).assign_attrs(units=u)


def load_member_6hourly(args):
    config, init, member, variable, n_days, box, data_root, names = args
    set_case_names(names)
    return open_member_6hourly(config, init, member, variable, n_days=n_days, data_root=data_root,
                               box=box).load()


# ---------------------------------------------------------------------------
# Weighted contrasts of configurations
# ---------------------------------------------------------------------------
def combo_stats(fields: dict, weights: dict) -> xr.Dataset:
    """``delta``, ``se``, ``spread``, ``z`` of sum_c w_c x ensemble mean_c, from (init, member, ...) fields
    ({config: field}) of ensembles started on the same dates (members unpaired; starts independent)."""
    from util.tracer_init import _stats

    diff = var = mvar = None
    used = 0
    for c, w in weights.items():
        if w == 0:
            continue
        f = fields[c]
        m, v, n = f.mean("member"), f.var("member", ddof=1), f.sizes["member"]
        diff = w * m if diff is None else diff + w * m
        var = w * w * v / n if var is None else var + w * w * v / n
        mvar = v if mvar is None else mvar + v
        used += 1
    return _stats(diff, var, mvar / used)


def combo_stats_windows(summaries: dict, weights: dict) -> xr.Dataset:
    """As ``combo_stats`` for the lead-window maps (``win_mean``, ``win_var``) of summaries ({config: Dataset})."""
    from util.tracer_init import _stats

    diff = var = mvar = None
    used = 0
    for c, w in weights.items():
        if w == 0:
            continue
        s = summaries[c]
        n = s.sizes["member"]
        diff = w * s.win_mean if diff is None else diff + w * s.win_mean
        var = w * w * s.win_var / n if var is None else var + w * w * s.win_var / n
        mvar = s.win_var if mvar is None else mvar + s.win_var
        used += 1
    return _stats(diff, var, mvar / used)


def contrast_text(weights: dict) -> str:
    """'E3SM-DART/DART - E3SM-ERA5/DATM'; terms in the order given, figure labels of the configurations."""
    out = ""
    for c, w in weights.items():
        if w == 0:
            continue
        sign = "-" if w < 0 else "+"
        coef = "" if abs(w) == 1 else f"{abs(w):g} "
        out += (f" {sign} " if out else ("-" if w < 0 else "")) + coef + config_label(c)
    return out


# ---------------------------------------------------------------------------
# Initial spread and initial imbalance (01)
# ---------------------------------------------------------------------------
def spread_table(summaries: dict, lead: int = 1) -> pd.DataFrame:
    """(config, region): ensemble mean and member spread (sqrt of the mean member variance over the starts) of
    the regional means on ``lead``; ``summaries``: {config: summary with ``reg`` (init, member, lead, region)}."""
    rows = []
    for c, s in summaries.items():
        r = s.reg.sel(lead=lead)
        for reg in r.region.values:
            x = r.sel(region=reg)
            rows.append(dict(config=c, region=str(reg), mean=float(x.mean()),
                             spread=float(np.sqrt(x.var("member", ddof=1).mean("init")))))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Ensemble coupling indices (05)
# ---------------------------------------------------------------------------
def weekly_anomalies(field: xr.DataArray, within_start: bool = True) -> xr.DataArray:
    """(init, member, week, ...) weekly means (weeks of complete lead days) minus the mean over members of each
    start (``within_start``) or over all members and starts."""
    from util.fcst_init_skill import weekly_means

    w = weekly_means(field)
    return w - (w.mean("member") if within_start else w.mean(("init", "member")))


def pair_indices(x: xr.DataArray, y: xr.DataArray, dims=("init", "member")) -> xr.Dataset:
    """r, slope dy/dx, sigma_x, sigma_y and the coupling index cov(x, y) / sigma_x (units of y) over ``dims``."""
    x, y = x - x.mean(dims), y - y.mean(dims)
    ok = x.notnull() & y.notnull()
    x, y = x.where(ok), y.where(ok)
    cov = (x * y).mean(dims)
    sx, sy = np.sqrt((x ** 2).mean(dims)), np.sqrt((y ** 2).mean(dims))
    good = (sx > 0) & (sy > 0)
    return xr.Dataset({"r": (cov / (sx * sy)).where(good), "slope": (cov / sx ** 2).where(sx > 0),
                       "index": (cov / sx).where(sx > 0), "sigma_x": sx, "sigma_y": sy})


def coupling_set(weekly: dict, pairs: dict, memory_variable: str | None) -> xr.Dataset:
    """(pair, metric, week, lat, lon) of every pair ({name: (x, y)}) of weekly anomalies ({variable: field}) and
    the soil-moisture ``memory`` (r of week 1 with week w)."""
    out = {}
    for name, (a, b) in pairs.items():
        ds = pair_indices(weekly[a], weekly[b])
        for k in ds.data_vars:
            out[f"{name}__{k}"] = ds[k]
    if memory_variable is not None:
        sm = weekly[memory_variable]
        out["memory__r"] = pair_indices(sm.sel(week=1, drop=True), sm)["r"]
    ds = xr.Dataset(out).astype("float32")
    first = next(iter(weekly.values()))
    return ds.assign_attrs(n_samples=int(first.sizes["init"] * first.sizes["member"]))


def critical_r(n: int, alpha: float = 0.05) -> float:
    """Two-sided critical correlation for ``n`` independent samples."""
    from scipy import stats

    t = stats.t.ppf(1 - alpha / 2, n - 2)
    return float(t / np.sqrt(n - 2 + t * t))


def regional_mean(field: xr.DataArray, mask: xr.DataArray) -> xr.DataArray:
    """cos-lat weighted mean over the points of ``mask`` where ``field`` is valid."""
    w = np.cos(np.deg2rad(field.lat)) * mask
    w = w.where(field.notnull())
    return (field * w).sum(("lat", "lon")) / w.sum(("lat", "lon"))


__all__ = ["DERIVED", "Derived", "is_known", "units", "long_name", "verifiable", "inputs", "streams",
           "open_member_field", "open_reference_field", "load_member", "open_member_6hourly", "load_member_6hourly",
           "SIXHOURLY_DERIVED", "combo_stats", "combo_stats_windows", "contrast_text", "spread_table",
           "weekly_anomalies", "pair_indices", "coupling_set", "critical_r", "regional_mean", "root_zone_weights"]


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def early_axes(fig, n_days: int) -> None:
    """Lead axis of the 6-hourly figures: 0..n_days, daily ticks (the shared helpers start at day 1)."""
    for ax in fig.axes:
        if ax.get_xlabel() or ax.lines:
            ax.set_xlim(0, n_days)
            ax.set_xticks(range(0, n_days + 1))


def plot_profiles(summaries: dict, *, variables_by_kind: dict, seasons, region: str, region_label: str, lead: int = 1,
                  depths=None, reference: str | None = None):
    """Soil profiles on ``lead``: one column per kind ({"H2OSOI": [H2OSOI_L1..], "TSOI": [...]}) and season; each
    configuration's mean over starts and members, and (``reference``) the difference from that configuration in
    a second row. ``summaries[(season, config, variable)]``: summary Dataset (``reg``)."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    from configs.fcst_init_experiment_config import STYLE_MAP
    from util.fcst_init_plotting import LEGEND_BOX, SEASON_PANEL, fig_size

    kinds = list(variables_by_kind)
    configs = list(dict.fromkeys(c for _, c, _ in summaries))
    nrow = 2 if reference else 1
    fig, axes = plt.subplots(nrow, len(kinds) * len(seasons), figsize=fig_size(3.6 * len(kinds) * len(seasons),
                                                                                4.4 * nrow),
                             squeeze=False, sharey=True, layout="constrained")
    k = 0
    for a, kind in enumerate(kinds):
        vs = variables_by_kind[kind]
        z = np.asarray(depths[: len(vs)]) if depths is not None else np.arange(1, len(vs) + 1)
        for b, s in enumerate(seasons):
            col = a * len(seasons) + b
            ref_profile = None
            if reference:
                ref_profile = np.array([float(summaries[s, reference, v].reg.sel(region=region, lead=lead).mean())
                                        for v in vs])
            for c in configs:
                if (s, c, vs[0]) not in summaries:
                    continue
                prof = np.array([float(summaries[s, c, v].reg.sel(region=region, lead=lead).mean()) for v in vs])
                st = STYLE_MAP.get(c, dict(color="0.3"))
                axes[0, col].plot(prof, z, marker="o", markersize=3, **st)
                if reference:
                    axes[1, col].plot(prof - ref_profile, z, marker="o", markersize=3, **st)
            for r in range(nrow):
                ax = axes[r, col]
                ax.set_title(f"({'abcdefghijklmnop'[k]}) {kind}{' - ' + config_label(reference) if r else ''}",
                             loc="left")
                ax.set_title(SEASON_PANEL.get(s, s), loc="right")
                if r:
                    ax.axvline(0, color="k", linewidth=0.8)
                k += 1
            axes[-1, col].set_xlabel(f"{kind} [{units(vs[0])}]")
    for ax in axes[:, 0]:
        ax.set_ylabel("Depth [m]" if depths is not None else "Layer")
        ax.invert_yaxis() if not ax.yaxis_inverted() else None
    if depths is not None:
        for ax in axes.flat:
            ax.set_yscale("log")
    handles = [Line2D([], [], **STYLE_MAP.get(c, dict(color="0.3"))) for c in configs]
    fig.legend(handles, [config_label(c) for c in configs], loc="outside lower center", ncols=min(len(configs), 6),
               **LEGEND_BOX)
    fig.suptitle(f"Soil profiles on lead day {lead} (mean over starts and members), {region_label}")
    return fig


def plot_partition_bars(summaries: dict, parts: dict, *, seasons, region: str, region_label: str, windows: dict,
                        total: str | None = None, title: str = ""):
    """Stacked bars of the lead-window regional means of ``parts`` ({variable: sign}) for each configuration
    (bars) and window (groups), seasons in columns; ``total`` drawn as a black tick. ``summaries[(season, config,
    variable)]``: summary Dataset with ``reg`` (init, member, lead, region)."""
    import matplotlib.pyplot as plt

    from util.fcst_init_plotting import LEGEND_BOX, SEASON_PANEL, fig_size

    configs = list(dict.fromkeys(c for _, c, _ in summaries))
    colors = plt.get_cmap("tab10").colors
    fig, axes = plt.subplots(1, len(seasons), figsize=fig_size(7.5 * len(seasons), 4.8), squeeze=False, sharey=True,
                             layout="constrained")
    nc = len(configs)
    width = 0.8 / nc
    for j, s in enumerate(seasons):
        ax = axes[0, j]
        for wi, (wname, (a, b)) in enumerate(windows.items()):
            for ci, c in enumerate(configs):
                x = wi + (ci - (nc - 1) / 2) * width
                pos = neg = 0.0
                for pi, (v, sign) in enumerate(parts.items()):
                    if (s, c, v) not in summaries:
                        continue
                    r = summaries[s, c, v].reg.sel(region=region).sel(lead=slice(a, b))
                    val = sign * float(r.mean())
                    base = pos if val >= 0 else neg
                    ax.bar(x, val, width * 0.9, bottom=base, color=colors[pi % 10],
                           edgecolor="k" if c in ("DA_COUPLED", "ERA5CLIMFILL") else "none", linewidth=0.6)
                    if val >= 0:
                        pos += val
                    else:
                        neg += val
                if total and (s, c, total) in summaries:
                    t = float(summaries[s, c, total].reg.sel(region=region).sel(lead=slice(a, b)).mean())
                    ax.plot([x - width * 0.45, x + width * 0.45], [t, t], color="k", linewidth=2)
        ax.set_xticks(range(len(windows)))
        ax.set_xticklabels(list(windows))
        ax.axhline(0, color="k", linewidth=0.8)
        ax.set_title(SEASON_PANEL.get(s, s), loc="right")
        ax.set_title(f"({'abcdefgh'[j]}) bars: " + ", ".join(config_label(c) for c in configs), loc="left",
                     fontsize="small")
    from matplotlib.patches import Patch
    handles = [Patch(color=colors[i % 10]) for i in range(len(parts))]
    labels = [("-" if sg < 0 else "") + v for v, sg in parts.items()]
    if total:
        from matplotlib.lines import Line2D
        handles.append(Line2D([], [], color="k", linewidth=2))
        labels.append(total)
    fig.legend(handles, labels, loc="outside lower center", ncols=min(len(labels), 6), **LEGEND_BOX)
    axes[0, 0].set_ylabel(units(next(iter(parts))))
    fig.suptitle(f"{title}, {region_label}" if title else region_label)
    return fig


def plot_coupling_weekly(table: pd.DataFrame, indices, *, seasons, region: str, region_label: str, labels: dict,
                         r_crit: float | None = None):
    """Regional coupling indices by lead week: rows ``indices`` (``<pair>__<metric>``), columns ``seasons``;
    ``table``: config, season, region, index, week, value."""
    from util.fcst_init_plotting import _legend, _season_grid

    t = table[table.region == region]
    indices = [i for i in indices if i in set(t["index"])]
    fig, axes = _season_grid([labels.get(i, i) for i in indices], seasons)
    configs = list(dict.fromkeys(t.config))
    from configs.fcst_init_experiment_config import STYLE_MAP
    for i, name in enumerate(indices):
        for j, s in enumerate(seasons):
            ax = axes[i, j]
            for c in configs:
                d = t[(t.config == c) & (t.season == s) & (t["index"] == name)].sort_values("week")
                ax.plot(d.week, d.value, marker="o", markersize=4, **STYLE_MAP.get(c, dict(color="0.3")))
            ax.axhline(0, color="k", linewidth=0.8)
            if r_crit is not None and name.endswith("__r"):
                for y in (-r_crit, r_crit):
                    ax.axhline(y, color="0.5", linestyle="--", linewidth=0.8)
            ax.set_xticks(sorted(set(t.week)))
    for ax in axes[-1]:
        ax.set_xlabel("Lead week")
    _legend(fig, configs)
    fig.suptitle(f"Ensemble land-atmosphere coupling by lead week, {region_label}")
    return fig
