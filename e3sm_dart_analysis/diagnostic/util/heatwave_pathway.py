"""Early verification and the land pathway of the 2012 heat wave hindcasts (``jupyter/hind_heatwave_2012`` 10, 11).

The EAM-DART analyses exist for the May starts only (the cycled DART run ends on 1 June 2012), so the June onset
cannot be tested at short range. These products ask instead whether DART initialization adds information in May,
whether it persists, and whether it reaches the onset through the land (``METHODS.md`` section 4b).

10, early verification (``EarlyVerification``): per configuration, start, window and variable, over the map box
(all points) and the region's land points: RMSE and mean error of the ensemble mean and the member spread against
the variable's reference. Windows: lead days 1-5, 6-10, 11-20 and the calendar phases of the event (pre-onset week,
onset phase). Contrasts a - b of the RMSE pooled over the starts (sqrt of the mean MSE), with 5-95 % intervals from
resampling the members of each configuration (``verify_boot``). ERA5 is not a neutral reference for the runs started
from ERA5 (their first days are close to it by construction); GPCP, IMERG and the NOAA OLR CDR are independent of
both initializations.

11, land pathway (``LandPathway``): regional means of every member on the event's calendar days, reduced to
stages: days 1-10 (where an initialization difference enters), the antecedent period (start to the day before
the pre-onset week: accumulated rain, mean shortwave down), the pre-onset week (soil water, fluxes, evaporative
fraction) and the onset phase (fluxes, onset warming from 04). Then (a) contrasts of the ensemble means along the
chain, (b) member-level links within each configuration and start (departures from their ensemble mean, pooled),
and (c) the model chain against the references where one exists (GPCP/IMERG rain, ERA5 fluxes and shortwave,
ESA CCI surface soil moisture).
"""
from __future__ import annotations

import zlib
from functools import cached_property

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from configs.fcst_init_experiment_config import config_label, relabel
from util.heatwave_case import calendar, observed_box


def region_mean(da: xr.DataArray, weights: xr.DataArray, min_cover: float = 0.5) -> xr.DataArray:
    """Weighted mean over lat/lon of the valid points (NaN where they hold less than ``min_cover`` of the weight)."""
    w = weights.reindex_like(da.isel({d: 0 for d in da.dims if d not in ("lat", "lon")}, drop=True))
    ww = w.where(da.notnull(), 0.0)
    cover = ww.sum(("lat", "lon")) / w.sum()
    return ((da * ww).sum(("lat", "lon")) / ww.sum(("lat", "lon"))).where(cover >= min_cover)
from util.hind_case_io import cached_table

REFERENCE_NAMES = {"PRECT": "GPCP V3.3", "PRECT_IMERG": "IMERG", "FLUT": "NOAA OLR CDR", "SOILM_5CM": "ESA CCI"}
INDEPENDENT = {"PRECT", "PRECT_IMERG", "FLUT"}         # independent of both initializations
MODEL_VARIABLE = {"PRECT_IMERG": "PRECT"}               # model field verified against a second reference
UNITS = {"TREFHT": "K", "TMQ": "kg m-2", "T850": "K", "Q850": "g kg-1", "U850": "m s-1", "V850": "m s-1",
         "Z500": "m", "U200": "m s-1", "PRECT": "mm day-1", "PRECT_IMERG": "mm day-1", "FLUT": "W m-2"}


def reference_name(variable: str) -> str:
    return REFERENCE_NAMES.get(variable, "ERA5")


def _seed(*keys) -> int:
    return zlib.crc32("|".join(map(str, keys)).encode())


def window_scores(x: np.ndarray, o: np.ndarray, w: np.ndarray, n_boot: int, seed: int) -> dict:
    """Ensemble-mean MSE, mean error and member variance of ``x`` (member, time, lat, lon) against ``o`` (time, lat,
    lon) with area weights ``w`` (lat, lon), and ``n_boot`` MSEs of member-resampled ensemble means."""
    valid = np.isfinite(o) & np.isfinite(x).all(0)
    W = (w[None] * valid)[valid]
    if W.sum() == 0:
        return dict(mse=np.nan, bias=np.nan, var=np.nan, mse_boot=np.full(n_boot, np.nan), n_days=0)
    X, O = x[:, valid], o[valid]                        # (member, point-day), (point-day)
    W = W / W.sum()
    e = X.mean(0) - O
    m = X.shape[0]
    rng = np.random.default_rng(seed)
    counts = np.zeros((n_boot, m))
    idx = rng.integers(0, m, size=(n_boot, m))
    np.add.at(counts, (np.repeat(np.arange(n_boot), m), idx.ravel()), 1.0 / m)
    eb = counts @ X - O[None]
    return dict(mse=float(W @ e ** 2), bias=float(W @ e), var=float(W @ X.var(0, ddof=1)),
                mse_boot=(eb ** 2) @ W, n_days=int(valid.any((1, 2)).sum()))


class EarlyVerification:
    """Heat wave notebook 10 (see the module docstring); ``case`` is a ``HeatwaveCase``."""

    def __init__(self, case):
        self.case, self.cfg = case, case.cfg
        self.configs = [c for c in case.scored]

    def windows(self) -> dict:
        """{name: ("lead", lo, hi) | ("calendar", first day, last day)}."""
        o, cfg = self.case.obs, self.cfg
        onset = pd.Timestamp(o.window[0])
        out = {k: ("lead", lo, hi) for k, (lo, hi) in cfg.verify_windows.items()}
        out["pre-onset"] = ("calendar", onset - pd.Timedelta(days=cfg.pre_onset_days), onset - pd.Timedelta(days=1))
        out["onset phase"] = ("calendar", onset, pd.Timestamp(o.peak))
        return out

    @cached_property
    def references(self) -> dict:
        cfg, p = self.cfg, self.cfg.paths
        out = {}
        for v in cfg.verify_variables:
            out[v] = observed_box(v, *cfg.obs_period, cfg.map_box, observation_root=p.observation_root)
        return out

    def _build(self):
        case, cfg = self.case, self.cfg
        domains = {"box": np.cos(np.deg2rad(case.obs.T.lat.values))[:, None] * np.ones(case.obs.T.shape[1:]),
                   "region": case.obs.w.values}
        wins = self.windows()
        rows, boots = [], {}
        for v in cfg.verify_variables:
            ref = self.references[v]
            for c in self.configs:
                f = case.field(c, MODEL_VARIABLE.get(v, v))
                for init in case.inits:
                    x = f.sel(init=np.datetime64(init, "ns"))
                    days = calendar(init, x.lead.values).astype("datetime64[ns]")
                    for wn, (kind, a, b) in wins.items():
                        if kind == "lead":
                            sel = (x.lead.values >= a) & (x.lead.values <= b)
                        else:
                            sel = (days >= np.datetime64(a, "ns")) & (days <= np.datetime64(b, "ns"))
                        if not sel.any():
                            continue
                        xs = x.isel(lead=np.where(sel)[0]).values
                        os_ = ref.reindex(time=days[sel]).values
                        for dn, w in domains.items():
                            r = window_scores(xs, os_, w, cfg.verify_boot, _seed(v, c, init, wn, dn))
                            boots[v, c, str(init)[:10], wn, dn] = r.pop("mse_boot")
                            rows.append(dict(variable=v, reference=reference_name(v), independent=v in INDEPENDENT,
                                             config=c, init=str(init)[:10], window=wn, domain=dn, **r))
        scores = pd.DataFrame(rows)
        scores["rmse"], scores["spread"] = np.sqrt(scores.mse), np.sqrt(scores["var"])
        crow = []
        for v in cfg.verify_variables:
            for wn in wins:
                for dn in domains:
                    def pooled(c):
                        b = [boots[k] for k in boots if k[0] == v and k[1] == c and k[3] == wn and k[4] == dn]
                        s = scores[(scores.variable == v) & (scores.config == c) & (scores.window == wn)
                                   & (scores.domain == dn)]
                        return (np.sqrt(s.mse.mean()), np.sqrt(np.mean(b, axis=0))) if b else (np.nan, None)
                    for a, b in cfg.verify_contrasts:
                        if a not in self.configs or b not in self.configs:
                            continue
                        (ra, ba), (rb, bb) = pooled(a), pooled(b)
                        if ba is None or bb is None:
                            continue
                        d = ba - bb
                        crow.append(dict(variable=v, reference=reference_name(v), independent=v in INDEPENDENT,
                                         window=wn, domain=dn, contrast=f"{a} - {b}", rmse_a=ra, rmse_b=rb,
                                         diff=ra - rb, lo=np.nanquantile(d, 0.05), hi=np.nanquantile(d, 0.95),
                                         rel=(ra - rb) / rb))
        return scores, pd.DataFrame(crow)

    @property
    def stamp(self) -> str:
        keys = ("verify_windows", "verify_variables", "verify_contrasts", "verify_boot", "pre_onset_days")
        return self.case.metrics_stamp + self.cfg.stamp(*keys)

    @cached_property
    def products(self) -> tuple:
        """(scores, contrasts), cached together in ``early_scores.csv`` and ``early_contrasts.csv``."""
        from util.hind_case_io import write_table
        paths = [self.case.data_dir / n for n in ("early_scores.csv", "early_contrasts.csv")]
        stamps = [p.with_name(p.name + ".stamp") for p in paths]
        if not self.case.force and all(st.exists() and st.read_text() == self.stamp for st in stamps):
            print(f"[READ] {paths[0]}, {paths[1].name}")
            return tuple(pd.read_csv(p) for p in paths)
        out = []
        for table, p, st in zip(self._build(), paths, stamps):
            write_table(table, p)
            st.write_text(self.stamp)
            out.append(pd.read_csv(p))
        return tuple(out)

    def outcomes(self, domain: str = "region") -> pd.DataFrame:
        """Per contrast and variable: early (days 1-10) and onset-phase result, and the outcome class of the
        planning table (``METHODS.md`` section 4b). Negative differences: a has the smaller error."""
        c = self.products[1]
        c = c[c.domain == domain]
        early_w, late_w = list(self.cfg.verify_windows)[:2], "onset phase"

        def verdict(g):
            if g.empty:
                return "n/a"
            if (g.hi < 0).any():
                return "better" if not (g.lo > 0).any() else "mixed"
            if (g.lo > 0).any():
                return "worse"
            return "no difference"
        rows = []
        for (con, v), g in c.groupby(["contrast", "variable"], sort=False):
            e, late = verdict(g[g.window.isin(early_w)]), verdict(g[g.window == late_w])
            if e == "better":
                cls = "early benefit persists" if late == "better" else "early benefit does not persist"
            elif e == "worse":
                cls = "early degradation"
            elif e == "mixed":
                cls = "mixed early signal (better in one window, worse in another)"
            else:
                cls = "no early benefit detected"
            rows.append(dict(contrast=con, variable=v, reference=reference_name(v), early=e, onset_phase=late,
                             outcome=cls))
        return pd.DataFrame(rows)


def _window_label(w: str) -> str:
    return w.replace("days ", "d")


def plot_rmse_by_window(cfg, scores: pd.DataFrame, variables, configs, styles: dict, *, domain: str, title=None,
                        figsize=None):
    """RMSE of the ensemble mean (solid, markers) and member spread (dashed) pooled over the starts, per window;
    * marks a reference independent of both initializations."""
    from util import heatwave_history as H
    from util.heatwave_case import _letter
    s = scores[scores.domain == domain]
    wins = list(dict.fromkeys(s.window))
    ncol = 4
    nrow = int(np.ceil(len(variables) / ncol))
    fig, axes = H._panel_grid(nrow, ncol, figsize=figsize, sharex=True, dates=False, aspect=0.7, panel_width=4.6)
    for k, (ax, v) in enumerate(zip(axes.flat, variables)):
        for c in configs:
            g = s[(s.variable == v) & (s.config == c)].groupby("window", sort=False)
            col = styles.get(c, {}).get("color")
            ax.plot(range(len(wins)), np.sqrt(g.mse.mean()).reindex(wins).values, "-o", color=col, lw=H._lw(1.8),
                    ms=6 * H._lw(1.0))
            ax.plot(range(len(wins)), np.sqrt(g["var"].mean()).reindex(wins).values, "--", color=col, lw=H._lw(1.2))
        star = " *" if v in INDEPENDENT else ""
        H._style_panel(ax, cfg, f"{_letter(k)} {v} vs {reference_name(v)}{star}", UNITS.get(v, ""), dates=False,
                       grid="y")
        ax.set_xticks(range(len(wins)), [_window_label(w) for w in wins], rotation=35, ha="right")
        ax.set_ylim(bottom=0)
    for ax in list(axes.flat)[len(variables):]:
        ax.set_visible(False)
    for k in range(len(variables)):
        if k + ncol >= len(variables):
            axes.flat[k].tick_params(labelbottom=True)
    handles = [H._line(styles.get(c, {}).get("color", "0.4"), config_label(c), marker="o") for c in configs]
    handles += [H._line("0.3", "ensemble-mean RMSE", marker="o", lw=1.8), H._line("0.3", "member spread", ls="--", lw=1.2),
                H._patch("white", "* reference independent of both initializations", edgecolor="white")]
    H._shared_legend(fig, handles, title)
    return fig


def plot_contrast_matrix(cfg, contrasts: pd.DataFrame, variables, contrast_names, *, domain: str, title=None,
                         figsize=None):
    """One panel per contrast: relative RMSE difference (a - b) / b per variable (rows) and window (columns);
    numbers in %, bold and boxed where the 5-95 % interval excludes zero. Blue: a has the smaller error."""
    from util import heatwave_history as H
    from util.fcst_init_plotting import fs
    from util.heatwave_case import _letter
    c = contrasts[contrasts.domain == domain]
    wins = list(dict.fromkeys(c.window))
    n = len(contrast_names)
    ncol = min(n, 4)
    nrow = int(np.ceil(n / ncol))
    pw = 0.75 * len(wins) + 0.6
    fig, axes = H._panel_grid(nrow, ncol, figsize=figsize, sharex=True, sharey=True, dates=False, legend=False,
                              panel_width=pw, aspect=0.42 * len(variables) / pw)
    lim = 0.3
    im = None
    for k, (ax, con) in enumerate(zip(axes.flat, contrast_names)):
        g = c[c.contrast == con]
        M = np.full((len(variables), len(wins)), np.nan)
        S = np.zeros_like(M, dtype=bool)
        for i, v in enumerate(variables):
            for j, w in enumerate(wins):
                r = g[(g.variable == v) & (g.window == w)]
                if not r.empty:
                    M[i, j] = r.rel.iloc[0]
                    S[i, j] = bool(r.hi.iloc[0] < 0 or r.lo.iloc[0] > 0)
        im = ax.imshow(M, cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                if np.isfinite(M[i, j]):
                    ax.text(j, i, f"{100 * M[i, j]:+.0f}", ha="center", va="center", fontsize=fs("cell"),
                            fontweight="bold" if S[i, j] else "normal")
                    if S[i, j]:
                        ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, lw=H._lw(1.5), ec="k"))
        H._style_panel(ax, cfg, f"{_letter(k)} {relabel(con)}", "", dates=False, grid=False)
        ax.set_xticks(range(len(wins)), [_window_label(w) for w in wins], rotation=35, ha="right")
        ax.set_yticks(range(len(variables)), [f"{v}{' *' if v in INDEPENDENT else ''}" for v in variables])
    for ax in list(axes.flat)[n:]:
        ax.set_visible(False)
    for k in range(n):
        if k + ncol >= n:
            axes.flat[k].tick_params(labelbottom=True)
    cb = fig.colorbar(im, ax=axes, orientation="horizontal", shrink=0.5, aspect=40,
                      format=lambda x, _: f"{100 * x:+.0f}%")
    cb.set_label("RMSE change (a - b) / b; blue: a better; boxed: 5-95 % interval excludes 0; * independent reference",
                 fontsize=fs("label"))
    cb.ax.tick_params(labelsize=fs("tick"))
    if title:
        fig.suptitle(title, fontsize=fs("suptitle"))
    return fig


# ---------------------------------------------------------------------------
# 11: land pathway
# ---------------------------------------------------------------------------
CHAIN = [  # (column, label, units): the order of the pathway
    ("PRECT_d1_10", "rain, days 1-10", "mm day-1"),
    ("SM_1M_d1", "root-zone soil water (1 m), day 1", "kg m-2"),
    ("SOILM_5CM_d1", "surface soil moisture (5 cm), day 1", "m3 m-3"),
    ("PRECT_ante", "rain, start to pre-onset (accumulated)", "mm"),
    ("PRECT_common", "rain, common period (latest start to pre-onset, accumulated)", "mm"),
    ("FSDS_ante", "shortwave down, start to pre-onset", "W m-2"),
    ("FSDS_common", "shortwave down, common period", "W m-2"),
    ("SM_1M_pre", "root-zone soil water, pre-onset week", "kg m-2"),
    ("SOILM_5CM_pre", "surface soil moisture, pre-onset week", "m3 m-3"),
    ("EF_pre", "evaporative fraction (ELM), pre-onset week", "1"),
    ("EF_ATM_pre", "evaporative fraction (EAM), pre-onset week", "1"),
    ("TURB_pre", "turbulent flux LH + SH (available-energy proxy), pre-onset week", "W m-2"),
    ("SHFLX_pre", "sensible heat flux, pre-onset week", "W m-2"),
    ("SHFLX_onset", "sensible heat flux, onset phase", "W m-2"),
    ("pre_onset_anomaly", "T2m anomaly, pre-onset week", "K"),
    ("onset_phase_anomaly", "T2m anomaly, onset phase", "K"),
    ("onset_warming", "warming across the onset", "K"),
]
LINKS = [("PRECT_ante", "SM_1M_pre"), ("FSDS_ante", "SM_1M_pre"), ("SM_1M_d1", "SM_1M_pre"),
         ("SM_1M_pre", "EF_pre"), ("SM_1M_pre", "SHFLX_pre"), ("SM_1M_pre", "TURB_pre"),
         ("EF_pre", "pre_onset_anomaly"), ("SM_1M_pre", "onset_phase_anomaly"), ("EF_pre", "onset_warming")]


class LandPathway:
    """Heat wave notebook 11 (see the module docstring); ``case`` is a ``HeatwaveCase``."""

    def __init__(self, case):
        self.case, self.cfg = case, case.cfg
        self.configs = list(case.scored)
        o = case.obs
        onset = pd.Timestamp(o.window[0])
        self.pre = (onset - pd.Timedelta(days=self.cfg.pre_onset_days), onset - pd.Timedelta(days=1))
        self.onset_phase = (onset, pd.Timestamp(o.peak))
        # the study period (case.obs.period_windows: the days before it, the whole period and its observed phases)
        self.period_windows = {k: (pd.Timestamp(a), pd.Timestamp(b))
                               for k, (a, b) in getattr(o, "period_windows", {}).items()}
        # the calendar period every start covers before the pre-onset week (removes the duration effect of totals)
        self.common = (pd.Timestamp(max(case.inits)), self.pre[0] - pd.Timedelta(days=1))

    @property
    def stamp(self) -> str:
        return self.case.metrics_stamp + self.cfg.stamp("pathway_variables", "pre_onset_days", "onset_tolerance_days")

    def _regional(self, c: str, v: str) -> xr.DataArray:
        """(init, member, time) regional means on the calendar days of each start (NaN outside its run)."""
        f = self.case.field(c, v)
        days = pd.date_range(*self.cfg.obs_period, freq="D").values
        per = []
        for init in self.case.inits:
            x = f.sel(init=np.datetime64(init, "ns"))
            x = x.assign_coords(lead=calendar(init, x.lead.values).astype("datetime64[ns]")).rename(lead="time")
            per.append(region_mean(x, self.case.obs.w).reindex(time=days).drop_vars("member")
                       .rename(member="member_index"))
        return xr.concat(per, pd.Index(np.array(self.case.inits, dtype="datetime64[ns]"), name="init"))

    def series_dataset(self) -> xr.Dataset:
        """Regional member series of the pathway variables and ``EF``/``EF_ATM`` (ratios of the regional means),
        dims (config, init, member, time), with the references (``obs_<var>``)."""
        cfg, case = self.cfg, self.case
        out = {}
        for v in cfg.pathway_variables:
            out[v] = xr.concat([self._regional(c, v) for c in self.configs], pd.Index(self.configs, name="config"))
        if {"EFLX_LH_TOT", "FSH"} <= set(out):
            out["EF"] = out["EFLX_LH_TOT"] / (out["EFLX_LH_TOT"] + out["FSH"])
        if {"LHFLX", "SHFLX"} <= set(out):
            out["EF_ATM"] = out["LHFLX"] / (out["LHFLX"] + out["SHFLX"])
        ds = xr.Dataset({k: v.astype("float32") for k, v in out.items()})
        p, w = cfg.paths, case.obs.w
        days = pd.date_range(*cfg.obs_period, freq="D").values
        for v in ("PRECT", "PRECT_IMERG", "FSDS", "LHFLX", "SHFLX", "SOILM_5CM"):
            try:
                ref = observed_box(v, *cfg.obs_period, cfg.map_box, observation_root=p.observation_root)
                ds[f"obs_{v}"] = region_mean(ref, w).reindex(time=days)
            except (FileNotFoundError, ValueError) as err:
                print(f"[REFERENCE] {v}: {err}")
        if "obs_LHFLX" in ds and "obs_SHFLX" in ds:
            ds["obs_EF_ATM"] = ds.obs_LHFLX / (ds.obs_LHFLX + ds.obs_SHFLX)
        ds.attrs.update(region=case.label, pre_onset=f"{self.pre[0]:%Y-%m-%d} to {self.pre[1]:%Y-%m-%d}",
                        onset_phase=f"{self.onset_phase[0]:%Y-%m-%d} to {self.onset_phase[1]:%Y-%m-%d}")
        return ds

    @cached_property
    def series(self) -> xr.Dataset:
        from util.hind_case_io import cached_dataset
        return cached_dataset(self.case.data_dir / "pathway_series.nc", self.series_dataset, self.stamp,
                              force=self.case.force)

    def _stage_values(self, da: xr.DataArray, kind: str, init) -> xr.DataArray:
        t0 = pd.Timestamp(init)
        if kind == "d1":
            return da.sel(time=np.datetime64(t0, "ns"))
        if kind == "d1_10":
            return da.sel(time=slice(t0, t0 + pd.Timedelta(days=9))).mean("time")
        if kind == "ante_sum":
            return da.sel(time=slice(t0, self.pre[0] - pd.Timedelta(days=1))).sum("time", min_count=1)
        if kind == "ante":
            return da.sel(time=slice(t0, self.pre[0] - pd.Timedelta(days=1))).mean("time")
        if kind == "common_sum":
            return da.sel(time=slice(*self.common)).sum("time", min_count=1)
        if kind == "common":
            return da.sel(time=slice(*self.common)).mean("time")
        if kind == "pre":
            return da.sel(time=slice(*self.pre)).mean("time")
        if kind == "onset":
            return da.sel(time=slice(*self.onset_phase)).mean("time")
        if kind in self.period_windows:
            return da.sel(time=slice(*self.period_windows[kind])).mean("time")
        raise ValueError(kind)

    STAGES = {"PRECT_d1_10": ("PRECT", "d1_10"), "SM_1M_d1": ("SM_1M", "d1"), "SOILM_5CM_d1": ("SOILM_5CM", "d1"),
              "PRECT_ante": ("PRECT", "ante_sum"), "PRECT_common": ("PRECT", "common_sum"),
              "FSDS_ante": ("FSDS", "ante"), "FSDS_common": ("FSDS", "common"), "SM_1M_pre": ("SM_1M", "pre"),
              "SOILM_5CM_pre": ("SOILM_5CM", "pre"), "EF_pre": ("EF", "pre"), "EF_ATM_pre": ("EF_ATM", "pre"),
              "TURB_pre": ("TURB", "pre"), "SHFLX_pre": ("SHFLX", "pre"), "SHFLX_onset": ("SHFLX", "onset")}
    # the study period: land state before it, root-zone water, EF and precipitation in it and in each phase
    PERIOD_STAGES = {"preperiod": ("SM_1M", "EF", "EF_ATM", "SHFLX", "PRECT"), "*": ("SM_1M", "EF_ATM", "PRECT")}

    def _stages(self) -> dict:
        """The chain stages of this case: ``STAGES`` and, with a study period, ``<var>_<window>`` of
        ``PERIOD_STAGES`` (``*``: the period and every phase)."""
        out = dict(self.STAGES)
        for w in self.period_windows:
            for v in self.PERIOD_STAGES.get(w, self.PERIOD_STAGES["*"]):
                out[f"{v}_{w}"] = (v, w)
        return out

    @staticmethod
    def _var(s: xr.Dataset, v: str, prefix: str = ""):
        """Series ``v`` of ``s`` (``TURB`` = LHFLX + SHFLX); None if absent."""
        if v == "TURB":
            a, b = f"{prefix}LHFLX", f"{prefix}SHFLX"
            return s[a] + s[b] if a in s and b in s else None
        return s[f"{prefix}{v}"] if f"{prefix}{v}" in s else None

    def members(self) -> pd.DataFrame:
        """One row per configuration, start and member: the chain stages and the onset metrics of 04 (``none``)."""
        def build():
            s, rows = self.series, []
            for c in self.configs:
                for init in self.case.inits:
                    vals = {}
                    for col, (v, kind) in self._stages().items():
                        da = self._var(s, v)
                        if da is not None:
                            vals[col] = self._stage_values(da.sel(config=c, init=np.datetime64(init, "ns")), kind,
                                                           init).values
                    for k, name in enumerate(self.case.members[c]):
                        rows.append(dict(config=c, init=str(init)[:10], member=str(name),
                                         **{col: float(x[k]) for col, x in vals.items()}))
            m = pd.DataFrame(rows)
            om = self.case.onset_metrics()
            keep = ["pre_onset_anomaly", "onset_phase_anomaly", "onset_warming",
                    *[f"{w}_anomaly" for w in self.period_windows]]
            om = om[om.bias == self.cfg.primary_bias][["config", "init", "member", *[k for k in keep if k in om]]]
            om["init"] = om.init.str[:10]
            return m.merge(om, on=["config", "init", "member"], how="left", validate="one_to_one")
        return cached_table(self.case.data_dir / "pathway_members.csv", build, self.stamp + "members4" + f"|{self.cfg.primary_bias}",
                            force=self.case.force)

    def observed_chain(self) -> dict:
        """The chain stages of the references where one exists, per start (the antecedent period depends on it)."""
        s, out = self.series, {}
        for init in self.case.inits:
            for col, (v, kind) in self._stages().items():
                if v not in ("PRECT", "FSDS", "SOILM_5CM", "EF_ATM", "SHFLX", "TURB"):
                    continue
                da = self._var(s, v, prefix="obs_")
                if da is not None:
                    out[col, str(init)[:10]] = float(self._stage_values(da, kind, init))
        oo = self.case.obs_onset
        for k in ("pre_onset_anomaly", "onset_phase_anomaly", "onset_warming", *[f"{w}_anomaly" for w in self.period_windows]):
            if k not in oo:
                continue
            for init in self.case.inits:
                out[k, str(init)[:10]] = float(oo[k])
        return out

    def contrasts(self, n_boot: int | None = None) -> pd.DataFrame:
        """Ensemble-mean differences a - b of every chain stage, pooled over the starts, with 5-95 % intervals from
        resampling the members, and the difference in units of the member standard deviation."""
        m, cfg = self.members(), self.cfg
        n_boot = n_boot or cfg.n_boot
        cols = [c for c, _, _ in CHAIN if c in m]
        rows = []
        for a, b in cfg.verify_contrasts:
            if a not in self.configs or b not in self.configs:
                continue
            for col in cols:
                diffs, boots, sds = [], [], []
                for init in sorted(m.init.unique()):
                    xa = m[(m.config == a) & (m.init == init)][col].dropna().values
                    xb = m[(m.config == b) & (m.init == init)][col].dropna().values
                    if len(xa) < 2 or len(xb) < 2:
                        continue
                    rng = np.random.default_rng(_seed(a, b, col, init))
                    diffs.append(xa.mean() - xb.mean())
                    boots.append(rng.choice(xa, (n_boot, len(xa))).mean(1) - rng.choice(xb, (n_boot, len(xb))).mean(1))
                    sds.append(np.sqrt(0.5 * (xa.var(ddof=1) + xb.var(ddof=1))))
                if not diffs:
                    continue
                bt = np.mean(boots, axis=0)
                rows.append(dict(contrast=f"{a} - {b}", stage=col, diff=np.mean(diffs), lo=np.quantile(bt, 0.05),
                                 hi=np.quantile(bt, 0.95), std_diff=np.mean(diffs) / np.mean(sds)))
        return pd.DataFrame(rows)

    def errors(self) -> pd.DataFrame:
        """Ensemble-mean error of every chain stage with a reference, per configuration and start."""
        m, obs = self.members(), self.observed_chain()
        rows = []
        for (c, init), g in m.groupby(["config", "init"], sort=False):
            for col, _, _ in CHAIN:
                if (col, init) in obs and col in g:
                    rows.append(dict(config=c, init=init, stage=col, model=g[col].mean(), obs=obs[col, init],
                                     error=g[col].mean() - obs[col, init]))
        return pd.DataFrame(rows)

    def links(self, by_config: bool = False) -> pd.DataFrame:
        """Member-level links: r and slope dy/dx of departures from each (configuration, start) ensemble mean,
        pooled over the configurations and starts (or per configuration); critical r at 5 % with n - groups."""
        from util.land_atm import critical_r
        m = self.members()
        rows = []
        groups = [(c, m[m.config == c]) for c in self.configs] if by_config else [("pooled", m)]
        for name, g in groups:
            for x, y in LINKS:
                if x not in g or y not in g:
                    continue
                d = g[["config", "init", x, y]].dropna()
                dx = d[x] - d.groupby(["config", "init"])[x].transform("mean")
                dy = d[y] - d.groupby(["config", "init"])[y].transform("mean")
                n_eff = len(d) - d.groupby(["config", "init"]).ngroups
                if n_eff < 5 or dx.std() == 0:
                    continue
                r = float(np.corrcoef(dx, dy)[0, 1])
                rows.append(dict(group=name, x=x, y=y, r=r, slope=float(np.polyfit(dx, dy, 1)[0]), n=n_eff,
                                 r_crit=critical_r(n_eff + 2)))
        return pd.DataFrame(rows)


def _hstyle():
    from util import heatwave_history as H
    from util import heatwave_case as HC
    return H, HC


def _tlabel(cfg, text: str) -> str:
    """``text`` with the definition's temperature name (Tmax for CTX90) in place of T2m."""
    H, _ = _hstyle()
    return text.replace("T2m", H.temperature_name(cfg))


def plot_pathway_series(cfg, series: xr.Dataset, configs, styles: dict, *, title=None, figsize=None):
    """Rows: rain since the start, shortwave down (5-day mean), root-zone and surface soil water, evaporative
    fraction (EAM, 5-day mean), sensible heat (5-day mean); columns: starts; ensemble means (lines) and references
    (black). Shading: pre-onset week (grey) and onset phase (pink)."""
    H, HC = _hstyle()
    rows = [("PRECT", "rain since\nstart (mm)", "cum", ["obs_PRECT", "obs_PRECT_IMERG"]),
            ("FSDS", "shortwave\ndown (W m-2)", "run5", ["obs_FSDS"]),
            ("SM_1M", "root-zone soil\nwater (kg m-2)", "raw", []),
            ("SOILM_5CM", "soil moisture,\n5 cm (m3 m-3)", "raw", ["obs_SOILM_5CM"]),
            ("EF_ATM", "evaporative\nfraction", "run5", ["obs_EF_ATM"]),
            ("SHFLX", "sensible heat\n(W m-2)", "run5", ["obs_SHFLX"])]
    rows = [r for r in rows if r[0] in series]
    inits = series.init.values
    fig, axes = H._panel_grid(len(rows), len(inits), figsize=figsize, sharex=True, sharey="row", dates=False,
                              aspect=0.55, panel_width=4.6)
    pre = [pd.Timestamp(t) for t in series.attrs["pre_onset"].split(" to ")]
    ons = [pd.Timestamp(t) for t in series.attrs["onset_phase"].split(" to ")]
    obs_style = {"obs_PRECT": dict(color="k", lw=H._lw(2.4)), "obs_PRECT_IMERG": dict(color="k", lw=H._lw(1.4), ls="--")}

    def treat(da, how, t0):
        da = da.sel(time=slice(t0, None))
        if how == "cum":
            return da.cumsum("time")
        if how == "run5":
            return da.rolling(time=5, center=True, min_periods=3).mean()
        return da

    k = 0
    for i, (v, lab, how, refs) in enumerate(rows):
        for j, init in enumerate(inits):
            ax = axes[i, j]
            t0 = pd.Timestamp(init)
            ax.axvspan(pre[0], pre[1] + pd.Timedelta(days=1), color="0.9", zorder=0, lw=0)
            ax.axvspan(ons[0], ons[1] + pd.Timedelta(days=1), color="mistyrose", zorder=0, lw=0)
            for c in configs:
                y = treat(series[v].sel(config=c, init=init).mean("member_index"), how, t0)
                ax.plot(y.time, y, color=styles.get(c, {}).get("color"), lw=H._lw(1.8))
            for r in refs:
                if r in series:
                    y = treat(series[r], how, t0)
                    ax.plot(y.time, y, **obs_style.get(r, dict(color="k", lw=H._lw(2.4))))
            H._style_panel(ax, cfg, f"{HC._letter(k)} start {HC._start_label(init)}", lab if j == 0 else "",
                           dates=False)
            ax.set_xlim(pd.Timestamp(inits[0]), ons[1] + pd.Timedelta(days=4))
            HC._half_month_axis(ax)
            k += 1
    handles = [H._line(styles.get(c, {}).get("color", "0.4"), config_label(c)) for c in configs]
    handles += [H._line("k", "reference (GPCP, ESA CCI, ERA5)", lw=2.4), H._line("k", "IMERG", ls="--", lw=1.4),
                H._patch("0.9", "week before the sustained episode"), H._patch("mistyrose", "onset phase")]
    H._shared_legend(fig, handles, title)
    return fig


def plot_chain_contrasts(cfg, contrasts: pd.DataFrame, contrast_names, *, title=None, figsize=None):
    """Ensemble-mean difference along the chain (rows) for each contrast (columns), coloured in units of the member
    standard deviation; numbers are the differences in physical units, bold and boxed where the 5-95 % interval
    excludes zero."""
    from util.fcst_init_plotting import fs
    H, HC = _hstyle()
    stages = [c for c, _, _ in CHAIN if c in set(contrasts.stage)]
    labels = {c: _tlabel(cfg, f"{l} ({u})") for c, l, u in CHAIN}
    M = np.full((len(stages), len(contrast_names)), np.nan)
    D, S = np.full_like(M, np.nan), np.zeros_like(M, dtype=bool)
    for j, con in enumerate(contrast_names):
        for i, st in enumerate(stages):
            r = contrasts[(contrasts.contrast == con) & (contrasts.stage == st)]
            if not r.empty:
                M[i, j], D[i, j] = r.std_diff.iloc[0], r["diff"].iloc[0]
                S[i, j] = bool(r.hi.iloc[0] < 0 or r.lo.iloc[0] > 0)
    pw = 2.3 * len(contrast_names)
    fig, axes = H._panel_grid(1, 1, figsize=figsize, dates=False, legend=False, panel_width=pw,
                              aspect=0.45 * len(stages) / pw)
    ax = axes[0, 0]
    im = ax.imshow(M, cmap="BrBG", vmin=-1, vmax=1, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isfinite(D[i, j]):
                txt = f"{D[i, j]:+.2f}" if abs(D[i, j]) < 10 else f"{D[i, j]:+.0f}"
                ax.text(j, i, txt, ha="center", va="center", fontsize=fs("cell"),
                        fontweight="bold" if S[i, j] else "normal")
                if S[i, j]:
                    ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, lw=H._lw(1.5), ec="k"))
    H._style_panel(ax, cfg, "", "", dates=False, grid=False)
    ax.set_xticks(range(len(contrast_names)), [relabel(c).replace(" - ", "\n- ") for c in contrast_names],
                  rotation=30, ha="right", rotation_mode="anchor")
    ax.set_yticks(range(len(stages)), [labels[s] for s in stages])
    cb = fig.colorbar(im, ax=ax, orientation="horizontal", shrink=0.6, aspect=40)
    cb.set_label("colour: a - b in member s.d.; numbers: a - b\nbold, boxed: 5-95 % interval excludes 0",
                 fontsize=fs("label"))
    cb.ax.tick_params(labelsize=fs("tick"))
    if title:
        fig.suptitle(title, fontsize=fs("suptitle"))
    return fig


def plot_links(cfg, members: pd.DataFrame, links: pd.DataFrame, configs, styles: dict, *, title=None, figsize=None):
    """Member departures from their (configuration, start) ensemble mean for each link, coloured by configuration;
    pooled slope (line), r and the 5 % critical r (* beyond it) in each title."""
    H, HC = _hstyle()
    n = len(links)
    ncol = 4
    nrow = int(np.ceil(n / ncol))
    fig, axes = H._panel_grid(nrow, ncol, figsize=figsize, sharex=False, dates=False, aspect=0.85, panel_width=4.6)
    labels = {c: _tlabel(cfg, l) for c, l, _ in CHAIN}
    for k, (ax, r) in enumerate(zip(axes.flat, links.itertuples())):
        d = members[["config", "init", r.x, r.y]].dropna()
        dx = d[r.x] - d.groupby(["config", "init"])[r.x].transform("mean")
        dy = d[r.y] - d.groupby(["config", "init"])[r.y].transform("mean")
        for c in configs:
            m = d.config == c
            ax.plot(dx[m], dy[m], ".", color=styles.get(c, {}).get("color"), ms=6 * H._lw(1.0), alpha=0.6)
        xx = np.linspace(dx.min(), dx.max(), 2)
        ax.plot(xx, r.slope * xx, "k-", lw=H._lw(1.8))
        ax.axvline(0, color="0.55", lw=H._lw(1.0), zorder=1)
        sig = "*" if abs(r.r) > r.r_crit else ""
        H._style_panel(ax, cfg, f"{HC._letter(k)} r = {r.r:+.2f}{sig}", labels.get(r.y, r.y), zero=True, dates=False,
                       xlabel=labels.get(r.x, r.x))
    for ax in list(axes.flat)[n:]:
        ax.set_visible(False)
    crit = float(links.r_crit.iloc[0]) if n else np.nan
    handles = HC._config_handles(H, configs, styles, kind="marker")
    handles += [H._line("k", "pooled slope", lw=1.8),
                H._patch("white", f"* |r| above the 5 % critical value ({crit:.2f})", edgecolor="white")]
    H._shared_legend(fig, handles, title)
    return fig


# ---------------------------------------------------------------------------
# 11: land contrasts by window, and member correspondence across configurations
# ---------------------------------------------------------------------------
LAND_VARIABLES = {"SM_1M": "root-zone soil water, top 1 m (kg m-2)", "SOILM_5CM": "soil moisture, top 5 cm (m3 m-3)",
                  "LHFLX": "latent heat flux (W m-2)", "SHFLX": "sensible heat flux (W m-2)",
                  "EF_ATM": "evaporative fraction (EAM)"}
LAND_REFERENCES = {"SOILM_5CM": "obs_SOILM_5CM", "LHFLX": "obs_LHFLX", "SHFLX": "obs_SHFLX", "EF_ATM": "obs_EF_ATM"}
LAND_WINDOWS = {"day 1": (1, 1), "days 2-5": (2, 5), "days 6-10": (6, 10), "days 11-20": (11, 20)}


def _window_values(da: xr.DataArray, init, window, calendar_windows: dict) -> xr.DataArray:
    if window in LAND_WINDOWS:
        lo, hi = LAND_WINDOWS[window]
        t0 = np.datetime64(pd.Timestamp(init), "ns")
        return da.sel(time=slice(t0 + np.timedelta64(lo - 1, "D"), t0 + np.timedelta64(hi - 1, "D"))).mean("time")
    return da.sel(time=slice(*calendar_windows[window])).mean("time")


def land_windows(lp: "LandPathway", n_boot: int = 2000) -> pd.DataFrame:
    """Each land contrast (``land_contrasts``: DART land minus another land state at one atmosphere) for every land
    variable and window (lead windows, then the pre-onset week and the onset phase): ensemble-mean difference pooled
    over the starts, 5-95 % member-resampling interval (members unpaired), member s.d.; rows ``interaction`` give the
    difference of the two land contrasts of a design (atmosphere dependence) with its interval."""
    s, cfg = lp.series, lp.cfg
    cal = {"pre-onset": lp.pre, "onset phase": lp.onset_phase}
    wins = list(LAND_WINDOWS) + list(cal)
    rows, boots = [], {}
    for name, (a, b) in cfg.land_contrasts.items():
        if a not in lp.configs or b not in lp.configs:
            continue
        for v in [v for v in LAND_VARIABLES if v in s]:
            for w in wins:
                d, bt, sd = [], [], []
                for init in s.init.values:
                    xa = _window_values(s[v].sel(config=a, init=init), init, w, cal).dropna("member_index").values
                    xb = _window_values(s[v].sel(config=b, init=init), init, w, cal).dropna("member_index").values
                    rng = np.random.default_rng(_seed(name, v, w, init))
                    d.append(xa.mean() - xb.mean())
                    bt.append(rng.choice(xa, (n_boot, xa.size)).mean(1) - rng.choice(xb, (n_boot, xb.size)).mean(1))
                    sd.append(np.sqrt(0.5 * (xa.var(ddof=1) + xb.var(ddof=1))))
                bt = np.mean(bt, axis=0)
                boots[name, v, w] = bt
                rows.append(dict(contrast=name, a=a, b=b, variable=v, window=w, diff=float(np.mean(d)),
                                 lo=float(np.quantile(bt, 0.05)), hi=float(np.quantile(bt, 0.95)),
                                 member_sd=float(np.mean(sd))))
    names = list(cfg.land_contrasts)
    for n1, n2 in ((names[0], names[1]), (names[2], names[3])) if len(names) >= 4 else ():
        for v in LAND_VARIABLES:
            for w in wins:
                if (n1, v, w) in boots and (n2, v, w) in boots:
                    bt = boots[n2, v, w] - boots[n1, v, w]
                    r1 = next(r for r in rows if r["contrast"] == n1 and r["variable"] == v and r["window"] == w)
                    r2 = next(r for r in rows if r["contrast"] == n2 and r["variable"] == v and r["window"] == w)
                    rows.append(dict(contrast=f"interaction: ({n2}) - ({n1})", a="", b="", variable=v, window=w,
                                     diff=r2["diff"] - r1["diff"], lo=float(np.quantile(bt, 0.05)),
                                     hi=float(np.quantile(bt, 0.95)), member_sd=r1["member_sd"]))
    return pd.DataFrame(rows)


def land_errors(lp: "LandPathway") -> pd.DataFrame:
    """Ensemble-mean error of each configuration against the land references, by window, pooled over the starts."""
    s = lp.series
    cal = {"pre-onset": lp.pre, "onset phase": lp.onset_phase}
    rows = []
    for v, o in LAND_REFERENCES.items():
        if v not in s or o not in s:
            continue
        for w in list(LAND_WINDOWS) + list(cal):
            for c in lp.configs:
                e = [float(_window_values(s[v].sel(config=c, init=i).mean("member_index"), i, w, cal)
                           - _window_values(s[o], i, w, cal)) for i in s.init.values]
                rows.append(dict(variable=v, window=w, config=c, error=float(np.mean(e))))
    return pd.DataFrame(rows)


def member_correspondence(lp: "LandPathway", ic_metadata_root, reference: str = "DA_COUPLED",
                          variables=("SM_1M", "SHFLX")) -> pd.DataFrame:
    """Correlation, across members, of each configuration's member departures (from its ensemble mean) with those of
    the corresponding ``reference`` members, by window, averaged over the starts.

    Correspondence is taken from the initial-state metadata, not the member labels: the DART-based configurations
    (DA_*, CLIMO_*) share the DART member labels (``EN<k>`` = DART member k); ERA5CLIMFILL member ``EN<j>`` carries
    the perturbation of DART member ``output_to_dart_member[EN<j>]``
    (``<ic_metadata_root>/ic_atm_era5climfill_dartpert20/<date>/dart_perturbation_metadata.json``; EN01 is the
    unperturbed control); CLIM_BASE members (free-running FREE_CLIM states) correspond to none and are paired by
    label as a null reference. A high correlation means the members are genuinely paired at that lead."""
    import json
    from pathlib import Path
    s, case = lp.series, lp.case
    cal = {"pre-onset": lp.pre, "onset phase": lp.onset_phase}
    wins = list(LAND_WINDOWS) + list(cal)
    ref_members = list(case.members[reference])
    rows = []
    for c in lp.configs:
        if c == reference:
            continue
        for v in variables:
            if v not in s:
                continue
            per = {w: [] for w in wins}
            n_pairs = 0
            for init in s.init.values:
                mem = list(case.members[c])
                if c == "ERA5CLIMFILL":
                    date = pd.Timestamp(init).strftime("%Y-%m-%d-00000")
                    f = Path(ic_metadata_root) / "ic_atm_era5climfill_dartpert20" / date / "dart_perturbation_metadata.json"
                    inv = {d: o for o, d in json.loads(f.read_text())["output_to_dart_member"].items()}
                    pairs = [(i, mem.index(inv[m])) for i, m in enumerate(ref_members) if inv.get(m) in mem]
                    basis = "metadata (perturbation member)"
                elif c == "CLIM_BASE":
                    pairs = list(zip(range(len(ref_members)), range(len(mem))))
                    basis = "none (label order, null)"
                else:
                    pairs = [(i, mem.index(m)) for i, m in enumerate(ref_members) if m in mem]
                    basis = "DART member label"
                n_pairs = len(pairs)
                for w in wins:
                    xa = _window_values(s[v].sel(config=reference, init=init), init, w, cal).values
                    xb = _window_values(s[v].sel(config=c, init=init), init, w, cal).values
                    xa = np.array([xa[i] for i, _ in pairs])
                    xb = np.array([xb[j] for _, j in pairs])
                    per[w].append(np.corrcoef(xa - xa.mean(), xb - xb.mean())[0, 1])
            rows.append(dict(config=c, reference=reference, variable=v, basis=basis, n_pairs=n_pairs,
                             **{w: float(np.nanmean(x)) for w, x in per.items()}))
    return pd.DataFrame(rows)


def plot_land_windows(cfg, table: pd.DataFrame, *, title=None, figsize=None):
    """One panel per land variable: each land contrast (ensemble-mean difference, 5-95 % interval) by window;
    solid under the climatological land reference, dashed otherwise."""
    H, HC = _hstyle()
    t = table[~table.contrast.str.startswith("interaction")]
    variables = [v for v in LAND_VARIABLES if v in set(t.variable)]
    names = list(dict.fromkeys(t.contrast))
    wins = list(dict.fromkeys(t.window))
    fig, axes = H._panel_grid(1, len(variables), figsize=figsize, sharex=True, dates=False, aspect=0.85,
                              panel_width=4.6)
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    for j, (ax, v) in enumerate(zip(axes[0], variables)):
        for k, n in enumerate(names):
            g = t[(t.contrast == n) & (t.variable == v)].set_index("window").reindex(wins)
            x = np.arange(len(wins)) + (k - (len(names) - 1) / 2) * 0.12
            ax.errorbar(x, g["diff"], yerr=[g["diff"] - g.lo, g.hi - g["diff"]], fmt="o", ls="-" if "CLIM land" in n else "--",
                        ms=7 * H._lw(1.0), capsize=3 * H._lw(1.0), lw=H._lw(1.6), color=colors[k % len(colors)])
        H._style_panel(ax, cfg, f"{HC._letter(j)} {LAND_VARIABLES[v]}", "", zero=True, dates=False, grid="y")
        ax.set_xticks(range(len(wins)), [w.replace("days ", "d") for w in wins], rotation=35, ha="right")
    handles = [H._line(colors[k % len(colors)], relabel(n), marker="o", ls="-" if "CLIM land" in n else "--")
               for k, n in enumerate(names)]
    H._shared_legend(fig, handles, title)
    return fig


CORRESPONDENCE_NAMES = {"SM_1M": "root-zone soil water", "SOILM_5CM": "surface soil moisture",
                        "SHFLX": "sensible heat flux", "LHFLX": "latent heat flux", "EF_ATM": "evaporative fraction"}


def plot_member_correspondence(cfg, table: pd.DataFrame, styles: dict, *, r_crit: float | None = None, title=None,
                               figsize=None):
    """Correlation of corresponding members' departures with the reference configuration's, by window; grey band:
    |r| below the 5 % critical value."""
    H, HC = _hstyle()
    variables = list(dict.fromkeys(table.variable))
    wins = [c for c in table.columns if c in list(LAND_WINDOWS) + ["pre-onset", "onset phase"]]
    fig, axes = H._panel_grid(1, len(variables), figsize=figsize, sharey=True, dates=False, aspect=0.8,
                              panel_width=5.0)
    handles, seen = [], set()
    for j, (ax, v) in enumerate(zip(axes[0], variables)):
        for r in table[table.variable == v].itertuples():
            col = styles.get(r.config, {}).get("color")
            ax.plot(range(len(wins)), table.loc[r.Index, wins].values.astype(float), "-o", ms=7 * H._lw(1.0),
                    lw=H._lw(1.8), color=col)
            lab = f"{config_label(r.config)} ({r.basis})"
            if lab not in seen:
                seen.add(lab)
                handles.append(H._line(col, lab, marker="o"))
        if r_crit:
            ax.axhspan(-r_crit, r_crit, color="0.92", zorder=0, lw=0)
        H._style_panel(ax, cfg, f"{HC._letter(j)} {CORRESPONDENCE_NAMES.get(v, v)}",
                       f"r with {config_label(table.reference.iloc[0])}\nmembers"
                       if j == 0 else "", zero=True, dates=False, grid="y")
        ax.set_xticks(range(len(wins)), [w.replace("days ", "d") for w in wins], rotation=35, ha="right")
        ax.set_ylim(-0.5, 1.05)
    if r_crit:
        handles.append(H._patch("0.92", f"|r| < {r_crit:.2f} (5 % critical)"))
    H._shared_legend(fig, handles, title)
    return fig


# ---------------------------------------------------------------------------
# 11: do the land-flux-atmosphere relationships change? (slopes per configuration and their differences)
# ---------------------------------------------------------------------------
RELATIONSHIPS = [("SM_1M_pre", "EF_pre"), ("SM_1M_pre", "SHFLX_pre"), ("EF_pre", "pre_onset_anomaly"),
                 ("SM_1M_pre", "onset_phase_anomaly"), ("PRECT_ante", "SM_1M_pre")]


def relationship_slopes(lp: "LandPathway", comparisons, n_boot: int = 2000) -> pd.DataFrame:
    """Per configuration, the slope dy/dx (and r) of member departures from their start's ensemble mean, with a
    5-95 % interval from resampling the members within each start; then for each comparison (a, b) the slope
    difference a - b and its interval. A slope difference whose interval excludes zero is evidence that the
    relationship (not only the state) changed."""
    m = lp.members()
    boots, rows = {}, []
    for c in lp.configs:
        g = m[m.config == c]
        for x, y in RELATIONSHIPS:
            if x not in g or y not in g:
                continue
            d = g[["init", x, y]].dropna()
            dx = (d[x] - d.groupby("init")[x].transform("mean")).values
            dy = (d[y] - d.groupby("init")[y].transform("mean")).values
            inits = d.init.values
            rng = np.random.default_rng(_seed(c, x, y))
            idx = {i: np.where(inits == i)[0] for i in np.unique(inits)}
            bs = []
            for _ in range(n_boot):
                k = np.concatenate([rng.choice(v, v.size) for v in idx.values()])
                vx = dx[k] - dx[k].mean()
                bs.append(float(vx @ (dy[k] - dy[k].mean()) / (vx @ vx)))
            bs = np.array(bs)
            boots[c, x, y] = bs
            rows.append(dict(kind="slope", config=c, x=x, y=y, slope=float(np.polyfit(dx, dy, 1)[0]),
                             r=float(np.corrcoef(dx, dy)[0, 1]), lo=float(np.quantile(bs, 0.05)),
                             hi=float(np.quantile(bs, 0.95)), n=len(d)))
    for a, b in comparisons:
        for x, y in RELATIONSHIPS:
            if (a, x, y) in boots and (b, x, y) in boots:
                sa = next(r["slope"] for r in rows if r["config"] == a and r["x"] == x and r["y"] == y)
                sb = next(r["slope"] for r in rows if r["config"] == b and r["x"] == x and r["y"] == y)
                bt = boots[a, x, y] - boots[b, x, y]
                rows.append(dict(kind="difference", config=f"{a} - {b}", x=x, y=y, slope=sa - sb, r=np.nan,
                                 lo=float(np.quantile(bt, 0.05)), hi=float(np.quantile(bt, 0.95)), n=np.nan))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# 11: composites aligned on each member's own onset vs on the observed onset
# ---------------------------------------------------------------------------
COMPOSITE_VARIABLES = ("anom", "SM_1M", "EF_ATM", "SHFLX", "LHFLX")


def onset_composites(lp: "LandPathway", lags=range(-14, 11), window: int = 7) -> tuple:
    """Composites of every member's T2m anomaly (``none``), root-zone soil water, evaporative fraction and turbulent
    fluxes around (i) its own onset (the first day of its event matched to the observed one, 04) and (ii) the
    observed onset, and the observed composite. Returns (dataset with dims config, alignment, lag; table per
    configuration: members with an own onset, warming across the own onset and across the observed onset for the
    same members, and the observed warming). Warming = mean over days 0..window-1 minus days -window..-1. Aligned on
    the observed onset, a timing error smears the warming; aligned on the member's own onset, it does not: a weak
    warming in both points to weak event development rather than timing."""
    case, s = lp.case, lp.series
    om = case.onset_metrics()
    om = om[(om.bias == case.cfg.primary_bias)].copy()
    om["init"] = om.init.str[:10]
    lags = np.asarray(list(lags))
    obs_on = np.datetime64(pd.Timestamp(case.obs.window[0]), "ns")
    out, rows = {}, []
    for c in lp.configs:
        per = {(al, v): [] for al in ("own onset", "observed onset") for v in COMPOSITE_VARIABLES}
        warm_own, warm_obs = [], []
        for init in s.init.values:
            i10 = str(pd.Timestamp(init).date())
            key = next(k for k in case.series.anom if k[0] == case.cfg.primary_bias and k[1] == c
                       and str(pd.Timestamp(k[2]).date()) == i10)
            anom = case.series.anom[key]
            mem = list(case.members[c])
            g = om[(om.config == c) & (om.init == i10)].set_index("member")
            for k, name in enumerate(mem):
                on = g.matched_onset.get(name) if name in g.index else None
                fields = {"anom": anom.isel(member=k).reindex(time=s.time.values)}
                for v in COMPOSITE_VARIABLES[1:]:
                    if v in s:
                        fields[v] = s[v].sel(config=c, init=init).isel(member_index=k)
                for al, t0 in (("observed onset", obs_on),
                               ("own onset", np.datetime64(pd.Timestamp(on), "ns") if isinstance(on, str) else None)):
                    if t0 is None:
                        continue
                    times = t0 + lags.astype("timedelta64[D]")
                    for v, f in fields.items():
                        per[al, v].append(f.reindex(time=times).values)
                if isinstance(on, str):
                    a = fields["anom"]
                    t0 = np.datetime64(pd.Timestamp(on), "ns")
                    w = np.timedelta64(window, "D")
                    warm_own.append(float(a.sel(time=slice(t0, t0 + w - np.timedelta64(1, "D"))).mean()
                                          - a.sel(time=slice(t0 - w, t0 - np.timedelta64(1, "D"))).mean()))
                    warm_obs.append(float(a.sel(time=slice(obs_on, obs_on + w - np.timedelta64(1, "D"))).mean()
                                          - a.sel(time=slice(obs_on - w, obs_on - np.timedelta64(1, "D"))).mean()))
        for (al, v), lst in per.items():
            if lst:
                arr = np.array(lst)
                out[c, al, v] = (np.nanmean(arr, 0), np.nanquantile(arr, 0.1, 0), np.nanquantile(arr, 0.9, 0), len(lst))
        rows.append(dict(config=c, members_with_own_onset=len(warm_own),
                         warming_own_onset=float(np.mean(warm_own)) if warm_own else np.nan,
                         warming_observed_onset_same_members=float(np.mean(warm_obs)) if warm_obs else np.nan))
    o = case.obs
    w = np.timedelta64(window, "D")
    obs_warm = float(o.a.sel(time=slice(obs_on, obs_on + w - np.timedelta64(1, "D"))).mean()
                     - o.a.sel(time=slice(obs_on - w, obs_on - np.timedelta64(1, "D"))).mean())
    table = pd.DataFrame(rows).assign(observed_warming=obs_warm)
    configs = lp.configs
    ds = xr.Dataset()
    for v in COMPOSITE_VARIABLES:
        for stat, k in (("mean", 0), ("p10", 1), ("p90", 2)):
            arr = np.full((len(configs), 2, len(lags)), np.nan)
            for i, c in enumerate(configs):
                for j, al in enumerate(("observed onset", "own onset")):
                    if (c, al, v) in out:
                        arr[i, j] = out[c, al, v][k]
            ds[f"{v}_{stat}"] = (("config", "alignment", "lag"), arr)
    ds = ds.assign_coords(config=configs, alignment=["observed onset", "own onset"], lag=lags)
    times = obs_on + lags.astype("timedelta64[D]")
    ds["obs_anom"] = ("lag", o.a.reindex(time=times).values)
    for v in ("EF_ATM", "SHFLX", "LHFLX"):
        if f"obs_{v}" in s:
            ds[f"obs_{v}"] = ("lag", s[f"obs_{v}"].reindex(time=times).values)
    return ds, table


def plot_onset_composites(cfg, ds: xr.Dataset, styles: dict, *, title=None, figsize=None):
    """Rows: alignment (observed onset, member's own onset); columns: temperature anomaly, root-zone soil water,
    evaporative fraction, sensible heat; ensemble composites per configuration, ERA5 in black (aligned on the
    observed onset)."""
    H, HC = _hstyle()
    cols = [("anom", f"{H.temperature_name(cfg)} anomaly (K)"), ("SM_1M", "soil water, 1 m (kg m-2)"),
            ("EF_ATM", "evaporative fraction"), ("SHFLX", "sensible heat (W m-2)")]
    fig, axes = H._panel_grid(2, len(cols), figsize=figsize, sharex=True, dates=False, aspect=0.75, panel_width=4.6)
    k = 0
    for i, al in enumerate(ds.alignment.values):
        for j, (v, lab) in enumerate(cols):
            ax = axes[i, j]
            for c in ds.config.values:
                ax.plot(ds.lag, ds[f"{v}_mean"].sel(config=c, alignment=al), color=styles.get(c, {}).get("color"),
                        lw=H._lw(1.8))
            ref = {"anom": "obs_anom"}.get(v, f"obs_{v}")
            if ref in ds:
                ax.plot(ds.lag, ds[ref], color="k", lw=H._lw(2.4))
            ax.axvline(0, color="0.3", ls="--", lw=H._lw(1.2))
            H._style_panel(ax, cfg, f"{HC._letter(k)} {lab}", f"aligned on the\n{al}" if j == 0 else "", dates=False,
                           xlabel="days from onset" if i == 1 else "")
            k += 1
    handles = [H._line(styles.get(c, {}).get("color", "0.4"), config_label(c)) for c in ds.config.values]
    handles += [H._line("k", "ERA5 (observed onset)", lw=2.4)]
    H._shared_legend(fig, handles, title)
    return fig


# ---------------------------------------------------------------------------
# 12: onset fidelity (occurrence and timing, warming and intensity, physical evolution)
# ---------------------------------------------------------------------------
def ridge_series(case) -> xr.Dataset:
    """Box-mean Z500 (``ridge_box``, cos-lat weights, 00Z) of every member on the calendar days of the observed
    period (dims config, init, member_index, time), ERA5 2012 and the ERA5 calendar-day climatology of the
    climatology years (``clim_years`` without ``exclude_years``; 31-day running mean). The same for the mean over
    the whole map box (``*_dom``): the eddy ridge (``eddy_ridge``) is the box anomaly minus the domain anomaly,
    the ridge without a domain-wide height offset."""
    from util.fcst_init_data import _reference_series
    cfg, p = case.cfg, case.cfg.paths
    box = cfg.ridge_box
    days = pd.date_range(*cfg.obs_period, freq="D").values

    def bmean(da, b=box):
        da = da.sel(lat=slice(*b["lat"]), lon=slice(*b["lon"]))
        w = np.cos(np.deg2rad(da.lat))
        return da.weighted(w).mean(("lat", "lon"))

    def dmean(da):
        return bmean(da, cfg.map_box)
    per_c, per_d = [], []
    for c in case.scored:
        f = case.field(c, "Z500")
        per_i, per_j = [], []
        for init in case.inits:
            x = f.sel(init=np.datetime64(init, "ns"))
            x = x.assign_coords(lead=calendar(init, x.lead.values).astype("datetime64[ns]")).rename(lead="time")
            per_i.append(bmean(x).reindex(time=days).drop_vars("member").rename(member="member_index"))
            per_j.append(dmean(x).reindex(time=days).drop_vars("member").rename(member="member_index"))
        idx = pd.Index(np.array(case.inits, dtype="datetime64[ns]"), name="init")
        per_c.append(xr.concat(per_i, idx))
        per_d.append(xr.concat(per_j, idx))
    ds = xr.Dataset({"Z500": xr.concat(per_c, pd.Index(case.scored, name="config")),
                     "Z500_dom": xr.concat(per_d, pd.Index(case.scored, name="config"))})
    obs = observed_box("Z500", *cfg.obs_period, cfg.map_box, observation_root=p.observation_root)
    ds["obs_Z500"] = bmean(obs).reindex(time=days)
    ds["obs_Z500_dom"] = dmean(obs).reindex(time=days)
    clim, clim_d = [], []
    for y in case.years:
        r = _reference_series("Z500", f"{y}-{days[0].astype('datetime64[D]').astype(str)[5:]}",
                              f"{y}-{days[-1].astype('datetime64[D]').astype(str)[5:]}", p.observation_root)
        from util.fcst_init_data import _convert
        r = _convert(r, "Z500")
        for fn, out in ((bmean, clim), (dmean, clim_d)):
            q = fn(r).load()
            q = q.assign_coords(time=pd.to_datetime(q.time.values).strftime("%m-%d"))
            out.append(q.groupby("time").mean())
    md = pd.to_datetime(days).strftime("%m-%d")
    for name, cl in (("clim_Z500", clim), ("clim_Z500_dom", clim_d)):
        c = xr.concat(cl, "year").mean("year").reindex(time=md).rolling(time=31, center=True, min_periods=10).mean()
        ds[name] = ("time", c.values)
    # model climatology (free-running AMIP, monthly, interpolated to the days): removes the model's mean bias
    from util.fcst_init_data import model_climatology
    mc = model_climatology("Z500", [np.datetime64(days[0], "D")], case.years, max_lead=len(days),
                           amip_root=p.amip_root, cases=cfg.amip_cases, land_support_dir=p.land_support_dir)
    mc = mc.isel(init=0, drop=True).drop_vars("time", errors="ignore").rename(lead="time")
    ds["amip_clim_Z500"] = ("time", bmean(mc).values)
    ds["amip_clim_Z500_dom"] = ("time", dmean(mc).values)
    ds.attrs.update(ridge_box=str(box), clim_years=f"{min(case.years)}-{max(case.years)}",
                    anomalies="model: against the AMIP climatology (mean bias removed); ERA5: against its own")
    return ds


def ridge_anomalies(ridge: xr.Dataset, kind: str = "box") -> tuple:
    """(model, ERA5) ridge anomaly series: ``box`` the box mean (models against the AMIP climatology, ERA5 against
    its own), ``eddy`` the box anomaly minus the domain-mean anomaly, ``dom`` the domain-mean anomaly."""
    box = ridge.Z500 - ridge.amip_clim_Z500, ridge.obs_Z500 - ridge.clim_Z500
    dom = ridge.Z500_dom - ridge.amip_clim_Z500_dom, ridge.obs_Z500_dom - ridge.clim_Z500_dom
    if kind == "box":
        return box
    if kind == "dom":
        return dom
    return box[0] - dom[0], box[1] - dom[1]


def fidelity_scorecard(case, lp, ridge: xr.Dataset, n_boot: int = 2000) -> pd.DataFrame:
    """One row per configuration, member-level (``none`` reference): occurrence and timing, warming and intensity,
    physical evolution, each with the ERA5 value where one exists (see ``METHODS.md`` section 4c)."""
    o, cfg = case.obs, case.cfg
    om = case.onset_metrics()
    om = om[om.bias == cfg.primary_bias]
    oo = case.obs_onset
    on = pd.Timestamp(o.window[0])
    pre = (on - pd.Timedelta(days=cfg.pre_onset_days), on - pd.Timedelta(days=1))
    phase = (on, pd.Timestamp(o.peak))
    ex = case.exceedance()[f"p_{cfg.primary_bias}"]
    m = lp.members()
    rows = []
    for c in lp.configs:
        g = om[om.config == c]
        rng = np.random.default_rng(_seed("fid", c))
        d = (g.matched - g.chance_match).values
        bt = np.array([rng.choice(d, d.size).mean() for _ in range(n_boot)])
        p = ex.sel(config=c)
        p_onset = float(p.sel(time=slice(*phase)).mean())
        p_june = float(p.sel(time=slice("2012-06-01", "2012-06-19")).mean())
        r, r_obs = (x.sel(config=c) if "config" in x.dims else x for x in ridge_anomalies(ridge, "box"))
        re, re_obs = (x.sel(config=c) if "config" in x.dims else x for x in ridge_anomalies(ridge, "eddy"))
        rd, rd_obs = (x.sel(config=c) if "config" in x.dims else x for x in ridge_anomalies(ridge, "dom"))
        mm = m[m.config == c]
        e = lp.errors()
        e = e[e.config == c].groupby("stage").error.mean()
        obs_chain = lp.observed_chain()
        rows.append(dict(
            config=c,
            matched_minus_chance=float(d.mean()), mmc_lo=float(np.quantile(bt, 0.05)), mmc_hi=float(np.quantile(bt, 0.95)),
            p_exceed_onset_phase=p_onset, p_exceed_early_june=p_june,
            false_early_per_member=float(g.n_false_early_events.mean()),
            warming_median=float(g.onset_warming.median()), warming_obs=float(oo["onset_warming"]),
            frac_warming_half_obs=float((g.onset_warming >= 0.5 * oo["onset_warming"]).mean()),
            phase_anom_median=float(g.onset_phase_anomaly.median()), phase_anom_obs=float(oo["onset_phase_anomaly"]),
            frac_phase_anom_75pct_obs=float((g.onset_phase_anomaly >= 0.75 * oo["onset_phase_anomaly"]).mean()),
            ridge_pre=float(r.sel(time=slice(*pre)).mean()), ridge_pre_obs=float(r_obs.sel(time=slice(*pre)).mean()),
            ridge_phase=float(r.sel(time=slice(*phase)).mean()),
            ridge_phase_obs=float(r_obs.sel(time=slice(*phase)).mean()),
            frac_ridge_phase_half_obs=float((r.sel(time=slice(*phase)).mean("time")
                                             >= 0.5 * float(r_obs.sel(time=slice(*phase)).mean())).mean()),
            dom_phase=float(rd.sel(time=slice(*phase)).mean()), dom_phase_obs=float(rd_obs.sel(time=slice(*phase)).mean()),
            eddy_pre=float(re.sel(time=slice(*pre)).mean()), eddy_pre_obs=float(re_obs.sel(time=slice(*pre)).mean()),
            eddy_phase=float(re.sel(time=slice(*phase)).mean()),
            eddy_phase_obs=float(re_obs.sel(time=slice(*phase)).mean()),
            frac_eddy_phase_half_obs=float((re.sel(time=slice(*phase)).mean("time")
                                            >= 0.5 * float(re_obs.sel(time=slice(*phase)).mean())).mean()),
            rain_ante_ratio=float((mm.PRECT_ante.mean()) / np.mean([v for (k, _), v in obs_chain.items()
                                                                    if k == "PRECT_ante"])),
            ef_pre_error=float(e.get("EF_ATM_pre", np.nan)), shflx_pre_error=float(e.get("SHFLX_pre", np.nan)),
            soilm5_pre_error=float(e.get("SOILM_5CM_pre", np.nan))))
    t = pd.DataFrame(rows)
    t["timing"] = np.where(t.mmc_lo > 0, "beyond chance", "at chance")
    t["warming"] = np.where((t.warming_median >= 0.5 * t.warming_obs) & (t.phase_anom_median >= 0.75 * t.phase_anom_obs),
                            "reproduced", np.where(t.warming_median >= 0.5 * t.warming_obs, "partial", "too weak"))
    box_ok, eddy_ok = t.ridge_phase >= 0.5 * t.ridge_phase_obs, t.eddy_phase >= 0.5 * t.eddy_phase_obs
    t["ridge"] = np.select([box_ok & eddy_ok, box_ok, eddy_ok],
                           ["present", "heights high, shape weak", "shape present, heights low"], "weak or missing")
    t["land"] = np.where((t.rain_ante_ratio > 1.2) | (t.ef_pre_error > 0.03), "too wet / evaporation too strong",
                         "reasonable")
    return t


def plot_fidelity(cfg, ridge: xr.Dataset, members: pd.DataFrame, obs_onset: dict, configs, styles: dict, *,
                  window, title=None, figsize=None):
    """(a-d) ridge index (box-mean Z500 anomaly) and (e-h) eddy ridge (box minus domain-mean anomaly) by start:
    ensemble mean and 10-90 % per configuration, ERA5 black, the observed onset dashed; (i, j) member distributions
    of the warming across the onset and of the onset-phase anomaly (dots: members, circles: median), ERA5 lines."""
    from util import heatwave_history as H
    from util.heatwave_case import _half_month_axis, _letter, _start_label
    inits = ridge.init.values
    n = len(inits)
    fig, axes = H._panel_grid(3, n, figsize=figsize, sharex=False, sharey="row", dates=False, aspect=0.75,
                              panel_width=4.6)
    on = pd.Timestamp(window[0])
    tname = H.temperature_name(cfg)
    k = 0
    for row, (kind, lab) in enumerate((("box", "ridge Z500 anomaly (m)"), ("eddy", "eddy ridge Z500 (m)"))):
        anom, obs = ridge_anomalies(ridge, kind)
        for j, init in enumerate(inits):
            ax = axes[row, j]
            for c in configs:
                a = anom.sel(config=c, init=init)
                col = styles.get(c, {}).get("color")
                ax.fill_between(a.time, a.quantile(0.1, "member_index"), a.quantile(0.9, "member_index"), color=col,
                                alpha=0.12, lw=0)
                ax.plot(a.time, a.mean("member_index"), color=col, lw=H._lw(1.8))
            ax.plot(obs.time, obs, color="k", lw=H._lw(2.4), zorder=5)
            ax.axvline(on, color="0.3", ls="--", lw=H._lw(1.2))
            ax.set_xlim(pd.Timestamp(init), pd.Timestamp(window[1]) + pd.Timedelta(days=3))
            H._style_panel(ax, cfg, f"{_letter(k)} start {_start_label(init)}", lab if j == 0 else "", zero=True,
                           dates=False)
            _half_month_axis(ax)
            k += 1
    gs = axes[2, 0].get_gridspec()
    for ax in axes[2]:
        ax.remove()
    half = max(n // 2, 1)
    for m, (col_name, lab) in enumerate((("onset_warming", f"warming across the onset ({tname}, K)"),
                                         ("onset_phase_anomaly", f"onset-phase {tname} anomaly (K)"))):
        ax = fig.add_subplot(gs[2, m * half:(m + 1) * half if m == 0 else n])
        for i, c in enumerate(configs):
            g = members[members.config == c]
            col = styles.get(c, {}).get("color")
            for x, init in enumerate(sorted(g.init.unique())):
                v = g[g.init == init][col_name].dropna()
                xx = x + (i - (len(configs) - 1) / 2) * 0.14
                ax.plot(np.full(len(v), xx), v, ".", color=col, alpha=0.5, ms=6 * H._lw(1.0))
                ax.plot(xx, v.median(), "o", color=col, mec="k", ms=10 * H._lw(1.0), mew=H._lw(0.8))
        ax.axhline(obs_onset[col_name], color="k", lw=H._lw(2.4))
        H._style_panel(ax, cfg, f"{_letter(k)} {lab}", "K", zero=True, dates=False, grid="y", xlabel="start")
        ax.set_xticks(range(n), [_start_label(i) for i in inits])
        k += 1
    handles = [H._line(styles.get(c, {}).get("color", "0.4"), config_label(c)) for c in configs]
    handles += [H._line("k", "ERA5", lw=2.4), H._line("0.3", "observed onset", ls="--", lw=1.2),
                H._patch("0.6", "10-90 % of members (line colour)", alpha=0.3),
                H._marker("o", "0.4", "member median"), H._marker(".", "0.4", "member", ms=8)]
    H._shared_legend(fig, handles, title)
    return fig


# ---------------------------------------------------------------------------
# 11 (tightened): start-resolved contrasts, memory, relationships over overlapping ranges, event supplement
# ---------------------------------------------------------------------------
KEY_STAGES = ("PRECT_common", "FSDS_common", "SM_1M_pre", "EF_ATM_pre", "SHFLX_pre", "TURB_pre",
              "pre_onset_anomaly", "onset_phase_anomaly")


def contrasts_by_start(lp: "LandPathway", contrasts, stages=KEY_STAGES, n_boot: int | None = None) -> pd.DataFrame:
    """Ensemble-mean difference a - b of each stage for every start separately (``init``) and their mean over the
    starts (``init`` = pooled). Intervals (5-95 %) resample the members of each configuration within a start: they
    are conditional ensemble-sampling uncertainty for one event seen from that start, not uncertainty across
    independent events (the four starts are overlapping views of the same event)."""
    m = lp.members()
    n_boot = n_boot or lp.cfg.n_boot
    rows = []
    for a, b in contrasts:
        if a not in lp.configs or b not in lp.configs:
            continue
        for col in [c for c in stages if c in m]:
            boots, diffs = [], []
            for init in sorted(m.init.unique()):
                xa = m[(m.config == a) & (m.init == init)][col].dropna().values
                xb = m[(m.config == b) & (m.init == init)][col].dropna().values
                if len(xa) < 2 or len(xb) < 2:
                    continue
                rng = np.random.default_rng(_seed(a, b, col, init, "start"))
                bt = rng.choice(xa, (n_boot, len(xa))).mean(1) - rng.choice(xb, (n_boot, len(xb))).mean(1)
                d = xa.mean() - xb.mean()
                rows.append(dict(contrast=f"{a} - {b}", stage=col, init=init, diff=d, lo=np.quantile(bt, 0.05),
                                 hi=np.quantile(bt, 0.95), member_sd=np.sqrt(0.5 * (xa.var(ddof=1) + xb.var(ddof=1)))))
                boots.append(bt)
                diffs.append(d)
            if diffs:
                bt = np.mean(boots, 0)
                rows.append(dict(contrast=f"{a} - {b}", stage=col, init="pooled", diff=float(np.mean(diffs)),
                                 lo=np.quantile(bt, 0.05), hi=np.quantile(bt, 0.95),
                                 member_sd=np.nan, same_sign_starts=int(max((np.array(diffs) > 0).sum(),
                                                                             (np.array(diffs) < 0).sum()))))
    return pd.DataFrame(rows)


def plot_start_contrasts(cfg, table: pd.DataFrame, stages, contrast_names, *, title=None, figsize=None):
    """One panel per stage: each contrast (rows) with its difference for the four starts (markers, 5-95 % member
    resampling within the start) and their mean (red diamond, descriptive)."""
    import textwrap
    H, HC = _hstyle()
    labels = {c: _tlabel(cfg, lab) for c, lab, _ in CHAIN}
    units = {c: u for c, _, u in CHAIN}
    stages = [s for s in stages if s in set(table.stage)]
    ncol = 4
    nrow = -(-len(stages) // ncol)
    fig, axes = H._panel_grid(nrow, ncol, figsize=figsize, sharex=False, sharey=True, dates=False, aspect=0.95,
                              panel_width=4.2)
    inits = sorted(i for i in table.init.unique() if i != "pooled")
    marks = dict(zip(inits, HC.START_MARKERS))
    for k, (ax, st) in enumerate(zip(axes.flat, stages)):
        for m, cn in enumerate(contrast_names):
            d = table[(table.stage == st) & (table.contrast == cn)]
            for j, init in enumerate(inits):
                r = d[d.init == init]
                if r.empty:
                    continue
                r = r.iloc[0]
                ax.errorbar(r["diff"], m + (j - 1.5) * 0.13, xerr=[[r["diff"] - r.lo], [r.hi - r["diff"]]],
                            fmt=marks[init], ms=6 * H._lw(1.0), color="0.35", lw=H._lw(1.2), capsize=0)
            p = d[d.init == "pooled"]
            if len(p):
                ax.plot(p["diff"].iloc[0], m + 0.36, "D", color="C3", mec="k", ms=10 * H._lw(1.0))
        ax.axvline(0, color="0.55", lw=H._lw(1.0), zorder=1)
        lab = labels.get(st, st).replace(" (available-energy proxy)", "")
        name = textwrap.fill(f"{lab} ({units.get(st, '')})", 27, subsequent_indent="    ")
        H._style_panel(ax, cfg, f"{HC._letter(k)} {name}", "", dates=False, grid="x")
        ax.set_yticks(range(len(contrast_names)), [relabel(c) for c in contrast_names])
        ax.set_ylim(len(contrast_names) - 0.45, -0.55)
    for ax in list(axes.flat)[len(stages):]:
        ax.set_visible(False)
    handles = [H._marker(marks[i], "0.35", f"start {HC._start_label(i)} (5-95 %)", ms=7) for i in inits]
    handles += [H._marker("D", "C3", "mean of starts")]
    H._shared_legend(fig, handles, title)
    return fig


def memory_diagnostics(lp: "LandPathway") -> tuple[pd.DataFrame, pd.DataFrame]:
    """Two kinds of land memory. (1) Member-level: per configuration and start, the member s.d. of root-zone soil
    water on day 1 and in the pre-onset week, and the correlation of the two across members (departures within the
    configuration and start), with the critical r; a day-1 spread far below the later spread cannot support a memory
    estimate. (2) Ensemble-mean: for each land contrast and start, the pre-onset and onset-phase differences as a
    fraction of the day-1 difference."""
    from util.land_atm import critical_r
    m = lp.members()
    rows = []
    for (c, init), g in m.groupby(["config", "init"], sort=False):
        d = g[["SM_1M_d1", "SM_1M_pre"]].dropna()
        sd1, sdp = d.SM_1M_d1.std(), d.SM_1M_pre.std()
        r = float(np.corrcoef(d.SM_1M_d1, d.SM_1M_pre)[0, 1]) if sd1 > 0 else np.nan
        rows.append(dict(config=c, init=init, n=len(d), sd_day1=sd1, sd_pre_onset=sdp, spread_ratio=sd1 / sdp,
                         r_day1_pre=r, r_crit=critical_r(len(d))))
    member = pd.DataFrame(rows)
    s = lp.series
    cal = {"pre-onset": lp.pre, "onset phase": lp.onset_phase}
    rows = []
    for name, (a, b) in lp.cfg.land_contrasts.items():
        if a not in lp.configs or b not in lp.configs:
            continue
        for init in s.init.values:
            d = {w: float(_window_values(s.SM_1M.sel(config=a, init=init).mean("member_index"), init, w, cal)
                          - _window_values(s.SM_1M.sel(config=b, init=init).mean("member_index"), init, w, cal))
                 for w in ("day 1", "pre-onset", "onset phase")}
            rows.append(dict(contrast=name, init=str(init)[:10], day1=d["day 1"], pre_onset=d["pre-onset"],
                             onset_phase=d["onset phase"], retained_pre_onset=d["pre-onset"] / d["day 1"],
                             retained_onset_phase=d["onset phase"] / d["day 1"]))
    return member, pd.DataFrame(rows)


OVERLAP_RELATIONSHIPS = [("SM_1M_pre", "EF_ATM_pre"), ("EF_ATM_pre", "pre_onset_anomaly"),
                         ("SM_1M_pre", "SHFLX_pre"), ("SM_1M_pre", "onset_phase_anomaly")]


def relationship_overlap(lp: "LandPathway", comparisons, pairs=OVERLAP_RELATIONSHIPS, n_boot: int = 2000,
                         q=(0.05, 0.95)) -> pd.DataFrame:
    """Slopes compared only where the two configurations share x values: the overlap of their ``q`` ranges of the
    absolute x; within it, members demeaned within their configuration and start (start fixed effects) and the
    slope dy/dx fitted per configuration, with 5-95 % intervals from resampling members within each start. A slope
    difference over overlapping ranges is evidence of a changed relationship; differing slopes over disjoint
    ranges are not (they may be one nonlinear curve sampled at different points)."""
    m = lp.members()
    rows = []
    for a, b in comparisons:
        if a not in lp.configs or b not in lp.configs:
            continue
        for x, y in pairs:
            if x not in m or y not in m:
                continue
            ga, gb = (m[m.config == c][["init", x, y]].dropna() for c in (a, b))
            lo = max(ga[x].quantile(q[0]), gb[x].quantile(q[0]))
            hi = min(ga[x].quantile(q[1]), gb[x].quantile(q[1]))
            row = dict(comparison=f"{a} - {b}", x=x, y=y, overlap_lo=lo, overlap_hi=hi,
                       range_a=f"{ga[x].min():.3g} to {ga[x].max():.3g}", range_b=f"{gb[x].min():.3g} to {gb[x].max():.3g}")
            if not lo < hi:
                rows.append(dict(row, note="no overlap: slopes not comparable"))
                continue
            fits, boots = {}, {}
            for c, g in ((a, ga), (b, gb)):
                g = g[(g[x] >= lo) & (g[x] <= hi)]
                dx = (g[x] - g.groupby("init")[x].transform("mean")).values
                dy = (g[y] - g.groupby("init")[y].transform("mean")).values
                idx = [np.where(g.init.values == i)[0] for i in g.init.unique()]
                if len(g) < 8 or dx.std() == 0:
                    break
                fits[c] = (float(dx @ dy / (dx @ dx)), len(g), len(m[(m.config == c)][[x, y]].dropna()))
                rng = np.random.default_rng(_seed(a, b, x, y, c))
                bs = []
                for _ in range(n_boot):
                    k = np.concatenate([rng.choice(v, v.size) for v in idx if v.size])
                    vx, vy = dx[k] - dx[k].mean(), dy[k] - dy[k].mean()
                    bs.append(vx @ vy / (vx @ vx))
                boots[c] = np.array(bs)
            if len(fits) < 2:
                rows.append(dict(row, note="too few members in the overlap"))
                continue
            bt = boots[a] - boots[b]
            rows.append(dict(row, slope_a=fits[a][0], slope_b=fits[b][0], kept_a=f"{fits[a][1]}/{fits[a][2]}",
                             kept_b=f"{fits[b][1]}/{fits[b][2]}", difference=fits[a][0] - fits[b][0],
                             lo=float(np.quantile(bt, 0.05)), hi=float(np.quantile(bt, 0.95)), note=""))
    return pd.DataFrame(rows)


def plot_relationship_scatter(cfg, members: pd.DataFrame, configs, styles: dict, pairs=OVERLAP_RELATIONSHIPS, *,
                              obs: dict | None = None, title=None, figsize=None):
    """Raw (absolute) member values of each relationship, coloured by configuration, one marker per start: the
    ranges each configuration samples, before any slope is read; star: the reference (mean of the starts)."""
    H, HC = _hstyle()
    fig, axes = H._panel_grid(1, len(pairs), figsize=figsize, sharex=False, dates=False, aspect=0.85, panel_width=5.0)
    labels = {c: _tlabel(cfg, lab) for c, lab, _ in CHAIN}
    inits = sorted(members.init.unique())
    marks = dict(zip(inits, HC.START_MARKERS))
    star = False
    for k, (ax, (x, y)) in enumerate(zip(axes[0], pairs)):
        for c in configs:
            for init in inits:
                g = members[(members.config == c) & (members.init == init)]
                ax.scatter(g[x], g[y], s=20 * H._lw(1.0), marker=marks[init], color=styles.get(c, {}).get("color"),
                           alpha=0.6, lw=0)
        if obs:
            ox = [v for (kk, _), v in obs.items() if kk == x]
            oy = [v for (kk, _), v in obs.items() if kk == y]
            if ox and oy:
                ax.plot(np.mean(ox), np.mean(oy), "*", ms=17 * H._lw(1.0), color="gold", mec="k", zorder=5)
                star = True
        H._style_panel(ax, cfg, f"{HC._letter(k)}", labels.get(y, y), dates=False, xlabel=labels.get(x, x))
    handles = HC._config_handles(H, configs, styles, kind="marker")
    handles += [H._marker(marks[i], "0.4", f"start {HC._start_label(i)}", ms=7) for i in inits]
    if star:
        handles.append(H._marker("*", "k", "reference", mfc="gold", ms=13))
    H._shared_legend(fig, handles, title)
    return fig


def onset_supplement(lp: "LandPathway") -> pd.DataFrame:
    """Supplementary event statistics per configuration (members of all starts; ``none`` anomalies, the observed
    threshold): the fraction of members with a qualifying event from June on, the quartiles of the first such onset,
    mean duration and peak anomaly of those events, the fraction matched to the observed event, the mean chance
    rate and the onset error of matched members. The own-onset composites stay exploratory (threshold-selected)."""
    from util.heatwave_case import series_events
    case = lp.case
    om = case.onset_metrics()
    om = om[om.bias == case.cfg.primary_bias]
    thr = case.obs.thr_anom
    rows = []
    for c in lp.configs:
        onsets, days, peaks, n_mem = [], [], [], 0
        for (b, cc, init), a in case.series.anom.items():
            if b != case.cfg.primary_bias or cc != c:
                continue
            th = thr.reindex(time=a.time).values
            for k in range(a.sizes["member"]):
                n_mem += 1
                ev = [e for e in series_events(a.isel(member=k).values, a.time.values, th, case.cfg.min_event_days)
                      if e["onset"] >= pd.Timestamp("2012-06-01")]
                if ev:
                    onsets.append(ev[0]["onset"])
                    days.append(np.mean([e["days"] for e in ev]))
                    peaks.append(np.mean([e["peak_anomaly"] for e in ev]))
        g = om[om.config == c]
        q = pd.Series(pd.to_datetime(onsets)).quantile([0.25, 0.5, 0.75]) if onsets else pd.Series([pd.NaT] * 3)
        rows.append(dict(config=c, members=n_mem, with_event_from_june=len(onsets) / n_mem,
                         first_onset_q25=str(q.iloc[0].date()) if onsets else "",
                         first_onset_median=str(q.iloc[1].date()) if onsets else "",
                         first_onset_q75=str(q.iloc[2].date()) if onsets else "",
                         event_days_mean=float(np.mean(days)) if days else np.nan,
                         event_peak_anomaly_mean=float(np.mean(peaks)) if peaks else np.nan,
                         matched_fraction=float(g.matched.mean()), chance_mean=float(g.chance_match.mean()),
                         onset_error_matched_median=float(g.onset_error_days.median())))
    return pd.DataFrame(rows)
