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
from util.fcst_init_plotting import LEGEND_BOX, fig_size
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


def plot_rmse_by_window(scores: pd.DataFrame, variables, configs, styles: dict, *, domain: str, title: str):
    """RMSE of the ensemble mean (solid) and member spread (dashed) pooled over the starts, per window."""
    s = scores[scores.domain == domain]
    wins = list(dict.fromkeys(s.window))
    ncol = 4
    nrow = int(np.ceil(len(variables) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=fig_size(4.2 * ncol, 3.0 * nrow + 0.8), squeeze=False)
    for ax, v in zip(axes.flat, variables):
        for c in configs:
            g = s[(s.variable == v) & (s.config == c)].groupby("window", sort=False)
            r = np.sqrt(g.mse.mean()).reindex(wins)
            sp = np.sqrt(g["var"].mean()).reindex(wins)
            st = styles.get(c, {})
            ax.plot(range(len(wins)), r.values, "-o", color=st.get("color"), ms=4, label=config_label(c))
            ax.plot(range(len(wins)), sp.values, "--", color=st.get("color"), lw=1)
        star = " *" if v in INDEPENDENT else ""
        ax.set_title(f"{v} vs {reference_name(v)}{star} ({UNITS.get(v, '')})", loc="left")
        ax.set_xticks(range(len(wins)), [w.replace("days ", "d") for w in wins], rotation=30)
        ax.set_ylim(bottom=0)
    for ax in list(axes.flat)[len(variables):]:
        ax.set_visible(False)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="outside lower center", ncol=len(configs), **LEGEND_BOX)
    fig.suptitle(title)
    return fig


def plot_contrast_matrix(contrasts: pd.DataFrame, variables, contrast_names, *, domain: str, title: str):
    """One panel per contrast: relative RMSE difference (a - b) / b per variable (rows) and window (columns);
    numbers in %, bold and boxed where the 5-95 % interval excludes zero. Blue: a has the smaller error."""
    c = contrasts[contrasts.domain == domain]
    wins = list(dict.fromkeys(c.window))
    n = len(contrast_names)
    ncol = min(n, 4)
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=fig_size(3.6 * ncol + 1.5, 0.42 * len(variables) * nrow + 1.6),
                             squeeze=False, sharey=True)
    lim = 0.3
    for ax, con in zip(axes.flat, contrast_names):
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
                    ax.text(j, i, f"{100 * M[i, j]:+.0f}", ha="center", va="center", fontsize=plt.rcParams["font.size"] * 0.6,
                            fontweight="bold" if S[i, j] else "normal")
                    if S[i, j]:
                        ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, lw=1.5, ec="k"))
        ax.set_xticks(range(len(wins)), [w.replace("days ", "d") for w in wins], rotation=35, ha="right")
        ax.set_yticks(range(len(variables)), [f"{v}{' *' if v in INDEPENDENT else ''}" for v in variables])
        ax.set_title(relabel(con), loc="left")
    for ax in list(axes.flat)[n:]:
        ax.set_visible(False)
    fig.colorbar(im, ax=axes, shrink=0.8, label="RMSE change (a - b) / b", format=lambda x, _: f"{100 * x:+.0f}%")
    fig.suptitle(title)
    return fig


# ---------------------------------------------------------------------------
# 11: land pathway
# ---------------------------------------------------------------------------
CHAIN = [  # (column, label, units): the order of the pathway
    ("PRECT_d1_10", "rain, days 1-10", "mm day-1"),
    ("SM_1M_d1", "root-zone soil water (1 m), day 1", "kg m-2"),
    ("SOILM_5CM_d1", "surface soil moisture (5 cm), day 1", "m3 m-3"),
    ("PRECT_ante", "rain, start to pre-onset (accumulated)", "mm"),
    ("FSDS_ante", "shortwave down, start to pre-onset", "W m-2"),
    ("SM_1M_pre", "root-zone soil water, pre-onset week", "kg m-2"),
    ("SOILM_5CM_pre", "surface soil moisture, pre-onset week", "m3 m-3"),
    ("EF_pre", "evaporative fraction (ELM), pre-onset week", "1"),
    ("EF_ATM_pre", "evaporative fraction (EAM), pre-onset week", "1"),
    ("SHFLX_pre", "sensible heat flux, pre-onset week", "W m-2"),
    ("SHFLX_onset", "sensible heat flux, onset phase", "W m-2"),
    ("pre_onset_anomaly", "T2m anomaly, pre-onset week", "K"),
    ("onset_phase_anomaly", "T2m anomaly, onset phase", "K"),
    ("onset_warming", "warming across the onset", "K"),
]
LINKS = [("PRECT_ante", "SM_1M_pre"), ("FSDS_ante", "SM_1M_pre"), ("SM_1M_d1", "SM_1M_pre"),
         ("SM_1M_pre", "EF_pre"), ("EF_pre", "SHFLX_pre"), ("EF_pre", "pre_onset_anomaly"),
         ("SM_1M_pre", "onset_phase_anomaly"), ("EF_pre", "onset_warming")]


class LandPathway:
    """Heat wave notebook 11 (see the module docstring); ``case`` is a ``HeatwaveCase``."""

    def __init__(self, case):
        self.case, self.cfg = case, case.cfg
        self.configs = list(case.scored)
        o = case.obs
        onset = pd.Timestamp(o.window[0])
        self.pre = (onset - pd.Timedelta(days=self.cfg.pre_onset_days), onset - pd.Timedelta(days=1))
        self.onset_phase = (onset, pd.Timestamp(o.peak))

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
        if kind == "pre":
            return da.sel(time=slice(*self.pre)).mean("time")
        if kind == "onset":
            return da.sel(time=slice(*self.onset_phase)).mean("time")
        raise ValueError(kind)

    STAGES = {"PRECT_d1_10": ("PRECT", "d1_10"), "SM_1M_d1": ("SM_1M", "d1"), "SOILM_5CM_d1": ("SOILM_5CM", "d1"),
              "PRECT_ante": ("PRECT", "ante_sum"), "FSDS_ante": ("FSDS", "ante"), "SM_1M_pre": ("SM_1M", "pre"),
              "SOILM_5CM_pre": ("SOILM_5CM", "pre"), "EF_pre": ("EF", "pre"), "EF_ATM_pre": ("EF_ATM", "pre"),
              "SHFLX_pre": ("SHFLX", "pre"), "SHFLX_onset": ("SHFLX", "onset")}

    def members(self) -> pd.DataFrame:
        """One row per configuration, start and member: the chain stages and the onset metrics of 04 (``none``)."""
        def build():
            s, rows = self.series, []
            for c in self.configs:
                for init in self.case.inits:
                    vals = {}
                    for col, (v, kind) in self.STAGES.items():
                        if v in s:
                            vals[col] = self._stage_values(s[v].sel(config=c, init=np.datetime64(init, "ns")), kind,
                                                           init).values
                    for k, name in enumerate(self.case.members[c]):
                        rows.append(dict(config=c, init=str(init)[:10], member=str(name),
                                         **{col: float(x[k]) for col, x in vals.items()}))
            m = pd.DataFrame(rows)
            om = self.case.onset_metrics()
            om = om[om.bias == "none"][["config", "init", "member", "pre_onset_anomaly", "onset_phase_anomaly",
                                        "onset_warming"]]
            om["init"] = om.init.str[:10]
            return m.merge(om, on=["config", "init", "member"], how="left", validate="one_to_one")
        return cached_table(self.case.data_dir / "pathway_members.csv", build, self.stamp + "members1",
                            force=self.case.force)

    def observed_chain(self) -> dict:
        """The chain stages of the references where one exists, per start (the antecedent period depends on it)."""
        s, out = self.series, {}
        alias = {"PRECT": "obs_PRECT", "FSDS": "obs_FSDS", "SOILM_5CM": "obs_SOILM_5CM", "EF_ATM": "obs_EF_ATM",
                 "SHFLX": "obs_SHFLX"}
        for init in self.case.inits:
            for col, (v, kind) in self.STAGES.items():
                if alias.get(v) in s:
                    out[col, str(init)[:10]] = float(self._stage_values(s[alias[v]], kind, init))
        oo = self.case.obs_onset
        for k in ("pre_onset_anomaly", "onset_phase_anomaly", "onset_warming"):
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


def plot_pathway_series(series: xr.Dataset, configs, styles: dict, *, title: str):
    """Rows: rain since the start, shortwave down (5-day mean), root-zone and surface soil water, evaporative
    fraction (EAM, 5-day mean), sensible heat (5-day mean); columns: starts; ensemble means (lines) and references
    (black). Shading: pre-onset week and onset phase."""
    rows = [("PRECT", "rain since start (mm)", "cum", ["obs_PRECT", "obs_PRECT_IMERG"]),
            ("FSDS", "shortwave down (W m-2)", "run5", ["obs_FSDS"]),
            ("SM_1M", "soil water, top 1 m (kg m-2)", "raw", []),
            ("SOILM_5CM", "soil moisture, 5 cm (m3 m-3)", "raw", ["obs_SOILM_5CM"]),
            ("EF_ATM", "evaporative fraction (EAM)", "run5", ["obs_EF_ATM"]),
            ("SHFLX", "sensible heat flux (W m-2)", "run5", ["obs_SHFLX"])]
    rows = [r for r in rows if r[0] in series]
    inits = series.init.values
    fig, axes = plt.subplots(len(rows), len(inits), figsize=fig_size(4.3 * len(inits), 2.5 * len(rows) + 1.0),
                             sharex=True, sharey="row", squeeze=False)
    pre = [pd.Timestamp(t) for t in series.attrs["pre_onset"].split(" to ")]
    ons = [pd.Timestamp(t) for t in series.attrs["onset_phase"].split(" to ")]
    obs_style = {"obs_PRECT": dict(color="k", lw=2), "obs_PRECT_IMERG": dict(color="k", lw=1.2, ls="--")}

    def treat(da, how, t0):
        da = da.sel(time=slice(t0, None))
        if how == "cum":
            return da.cumsum("time")
        if how == "run5":
            return da.rolling(time=5, center=True, min_periods=3).mean()
        return da

    for i, (v, lab, how, refs) in enumerate(rows):
        for j, init in enumerate(inits):
            ax = axes[i, j]
            t0 = pd.Timestamp(init)
            for c in configs:
                y = treat(series[v].sel(config=c, init=init).mean("member_index"), how, t0)
                ax.plot(y.time, y, color=styles.get(c, {}).get("color"), lw=1.4, label=config_label(c))
            for r in refs:
                if r in series:
                    y = treat(series[r], how, t0)
                    ax.plot(y.time, y, label={"obs_PRECT": "GPCP", "obs_PRECT_IMERG": "IMERG"}.get(r, "reference"),
                            **obs_style.get(r, dict(color="k", lw=2)))
            ax.axvspan(pre[0], pre[1] + pd.Timedelta(days=1), color="0.9", zorder=0)
            ax.axvspan(ons[0], ons[1] + pd.Timedelta(days=1), color="mistyrose", zorder=0)
            if i == 0:
                ax.set_title(f"start {t0:%d %b}", loc="left")
            if j == 0:
                ax.set_ylabel(lab)
            ax.set_xlim(pd.Timestamp(inits[0]), pd.Timestamp("2012-07-08"))
    import matplotlib.dates as mdates
    for ax in axes[-1]:
        ax.xaxis.set_major_locator(mdates.DayLocator(bymonthday=[1, 15]))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncol=min(len(l), 5), **LEGEND_BOX)
    fig.suptitle(title)
    return fig


def plot_chain_contrasts(contrasts: pd.DataFrame, contrast_names, *, title: str):
    """Ensemble-mean difference along the chain (rows) for each contrast (columns), in units of the member
    standard deviation; numbers are the differences in physical units, bold and boxed where the 5-95 % interval
    excludes zero."""
    stages = [c for c, _, _ in CHAIN if c in set(contrasts.stage)]
    labels = {c: f"{l} ({u})" for c, l, u in CHAIN}
    M = np.full((len(stages), len(contrast_names)), np.nan)
    D, S = np.full_like(M, np.nan), np.zeros_like(M, dtype=bool)
    for j, con in enumerate(contrast_names):
        for i, st in enumerate(stages):
            r = contrasts[(contrasts.contrast == con) & (contrasts.stage == st)]
            if not r.empty:
                M[i, j], D[i, j] = r.std_diff.iloc[0], r["diff"].iloc[0]
                S[i, j] = bool(r.hi.iloc[0] < 0 or r.lo.iloc[0] > 0)
    fig, ax = plt.subplots(figsize=fig_size(2.3 * len(contrast_names) + 7.5, 0.55 * len(stages) + 2.4))
    im = ax.imshow(M, cmap="BrBG", vmin=-1, vmax=1, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isfinite(D[i, j]):
                txt = f"{D[i, j]:+.2f}" if abs(D[i, j]) < 10 else f"{D[i, j]:+.0f}"
                ax.text(j, i, txt, ha="center", va="center", fontsize=plt.rcParams["font.size"] * 0.6,
                        fontweight="bold" if S[i, j] else "normal")
                if S[i, j]:
                    ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, lw=1.5, ec="k"))
    ax.set_xticks(range(len(contrast_names)), [relabel(c).replace(" - ", "\n- ") for c in contrast_names])
    ax.set_yticks(range(len(stages)), [labels[s] for s in stages])
    fig.colorbar(im, ax=ax, shrink=0.8, label="difference / member s.d.")
    ax.set_title(title, loc="left")
    return fig


def plot_links(members: pd.DataFrame, links: pd.DataFrame, configs, styles: dict, *, title: str):
    """Member departures from their (configuration, start) ensemble mean for each link, coloured by
    configuration; pooled r, slope and the 5 % critical r."""
    n = len(links)
    ncol = 4
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=fig_size(4.2 * ncol, 3.8 * nrow + 0.8), squeeze=False)
    labels = {c: l for c, l, _ in CHAIN}
    for ax, r in zip(axes.flat, links.itertuples()):
        d = members[["config", "init", r.x, r.y]].dropna()
        dx = d[r.x] - d.groupby(["config", "init"])[r.x].transform("mean")
        dy = d[r.y] - d.groupby(["config", "init"])[r.y].transform("mean")
        for c in configs:
            k = d.config == c
            ax.plot(dx[k], dy[k], ".", color=styles.get(c, {}).get("color"), ms=4, alpha=0.6, label=config_label(c))
        xx = np.linspace(dx.min(), dx.max(), 2)
        ax.plot(xx, r.slope * xx, "k-", lw=1.2)
        sig = "*" if abs(r.r) > r.r_crit else ""
        ax.set_title(f"r = {r.r:+.2f}{sig} (crit {r.r_crit:.2f})", loc="left")
        ax.set_xlabel(labels.get(r.x, r.x))
        ax.set_ylabel(labels.get(r.y, r.y))
        ax.axhline(0, color="0.6", lw=0.6)
        ax.axvline(0, color="0.6", lw=0.6)
    for ax in list(axes.flat)[n:]:
        ax.set_visible(False)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="outside lower center", ncol=len(configs),
               markerscale=3, **LEGEND_BOX)
    fig.suptitle(title)
    return fig
