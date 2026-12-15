"""Workflow of the land-atmosphere initialization notebooks (``hind_lead_eval`` 01, 02, 04, 05).

``LandAtmCase`` holds one set of ``LandAtmSettings`` and gives the notebooks their products, each cached on disk
(``data/hind_lead_eval/land_atm/``) with the settings it depends on; the notebooks share them:

* ``summary(config, season, variable)``: every member reduced as it is read (``util.tracer_init.reduce_start``):
  regional and zonal means of each member by lead day, ensemble mean and member variance of the lead-window means,
  and the regional ensemble-mean error against the reference where one exists (``summary_<CONFIG>_<SEASON>_<VAR>.nc``);
* ``summary_6h(config, season, variable)``: the same for the 6-hour means of the first ``early_days`` days
  (``summary6h_*``; lead in days at the interval centre, windows ``early_windows``);
* ``reference(season, variable)``: regional and zonal means of the reference;
* ``contrasts(variables, tag)``: regional difference, standard error, member spread and z of every contrast of
  ``LandAtmSettings.contrasts`` by lead (``contrasts_<tag>.csv``), ``recovery(variables, tag)`` the day-1 and peak
  difference and the convergence days, ``skill(variables, tag)`` bias, RMSE, spread against the reference;
* ``contrast_maps(season, variables, tag)`` (contrast, variable, window, lat, lon) and ``config_maps`` (config,
  variable, window, lat, lon) ensemble-mean and spread maps of the lead windows;
* ``coupling(config, season)``: the ensemble coupling indices of ``coupling_pairs`` and the soil-moisture memory,
  (week, lat, lon) per index (``coupling_<CONFIG>_<SEASON>.nc``).

A product is read when its file exists with the same settings, unless ``force_compute`` (results) or
``force_inputs`` (also the model and observation reads) is set. Methods: ``util/land_atm.py``.
"""
from __future__ import annotations

from functools import cached_property

import numpy as np
import pandas as pd
import xarray as xr

from configs.fcst_init_experiment_config import (balanced_runs, case_names, check_configs, experiments_table,
                                                  init_dates, readiness)
from configs.fcst_init_experiment_config import members as config_members
from configs.hind_lead_eval_cases import LandAtmSettings
from configs.output_paths import workflow_output_dirs
from util.fcst_init_data import region_label, region_masks, select_regions
from util.heatwave_case import _parallel_map
from util.hind_case_io import cached_dataset, cached_table
from util import land_atm as la
from util.tracer_init import GLOBE, pooled_skill, recovery, reduce_reference, reduce_start

SUBDIR = "land_atm"
FIGURE_SUBDIRS = {"01": "initial_state", "02": "early_adjustment", "04": "surface_budget", "05": "coupling"}

_READ_KEYS = ("regions", "custom_regions", "max_lead", "lead_windows")
_READ6_KEYS = ("regions", "custom_regions", "early_days", "early_windows")
_CONTRAST_KEYS = ("contrasts", "roles")


class LandAtmCase:
    """Products of the land-atmosphere initialization analysis for one set of settings (module docstring)."""

    def __init__(self, settings: LandAtmSettings, *, notebook: str, force_compute: bool = False,
                 force_inputs: bool = False):
        self.cfg = settings
        self.force_inputs = force_inputs
        self.force = force_compute or force_inputs
        configs = list(settings.configs)
        check_configs(configs)
        for name in settings.contrasts:
            missing = [c for c in settings.contrast_weights(name) if c not in configs]
            if missing:
                raise ValueError(f"contrast {name!r} uses {missing}, which are not in configs {configs}")
        p = settings.paths
        self.data_dir, _ = workflow_output_dirs(p.workflow_name, SUBDIR, output_root=p.diagnostic_output_root)
        _, self.figure_dir = workflow_output_dirs(p.workflow_name, FIGURE_SUBDIRS.get(notebook, notebook),
                                                  output_root=p.diagnostic_output_root)
        self.regions = select_regions(settings.regions, settings.custom_regions)
        self.region_labels = {r["name"]: region_label(r) for r in self.regions}
        self.members = {(c, s): tuple(config_members(c, s))[:settings.max_members]
                        for c in configs for s in settings.seasons}
        self._masks = None
        print(f"[DATA] {self.data_dir}\n[FIGURE] {self.figure_dir}")
        print("[CONTRASTS] " + "; ".join(f"{n}: {self.contrast_label(n)}" for n in settings.contrasts))

    # ------------------------------------------------------------------
    def experiments(self) -> pd.DataFrame:
        return experiments_table(list(self.cfg.configs))

    def contrast_label(self, name: str) -> str:
        return la.contrast_text(self.cfg.contrast_weights(name))

    @property
    def contrast_labels(self) -> dict:
        return {n: f"{n}: {self.contrast_label(n)}" for n in self.cfg.contrasts}

    def units(self, variables) -> dict:
        return {v: la.units(v) for v in variables}

    def _stamp(self, *keys: str, configs=None) -> str:
        configs = self.cfg.configs if configs is None else configs
        members = {f"{c} {s}": m for (c, s), m in self.members.items() if c in configs}
        return self.cfg.stamp(*keys) + str(members) + str({c: case_names()[c] for c in configs})

    def check_ready(self, variables) -> list[str]:
        """Seasons of the settings, every configuration post-processed in each for the streams of ``variables``
        (raises otherwise)."""
        cfg = self.cfg
        status = readiness(list(cfg.configs), cfg.seasons, streams=la.streams(variables),
                           data_root=cfg.paths.input_data_root)
        balanced_runs(status, cfg.require_all_members)
        return list(cfg.seasons)

    @cached_property
    def seasons(self) -> list[str]:
        print(f"[SEASONS] {list(self.cfg.seasons)}; members: "
              + ", ".join(f"{c} {s} {len(m)}" for (c, s), m in self.members.items()))
        return list(self.cfg.seasons)

    def masks(self, lat, lon) -> xr.DataArray:
        if self._masks is None:
            self._masks = region_masks(self.regions, np.asarray(lat), np.asarray(lon),
                                       land_support_dir=self.cfg.paths.land_support_dir)
        return self._masks

    # ------------------------------------------------------------------
    # Inputs
    # ------------------------------------------------------------------
    def _reference_field(self, season: str, variable: str) -> xr.DataArray:
        inits = init_dates([season])[season]
        return la.open_reference_field(variable, inits, max_lead=self.cfg.max_lead,
                                       observation_root=self.cfg.paths.observation_root).drop_vars("time").load()

    def summary(self, config: str, season: str, variable: str) -> xr.Dataset:
        """(init, member, ...) reductions of every member of ``config`` in ``season`` (cached)."""
        cfg = self.cfg

        def build():
            inits = list(init_dates([season])[season])
            members = list(self.members[config, season])
            names = {config: case_names()[config]}
            ref = self._reference_field(season, variable) if la.verifiable(variable) else None
            parts = []
            for i in inits:
                jobs = [(config, i, m, variable, cfg.max_lead, None, cfg.paths.input_data_root,
                         cfg.paths.land_support_dir, names) for m in members]
                fields = _parallel_map(la.load_member, jobs, cfg.workers)
                ens = xr.concat(fields, pd.Index(members, name="member"), coords="minimal", compat="override")
                masks = self.masks(ens.lat.values, ens.lon.values)
                r = None
                if ref is not None:
                    r = ref.sel(init=np.datetime64(i, "ns"))
                    if not (np.allclose(r.lat, ens.lat) and np.allclose(r.lon, ens.lon)):
                        raise ValueError(f"{variable}: model and reference grids differ")
                parts.append(reduce_start(ens, masks, cfg.lead_windows, r))
                print(f"[READ] {config} {season} {variable} {i}: {len(members)} members", flush=True)
            out = xr.concat(parts, pd.Index(np.array(inits, dtype="datetime64[ns]"), name="init"))
            return out.assign_attrs(config=config, season=season, variable=variable, units=la.units(variable),
                                    long_name=la.long_name(variable), n_members=len(members))
        return cached_dataset(self.data_dir / f"summary_{config}_{season}_{variable}.nc", build,
                              self._stamp(*_READ_KEYS, configs=[config]), force=self.force_inputs)

    def summary_6h(self, config: str, season: str, variable: str) -> xr.Dataset:
        """As ``summary`` for the 6-hour means of the first ``early_days`` days (no reference)."""
        cfg = self.cfg

        def build():
            inits = list(init_dates([season])[season])
            members = list(self.members[config, season])
            names = {config: case_names()[config]}
            parts = []
            for i in inits:
                jobs = [(config, i, m, variable, cfg.early_days, None, cfg.paths.input_data_root, names)
                        for m in members]
                fields = _parallel_map(la.load_member_6hourly, jobs, cfg.workers)
                ens = xr.concat(fields, pd.Index(members, name="member"), coords="minimal", compat="override")
                masks = self.masks(ens.lat.values, ens.lon.values)
                windows = {k: (a + 1e-6, b) for k, (a, b) in cfg.early_windows.items()}   # (a, b] in days
                parts.append(reduce_start(ens, masks, windows))
                print(f"[READ6H] {config} {season} {variable} {i}: {len(members)} members", flush=True)
            out = xr.concat(parts, pd.Index(np.array(inits, dtype="datetime64[ns]"), name="init"))
            u = parts and fields[0].attrs.get("units", "")
            return out.assign_attrs(config=config, season=season, variable=variable, units=u or "",
                                    n_members=len(members))
        return cached_dataset(self.data_dir / f"summary6h_{config}_{season}_{variable}.nc", build,
                              self._stamp(*_READ6_KEYS, configs=[config]), force=self.force_inputs)

    def reference(self, season: str, variable: str) -> xr.Dataset | None:
        """Regional and zonal means of the reference of ``variable`` (cached); None without a reference."""
        if not la.verifiable(variable):
            return None

        def build():
            ref = self._reference_field(season, variable)
            out = reduce_reference(ref, self.masks(ref.lat.values, ref.lon.values))
            return out.assign_attrs(variable=variable, units=la.units(variable))
        return cached_dataset(self.data_dir / f"reference_{season}_{variable}.nc", build,
                              self.cfg.stamp(*_READ_KEYS), force=self.force_inputs)

    def series(self, variables, region: str, *, six_hourly: bool = False):
        """Regional series of every configuration ({(season, config, variable): (init, member, lead)}) and of the
        references ({(season, variable): (init, lead)}; daily only)."""
        model, obs = {}, {}
        for s in self.seasons:
            for v in variables:
                for c in self.cfg.configs:
                    sm = self.summary_6h(c, s, v) if six_hourly else self.summary(c, s, v)
                    model[s, c, v] = sm.reg.sel(region=region)
                ref = None if six_hourly else self.reference(s, v)
                if ref is not None:
                    obs[s, v] = ref.reg.sel(region=region)
        return model, obs

    # ------------------------------------------------------------------
    # Results (cached)
    # ------------------------------------------------------------------
    def _summaries(self, season, variable, six_hourly):
        get = self.summary_6h if six_hourly else self.summary
        return {c: get(c, season, variable) for c in self.cfg.configs}

    def contrasts(self, variables, tag: str, *, six_hourly: bool = False) -> pd.DataFrame:
        """Long table (contrast, season, variable, region, lead): delta, se, spread, z."""
        cfg = self.cfg
        variables = list(variables)

        def build():
            rows = []
            for s in self.seasons:
                for v in variables:
                    sm = self._summaries(s, v, six_hourly)
                    for name in cfg.contrasts:
                        w = cfg.contrast_weights(name)
                        st = la.combo_stats({c: sm[c].reg for c in w}, w)
                        rows.append(st.to_dataframe().reset_index().assign(contrast=name, season=s, variable=v))
            cols = ["contrast", "season", "variable", "region", "lead", "delta", "se", "spread", "z"]
            return pd.concat(rows, ignore_index=True)[cols]
        keys = (*(_READ6_KEYS if six_hourly else _READ_KEYS), *_CONTRAST_KEYS, "seasons")
        return cached_table(self.data_dir / f"contrasts_{tag}.csv", build, self._stamp(*keys) + str(variables),
                            force=self.force)

    def recovery(self, variables, tag: str, *, six_hourly: bool = False) -> pd.DataFrame:
        """(contrast, season, variable, region): day-1 and peak difference, member spread at the peak, the last
        lead outside k x spread (converged from then on; max lead: not converged) and the last significant one."""
        cfg = self.cfg
        variables = list(variables)

        def build():
            t = self.contrasts(variables, tag, six_hourly=six_hourly)
            rows = []
            for key, g in t.groupby(["contrast", "season", "variable", "region"], sort=False):
                st = xr.Dataset.from_dataframe(g.set_index("lead")[["delta", "se", "spread", "z"]])
                rows.append(dict(zip(("contrast", "season", "variable", "region"), key),
                                 **recovery(st, cfg.recovery_k, cfg.z_crit)))
            out = pd.DataFrame(rows)
            out["units"] = out.variable.map(self.units(variables))
            return out
        keys = (*(_READ6_KEYS if six_hourly else _READ_KEYS), *_CONTRAST_KEYS, "seasons", "recovery_k", "z_crit")
        return cached_table(self.data_dir / f"recovery_{tag}.csv", build, self._stamp(*keys) + str(variables),
                            force=self.force)

    def skill(self, variables, tag: str) -> pd.DataFrame:
        """Long table (config, season, variable, region, lead): bias, rmse, spread, spread_ratio."""
        cfg = self.cfg
        variables = [v for v in variables if la.verifiable(v)]

        def build():
            rows = []
            for s in self.seasons:
                for v in variables:
                    for c in cfg.configs:
                        sk = pooled_skill(self.summary(c, s, v))
                        rows.append(sk.to_dataframe().reset_index().assign(config=c, season=s, variable=v))
            cols = ["config", "season", "variable", "region", "lead", "bias", "rmse", "spread", "spread_ratio"]
            return pd.concat(rows, ignore_index=True)[cols] if rows else pd.DataFrame(columns=cols)
        return cached_table(self.data_dir / f"skill_{tag}.csv", build,
                            self._stamp(*_READ_KEYS, "seasons") + str(variables), force=self.force)

    def skill_datasets(self, table: pd.DataFrame) -> dict:
        """{(season, config, variable): (region, lead) Dataset} of a ``skill`` table (``plot_lead_metric``)."""
        out = {}
        for (c, s, v), g in table.groupby(["config", "season", "variable"], sort=False):
            ds = xr.Dataset.from_dataframe(g.set_index(["region", "lead"])[["bias", "rmse", "spread", "spread_ratio"]])
            out[s, c, v] = ds.assign_attrs(units=la.units(v))
        return out

    def contrast_maps(self, season: str, variables, tag: str, *, six_hourly: bool = False) -> xr.Dataset:
        """(contrast, variable, window, lat, lon) lead-window contrast statistics (cached)."""
        cfg = self.cfg
        variables = list(variables)

        def build():
            per_c = []
            for name in cfg.contrasts:
                w = cfg.contrast_weights(name)
                per_v = [la.combo_stats_windows({c: self._summaries(season, v, six_hourly)[c] for c in w}, w)
                         for v in variables]
                per_c.append(xr.concat(per_v, pd.Index(variables, name="variable")))
            out = xr.concat(per_c, pd.Index(list(cfg.contrasts), name="contrast"))
            return out.astype("float32").transpose("contrast", "variable", "window", "lat", "lon")
        keys = (*(_READ6_KEYS if six_hourly else _READ_KEYS), *_CONTRAST_KEYS)
        return cached_dataset(self.data_dir / f"contrast_maps_{tag}_{season}.nc", build,
                              self._stamp(*keys) + str(variables), force=self.force)

    def config_maps(self, season: str, variables, *, six_hourly: bool = False) -> xr.Dataset:
        """(config, variable, window, lat, lon) ensemble mean (``mean``, over starts) and member spread
        (``spread``, sqrt of the mean member variance) of the lead-window means (not cached: read from the
        summaries)."""
        per_c = []
        for c in self.cfg.configs:
            per_v = []
            for v in variables:
                sm = (self.summary_6h if six_hourly else self.summary)(c, season, v)
                per_v.append(xr.Dataset({"mean": sm.win_mean.mean("init"),
                                         "spread": np.sqrt(sm.win_var.mean("init"))}))
            per_c.append(xr.concat(per_v, pd.Index(list(variables), name="variable")))
        return xr.concat(per_c, pd.Index(list(self.cfg.configs), name="config"))

    # ------------------------------------------------------------------
    # Coupling (05)
    # ------------------------------------------------------------------
    def _weekly(self, config, season, variable) -> xr.DataArray:
        """(init, member, week, lat, lon) weekly anomalies of every member (within-start or pooled)."""
        cfg = self.cfg
        inits = list(init_dates([season])[season])
        members = list(self.members[config, season])
        names = {config: case_names()[config]}
        per_init = []
        for i in inits:
            jobs = [(config, i, m, variable, cfg.max_lead, None, cfg.paths.input_data_root,
                     cfg.paths.land_support_dir, names) for m in members]
            fields = _parallel_map(la.load_member, jobs, cfg.workers)
            per_init.append(xr.concat(fields, pd.Index(members, name="member"), coords="minimal", compat="override"))
            print(f"[READ] {config} {season} {variable} {i}", flush=True)
        field = xr.concat(per_init, pd.Index(np.array(inits, dtype="datetime64[ns]"), name="init"))
        return la.weekly_anomalies(field, cfg.within_start).astype("float32")

    def coupling(self, config: str, season: str) -> xr.Dataset:
        """(week, lat, lon) coupling indices of ``coupling_pairs`` (``<pair>__<r|slope|index|sigma_x|sigma_y>``)
        and ``memory__r`` (cached)."""
        cfg = self.cfg

        def build():
            needed = list(dict.fromkeys([v for pair in cfg.coupling_pairs.values() for v in pair]
                                        + ([cfg.memory_variable] if cfg.memory_variable else [])))
            weekly = {}
            for v in needed:
                weekly[v] = self._weekly(config, season, v)
            out = la.coupling_set(weekly, cfg.coupling_pairs, cfg.memory_variable)
            return out.assign_attrs(config=config, season=season, within_start=int(cfg.within_start))
        return cached_dataset(self.data_dir / f"coupling_{config}_{season}.nc", build,
                              self._stamp("max_lead", "within_start", "coupling_pairs", "memory_variable",
                                          configs=[config]), force=self.force_inputs)

    def coupling_regional(self) -> pd.DataFrame:
        """Long table (config, season, region, index, week): regional means of every coupling field."""
        def build():
            rows = []
            for s in self.seasons:
                for c in self.cfg.configs:
                    ds = self.coupling(c, s)
                    masks = self.masks(ds.lat.values, ds.lon.values)
                    for r in masks.region.values:
                        m = masks.sel(region=r)
                        for name in ds.data_vars:
                            series = la.regional_mean(ds[name], m)
                            rows += [dict(config=c, season=s, region=str(r), index=name, week=int(w),
                                          value=float(series.sel(week=w))) for w in ds.week.values]
            return pd.DataFrame(rows)
        return cached_table(self.data_dir / "coupling_regional.csv", build,
                            self._stamp("regions", "custom_regions", "max_lead", "within_start", "coupling_pairs",
                                        "memory_variable", "seasons"), force=self.force)

    def coupling_contrasts(self, season: str) -> xr.Dataset:
        """(contrast, index, week, lat, lon) weighted differences of the coupling fields (no standard error: one
        estimate per configuration)."""
        cfg = self.cfg
        per = []
        for name in cfg.contrasts:
            w = cfg.contrast_weights(name)
            total = None
            for c, wc in w.items():
                d = self.coupling(c, season) * wc
                total = d if total is None else total + d
            per.append(total)
        return xr.concat(per, pd.Index(list(cfg.contrasts), name="contrast"))


__all__ = ["LandAtmCase", "SUBDIR", "FIGURE_SUBDIRS"]
