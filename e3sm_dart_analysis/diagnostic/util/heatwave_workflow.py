"""Workflow of the 2012 central U.S. heat wave notebooks (``jupyter/hind_heatwave_2012``, 01-09).

``HeatwaveCase`` holds one set of ``HeatwaveSettings`` and gives every notebook the same products,
each computed once and cached on disk with the settings it depends on:

* ``obs``: ERA5/GPCP fields on the map box, both climatologies and the calendar-day thresholds
  (cached, ``observed_fields.nc``), and from them the observed events, event window, metrics, coverage;
* ``field(config, variable)``: daily member fields on the map box (cached, ``box_<CONFIG>_<SEASON>_<VAR>.nc``);
* ``series``: regional series of every configuration, start and member (from the two above, in memory);
* ``metrics``: heat metrics of every member on the event window (cached, ``heat_metrics.csv``);
* ``onset_metrics``, ``onset_scores``, ``exceedance``: onset diagnostics of every member, their ensemble summary
  and the daily member fraction above the threshold (04; cached).

A product is read when its file exists with the same settings, unless ``force_compute`` (this case's
results) or ``force_inputs`` (also the model and observation reads) is set. Methods: ``util/heatwave_case.py``.
"""
from __future__ import annotations

from functools import cached_property
from types import SimpleNamespace

import numpy as np
import pandas as pd
import xarray as xr

from configs.fcst_init_experiment_config import balanced_runs, case_stamp, check_configs, readiness
from configs.fcst_init_experiment_config import members as config_members
from configs.hind_lead_eval_cases import HeatwaveSettings
from configs.output_paths import workflow_output_dirs
from util.fcst_init_data import region_masks
from util.heatwave_case import (bootstrap_contrast, calendar, climatologies, coverage_table, crps_ensemble,
                                exceedance_probability, heat_metrics, lead_window_scores, model_box, observed_box,
                                observed_events, onset_metrics, percentile_threshold, region_mean, region_weights,
                                runs)
from util.heatwave_history import DEFINITION_LABELS, definition_subdirs
from util.hind_case_io import cached_dataset, cached_table

VARIABLES = ("TREFHT", "PRECT")
REFERENCE_LABELS = {"none": "observed-reference anomalies, no mean-bias adjustment (differences = absolute error)",
                    "amip": "AMIP-reference anomalies (AMIP mean bias removed; drift kept)"}
METRIC_UNITS = dict(event_mean_T_error="K", event_mean_anomaly="K", peak_anomaly="K", peak_date_error_days="days",
                    exceedance_days="days", longest_run_days="days", accumulated_exceedance="K day",
                    area_fraction_mean="0-1", event_precip_mm="mm", peak_anomaly_tol="K",
                    peak_date_error_tol_days="days", longest_run_tol_days="days", crps_event_mean="K")
PRIMARY_METRICS = ["event_mean_T_error", "event_mean_anomaly", "peak_anomaly", "peak_date_error_days", "exceedance_days",
                   "longest_run_days", "accumulated_exceedance", "area_fraction_mean", "event_precip_mm"]
TOLERANT_METRICS = ["peak_anomaly_tol", "peak_date_error_tol_days", "longest_run_tol_days"]
START_METRICS = ["event_mean_T_error", "event_mean_anomaly", "exceedance_days", "accumulated_exceedance",
                 "area_fraction_mean", "event_precip_mm"]
CONTRAST_METRICS = ["event_mean_anomaly", "exceedance_days", "event_precip_mm", "crps_event_mean"]
SERIES_YLABELS = {"TREFHT": "anomaly (K)", "PRECT": "since the start (mm)"}   # y labels; panel titles name the variable

# settings each product depends on
_OBS_KEYS = ("map_box", "region", "obs_period", "clim_years", "exclude_years", "amip_cases", "percentile",
             "half_window")
_EVENT_KEYS = _OBS_KEYS + ("min_event_days", "event_window", "peak_tolerance_days")
_MODEL_KEYS = ("configs", "season", "n_days", "max_members", "map_box")
_ONSET_KEYS = ("onset_tolerance_days", "pre_onset_days", "spell_max_gap_days")
ONSET_METRICS = ["onset_error_days", "onset_phase_anomaly", "pre_onset_anomaly", "onset_warming"]
METRIC_UNITS.update(onset_error_days="days", end_error_days="days", onset_phase_anomaly="K", pre_onset_anomaly="K",
                    onset_warming="K", matched_days="days", matched_peak_anomaly="K")


class HeatwaveCase:
    """Products of the heat-wave case for one set of settings (see the module docstring)."""

    def __init__(self, settings: HeatwaveSettings, *, force_compute: bool = False, force_inputs: bool = False):
        self.cfg = settings
        self.force_inputs = force_inputs
        self.force = force_compute or force_inputs
        self._fields = {}
        check_configs(list(settings.configs))
        p = settings.paths
        self.data_dir, self.figure_dir = workflow_output_dirs(p.workflow_name,
                                                              *definition_subdirs(settings.heatwave_definition),
                                                              *(() if settings.start_set == "may" else (settings.start_set,)),
                                                              output_root=p.diagnostic_output_root)
        print(f"[DEFINITION] {DEFINITION_LABELS[settings.heatwave_definition]}")
        self.scored = [c for c in settings.configs if c not in settings.ic_defect]   # scores, rankings, contrasts
        self.primary = [c for c in settings.primary if c in self.scored]
        self.inits = [np.datetime64(i, "D") for i in settings.starts]
        self.members = {c: tuple(config_members(c, settings.season))[:settings.max_members] for c in settings.configs}
        self.years = [y for y in range(settings.clim_years[0], settings.clim_years[1] + 1)
                      if y not in settings.exclude_years]
        r = settings.region
        self.label = (f"{r['name']} land ({r['lat'][0]:g}-{r['lat'][1]:g}N, "
                      f"{360 - r['lon'][0]:g}-{360 - r['lon'][1]:g}W)")
        print(f"[DATA] {self.data_dir}\n[FIGURE] {self.figure_dir}\n[SCORED] {self.scored}\n"
              f"[QC ONLY] {list(settings.ic_defect)}")

    def stamp(self, *keys: str, extra: str = "") -> str:
        d = self.cfg.heatwave_definition    # CTM90 (the original daily-mean products) keeps its stamps
        s = self.cfg.start_set              # the May starts (main) keep their stamps
        return (self.cfg.stamp(*keys) + extra + case_stamp(self.cfg.configs) + ("" if d == "CTM90" else f"|{d}")
                + ("" if s == "may" else f"|starts={s}"))

    @property
    def metrics_stamp(self) -> str:
        return self.stamp(*sorted(set(_EVENT_KEYS + _MODEL_KEYS + ("biases",))),
                          extra=str({c: m for c, m in self.members.items()}))

    # ------------------------------------------------------------------
    # Inputs
    # ------------------------------------------------------------------
    @cached_property
    def runs(self) -> list:
        """(config, season) pairs whose members are post-processed (raises when one is missing)."""
        status = readiness(list(self.cfg.configs), [self.cfg.season], streams=(("atm", "daily"), ("atm", "6hourly")),
                           data_root=self.cfg.paths.input_data_root, inits=self.inits)
        out = balanced_runs(status, self.cfg.require_all_members)
        print(f"[RUNS] {out}\n[STARTS] {[str(i) for i in self.inits]}\n"
              f"[MEMBERS] {({c: len(m) for c, m in self.members.items()})}")
        return out

    def _observed_fields(self) -> xr.Dataset:
        cfg, p = self.cfg, self.cfg.paths
        T = cfg.temperature_variable
        obs_T = observed_box(T, *cfg.obs_period, cfg.map_box, observation_root=p.observation_root)
        obs_P = observed_box("PRECT", *cfg.obs_period, cfg.map_box, observation_root=p.observation_root)
        mask = region_masks([cfg.region], obs_T.lat.values, obs_T.lon.values,
                            land_support_dir=p.land_support_dir).isel(region=0, drop=True)
        clim = climatologies(T, *cfg.obs_period, self.years, cfg.map_box, observation_root=p.observation_root,
                             amip_root=p.amip_root, amip_cases=cfg.amip_cases, land_support_dir=p.land_support_dir)
        thr = percentile_threshold(T, *cfg.obs_period, self.years, cfg.map_box, region_weights(mask),
                                   q=cfg.percentile, half_window=cfg.half_window, observation_root=p.observation_root)
        ds = xr.merge([obs_T.rename("obs_T"), obs_P.rename("obs_P"), mask.rename("mask").astype("int8"),
                       clim.clim_obs, clim.clim_amip, thr.thr_grid, thr.thr_region], join="exact",
                      combine_attrs="drop")
        ds.attrs.update(clim_obs=clim.attrs["clim_obs"], clim_amip=clim.attrs["clim_amip"])
        return ds

    @cached_property
    def obs(self) -> SimpleNamespace:
        """Observed fields (cached) and everything derived from them: regional series, events, window,
        observed metrics and outcome, simulation coverage."""
        cfg = self.cfg
        ds = cached_dataset(self.data_dir / "observed_fields.nc", self._observed_fields, self.stamp(*_OBS_KEYS),
                            force=self.force_inputs)
        mask = ds.mask.astype(bool)
        w = region_weights(mask)
        o = SimpleNamespace(T=ds.obs_T, P=ds.obs_P, clim=ds[["clim_obs", "clim_amip"]], mask=mask, w=w,
                            times=ds.time.values)
        o.s = region_mean(ds.obs_T, w)                                  # absolute regional-mean T (K)
        o.c_reg = {"none": region_mean(ds.clim_obs, w), "amip": region_mean(ds.clim_amip, w)}
        o.a = o.s - o.c_reg["none"]
        o.thr_region = ds.thr_region
        o.thr_anom = ds.thr_region - o.c_reg["none"]                    # regional threshold as an anomaly
        o.thr_anom_grid = ds.thr_grid - ds.clim_obs                     # gridpoint threshold as an anomaly
        o.area = region_mean((ds.obs_T > ds.thr_grid).astype("float64"), w)
        o.P_reg = region_mean(ds.obs_P, w)
        o.events = observed_events(o.s, ds.thr_region, o.a, cfg.min_event_days)
        if cfg.event_window is None:
            cand = o.events[pd.to_datetime(o.events.onset) >= pd.Timestamp("2012-06-01")]
            best = cand.loc[cand.accumulated_exceedance.idxmax()]
            o.window, o.peak = (str(best.onset), str(best.end)), str(best.peak_date)
        else:
            o.window = tuple(cfg.event_window)
            seg = o.a.sel(time=slice(*o.window))
            o.peak = str(pd.Timestamp(seg.time.values[int(np.argmax(seg.values))]).date())
        # the first episode: the last observed event that ends at most spell_max_gap_days before the main onset
        main0 = pd.Timestamp(o.window[0])
        prior = o.events[pd.to_datetime(o.events.end) < main0]
        prior = prior[(main0 - pd.to_datetime(prior.end)).dt.days <= cfg.spell_max_gap_days]
        o.spell = (str(prior.iloc[-1].onset), str(prior.iloc[-1].end)) if len(prior) else None
        # the study period (warm-spell onset, else the onset, to the event end), its observed phases and the days
        # before it (pre_onset_days); the peak is set below
        p0 = pd.Timestamp(o.spell[0]) if o.spell else main0
        p1, day = pd.Timestamp(o.window[1]), pd.Timedelta(days=1)
        o.period = (str(p0.date()), str(p1.date()))
        o.preperiod = (str((p0 - cfg.pre_onset_days * day).date()), str((p0 - day).date()))
        m = heat_metrics(o.a.values, o.times, o.thr_anom.values, o.area.values, o.window, o.peak,
                         cfg.peak_tolerance_days)
        m["event_mean_T"] = float(o.s.sel(time=slice(*o.window)).mean())
        m["event_mean_T_error"] = 0.0
        m["event_precip_mm"] = float(o.P_reg.sel(time=slice(*o.window)).sum())
        o.metrics = m
        o.y = int(m["longest_run_days"] >= cfg.min_event_days)          # observed outcome of the event definition
        o.y_tol = int(m["longest_run_tol_days"] >= cfg.min_event_days)
        o.coverage = coverage_table(self.inits, cfg.n_days, o.window)
        o.event_leads = {r.init: (r.lead_at_onset, r.lead_at_end) for r in o.coverage.itertuples()}
        o.clim_sources = (ds.attrs.get("clim_obs", ""), ds.attrs.get("clim_amip", ""))
        print(f"[EVENT] window {o.window[0]} to {o.window[1]}, observed peak {o.peak}")
        print(f"[SPELL] {'none' if o.spell is None else f'{o.spell[0]} to {o.spell[1]}'} "
              f"(observed event ending at most {cfg.spell_max_gap_days} days before the onset)")
        pk = pd.Timestamp(o.peak)
        phases = {}
        if o.spell:
            phases["spell"] = o.spell
            if pd.Timestamp(o.spell[1]) + day < main0:
                phases["break"] = (str((pd.Timestamp(o.spell[1]) + day).date()), str((main0 - day).date()))
        phases["onset"] = (str(main0.date()), str(pk.date()))
        if pk < p1:
            phases["late"] = (str((pk + day).date()), str(p1.date()))
        o.period_phases = phases
        o.period_windows = {"preperiod": o.preperiod, "period": o.period, **phases}
        print(f"[PERIOD] {o.period[0]} to {o.period[1]}; phases " + ", ".join(f"{k} {a[5:]}..{b[5:]}" for k, (a, b) in
              phases.items()) + f"; before {o.preperiod[0]} to {o.preperiod[1]}")
        return o

    def field(self, config: str, variable: str) -> xr.DataArray:
        """(init, member, lead, lat, lon) daily field of ``config`` on the map box (cached)."""
        key = (config, variable)
        if key not in self._fields:
            cfg = self.cfg
            cache = self.data_dir / f"box_{config}_{cfg.season}_{variable}.nc"
            if self.force_inputs or not cache.exists():
                self.runs   # every configuration must be post-processed before a read
            da = model_box(config, cfg.season, variable, self.members[config], cfg.map_box, n_days=cfg.n_days,
                           cache=cache, force=self.force_inputs, workers=cfg.workers, inits=self.inits,
                           data_root=cfg.paths.input_data_root, land_support_dir=cfg.paths.land_support_dir)
            if not (np.allclose(da.lat, self.obs.T.lat) and np.allclose(da.lon, self.obs.T.lon)):
                raise ValueError(f"model ({config} {variable}) and observation grids differ on the map box")
            print(f"[MODEL] {config} {variable}: {dict(da.sizes)}")
            self._fields[key] = da
        return self._fields[key]

    def on_calendar(self, da: xr.DataArray, init) -> xr.DataArray:
        """(member, time, lat, lon) of one start on its calendar days, within the observed period."""
        x = da.sel(init=np.datetime64(init, "ns")).drop_vars("init", errors="ignore")
        x = x.assign_coords(lead=calendar(init, x.lead.values).astype("datetime64[ns]")).rename(lead="time")
        return x.sel(time=slice(*self.cfg.obs_period))

    # ------------------------------------------------------------------
    # Derived products
    # ------------------------------------------------------------------
    @cached_property
    def series(self) -> SimpleNamespace:
        """Regional means of every member and start, all configurations: absolute temperature ``absT``,
        anomalies against both references ``anom[bias, c, init]``, area fraction above the gridpoint threshold
        ``area[bias, c, init]``, precipitation ``prect`` (daily) and ``precip`` (accumulated from the start)."""
        o, s = self.obs, SimpleNamespace(absT={}, anom={}, area={}, prect={}, precip={})
        for c in self.cfg.configs:
            for init in self.inits:
                T = self.on_calendar(self.field(c, self.cfg.temperature_variable), init)
                t = T.time.values
                s.absT[c, init] = region_mean(T, o.w)
                s.prect[c, init] = region_mean(self.on_calendar(self.field(c, "PRECT"), init), o.w)
                s.precip[c, init] = s.prect[c, init].cumsum("time")
                for b in self.cfg.biases:
                    anom_grid = T - (o.clim.clim_amip if b == "amip" else o.clim.clim_obs).sel(time=t)
                    s.anom[b, c, init] = region_mean(anom_grid, o.w)
                    s.area[b, c, init] = region_mean((anom_grid > o.thr_anom_grid.sel(time=t)).astype("float64"), o.w)
        s.obs_cum = {init: o.P_reg.sel(time=slice(np.datetime64(init, "ns"), None)).cumsum("time") for init in self.inits}
        print(f"[SERIES] {len(s.absT)} (config, start) pairs, {len(s.anom)} anomaly series")
        return s

    def series_dataset(self) -> xr.Dataset:
        """The regional series on the calendar days of the observed period (NaN where a start has no
        simulated day), dimensions (config, init, member_index, time); member labels in ``member``."""
        days = pd.date_range(*self.cfg.obs_period, freq="D").values
        s, configs = self.series, list(self.cfg.configs)

        def stack(d, prefix=()):
            per_c = []
            for c in configs:
                per_i = [d[(*prefix, c, i)].reindex(time=days).drop_vars("member")
                         .rename(member="member_index") for i in self.inits]
                per_c.append(xr.concat(per_i, pd.Index(np.array(self.inits, dtype="datetime64[ns]"), name="init")))
            return xr.concat(per_c, pd.Index(configs, name="config"), join="outer")

        ds = xr.Dataset({"absT": stack(s.absT), "prect": stack(s.prect), "precip": stack(s.precip),
                         **{f"anom_{b}": stack(s.anom, (b,)) for b in self.cfg.biases},
                         **{f"area_{b}": stack(s.area, (b,)) for b in self.cfg.biases}})
        n = max(len(m) for m in self.members.values())
        labels = np.array([[m[k] if k < len(m) else "" for k in range(n)] for m in
                           (self.members[c] for c in configs)])
        ds["member"] = (("config", "member_index"), labels)
        ds["obs_anom"], ds["obs_precip"] = self.obs.a, self.obs.P_reg
        ds.attrs.update(region=self.label, units_T="K", units_P="mm/day; precip accumulated from the start (mm)")
        return ds

    def _metrics(self) -> pd.DataFrame:
        o, s, rows = self.obs, self.series, []
        for c in self.cfg.configs:
            for init in self.inits:
                t = s.absT[c, init].time.values
                th = o.thr_anom.sel(time=t).values
                T_event = s.absT[c, init].sel(time=slice(*o.window)).mean("time")
                p_event = s.prect[c, init].sel(time=slice(*o.window)).sum("time")
                for b in self.cfg.biases:
                    for k, m in enumerate(s.absT[c, init].member.values):
                        r = heat_metrics(s.anom[b, c, init].isel(member=k).values, t, th,
                                         s.area[b, c, init].isel(member=k).values, o.window, o.peak,
                                         self.cfg.peak_tolerance_days)
                        rows.append(dict(bias=b, config=c, init=str(init), member=str(m), **r,
                                         event_mean_T=float(T_event.isel(member=k)),
                                         event_precip_mm=float(p_event.isel(member=k))))
        metrics = pd.DataFrame(rows)
        metrics["event_mean_T_error"] = metrics.event_mean_T - o.metrics["event_mean_T"]
        return metrics

    @cached_property
    def metrics(self) -> pd.DataFrame:
        """Heat metrics of every member, start, configuration and bias treatment on the event window (cached)."""
        return cached_table(self.data_dir / "heat_metrics.csv", self._metrics, self.metrics_stamp, force=self.force)

    # ------------------------------------------------------------------
    # Onset (notebook 04)
    # ------------------------------------------------------------------
    def _onset_kwargs(self) -> dict:
        cfg = self.cfg
        return dict(min_days=cfg.min_event_days, tolerance_days=cfg.onset_tolerance_days, pre_days=cfg.pre_onset_days,
                    periods=self.obs.period_windows, episode=self.obs.spell)

    @cached_property
    def obs_onset(self) -> dict:
        """The onset diagnostics of the observed series (its own event: onset error 0)."""
        o = self.obs
        return onset_metrics(o.a.values, o.times, o.thr_anom.values, o.window, o.peak, o.events, **self._onset_kwargs())

    def onset_metrics(self) -> pd.DataFrame:
        """Onset diagnostics of every member, start, configuration and bias treatment (cached)."""
        o, s = self.obs, self.series

        def build():
            rows = []
            for c in self.cfg.configs:
                for init in self.inits:
                    t = s.absT[c, init].time.values
                    th = o.thr_anom.sel(time=t).values
                    for b in self.cfg.biases:
                        a = s.anom[b, c, init]
                        for k, m in enumerate(a.member.values):
                            r = onset_metrics(a.isel(member=k).values, t, th, o.window, o.peak, o.events,
                                              **self._onset_kwargs())
                            rows.append(dict(bias=b, config=c, init=str(init), member=str(m), **r))
            return pd.DataFrame(rows)
        return cached_table(self.data_dir / "onset_metrics.csv", build,
                            self.metrics_stamp + self.cfg.stamp(*_ONSET_KEYS) + "chance1episode", force=self.force)

    def onset_scores(self) -> pd.DataFrame:
        """Per configuration, start and bias treatment: matched fraction, onset error of the matched members
        (median, 10/90 %, mean absolute), early (false) events per member, and the ensemble-mean error of the
        onset-phase anomaly and of the warming across the onset."""
        om, ob = self.onset_metrics(), self.obs_onset
        rows = []
        for (b, c, i), g in om.groupby(["bias", "config", "init"], sort=False):
            e = g.onset_error_days.dropna()
            rows.append(dict(bias=b, config=c, init=i, n_members=len(g), matched_fraction=g.matched.mean(),
                             chance_fraction=g.chance_match.mean(),
                             matched_minus_chance=g.matched.mean() - g.chance_match.mean(),
                             onset_error_median=e.median() if len(e) else np.nan,
                             onset_error_p10=e.quantile(0.1) if len(e) else np.nan,
                             onset_error_p90=e.quantile(0.9) if len(e) else np.nan,
                             onset_error_mae=e.abs().mean() if len(e) else np.nan,
                             early_events_per_member=g.n_early_events.mean(),
                             false_early_events_per_member=g.n_false_early_events.mean(),
                             onset_phase_error=g.onset_phase_anomaly.mean() - ob["onset_phase_anomaly"],
                             onset_warming_error=g.onset_warming.mean() - ob["onset_warming"]))
        return pd.DataFrame(rows)

    def episode_scores(self) -> pd.DataFrame:
        """The two observed episodes verified separately, and the episode structure, per configuration, start and
        bias treatment: matched and chance fractions of the first episode and of the sustained event, their
        matched-minus-chance, the fraction with two separate matched episodes, with one merged event (no
        interruption), with the break interrupted (a day below the threshold), the mean number of break days below
        the threshold, and the ensemble-mean first-episode, break and onset-phase anomalies. The first row of each
        bias is ERA5."""
        om, ob = self.onset_metrics(), self.obs_onset
        if "episode_matched" not in om:
            return pd.DataFrame()
        cols = dict(episode_matched="episode_matched_fraction", episode_chance_match="episode_chance_fraction",
                    matched="sustained_matched_fraction", chance_match="sustained_chance_fraction",
                    separate_episodes="separate_fraction", merged_episodes="merged_fraction",
                    break_interrupted="interrupted_fraction", break_below_days="break_below_days",
                    spell_anomaly="episode_anomaly", break_anomaly="break_anomaly",
                    onset_phase_anomaly="onset_phase_anomaly")
        rows = []
        for b in self.cfg.biases:
            rows.append(dict(bias=b, config="ERA5", init="", n_members=1,
                             **{v: ob.get(k, np.nan) for k, v in cols.items()}))
            for (c, i), g in om[om.bias == b].groupby(["config", "init"], sort=False):
                r = dict(bias=b, config=c, init=i, n_members=len(g),
                         **{v: g[k].mean() for k, v in cols.items() if k in g})
                rows.append(r)
        t = pd.DataFrame(rows)
        t["episode_matched_minus_chance"] = t.episode_matched_fraction - t.episode_chance_fraction
        t["sustained_matched_minus_chance"] = t.sustained_matched_fraction - t.sustained_chance_fraction
        return t

    def exceedance(self) -> xr.Dataset:
        """Daily member fraction above the observed threshold, ``p_<bias>`` (config, init, time) on the observed
        period, and the observed hot days ``obs_hot`` (cached)."""
        o, s = self.obs, self.series
        days = pd.date_range(*self.cfg.obs_period, freq="D").values

        def build():
            out = {}
            for b in self.cfg.biases:
                per_c = []
                for c in self.cfg.configs:
                    per_i = []
                    for init in self.inits:
                        a = s.anom[b, c, init].reindex(time=days)
                        p = exceedance_probability(a.transpose("member", "time").values, o.thr_anom.sel(time=days).values)
                        per_i.append(xr.DataArray(p, coords={"time": days}, dims="time"))
                    per_c.append(xr.concat(per_i, pd.Index(np.array(self.inits, dtype="datetime64[ns]"), name="init")))
                out[f"p_{b}"] = xr.concat(per_c, pd.Index(list(self.cfg.configs), name="config"))
            out["obs_hot"] = (o.a > o.thr_anom).astype("int8").reindex(time=days)
            return xr.Dataset(out)
        return cached_dataset(self.data_dir / "exceedance_probability.nc", build, self.metrics_stamp, force=self.force)

    @property
    def scored_metrics(self) -> pd.DataFrame:
        return self.metrics[self.metrics.config.isin(self.scored)]

    # ------------------------------------------------------------------
    # Scores of the individual notebooks (cached)
    # ------------------------------------------------------------------
    def init_qc(self) -> pd.DataFrame:
        """Ensemble-mean error of regional-mean TREFHT on lead day 1 and in week 1, every configuration."""
        def build():
            rows = []
            for c in self.cfg.configs:
                for init in self.inits:
                    x = self.series.absT[c, init]
                    e = x.mean("member") - self.obs.s.sel(time=x.time)
                    rows.append(dict(config=c, init=str(init), lead1_error=float(e.isel(time=0)),
                                     week1_error=float(e.isel(time=slice(0, 7)).mean()),
                                     status="IC defect: QC only" if c in self.cfg.ic_defect else "scored"))
            return pd.DataFrame(rows)
        stamp = self.stamp(*sorted(set(_OBS_KEYS + _MODEL_KEYS + ("ic_defect",))), extra=str(self.members))
        return cached_table(self.data_dir / "init_qc.csv", build, stamp, force=self.force)

    def lead_scores(self) -> pd.DataFrame:
        """Ensemble-mean error, spread and CRPS of the lead-window means of every configuration and start."""
        def build():
            rows = []
            for b in self.cfg.biases:
                for c in self.cfg.configs:
                    for init in self.inits:
                        for r in lead_window_scores(self.series.anom[b, c, init], self.obs.a, init, self.cfg.lead_windows):
                            rows.append(dict(bias=b, config=c, init=str(init), **r))
            return pd.DataFrame(rows)
        stamp = self.metrics_stamp + self.cfg.stamp("lead_windows")
        return cached_table(self.data_dir / "lead_window_scores.csv", build, stamp, force=self.force)

    def event_scores(self) -> pd.DataFrame:
        """Per start: CRPS of the event-window mean anomaly, event probability and Brier score (exact and
        timing-tolerant)."""
        o = self.obs

        def build():
            rows = []
            for (b, c, i), g in self.metrics.groupby(["bias", "config", "init"], sort=False):
                p = float((g.longest_run_days >= self.cfg.min_event_days).mean())
                p_tol = float((g.longest_run_tol_days >= self.cfg.min_event_days).mean())
                rows.append(dict(bias=b, config=c, init=i, n_members=len(g),
                                 crps_event_mean=crps_ensemble(g.event_mean_anomaly, o.metrics["event_mean_anomaly"]),
                                 ens_mean_error=float(g.event_mean_anomaly.mean() - o.metrics["event_mean_anomaly"]),
                                 p_event=p, brier=(p - o.y) ** 2, p_event_tol=p_tol, brier_tol=(p_tol - o.y_tol) ** 2))
            return pd.DataFrame(rows)
        return cached_table(self.data_dir / "event_scores.csv", build, self.metrics_stamp, force=self.force)

    def contrasts(self) -> pd.DataFrame:
        """Differences between two scored experiments (a minus b) per start, with a 90 % bootstrap interval
        from resampling the members of each ensemble independently."""
        pairs = [(a, b) for a, b in self.cfg.contrasts if a in self.scored and b in self.scored]
        o = self.obs.metrics["event_mean_anomaly"]

        def build():
            rows = []
            for bias in self.cfg.biases:
                mb = self.metrics[self.metrics.bias == bias]
                for a, b in pairs:
                    for i in map(str, self.inits):
                        A, B = (mb[(mb.config == x) & (mb.init == i)] for x in (a, b))
                        for m in CONTRAST_METRICS:
                            if m == "crps_event_mean":
                                r = bootstrap_contrast(A.event_mean_anomaly, B.event_mean_anomaly,
                                                       stat=lambda x: crps_ensemble(x, o), n_boot=self.cfg.n_boot)
                            else:
                                r = bootstrap_contrast(A[m], B[m], n_boot=self.cfg.n_boot)
                            rows.append(dict(bias=bias, contrast=f"{a} - {b}", init=i, metric=m, **r))
            return pd.DataFrame(rows)
        stamp = self.metrics_stamp + self.cfg.stamp("contrasts", "n_boot", "ic_defect")
        print(f"[PAIRS] {pairs}")
        return cached_table(self.data_dir / "contrasts.csv", build, stamp, force=self.force)

    def model_threshold_height(self) -> xr.DataArray | None:
        """The coupled model's own threshold height above its own climatology (K) on the calendar days of the target
        year: ``model_thr - model_clim`` of ``../s2s_heatwave_history`` (``history_reference.nc``, the target-year
        row, built without it; mean of the S2S sources), same definition and percentile. None when that reference
        has not been built (run s2s_heatwave_history 00 first)."""
        cfg = self.cfg
        data_dir, _ = workflow_output_dirs("s2s_heatwave_history", *definition_subdirs(cfg.heatwave_definition),
                                           output_root=cfg.paths.diagnostic_output_root, create=False)
        f = data_dir / "history_reference.nc"
        if not f.exists():
            print(f"[SKIP] model threshold height: {f} not found")
            return None
        with xr.open_dataset(f) as ref:
            if float(ref.attrs.get("percentile", cfg.percentile)) != cfg.percentile:
                print(f"[SKIP] model threshold height: {f} has another percentile")
                return None
            ty = int(cfg.exclude_years[0])
            h = (ref.model_thr_TREFHT - ref.model_clim_TREFHT).sel(year=ty).mean("source").load()
        dates = pd.Timestamp(f"{ty}-05-01") + pd.to_timedelta(h.day.values - 1, unit="D")
        return xr.DataArray(h.values, coords={"time": dates.values}, dims="time", name="model_height")

    def threshold_sensitivity(self) -> pd.DataFrame:
        """Observed hot days and longest run, and the event probability of each scored experiment and start, on the
        fixed event window, for each model anomaly reference (``biases``: ``reference``) and threshold:

        * ERA5 thresholds recomputed from other reference periods and percentiles (``sens_threshold_years``,
          ``sens_percentiles``), applied as their height above the ERA5 climatology (``height`` = ERA5): the model
          anomaly against ``reference`` above it (for ``none`` the same as absolute temperature above the absolute
          threshold);
        * the coupled model's own threshold height (``height`` = model, ``model_threshold_height``) on the main
          period and percentile: the construction of ``../s2s_heatwave_history`` (own-climate threshold) as far as
          these runs allow, the counterpart of its ``obs_height`` sensitivity."""
        cfg, o = self.cfg, self.obs

        def p_event(a: xr.DataArray, thr: xr.DataArray) -> float:
            a = a.sel(time=slice(*o.window))    # the thresholds need not cover the days after the event (June starts)
            hot_m = (a > thr.sel(time=a.time)).values    # (member, time)
            longest = [max((e - s + 1 for s, e in runs(h)), default=0) for h in hot_m]
            return float(np.mean(np.array(longest) >= cfg.min_event_days))

        def build():
            rows, base_years = [], tuple(cfg.clim_years)
            choices = []
            for y0, y1 in cfg.sens_threshold_years:
                ys = [y for y in range(y0, y1 + 1) if y not in cfg.exclude_years]
                for q in cfg.sens_percentiles:
                    th = percentile_threshold(cfg.temperature_variable, *cfg.obs_period, ys, cfg.map_box, o.w, q=q,
                                              half_window=cfg.half_window,
                                              observation_root=cfg.paths.observation_root).thr_region
                    hot = (o.s > th).sel(time=slice(*o.window)).values
                    choices.append((dict(threshold_years=f"{y0}-{y1}", percentile=q, height="ERA5",
                                         obs_hot_days=int(hot.sum()),
                                         obs_longest_run=max((e - s + 1 for s, e in runs(hot)), default=0)),
                                    th - o.c_reg["none"]))
            mh = self.model_threshold_height()
            if mh is not None:
                choices.append((dict(threshold_years=f"{base_years[0]}-{base_years[1]}", percentile=cfg.percentile,
                                     height="model", obs_hot_days=np.nan, obs_longest_run=np.nan), mh))
            for base, thr in choices:
                for b in cfg.biases:
                    for c in self.scored:
                        for init in self.inits:
                            rows.append(dict(base, reference=b, config=c, init=str(init),
                                             p_event=p_event(self.series.anom[b, c, init], thr)))
            return pd.DataFrame(rows)
        stamp = (self.metrics_stamp + cfg.stamp("sens_threshold_years", "sens_percentiles", "ic_defect", "biases")
                 + "|sens2")
        return cached_table(self.data_dir / "threshold_sensitivity.csv", build, stamp, force=self.force)


__all__ = ["HeatwaveCase", "REFERENCE_LABELS", "METRIC_UNITS", "PRIMARY_METRICS", "TOLERANT_METRICS",
           "START_METRICS", "CONTRAST_METRICS", "SERIES_YLABELS"]
