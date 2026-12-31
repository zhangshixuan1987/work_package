# Diagnostic notebooks

The notebooks are grouped by diagnostic area and numbered in their recommended
workflow order. They are interactive drivers: shared implementation belongs in
`../util/`, shared configuration in `../configs/`, and unattended entry points
in `../script/`.

## Top-level path parameters

Each notebook starts with a path-parameter code cell (tagged `parameters` for papermill). Input data depend on
the machine and analysis case, so these paths are notebook parameters rather
than values in `../configs/`. Edit them per run, or pass them with papermill
(`papermill nb.ipynb out.ipynb -p INPUT_DATA_ROOT /other/scratch`):

```python
INPUT_DATA_ROOT = Path("/compyfs/zhan391/v3_dart_cda_scratch")
WORK_DIR = Path("/compyfs/zhan391/work_package/e3sm_dart_analysis")
DIAGNOSTIC_OUTPUT_ROOT = Path("/compyfs/www/zhan391/e3sm_dart/diag_dart_2026")
# only where used:
OBSERVATION_ROOT = Path("/compyfs/zhan391/acme_init/Observations")   # observations
LAND_SUPPORT_DIR = Path("/compyfs/zhan391/acme_init/lnd_sea_mask")   # land mask, soil-layer thickness
REGRID_MAP_DIR = Path("/compyfs/zhan391/acme_init/map_file")         # regrid grids and maps
```

The parameter cell holds plain values only. `sys.path` setup and
`workflow_output_dirs(...)` live in the following cell, so overridden
parameters are honored. Shared modules accept paths as arguments
(e.g. `get_experiment_dict(..., data_root=INPUT_DATA_ROOT)`) instead of
reading fixed defaults.

Outputs are derived consistently as
`DIAGNOSTIC_OUTPUT_ROOT/data/<workflow>/...` for NetCDF and intermediate data,
and `DIAGNOSTIC_OUTPUT_ROOT/figure/<workflow>/...` for figures. Model output
is resolved beneath `INPUT_DATA_ROOT`; observations beneath `OBSERVATION_ROOT`
(the shared archive, one copy per product; ESA CCI soil moisture is in
`ESA_CCI/H20SOI/`); land masks and soil-layer thicknesses in `LAND_SUPPORT_DIR`;
regrid grids and maps in `REGRID_MAP_DIR`. Module defaults for these locations
are in `../configs/input_paths.py` (overridable with `E3SM_DART_OBS_ROOT`,
`E3SM_DART_LAND_REFERENCE_DIR`, `E3SM_DART_REGRID_MAP_DIR`). Repository modules
are loaded from `WORK_DIR/diagnostic`.

## Layout

Directories are prefixed by period and component: `analysis_*` covers the DA
(analysis) windows, S0 = Dec 2011 and S1 = May 2012; `fcst_*` covers the
hindcasts started from them. `atm`, `lnd`, and `lac` (land-atmosphere coupling)
name the component; `*_init` describes the initial/analysis state, `*_eval`
verifies it against observations. Notebooks are numbered in workflow order
within a directory; notebooks sharing a number are independent workflows.

`hind_*` covers the 2012-2013 AMIP hindcasts: eight continuous E3SMv3 LR AMIP
runs started on 2012-01-01 from different atmosphere/land initial states
(CTRL from the piControl; DART, ERA5, and mixed atmosphere/land states;
`configs/hind_experiment_config.py`). They run on Perlmutter, so their
parameter cells default to

```python
INPUT_DATA_ROOT = Path("/global/cfs/cdirs/m4849/zhan391/eam_hindcast")
WORK_DIR = Path("/global/cfs/cdirs/m4849/zhan391/work_package/e3sm_dart_analysis")
DIAGNOSTIC_OUTPUT_ROOT = Path("/global/cfs/cdirs/e3sm/www/zhan391/e3sm_dart/diag_dart_2026")
OBSERVATION_ROOT = Path("/global/cfs/cdirs/e3sm/zhan391/data")  # reference-data archive
```

The archive holds every reference these notebooks read: ERA5 1-degree daily means
(`ERA5/1x1/daily`, 1979-2026, from `ERA5/1x1/6hourly`), ERA5 single-level monthly
fields (`ERA5/1x1/monthly`), NOAA OLR CDR daily (`NOAA_CDR/1x1/daily`), GPCP V3.3
daily (`GPCPv3.3/1x1/daily`) and IMERG daily (`NASA_GPM/1x1/daily`), the BoM RMM index
(`MJO_INDEX`), and, from the E3SM Diags time series (`obs_for_e3sm_diags/time-series`),
only the ERA5, ERA-Interim and NOAA-20C monthly pressure-level fields.

with outputs under `DIAGNOSTIC_OUTPUT_ROOT/{data,figure}/<workflow>/<topic>/`.
Model and reference readers (`util/hind_model_data.py`,
`util/hind_observation_data.py`) open files lazily with Dask, label daily means
by the day they cover and monthly means by year-month, and subset before
computing (the ERA5 pressure-level references are 0.25-degree, ~75 GB files).

Experiment labels: DA figures (`analysis_*`) name experiments `<TYPE><members>-S<cycle>`
(`CTRL10-S0`, `DART40-S1`; S0 boreal winter, S1 boreal summer). Hindcast figures
(`fcst_*`, `hind_*`) write the cycle as `H<cycle>` (`CTRL10-H0`, `DART40-H1`) to
tell the hindcasts from the DA runs they start from. The S names remain the keys
of registries, file names and caches; `configs.experiment_labels.hindcast_label`
gives the H name (`configs.s2s_config.display_label` in the S2S workflows, where
the Dec2011 analysis group keeps S). Two hindcast sets start from ERA5:
`REAN10` (keys `REAN10-S0`/`REAN10-S1`, cases `ERA5EN10_15day`/`ERA5EN10S1_15day`)
from the ERA5 reanalysis state, and the hybrid ERA5-based runs shown as `RHYB`
(`RHYB10-H0`; mixed hindcasts `RHYBA-DARTL-H0`), not CAPT, so they are not
mistaken for the official CAPT protocol; their keys and case names keep `CAPT`
(`CAPT10-S0`, `CAPTEN10_15day`), so existing caches are reused.

## `analysis_atm_da/`

DART observation-space and state-space diagnostics of the assimilation.

1. `01_obs_distribution.ipynb` - map DART observation distributions.
2. `02_obs_diag_check.ipynb` - compare two observation-diagnostic products.
3. `03_obs_diag_compare.ipynb` - compare bias, RMSE, total spread, spread/RMSE, and rejection-rate time series across experiments.
4. `04_obs_multilevel_diagnostics.ipynb` - analyze multiple pressure layers and regions.
5. `05_prior_innovation_profiles.ipynb` - separate systematic and random components of prior observation-space mismatch.
6. `06_state_update_profiles.ipynb` - compute long-window pressure-profile increments, normalized increments, and posterior/prior spread ratios from DART ensemble summaries.
7. `07_state_update_spatial_patterns.ipynb` - compute representative increment maps and spatial increment/spread-ratio sections as a one-day case-study companion to notebook 06.
8. `08_obs_profile_diagnostics.ipynb` - compare bias, RMSE, total spread, spread/RMSE, and rejection-rate vertical profiles.

## `analysis_atm_init/`

1. `01_compute_and_plot_horizontal_maps.ipynb` - compute and plot bias, RMSE, and spread maps for surface variables or selected 3-D levels.
2. `02_compute_and_plot_vertical_cross_sections.ipynb` - compute and plot latitude–level or longitude–level bias, RMSE, and spread sections for 3-D variables.
3. `04_check_restart_stability.ipynb` - validate native EAM restarts across members and timestamps using cached range, non-finite, spatial-flag, and inter-snapshot change diagnostics (`util/atm_restart_stability.py`).

Each notebook is independently runnable and lists its available variables and metrics. Request-keyed NetCDF files are stored under `DIAGNOSTIC_OUTPUT_ROOT/data/analysis_atm_init/atmosphere_metrics/`; existing files are overwritten only when `force_compute = True`.

## `analysis_atm_bias/`

1. `01_compute_and_plot_bias_metrics.ipynb` - compute cached atmospheric bias, RMSE, spread, and CRPS maps for DA analysis periods (`util/bias_metrics.py`).

The bias workflows are separated by period and component: `analysis_atm_bias/01` and `analysis_lnd_init/01` (DA analysis periods), `fcst_atm_eval/04_compute_and_plot_bias_metrics` and `fcst_lnd_eval/01_compute_and_plot_bias_metrics` (forecast periods). Each reads, processes, caches, and plots independently; cached products are reused unless `force_compute = True`.

## `analysis_atm_eval/`

Atmospheric verification over the DA windows (workflow `analysis_atm_model_evaluation`).

1. `01_compute_and_plot_scalar_metrics.ipynb` - global (cos-latitude weighted) ensemble verification metrics and rank histograms per case (`util/model_evaluation.py`).
2. `02_compute_and_plot_map_metrics.ipynb` - maps of the same metrics (bias, RMSE, spread, CRPS, ...) per case, variable, and metric, from the same verification step as notebook 01.
3. `03_compute_and_plot_surface_energy_budget.ipynb` - member-level surface-energy-budget caches and regional ensemble summaries (`util/atm_surface_energy_budget.py`).
4. `04_compute_da_scorecard_metrics.ipynb` - score variables against references at every verification time of the DA window and write the scorecard tables: S0 % RMSE change of DART10/20/40 vs CTRL10, DART40 S0 vs S1 normalised RMSE, and the update impact (`util/da_scorecard.py`).
5. `05_plot_da_scorecards.ipynb` - scorecard heat maps from the notebook 04 tables; no model data are read.

## `analysis_lnd_init/`

Land state during the DA (analysis) periods. Implementation lives in `../util/`; notebooks are thin drivers.

1. `01_compute_and_plot_bias_metrics.ipynb` - cached land bias, RMSE, spread, and CRPS maps for the DA analysis periods (`util/bias_metrics.py`).
2. `02_soil_moisture_distribution.ipynb` - top-5 cm soil-moisture bias and spread vs ESA CCI at the end of the DA window; writes the processed snapshot used by `analysis_lnd_eval/03` (`util/initial_lnd_soil_moisture.py`).
3. `03_restart_processing.ipynb` - ELM restart column-to-gridcell aggregation and optional conservative regridding (`util/initial_lnd_restart_aggregation.py`, `util/initial_lnd_restart_regridding.py`).

## `analysis_lnd_eval/`

Land verification over the DA windows.

1. `01_land_forcing_scorecard.ipynb` - land-only DA scorecard on the 64 scorecard cycles: % RMSE change of DART10/20/40 vs CTRL10 for TS, TREFHT, net surface shortwave (FSNS), and atmospheric forcing (PRECT, FSDS, FLDS) (`util/da_scorecard.py`).
2. `02_soil_moisture_daily_skill.ipynb` - daily top-5 cm soil-moisture anomaly correlation and ubRMSE of DART40-S0/S1 and the CTRF10-S0/S1 free-run (no-DA) control against ESA CCI over the scorecard windows (`util/lnd_sm_daily_skill.py`).
3. `03_plot_atm_da_land_impact.ipynb` - spread ratio, mean shift, and error change of DART vs CTRL10 top-5 cm soil moisture at the end of the S0 window; reads the snapshot from `analysis_lnd_init/02` (`util/initial_lnd_da_impact.py`).
4. `04_surface_variable_distribution.ipynb` - PRECT/TREFHT ensemble bias, spread, and significance vs GPCP/ERA5 on selected January forecast dates (`util/initial_lnd_surface_variables.py`).

## `fcst_atm_eval/`

Atmospheric verification of the hindcasts. Every notebook loops over `cases` (S0: Jan-Feb 2012, S1: Jun-Jul 2012 by default) and can run on its own; the two 03 notebooks share caches.

1. `01_compute_and_plot_scorecard.ipynb` - heat maps of anomaly PCC, MSSS vs the climatology forecast (optionally with the mean bias removed), and fair-CRPS skill vs the climatological ensemble per biweekly lead window (four triangles per cell) for surface (PSL, TREFHT, TS, 10-m wind, PRECT, FLUT, surface fluxes), upper-air (U, V, T, Q, Z at 200/500/700/850/925 hPa), and land variables, CTRL/REAN/RHYB/DART40 in S0 and S1 in one figure (`full_list`: every variable; `sub_list`: key variables), against ERA5, GPM IMERG, NOAA OLR, and ESA CCI with a shared 2001-2017 climatology (`fcst_window_scorecard`; `util/forecast_window_scorecard.py`).
2. `02_compute_and_plot_ens_ts.ipynb` - daily performance (6-hourly member fields aggregated to 24-h lead bins, then daily ensemble-mean RMSE, finite-ensemble-corrected spread/RMSE, bias, and fair CRPS of PSL, TREFHT, PRECT, FLUT against ERA5, GPCP, and NOAA OLR, with a 10-member-subset fairness test; `util/forecast_daily_skill.py`) and initial shock (6-hourly tendency of the same variables; `util/forecast_ensemble_ts.py`) (`fcst_atm_ensemble_ts`).
3. `03_compute_and_plot_scalar_metrics.ipynb` - global ensemble verification metrics, summary table, and rank histograms (`fcst_atm_model_evaluation`; `util/model_evaluation.py`).
4. `03_compute_and_plot_map_metrics.ipynb` - bias, RMSE, spread, CRPS, and coverage maps from the same verification step (`fcst_atm_model_evaluation`; `util/model_evaluation.py`).
5. `04_compute_and_plot_bias_metrics.ipynb` - bias, RMSE, spread, and CRPS maps with bootstrap significance hatching (`fcst_atm_bias`; `util/bias_metrics.py`).
6. `05_compute_and_plot_surface_energy_budget.ipynb` - member-level surface-energy-budget terms and regional ensemble time series (`fcst_atm_model_evaluation/surface_energy_budget`; `util/atm_surface_energy_budget.py`).
7. `06_compute_and_plot_decay_timescales.ipynb` - shock-minus-baseline anomalies and exponential decay timescales (`fcst_atm_initial_shock`; `util/forecast_initial_shock.py`).

## `fcst_lnd_eval/`

Land verification of the hindcasts.

1. `01_compute_and_plot_bias_metrics.ipynb` - forecast-period land bias, RMSE, spread, and CRPS maps (`fcst_lnd_bias`; `util/bias_metrics.py`).
2. `01_compute_and_plot_ensemble_metrics.ipynb` - extended forecast land ensemble verification (`fcst_lnd_model_evaluation`; `util/model_evaluation.py`).
3. `02_plot_soil_point_timeseries.ipynb` - cached member spaghetti or mean ± spread of forecast soil moisture against ESA CCI at selected points (`util/initial_lnd_point_timeseries.py`).
4. `03_process_initial_condition_errors.ipynb` - top-10 cm soil-moisture bias, spread, and significance vs ESA CCI on the forecast start dates (January/June 2012) (`util/initial_lnd_file_collection.py`, `util/initial_lnd_soil_error.py`).
5. `04_plot_initial_condition_error_maps.ipynb` - 2x2 bias/spread maps of two experiments from notebook 03.

## `fcst_lac_eval/`

Land-atmosphere coupling in the hindcasts.

1. `01_compute_and_plot_lag_coupling.ipynb` - lagged correlation of land and atmosphere ensemble departures (SM5-LHFLX, SM5-PRECT, TS-LHFLX): significance maps and regional lag curves for S0/S1 hindcasts (`fcst_lac_feedback`; `util/lnd_atm_feedback.py`).
2. `02_compute_correlation_coupling.ipynb` - LHFLX-TREFHT squared-correlation coupling.
3. `03_compute_dirmeyer_tci.ipynb` - model and observational Dirmeyer TCI.
4. `04_plot_tci_differences.ipynb` - original model TCI comparison plots.
5. `05_plot_coupling_diagnostics.ipynb` - TCI/TCC differences and observational products.
6. `06_compute_and_plot_ensemble_cross_correlation.ipynb` - compute, cache, and plot ensemble atmosphere-land restart cross correlations on collocated grids or from one land point to all atmosphere columns.

## `fcst_atm_mjo/`

1. `01_hovmoller_phase_composites.ipynb` - configurable PRECT/FLUT Hovmöller diagrams, RMM phase space, and phase composites.
2. `02_rmm_diagnostics.ipynb` - RMM of every S0/S1 hindcast member and of the observations, all projected onto the observed WH04 EOFs of `hind_atm_mjo/03` (aligned with the BoM index; previous-120-day mean from the observations before each start date); ensemble-mean error, spread, amplitude and phase errors per lead day, and bivariate COR/RMSE per lead window (`fcst_atm_mjo`; `util/mjo_rmm_projection.py`).

## `fcst_s2s_pcc/`

1. `01_compute_regional_skill.ipynb` - compute and cache lead-dependent regional PCC/ACC and RMSE metrics for selected groups, runs, observations, and variables.
2. `02_compute_acc_maps.ipynb` - compute and cache horizontal ACC maps for configurable lead windows.
3. `03_plot_regional_skill.ipynb` - plot cached regional PCC/ACC and RMSE summaries without rereading raw forecasts.

## `fcst_s2s_tcc/`

1. `01_compute_window_metrics.ipynb` - compute and cache per-member and ensemble-mean TCC, RMSE, and bias maps by lead window for forecast groups or the Dec2011 DA analysis group.
2. `02_compute_regional_metrics.ipynb` - reduce cached window maps to weighted regional ensemble statistics.
3. `03_plot_window_maps.ipynb` - plot cached TCC, RMSE, or bias maps across experiments and lead windows.
4. `04_plot_regional_skill.ipynb` - plot cached regional TCC/RMSE ensemble summaries.

Both S2S workflows expose January/June forecast groups, observation-variable selections, regions, and metrics as notebook parameters. The TCC workflow also accepts the Dec2011 analysis group with the `da` run. Weekly, biweekly, 15-day, and monthly TCC caches are kept in separate subdirectories. Existing NetCDF products are reused unless `force_compute = True`.

## `hind_lead_eval/`

Data and methods, with the reasons for each choice (sampling, climatologies, bias treatments, MJO winds, limitations): [`hind_lead_eval/METHODS.md`](hind_lead_eval/METHODS.md).

Initialization-strategy hindcasts on Perlmutter (`INPUT_DATA_ROOT/F20TR_ne30pg2_r05_IcoswISC30E3r5_<CONFIG>_<YYYYMMDD>00/<ENxx>`): eight configurations, named in figures by their `<atmosphere>/<land>` initial states: CLIM_BASE (CLIM/CLIM, free-running climate state), ERA5CLIMFILL (ERA5/DATM, CAPT-like: ERA5 completed with CLIM_BASE fields + DATM-forced land), DA_ATM (DART/DATM), DA_LND_CLIMFILL (ERA5/DART), DA_COUPLED (DART/DART), the component swaps CLIMO_ATM (CLIM/DART) and CLIMO_LND (DART/CLIM), and the superseded HYB_BASE (ERA5inc/DATM, ERA5 without the radiative tracers, aerosols and chemistry). Each runs 20 members for 2 months from 4 starts per season, 00Z on 16, 21, 26, 31 Dec 2011 and May 2012 (lead day 1 = the start date; time conventions in `METHODS.md` section 1) (`EXPERIMENTS` in `configs/fcst_init_experiment_config.py`). Readers: `util/fcst_init_data.py`, which handles lead-day alignment, sampling (00Z states for pressure levels) and units as in the window scorecard, and reads ERA5, GPCP V3.3 daily (precipitation), NOAA OLR and ESA CCI references and their climatology, and the monthly climatology of the free-running E3SMv3 AMIP runs (`v3.LR.amip_0101`, `0151`) used for the forecast anomalies. The ERA5 1-degree archive is built independently of this repository by `/global/cfs/cdirs/e3sm/zhan391/data/ERA5/scripts/` (README there) (6-hourly files from the hourly 0.25-degree ERA5, and `1x1/daily`, their daily means: exact for fluxes, trapezoid rule over 00Z..00Z for states). Daily-mean fields are verified against `1x1/daily`, the 00Z pressure-level fields against `1x1/6hourly`. Scores: `util/fcst_init_skill.py`. Figures: `util/fcst_init_plotting.py`. The model time series must first be made with `post_process/submit_process_e3sm_post.sbatch`; zppy's own `ncclimo --split` files stop after 4 days. Each notebook only uses configuration-seasons whose members all report `regen_ts_<stream>.status` OK (`REQUIRE_ALL_MEMBERS`). Every notebook's parameter cell picks its experiments with `CONFIG_GROUP`, a group of `CONFIG_GROUPS` by science question: `tracer_init` (a, incomplete vs completed ERA5 state: CLIM_BASE, HYB_BASE, ERA5CLIMFILL, DA_ATM), `lnd_vs_atm` (b, {CLIM, DART} atmosphere x land: CLIM_BASE, CLIMO_LND, CLIMO_ATM, DA_COUPLED), `dart_vs_capt` (c, the default, {ERA5, DART} atmosphere x {DATM, DART} land + CLIM_BASE), `coupling_consistency` (d, matched vs mixed land-atmosphere states, every complete-IC configuration), `all`, or a list of configuration keys. `select_configs(CONFIG_GROUP, CASE_NAMES_OVERRIDE)` gives the {configuration key: raw case name} dictionary, the case of a start being `INPUT_DATA_ROOT/<case name>_<YYYYMMDD>00` (`CASE_NAMES_OVERRIDE` points a configuration to another case); `set_case_names` makes every reader use these names, and saved products record the case they were built from, so renaming a case recomputes them. `design_grid(group)` and `experiments_table(group)` lay a group out.

The notebooks follow one framework (`METHODS.md` sections 0-1): how two initialization strategies, ERA5 interpolated onto the model grid over a DATM-forced land (ERA5CLIMFILL, ERA5/DATM) and the EAM-DART atmosphere and land analyses (DA_COUPLED, DART/DART), differ in the coupled initial state (A), how the model adjusts it (B), how the difference drifts (C), propagates into the surface energy and water exchanges (D) and the land-atmosphere coupling (E), how much of it comes from the atmosphere, the land and their interaction (F), and what it means for two contrasting-season events (G). Supplementary notebooks (S) hold the general skill scores and the tracer-initialization check. The heat wave study (`hind_heatwave_2012/`) is the focused application: how atmospheric and land initialization influence the subseasonal prediction of the onset and early intensification of the June-July 2012 central U.S. heat wave (May starts only; its own README and METHODS).

Every attribution uses the same 2 x 2 factorial and terms: Y00 = ERA5CLIMFILL (ERA5/DATM), Y10 = DA_ATM (DART/DATM), Y01 = DA_LND_CLIMFILL (ERA5/DART), Y11 = DA_COUPLED (DART/DART); atmosphere A = Y10 - Y00, land L = Y01 - Y00, interaction I = Y11 - Y10 - Y01 + Y00, total Y11 - Y00 = A + L + I (roles `E00`, `E10`, `E01`, `E11` in the code; `LandAtmSettings.contrasts`, `InitBenefitSettings.contrasts`). I measures the non-additivity of the model response, not by itself better physical consistency. CLIM_BASE (CLIM/CLIM) is the no-information baseline; CLIMO_ATM (CLIM/DART) and CLIMO_LND (DART/CLIM) are additional references. The land state of the ERA5 strategy is a DATM-forced land run, not an interpolated reanalysis. What else differs between the four factorial runs (sea-ice reference case, trace constituents, build) is listed in `METHODS.md` section 1.

**A. Initial state**
1. `01_compute_and_plot_initial_state_consistency.ipynb` - the land and near-surface states on lead day 1 (soil water of the top 5 cm against ESA CCI, 10 cm and 1 m, storage, snow, soil and ground temperature, 2-m temperature and humidity, ground minus air temperature, day-1 surface fluxes and evaporative fraction against ERA5), soil-moisture and temperature profiles of the top 10 ELM layers, the day-1 member spread of each configuration, the initial imbalance (day 1 minus days 6-14 of the same run), and lead-window maps of the total, atmosphere (A), land (L) and interaction (I) contrasts.

**B. Early adjustment**
2. `02_compute_and_plot_early_adjustment.ipynb` - 6-hourly series of the first `early_days` (10) days: 2-m temperature and humidity, surface temperature, latent and sensible heat, net radiation, evaporative fraction, lifting condensation level, precipitation, low cloud, precipitable water; the total, A, L and I contrasts with their convergence time (back within `recovery_k` x member spread), daily drift against ERA5 in the first two weeks (bias, RMSE, drift rate), contrast maps of the first days, and the daily land state.

**C. Drift of the near-surface state and soil**
3. `03a_compute_and_plot_lead_skill.ipynb` - daily ensemble-mean RMSE, bias, spread, spread/RMSE, and fair CRPS by lead day (1-56), pooled over the starts of a season, for each region.
   `03b_compute_and_plot_land_skill_and_coupling.ipynb` - top-5-cm soil moisture vs ESA CCI and TSA vs ERA5 over land (lead-day and weekly, anomalies as in S1; differences from `BASELINE` ERA5CLIMFILL), and ensemble-based soil-moisture memory and SM-TSA/SM-LHFLX coupling per configuration.

**D. Surface energy and water exchanges**
4. `04_compute_and_plot_surface_energy_water_budget.ipynb` - land net radiation and its partition into sensible, latent and ground heat flux, evaporative fraction; precipitation, evapotranspiration and its partition into transpiration, soil and canopy evaporation, runoff, storage change and the water-budget residual (a closure check); the atmosphere-side fluxes against ERA5; partition bars by lead window, contrasts by lead day and lead-window maps. Needs the land budget stream (`ts_lnd_daily_budget_180x360_aave`, `regen_ts_lnd_daily_budget.status`).

**E. Land-atmosphere coupling**
5. `05_compute_and_plot_land_atm_coupling.ipynb` - ensemble coupling indices by lead week over the 80 member-starts of a season (weekly anomalies from each start's ensemble mean): terrestrial leg SM -> LH, atmospheric leg LH -> LCL, two-legged SM -> LCL (Dirmeyer 2011: sigma_x x slope), r, slope and sigma_x, SM -> EF, SM -> T2m, SM -> precipitation and soil-moisture memory; regional curves, maps per configuration and contrast maps.

**F. Attribution: atmosphere, land and their interaction**
6. `06a`-`06c` - atmospheric and land DART-initialization benefits for 2-m temperature over 30-60N land. A 2 x 2 of the atmosphere and land initial states, chosen by `CONFIG_GROUP` (`INIT_BENEFIT_DESIGNS` in `configs/hind_lead_eval_cases.py`): `dart_vs_capt` (question c, default) with ERA5CLIMFILL (Y00, CAPT-like) and DA_COUPLED (Y11, coupled DART) as the matched initializations and DA_ATM (Y10) and DA_LND_CLIMFILL (Y01) as the mixed ones; `lnd_vs_atm` (question b) with CLIM_BASE (Y00), CLIMO_LND (Y10), CLIMO_ATM (Y01) and DA_COUPLED (Y11). Each design's scores and figures go to `init_benefit/<design>/`. Benefits are the factorial terms of the pattern ACC S: atmosphere A = S10 - S00, land L = S01 - S00, interaction I = S11 - S10 - S01 + S00 and total S11 - S00 = A + L + I (until 2026-12-14 they were centred on DA_COUPLED, S11 - S01 = A + I and S11 - S10 = L + I; members exchangeable, not paired across experiments; `util/init_benefit.py`), with a paired bootstrap over starts and member indices. The CLIM land of CLIM_BASE and CLIMO_LND is one FREE_CLIM state shared by every member (no initial land spread). `06a_compute_and_plot_init_benefit_curves.ipynb` the three-panel figure on daily running means (schematic hypothesis, ERA5 verification, held-out-member verification); `06b_compute_and_plot_init_benefit_weekly.ipynb` weekly benefits with intervals and absolute skill; `06c_compute_and_plot_init_benefit_maps.ipynb` gridpoint-ACC benefit maps, weeks 3-4 (one figure per bias treatment: DJF, JJA and both seasons by atmosphere and land benefit).

**G. Contrasting-season case studies**
7. The 2012 central U.S. heat wave onset study (May 2012 starts only) has its own directory, [`hind_heatwave_2012/`](#hind_heatwave_2012) (formerly `07a`-`07i` here).
8. `08a`-`08d` - case study of the January 2012 Pacific Northwest storm (Dec 2011 starts): `08a` regional series (design and event definition); `08b` member storm metrics; `08c` event maps of precipitation and temperature anomaly; `08d` storm environment (IVT, Z500, PSL) (`util/winter_storm_case.py`).

**Supplementary**
- S1. `S1_compute_and_plot_s2s_weekly_skill.ipynb` - weekly S2S anomaly skill following the ESP-Lab `s2s_skill` protocol (weeks 1-8, ACC with a t-test, ΔACC vs `BASELINE`). Both climatologies are built the same way for every variable: calendar-month means over `CLIM_YEARS` (2001-2014), interpolated linearly between mid-month values to the verification days. Observed anomalies use the monthly means of the daily reference (ERA5 `1x1/daily`, GPCP V3.3 daily, NOAA OLR), so the climatology comes from the same product as the verifying days; forecast anomalies are computed two ways (`BIASES`): against the observed climatology (`"none"`: initialization drift and model mean bias count as error, the full-field forecast) and against the AMIP monthly climatology (`"amip"`: model mean bias removed, the S2S convention; 4 starts per season are too few for a hindcast climatology). Neither removes the drift; `s2s_bias_impact_*` shows their difference (the effect of the model mean bias on skill, negative while the forecast is still near the observed state, positive once it has drifted to the model climate). Both are all-hours means, so the 00Z anomalies of the pressure-level fields carry each system's 00Z departure from the daily mean (ERA5 RMS about 6 m Z500, 0.5 K T850). The leave-one-start-out drift removal (`"loo"`) is kept for comparison only, since its starts verify on overlapping days. Outputs: regional lead-time skill curves in the layout of ESP-Lab `2a_regional_acc_skill_ts` (area-mean gridpoint ACC and regional nRMSE by lead week; rows Dec, May and all starts, columns ACC and nRMSE), regional-index skill and series in the layout of `3a_sst_skill_ts` (ACC with filled markers where significant and nRMSE of the regional-mean anomaly; the index by start date at fixed lead windows, for `INDEX_REGIONS`), regional pattern ACC and MSSS, plus gridpoint ACC over the starts of the available seasons (8 when both are ready). ΔACC uses only the seasons that both the configuration and `BASELINE` have. Every variable and region is scored and saved; only the selection is plotted: a named setup of `PLOT_SETUPS` (`PLOT_SETUP`: bias treatments, seasons, figure types), `PLOT_VARIABLES` and `PLOT_REGIONS`.
   `S1b_compute_and_plot_s2s_leadtime_skill_maps.ipynb` - lead-time skill maps of two-week means (weeks 1-2, 3-4, 5-6, 7-8), the S2S analogue of the ESP-Lab `1a`/`1b` lead-time ACC and RMSE maps, from the weekly anomalies saved by S1: gridpoint ACC over the starts (stippled above the 95% critical value) and nRMSE = RMSE / climatology-forecast RMSE (below 1 beats climatology), Dec and May starts stacked in one figure (optionally both pooled), configurations in columns; differences from `BASELINE` (CLIM_BASE) and a regional summary (`s2s_window_summary.csv`).
- S2. `S2_compute_and_plot_mjo_rmm_skill.ipynb` - RMM projection of every member on the observed EOFs of `hind_atm_mjo/03` (previous-120-day mean taken from the observations), then bivariate COR/RMSE, spread, and amplitude error by lead pooled over starts, plus lead-window skill.
- S3. `S3_compute_and_plot_tracer_init_impact.ipynb` - tracer initialization and its impact (question a, `CONFIG_GROUP = "tracer_init"`): HYB_BASE (ERA5 without ozone, linoz gases, aerosols and chemistry) minus ERA5CLIMFILL (the same state completed with CLIM_BASE fields), followed from the ozone columns through clear-sky radiation and stratospheric temperature to the troposphere and the surface (`TRACER_CHAIN`), and set against the DART - ERA5 (`DA_ATM - ERA5CLIMFILL`) and ERA5 - free-running (`ERA5CLIMFILL - CLIM_BASE`) initialization signals. Regional series, contrasts by lead day with standard errors and the recovery day (back within k x member spread), a normalized tracer-to-surface recovery chain, zonal-mean latitude x lead and lead-window maps, and the skill change (bias, RMSE, spread/RMSE against ERA5/GPCP). Settings: `TracerInitSettings`; products: `util/tracer_init_workflow.py`; methods and figures: `util/tracer_init.py`.

Notebooks 01, 02, 04 and 05 share their settings (`LandAtmSettings`, `LAND_ATM_VARIABLES`, `LAND_ATM_REGIONS` in `configs/hind_lead_eval_cases.py`) and cached products (`data/hind_lead_eval/land_atm/`, `util/land_atm_workflow.py`; variables, statistics and figures in `util/land_atm.py`), with figures in `initial_state/`, `early_adjustment/`, `surface_budget/` and `coupling/`. The regions are the land and the warm-season hotspots of each start set (May starts: NH mid-latitudes, Great Plains, central U.S. (the heat wave box), Sahel, India, Europe; December starts: SH land, La Plata, southern Africa, Australia).

The case notebooks 01, 02, 04-06, 08 and S3 (and `hind_heatwave_2012/`) are split into small notebooks that each read the data they need, compute, save and plot, independently of each other. Their case definitions are dataclass defaults in `configs/hind_lead_eval_cases.py` (one per series, changed per notebook with `CASE_OVERRIDES`), and their shared products come from `util/land_atm_workflow.py`, `util/init_benefit_workflow.py`, `util/heatwave_workflow.py`, `util/winter_storm_workflow.py` and `util/tracer_init_workflow.py`. Every product is saved with the settings it was computed from and read back when they are unchanged (`util/hind_case_io.py`); `FORCE_COMPUTE` recomputes a notebook's results, and `FORCE_INPUTS` also re-reads the model output and observations.

## `hind_heatwave_2012/`

The 2012 central U.S. heat wave onset study: how atmospheric and land initialization influence the subseasonal prediction of the onset and early intensification of the June-July 2012 heat wave (35-45N, 105-85W land; daily maximum T2m, CTX90pct: 23 Jun-7 Jul; daily mean, CTM90, as the sensitivity: 27 Jun-7 Jul) in the May 2012 F20TR hindcasts. Question, hypotheses, experiment matrix, definitions, first results, figure plan and status: [`hind_heatwave_2012/METHODS.md`](hind_heatwave_2012/METHODS.md); experiments and attribution terms as `hind_lead_eval/METHODS.md` section 1. Settings `HeatwaveSettings` (`configs/hind_lead_eval_cases.py`), products `util/heatwave_workflow.py`, methods `util/heatwave_case.py`; outputs `data/` and `figure/hind_heatwave_2012/`.

1. `01_compute_and_plot_observed_event.ipynb` - observed event, thresholds and simulation coverage.
2. `02_compute_and_plot_init_qc.ipynb` - experiment QC.
3. `03_compute_and_plot_trajectories.ipynb` - start-resolved regional trajectories.
4. `04_compute_and_plot_onset.ipynb` - onset and early intensification (member events against the observed onset with a chance baseline, onset error, early false events, warming across the onset, daily exceedance probability).
5. `05_compute_and_plot_event_metrics.ipynb` - fixed-event-window metrics and maps.
6. `06_compute_and_plot_event_probability.ipynb` - event probability and Brier score.
7. `07_compute_and_plot_lead_windows.ipynb` - S2S lead-window scores.
8. `08_compute_and_plot_contrasts.ipynb` - ensemble contrasts.
9. `09_compute_and_plot_threshold_sensitivity.ipynb` - sensitivity of the event definition.

10-12, 14 and 15 (early verification, land pathway, onset fidelity, circulation on the observed dates, the coupled-model onset sensitivity applied to 2012): see [`hind_heatwave_2012/README.md`](hind_heatwave_2012/README.md).

## `s2s_heatwave_history/`

Background for the 2012 heat wave study: heat wave onset over the central U.S. in the 1980-2018 May-1 fully coupled E3SMv3 S2S hindcasts (WCYCL20TR; E3SM-Reanalysis = BruteForce and E3SM-FOSIRL = JRA55_FOSIRL, 39 years x 10 members) against ERA5 and ERA5-Land. Same atmosphere and land model configuration as the F20TR hindcasts, interactive ocean and sea ice instead of prescribed SST: onset representation is background, skill and drift are not transferred. Data, methods and results: [`s2s_heatwave_history/METHODS.md`](s2s_heatwave_history/METHODS.md). Settings `HeatwaveHistorySettings` (`configs/hind_lead_eval_cases.py`), methods and products `util/heatwave_history.py`; outputs `data/` and `figure/s2s_heatwave_history/`.

One diagnostic and one message per notebook; 00 reads the hindcasts once and caches the series, the others reuse the cache. From a 1 May start June-July is a 1-3-month lead, so the forecast target is the season's heat wave statistics (HWF, HWN) from the ensemble distribution; onset dates are composite anchors, verified only against chance. Heat waves are defined on daily maximum T2m (CTX90pct, Perkins and Alexander 2013); the daily mean (CTM90) is the sensitivity test, as in `hind_heatwave_2012`. Notebooks are numbered by part and share the event definitions and the leave-one-year-out reference: shared reference and method (00-01); Part 1, representation and seasonal prediction (10-14); Part 2, onset and physical development over all events: A conditional onset representation (20-23), B observed-onset forecast assessment (24), C onset response and member diagnosis (25-26); Part 3, the 2012 case (30-32). Local (grid-point) heat waves (12) add spatial extent; the regional-mean events stay the primary set and a cell's local onset is not the regional onset.

Shared:

- `00_compute_and_plot_reference_and_drift.ipynb` - lead-dependent reference and drift (leave one year out) and its compatibility with the AMIP bias of the 2012 study: the May-1 drift does not transfer.
- `01_compute_and_plot_method_and_target.ipynb` - the method and the verification target: the detection step by step, the ERA5 catalogue (2012, 1980, 2011 first), the threshold reference (own-climate against ERA5's percentile on raw model temperature) and criteria sensitivity (2012 first under every rule change, year-ranking Spearman r 0.76-0.93), ending in the decision used by 10-32: CTX90 on own-climate, leave-one-year-out thresholds.

Part 1, heat-wave representation and seasonal prediction:

- `10_compute_and_plot_heatwave_aspects.ipynb`, `11_compute_and_plot_event_temperature.ipynb`, `12_compute_and_plot_local_heatwaves.ipynb` - event representation, grouped by topic with one cached table and figure per metric: the five heat wave aspects (HWN, HWF, HWD realistic, HWM and HWA, anomalies against each dataset's own climatology, 22-25 % larger; 10 also builds the event table), event metrics (duration, event-mean and peak anomaly about 24 % too warm, cumulative exceedance, onset warming +14-16 %), local heat waves and central-U.S. coverage (local HWN / HWF realistic, coverage peaks larger).
- `13_compute_and_plot_coupling_representation.ipynb` - June-July land-atmosphere coupling (EF-T and TCI) on the 1-degree CONUS cells for ERA5 and every member: TCI too strong almost everywhere, EF-T too weak in the humid East, beyond the member spread (model physics, not initialization).
- `14_compute_and_plot_seasonal_skill.ipynb` - seasonal HWF / HWN skill (HWF ACC 0.27 / 0.11, upper-tercile ROC 0.62 / 0.52, CRPSS about 0), then skill across aggregation levels (weekly and June-July hot days, heat wave days, mean anomaly) and per-cell skill by climate region and coupling tercile: weak June-July information, highest in the West and Southwest and where the model's own coupling is strong; per grid point local HWF / HWN skill is similar and the seasonal maximum coverage is not predicted.

Part 2, onset and physical development (all events):

- `20_compute_and_plot_onset_evolution.ipynb`, `21_compute_and_plot_preonset_land.ipynb`, `22_compute_and_plot_ridge.ipynb`, `23_compute_and_plot_phase_fluxes.ipynb` - conditional onset representation on each series' own onsets: the onset-aligned evolution (heat-wave area, local onsets and composites around the regional onset), the pre-onset land state (0-10 cm and the 0-100 cm root-zone proxy), the ridge (box excess about a third in the wave, half a CONUS-wide rise), and the onset calendar and phase fluxes.
- `24_compute_and_plot_onset_timing.ipynb` - probability skill (BSS, ROC) and matched - chance per observed event, and the observed-onset assessment (observed onsets as anchors, every member matched / mistimed / no event against a calendar chance): no timing information at 1-3-month leads; missing events outnumber mistimed ones.
- `25_compute_and_plot_onset_sensitivity.ipynb` - the model's onset sensitivity to the ridge and the pre-onset EF on fixed windows: the bridge applied in `hind_heatwave_2012/15`.
- `26_compute_and_plot_event_member_diagnosis.ipynb` - the member diagnosis of 31 applied to every observed event 1980-2018, with a selection control: timing at chance in general, 2012 stands out in circulation (no member with 75 % of a top-decile eddy ridge), the ERA5 residual beyond ridge and EF is mostly selection and does not grow with pre-onset dryness.

Part 3, the 2012 case:

- `30_compute_and_plot_2012_placement.ipynb` - 2012 in its seasonal forecast (E3SM-Reanalysis ranked it first, ensemble-mean HWF 9.9 days, but ERA5's 33 days exceeded every member), among the observed events and their forecasts, and the implication table: a typical forecast miss of an observed event extreme in land preconditioning.
- `31_compute_and_plot_2012_member_diagnosis.ipynb` - the 2012 onset member by member on the observed date (timing, circulation, land, three alignments against a chance baseline, the regression without 2012): mostly the wrong circulation, no member with the land drying.
- `32_compute_and_plot_2012_circulation_and_land.ipynb` - the 2012 circulation maps and member classes, root-zone soil water and the surface energy budget, 31's regression with root-zone soil water and FSDS: ridges misplaced or mistimed and never anchored; the land initial state missed the observed root-zone deficit; with it and the sunshine ERA5 2012 fits the model's statistics (statistical association, not causal land sensitivity); locally 2012 is ERA5's most extensive heat-wave season and the E3SM-Reanalysis members' too, at a third of the amplitude.

## `heatwave_paper/`

The redesigned paper has eight main figures, one notebook each: `fig1_experiment_design`, `fig2_realism_skill`, `fig3_circulation_persistence`, `fig4_dart_effect_by_phase`, `fig5_start_date`, `fig6_nudging`, `fig7_heat_against_ridge`, `fig8_processes`. They read the saved results of `s2s_heatwave_history` and `hind_heatwave_2012` and share `util/heatwave_paper.py`; `figS_supplementary_checks` tests their open points (land, all events, climatology, 1980 and 2011; `util/heatwave_paper_checks.py`), and `figS_trigger_members` asks whether the ridge starts or strengthens the heat and where the June 2012 starts lose it (`util/heatwave_paper_trigger.py`). `sample_figure/slide_figures` draws simplified versions for slides (`util/heatwave_paper_slides.py`). Questions, settings and answers are in [`heatwave_paper/STORYLINE.md`](heatwave_paper/STORYLINE.md).

The earlier 14-figure draft: figures of the heat-wave paper that are not single products of one analysis notebook: `01_plot_paper_figures.ipynb` draws Figure 1, the storyline graphic (`util/heatwave_storyline.py`), and composes Figures 4 (s2s 23, 13), 5 (s2s 34), 6 (s2s 14, 24), 7 (hind 01, s2s 30), 8 (s2s 32), 11 (hind 04) and 12 (hind 16, 14, 18) from the cached products with `heatwave_history.compose_figure`; nothing is recomputed. [`heatwave_paper/PAPER_MAP.md`](heatwave_paper/PAPER_MAP.md) lists the notebook behind every section and figure of the paper. Outputs `figure/heatwave_paper/`.

## `hind_ic_test/`

Data, methods and results: [`hind_ic_test/METHODS.md`](hind_ic_test/METHODS.md).

Single-member test hindcasts started 16 Dec 2011 00Z that address the ERA5 initial-condition issues of the `hind_lead_eval` hindcasts: ERA5 atmosphere states completed with DART-mean or CLIM_BASE fields (the bare ERA5 file lacks the radiative tracers, ozone, aerosols and hydrometeor numbers), and DA_COUPLED EN40 with its atmosphere or land replaced by the CLIM_BASE state. Each test is compared with the production members that share its other initial states (the ERA5 + CLIM_BASE fill was then adopted in production: ERA5CLIMFILL, DA_LND_CLIMFILL). The tests are read from `TEST_DATA_ROOT` (scratch), the production members from `INPUT_DATA_ROOT`, the initial files from `IC_ROOT`; their time series must first be made with `post_process/submit_process_e3sm_post.sbatch`. Runs and comparisons (A - B): `configs/hind_ic_test_runs.py`; readers and metrics: `util/hind_ic_test_eval.py`. A single-member difference is judged against sqrt(2) x the spread of the 20 DA_COUPLED members of the same start.

1. `01_compute_and_plot_initial_state_completeness.ipynb` - fields, global means and zonal profiles of every atmosphere initial file, and a check that the completed files keep the ERA5 fields unchanged.
2. `02_compute_and_plot_drift_and_bias.ipynb` - daily regional bias against ERA5 (lead days 1-56) with the DA_COUPLED ensemble range, and lead-window means of each comparison with their ratio to the noise scale; section 7 scores a test member against the whole ensemble of another configuration (by default ERA5_CLIMFILL against DA_COUPLED: z score and rank among the members).
3. `03_compute_and_plot_lead_window_maps.ipynb` - maps of each comparison for days 1-3, 4-10, 11-28 and 29-56, stippled where |A - B| > 2 x noise.

## `hind_atm_mjo/`

MJO in the AMIP hindcasts (same diagnostics as `fcst_atm_mjo/`, for continuous runs; `util/mjo_hovmoller_coupling.py`, `util/mjo_rmm_projection.py`).

1. `01_compute_and_plot_hovmoller.ipynb` - 10S-10N Hovmöller diagrams of OLR and precipitation vs NOAA OLR (CDR) and GPCP V3.3, with pattern correlation and RMSE.
2. `02_compute_and_plot_convection_wind_coupling.ipynb` - 20-100 day band-passed OLR-U850 lag correlation over 60-150E and its minimum and lag.
3. `03_compute_and_plot_rmm_skill.ipynb` - observed WH04 EOFs of OLR/U850/U200 (1986-2017; previous-120-day mean removed), order and signs aligned with the BoM index, and their checks (exact self-projection, orthogonality, agreement with BoM); the EOF file is shared with `fcst_atm_mjo/02`. Then the projection of observations and experiments on those EOFs (each run's previous-120-day mean starts from the observations before 2012-01-01) and bivariate COR/RMSE (Rashid et al. 2011) in running windows and lead bins. Reads ERA5 U850/U200 from `ERA5/1x1/6hourly`.

## `hind_atm_eval/`

Stratosphere, extratropical modes, and tropical winds in the AMIP hindcasts.

1. `01_compute_and_plot_qbo.ipynb` - 5S-5N zonal-mean U and T time-height sections and amplitudes for every experiment, ERA5, and ERA-Interim (`util/qbo_diagnostics.py`). Wind: sections, differences, amplitudes, RMSE/PCC skill bars over both reanalyses with block-bootstrap CI, persistence, memory and onset timing (`util/qbo_plotting.py`). Temperature: anomalies, amplitudes, vertical coherence, and T′-wind-shear (thermal-wind) coupling; the paper figure `qbo_thermal_wind_consistency.png` splits each run's temperature error into the part balanced by its shear error and the unbalanced rest, by lead month and atmospheric initial state.
2. `02_compute_and_plot_ssw_diagnostics.ipynb` - monthly U(55-65N), polar-cap Z and T, biases and window RMSEs vs ERA5 and ERA-Interim (`util/ssw_diagnostics.py`); 2012-13 SSW bias and running RMSE, RMSE attribution by initial-state component, evolution, RMSE profiles (`util/ssw_plotting.py`); uses the QBO U sections of notebook 01.
3. `03_compute_and_plot_nao_index.ipynb` - NAO EOF base from NOAA-20C SLP (NDJFM, 1985-2014) and its check, then the daily NAO index of every experiment and ERA5 projected on it; 14-day lead-window means and correlations (`util/nao_index.py`).
4. `04_compute_and_plot_tropical_wind_skill.ipynb` - daily 20S-20N U850/U200 spatial ACC and RMSE vs ERA5 by lead day, window means with block-bootstrap CI (`util/tropical_wind_skill.py`).

Experiment set: every `hind_atm_*` parameter cell maps run keys to figure labels in `EXPERIMENTS_FULL`, all eight runs of the atmosphere x land factorial, and in `EXPERIMENTS_FCST`, the three runs whose initial states match the `fcst_atm_eval` forecasts and which carry their names (CTRL -> CTRL10-H0, ERA5OP -> REAN10-H0, DARTOP -> DART40-H0); the mixed runs are labelled `<atm>A-<lnd>L-H0` by the experiments their states come from (e.g. ERA5DL -> REANA-DARTL-H0); `EXPERIMENTS = EXPERIMENTS_FCST` by default. Files and tables keep the run keys; `util.hind_factorial.relabel_figure` applies the labels when a figure is saved. Per-source files (sections, indices, projections) are shared between the sets; the tables and figures of a subset go to a `fcst_aligned/` subdirectory of the data and figure directories. The factorial effects and scorecards, and the noise floor of the SSW RMSE attribution, need the full set and are skipped otherwise (the SSW attribution then shows only the bars whose two runs are present).

Every `hind_atm_*` notebook covers one metric in the same order: read input, derive, save (then reload every source from disk), scores or checks, plot. Saved diagnostics are reused: input fields are opened lazily, and only for sources whose output file is missing, unless `FORCE_COMPUTE = True` (a rebuilt NAO or RMM EOF file recomputes every index projected on it). The long training records behind the NAO and RMM EOF checks are read only when the EOFs are built or `RECHECK = True`. In the derive step the expensive reductions of all sources are computed in one Dask graph (`util.dask_helpers.compute_all`); `DASK_WORKERS` (default 8) caps the threads, which bounds memory on many-core login nodes; `USE_DISTRIBUTED = True` runs the graph on a local `dask.distributed` cluster of `DASK_WORKERS` processes instead, which read NetCDF files in parallel.

These notebooks replace the former `v3_dart_paper/` notebooks (`mjo_analysis`, `qbo_analysis`, `ssw_analysis`, `nao_analysis`, `tropicwind_analysis`), whose duplicated classes and `ExperimentUtil.py` copies are now the modules above.

## Running

Notebooks load repository modules from `WORK_DIR/diagnostic`, so they can be
opened from any directory; set `WORK_DIR` in the parameter cell to use another
checkout.
