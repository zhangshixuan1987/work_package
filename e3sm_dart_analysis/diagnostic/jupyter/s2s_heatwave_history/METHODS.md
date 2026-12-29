# `s2s_heatwave_history`: heat wave onset in the 1980-2018 May-1 coupled E3SMv3 S2S hindcasts

**Purpose: the first three steps of a four-step study** ([`../hind_heatwave_2012`](../hind_heatwave_2012/METHODS.md)
is step 4): characterize heat-wave representation, test prediction of observed-event onset, then diagnose which
conditions associated with the observed 2012 event were missing. The targeted DART initialization study asks
whether alternative initialization improves those conditions; it is a separate experiment, not a continuation of
the historical forecast-skill test.

## 0. Question, hypotheses and frozen definitions (2026-12-16)

**Question.** Can May-1 E3SMv3 hindcasts (1) represent central-US June-July heat-wave characteristics, (2) predict
the observed seasons' heat wave statistics (HWF, HWN; onset timing only against chance), and (3) explain the 2012 miss in terms of missing circulation or land conditions versus a
deficient temperature response to those conditions? The multi-year analysis establishes representation and the
limits of seasonal and onset prediction (01, 10-14, 20-26); 2012 is the physical diagnosis (30-32). Selection-controlled
comparisons (26) are part of the main argument: no residual is interpreted before them.

**Four-step storyline and evidence.**

| Step | Question | Evidence and conclusion |
|---|---|---|
| 0. Method and target | Can the event detection be trusted, and what is a May-1 forecast judged on? | 01: on ERA5 the detection ranks 2012 (33 heat-wave days), 1980 (23) and 2011 (14) first, and 2012 stays first under every change of percentile, duration and temperature (24-35 days; year-ranking Spearman r 0.76-0.93). At a 1-3-month lead the target is the season's HWF / HWN from the ensemble distribution; onset dates anchor composites and are verified only against chance. |
| 1. Heat-wave representation | Does E3SMv3 reproduce the clustering, persistence and severity of locally unusual heat, after accounting for its evolving climatological temperature distribution? | 00: daily-maximum T2m drifts warm with lead (+2.4 to +3.0 K by 27 June). 10-12, own-climate thresholds: HWN/HWF/HWD broadly as ERA5 (own percentiles constrain the exceedance frequency by construction); severity too high: HWM / HWA, anomalies against each dataset's own climatology, 22-25 % (+1.0 to +1.3 K) larger, peak event anomaly 23-25 % larger, accumulated exceedance above the threshold closer (1.26 / 1.09); CTM90 excess 16-19 %. The June-July land-atmosphere coupling is misrepresented beyond the member spread: the soil water-latent heat leg (TCI) too strong (CONUS 16 against 9.5 W m-2, most in the interior), the EF-T leg too weak in the humid East. Event generation is not evidence of onset prediction. |
| 2. Seasonal heat-wave prediction | Does realistic event generation translate into prediction of the observed seasons? | 14, 24: ensemble-mean HWF ACC 0.27 / 0.11 (E3SM-Reanalysis / E3SM-FOSIRL; detrended 0.23 / 0.03); E3SM-Reanalysis 0.03 without 2012, so its skill rests on 2012 (hind 17), upper-tercile ROC area 0.62 / 0.52, CRPSS about 0 (14); no onset-timing skill beyond chance (24), as expected at these leads; weekly hot-day skill is limited to June and June-July aggregate skill is weak, highest in the Southwest and West and, within regions, where the model's own TCI is strong (14). |
| 3. Physical diagnosis: 2012 | Which conditions associated with the observed 2012 event were missing? | 30-32: the E3SM-Reanalysis ensemble ranked 2012 as its most heat-wave-prone summer (ensemble-mean HWF 9.9 days, forecast rank 1.00) but ERA5's 33 days exceeded every member (largest 22; E3SM-FOSIRL 4.3 days, rank 0.63): right direction, missed magnitude, as in 1980 and 2011. The event was exceptional in observed dryness and peak intensity; the timing miss was typical. The forecasts lacked the observed ridge and dry land state; selection-controlled analysis finds no clear conditional temperature-response deficiency. |
| 4. Targeted DART initialization | Can alternative initialization improve conditions associated with onset? | Follow-on in [`hind_heatwave_2012`](../hind_heatwave_2012/METHODS.md): later-May prescribed-SST experiments modestly change land partitioning but do not recover the observed ridge. An exploratory same-date check puts DART-land root-zone means below all other-year values in both 1980-2018 S2S ELM source distributions at all four late-May starts; ERA5-Land 2012 is also below all other-year values in its own distribution. These separate system-specific distributions suggest a very dry DART state but do not confirm root-zone storage recovery or test historical skill in the coupled May-1 system. |

**Interpretation boundaries.** Event statistics do not validate mechanisms; forecast skill does not measure intrinsic
predictability; conditional relationships are not causal evidence of land-atmosphere coupling; and the targeted
DART experiments are not a controlled historical-skill comparison.

**Working hypotheses, tested, not assumed.** (H1, aggregation) forecast information may exist in June-July heat
activity without useful onset timing (14, 24). (H2, conditional representation) model events may develop plausibly
although observed dates are poorly forecast (10-12, 20-24). (H3, state vs response) the 2012 failure may reflect missing
precursor conditions more than an insufficient conditional temperature response (25-26, 31-32). (H4, selection) comparing
observed events with unconditioned members can inflate an apparent response deficiency (26).

| Item | Primary specification |
|---|---|
| System | fully coupled May-1 E3SMv3 hindcasts (WCYCL20TR), 1980-2018, E3SM-Reanalysis (BruteForce) and E3SM-FOSIRL x 10 members |
| Target | central-US (land of 35-45N, 105-85W) June-July extreme heat |
| Event | regional CTX90pct: at least 3 consecutive days with the regional daily maximum T2m above its threshold; onset 1 June-31 July |
| Forecast target | seasonal HWF (heat-wave days) and HWN (heat waves) per June-July season from the 10-member distribution (01, 14, 30); onset dates are composite anchors, verified only against chance (24) |
| Threshold | calendar-day 90th percentile of the raw regional temperature, pooled over a centred 15-day window (+-7 days) and, for the model, over members |
| Reference | source-specific, lead-dependent (a calendar day is a lead day: one start date), leave-one-year-out |
| Temperature sensitivity | CTM90 (daily mean), analysed separately (`CTM90/` outputs) |
| Uncertainty | resample whole start years with all their members and events (5-95 %) |
| Skill reference | leave-one-year-out climatology of the same calendar days and leads (frequency, mean or distribution of ERA5's other years) |
| Spatial construction | one regional series: the cos(latitude)-weighted land mean of the region; events are detected on this series, not per grid cell or as area coverage (grid-cell heat waves: 12) |
| Model reference sample | per source and calendar day (= lead day): the other 38 start years x 10 members x 15 window days (5700 values); leaving year Y out removes all 10 members of Y |
| Threshold reference | **own-climate** (decided in 01, 2026-12-20): each dataset's own percentile and climatology, the model's lead-dependent (drift removed). ERA5's percentile on raw model temperature (drift, climatological bias and variability differences combined) is compared only in 01 |
| Severity | HWM: mean over events of the event-mean anomaly; HWA: maximum daily anomaly in the event of highest mean; peak: per-event maximum anomaly (all K against the dataset's own climatology, not absolute temperatures); accumulated exceedance: sum of daily T - Q90 over the event (K day). A ratio of these is a ratio of anomalies or exceedances, not of temperatures |

* **Regional averaging.** Daily fields on the 1-degree grid (model output remapped `aave` to 180x360; ERA5 1x1),
  averaged with cos(latitude) weights over the region's land points (land fraction of `lnd_sea_mask`); the event is
  detected on this regional series, not grid point by grid point. Z500 indices: all points of the ridge box
  (35-50N, 110-80W) and of the CONUS map box.
* **Day boundaries.** UTC days. Model daily mean and maximum are over the model time steps of the UTC day
  (TREFHT, TREFHTMX); ERA5 daily maximum is the maximum of hourly mx2t over the UTC day (00-23 UTC), its daily mean
  the mean of the hourly values. Over the central US (UTC-6) the UTC day contains the whole afternoon, so the
  daily maximum is that of the local afternoon.
* **Thresholds on raw temperatures.** The percentile is taken on the raw regional temperature; anomalies (threshold
  minus climatology, series minus climatology) are used only to express it: "T - mu > Q90 - mu" is the same test as
  "T > Q90" with the same reference. Every dataset uses its own
  percentile and climatology (the model's drift removed); ERA5's percentile on raw model temperature appears only in
  the threshold-reference comparison of 01.
* **Published definition versus study adaptations.** Perkins and Alexander (2013) directly support the CTX90pct
  temperature, calendar-day 90th-percentile threshold, centred 15-day window and three-consecutive-day
  persistence rule. They calculate thresholds at each grid box; detecting events from a central-U.S. regional-mean
  series, using lead-dependent model references and leave-one-year-out estimation are adaptations for this study.
  CTM90 (daily mean) is a study-specific sensitivity, not a named Perkins-Alexander index. CTN90pct is another
  published definition, included here only as a sensitivity; EHF is not analyzed.
* **Cumulative threshold exceedance.** `accumulated_exceedance` is the sum of daily temperature-minus-threshold
  exceedances over an event, in K days. It is a useful study-specific event-selection and ranking measure, not
  HWM (magnitude).
* **Three linked parts (notebooks renumbered by part 2026-12-20).** Shared: reference and drift (00), method and
  verification target (01). *Part 1, representation and seasonal prediction* (10-14):
  HWF (heat-wave days of events with onset 1 June-31 July, counted within the season), HWN, the event metrics
  (11: duration, event-mean anomaly = mean of the daily T - climatology over event days, peak anomaly, cumulative
  threshold exceedance, each labeled separately), local heat waves and coverage (12), seasonal HWF / HWN
  verification against ERA5 with the leave-one-year-out climatology as reference (14). *Part 2, onset and physical
  development (isolated onsets)*: (A) conditional onset representation, each series aligned to its own onset (20-23);
  (B) observed-onset forecast assessment (24); (C) onset response and member diagnosis: the onset sensitivity (25)
  and every observed event member by member with selection controls (26). *Part 3, the 2012 case* (30-32): 2012
  in its seasonal forecast and among the observed events (30), its members one by one (31), its circulation and
  land state (32). Activity (HWF, HWN) and onset are different
  targets and are not interchanged.
* **Local (grid-point) heat waves** (`util/heatwave_local.py`, 12). The same CTX90pct rule applied to each 1-degree
  CONUS land cell's daily maximum T2m, with the cell's own threshold (ERA5: leave-one-year-out; model: lead-dependent,
  members pooled, leave-one-year-out), onset 1 June-31 July. Per cell and season: local HWN (events), HWF (event
  days), HWD (longest event; 0 without an event, as the regional HWD), mean duration, HWM, HWA and cumulative
  exceedance. *Coverage*: the cos(latitude)-weighted central-U.S. land fraction of cells in a local heat wave on a
  day (`COVERAGE_MAX`: its seasonal maximum). *Local onset*: a cell's first local onset; *local onset lag*: local
  onset minus the regional onset of a regional event, within +-`local_lag_window` (15) days. The cell mean of local
  HWN is the heat waves per cell, **not** the number of distinct region-wide events; neighbouring local onsets are
  not pooled as independent events; no event is defined by a coverage threshold (that would be a separate
  regional-expansion criterion, not approved). The regional-mean catalogue stays the primary event set and the
  regional onset the anchor of the circulation and land composites.
* **Onset sample and its robustness** (Part 2; `onset_sample`, `onset_robustness`). Day 0 is the regional onset. The
  main sample is the *isolated* onsets: no regional heat-wave day (a run of at least 3 days above the threshold, any
  onset date, May included) in the `onset_isolation_days` = 7 days before, so the pre-onset window is not the tail
  of an earlier event (ERA5 27 of 34, models 268 of 332 and 265 of 336). Variants (`onset_variant_events`): every
  onset; the event table with 1-day cool spells bridged (`onset_gap_merge` = 1); June and July onsets; events ending
  by 31 July. A model-minus-ERA5 verdict is *robust* when a variant gives the same one (interval excluding no
  difference with the same sign, or including it). CTM90 is the definition sensitivity.
* **Onset-aligned spatial evolution** (20; `heatwave_local.onset_evolution`). The local heat waves above, followed
  from 20 days before to 10 days after each regional onset; no new tracking. *Overlap rule*: a cell's local heat
  wave is linked to a regional event when it covers at least one event day; its *lag* is its onset minus the
  regional onset and its *participation* the share of event days in a local heat wave. Each day: central-U.S.
  coverage and onset coverage; over CONUS (cos-lat) the heat-wave area, its centre and its mean T anomaly (own
  climatology). Per event: the build-up (the run of coverage >= 0.10 containing the onset day: start, largest
  coverage and its day) and the area-weighted 10th and 50th percentiles of the linked lags over the central U.S.
* **Soil water layers** (21). 0-10 cm (surface soil water) and 0-100 cm, labeled a root-zone proxy (ERA5-Land
  layers 1-3 weighted to 100 cm; ELM `H2OSOI` levels to 100 cm), as anomaly (kg m-2) and as leave-one-year-out
  percentile of the same calendar days; the full sample (every event with data) and the common sample (years with
  data in all sources: E3SM-FOSIRL misses 9) are both shown. Gaps are not interpolated.
* **Observed-onset forecast assessment** (Part 2B, 24). Each observed (ERA5) onset is a fixed anchor and every
  member of its year is kept: *matched* if a member onset is within +-W days, *mistimed* if it has an onset in 1
  June-31 July elsewhere, *no event* otherwise; P = matched fraction. Windows W = 3, 7 (primary) and 14 days. Chance
  (primary): the fraction of the same source's member seasons of the other years with an onset in the same
  calendar window, so it follows the seasonal cycle of onsets and is out of sample. Secondary pair: event overlap
  (+-`onset_tolerance_days`) against the sliding chance of section 2; each matching is compared only with its own
  chance. Intervals resample years. Process comparisons of matched members (31, 26) are conditional diagnostics,
  not the performance of the full ensemble.
* **Missing data.** Members with no temperature output are dropped (none in 1980-2018); E3SM-FOSIRL has no daily soil
  water in 1980, 1982, 1983, 2004-2009 (the runs' `elm.h1` stream carries 9 variables): soil-water metrics use the
  remaining years, EF (from the atmosphere fluxes) is complete. ERA5-Land soil water for every year.
* **Censoring.** Runs end on 31 July (lead 92): an event still running then is truncated and flagged `censored`;
  onsets before 1 June are not counted (the event must start in the window); windows reaching past 31 July are
  shortened (the last onsets have fewer onset-phase days).
* **Two 2012 anchors, two questions.** *Detected onset* (23 June for CTX90, 27 June for CTM90): the start of the
  observed event, used where the question is about the event as detected (31: timing, warming across the onset,
  member diagnosis; 26: each event on its own onset). *Fixed circulation / intensification window* (27 Jun-4 Jul
  and the week before, `bridge_target`, `diag_event`): the same calendar window for every definition, used where
  the question is about the circulation and land state during the observed intensification (25's 2012 window, 32)
  so that the result does not move with the definition. 25 also fits a window at the detected onset
  (`bridge_event_onset`, "2012 onset window"), whose coefficients `hind_heatwave_2012` 15 applies, because every
  hind window follows the observed event of the definition. Each figure and table states which anchor it uses.
* **Percentiles of 2012.** Always the fraction of the comparison set below the 2012 value (ties count half), with
  the set and its size stated (e.g. the 34 CTX90 events; the 30 with a positive ERA5 eddy ridge). Two sets
  appear and give different numbers for the same quantity. *30* ranks the main 2012 event among the events of the
  other years (31 = 30 + 1; daily mean 29), so 2012's own secondary events do not compete with it. *26* reads it
  against the isolated onsets (27 of 34; daily mean 26 of 31), of which 2012's main event is not one (it follows a
  17-20 June event by two days; with the daily mean an 18-20 June event by six). Example: 2012 pre-onset EF is rank
  2 of 31 (percentile 0.03) in 30 and the 7th percentile of the 27 isolated onsets in 26. The 87th percentile of
  2012's matched - chance in 26 is the share of the 27 isolated onsets with a smaller value (ties half). For dry-land terms a low percentile is extreme; 30's `rank` counts from the extreme end.

**Intended conclusion, to be tested and not to be overstated.** E3SMv3 generates recognizable, somewhat excessive
heat-wave transitions; from 1 May the ensemble carries weak seasonal heat-wave (HWF / HWN) information and no onset
timing information. In 2012 it pointed in the right direction (E3SM-Reanalysis) but missed the magnitude; the forecasts
lacked the observed circulation development and dry land state; after controlling for selection there is no clear
evidence that an insufficient conditional temperature response to dryness is the principal failure. This analysis
does not establish causal land sensitivity. The targeted initialization follow-on is in
[`hind_heatwave_2012`](../hind_heatwave_2012/METHODS.md), whose different system and lead time mean its results
should be read as experimental context, not as a transfer of skill or drift.

**A different system from the 2012 hindcasts.** These are fully coupled WCYCL20TR hindcasts (interactive ocean and
sea ice, one start on 1 May, BruteForce / E3SM-FOSIRL initial states, 10 members); the 2012 study uses F20TR hindcasts
(atmosphere and land with prescribed SST and sea ice, May 16-31 starts, 20 members). The atmosphere and land
components are the same (EAM / ELM v3), so:

* **transfers, as background**: the model's ability to produce realistic onsets and their land and ridge
  preconditioning (a property of the atmosphere-land model), and the observed-event climatology (where 2012 ranks
  among 1980-2018 events);
* **does not transfer**: forecast skill, timing and drift (they depend on the coupled ocean, the initial states and
  the start date); the May-1 climatology and thresholds are not used for the 2012 F20TR hindcasts.

**Configuration check (2026-12-15; run namelists and history-file metadata of BruteForce 2012-05-01 EN00 and
F20TR CLIM_BASE 2012-05-16 EN01).** Same: EAM v3 (`EAM%CMIP6`: 80 layers, P3, ZM, CLUBB, chemUCI/Linozv3/MAM5) and
ELM (`ELM%CNPRDCTCBCTOP`), every physics and tuning entry of `atm_in` and `lnd_in`, the ne30pg2_r05 grid, the
topography file, transient PFTs from the same land-use timeseries, no crop model. Different: the ocean and sea ice
(compset `20TRSOI` with MPAS-Ocean and MPAS-Seaice vs `20TR` with DOCN and prescribed sea ice); `ieflx_opt` 3 vs 0
(the coupled energy-flux correction to the ocean); the base ELM surface dataset (simyr1850 vs simyr2010; the PFT
fractions come from the shared transient land-use timeseries in both); the build (E3SM maint-3.0 34bd782d18,
16 Jun 2026, vs 1eda4d4dca, whose source tree is no longer on disk, so a code diff was not possible); and the
initial states.

Notebooks: `00_compute_and_plot_reference_and_drift.ipynb` (reference and compatibility), `01_compute_and_plot_method_and_target.ipynb` (method, verification target and criteria sensitivity), Part 1: `10`-`12` (the five aspects 10, event metrics 11, local heat waves and coverage 12; one section, cached table and figure per metric), `13_compute_and_plot_coupling_representation.ipynb` (land-atmosphere coupling), `14_compute_and_plot_seasonal_skill.ipynb` (seasonal HWF / HWN skill, skill across aggregation levels and where it is); Part 2: `20`-`23` (onset-aligned evolution 20, pre-onset land state 21, the ridge 22, onset calendar and phase fluxes 23), `24_compute_and_plot_onset_timing.ipynb` (onset timing), all for sections 1-2; `25_compute_and_plot_onset_sensitivity.ipynb` (section 3, the bridge to the 2012 study); `26_compute_and_plot_event_member_diagnosis.ipynb` (section 4, generality and selection controls); Part 3: `30_compute_and_plot_2012_placement.ipynb` (2012 in its seasonal forecast, placement and implication; sections 1-2); `31_compute_and_plot_2012_member_diagnosis.ipynb` (section 5, the 2012 onset member by member); `32_compute_and_plot_2012_circulation_and_land.ipynb` (section 6, the 2012 circulation and land state). Settings `HeatwaveHistorySettings`
(`configs/hind_lead_eval_cases.py`), methods and products `util/heatwave_history.py`; outputs `data/` and
`figure/s2s_heatwave_history/`. Region, ridge box and event rules are those of the 2012 study.

## 1. Data and methods

* **Hindcasts**: the E3SMv3 S2S hindcasts (`HeatwaveHistorySettings`; fully coupled WCYCL20TR with interactive ocean
  and sea ice, ne30pg2/r05/IcoswISC30E3r5; the 2012 F20TR hindcasts instead prescribe SST and sea ice),
  two sources: E3SM-Reanalysis (BruteForce) and E3SM-FOSIRL (JRA55_FOSIRL); start 1 May 1980-2018, 10 members (EN00-EN09),
  daily output 1 May-31 July (lead 1-92; 2-year runs, only the first summer used). 390 integrations per source; E3SM-FOSIRL
  has no daily land output in 9 years (its land variables are NaN there). Root: notebook input `S2S_HINDCAST_ROOT`.
* **Observations**: ERA5 1-degree daily means (TREFHT, PRECT, LHFLX, SHFLX, Z500) and ERA5-Land soil water above
  10 cm (joint_v1, ELM layers, summed over 0-10 cm; model SOILWATER_10CM).
* **Series**: regional daily means over the land of 35-45N, 105-85W (Z500 over the ridge box 35-50N, 110-80W, all
  points), as in `hind_heatwave_2012`; EF = LHFLX / (LHFLX + SHFLX) of the regional means.
* **Reference (leave one year out)**: for scored year Y, the climatology and the 90th percentile of every calendar day
  (= lead day) come from the other 38 start years, pooled over +-7 days (and over members for the model). The model
  climatology minus ERA5's is the lead-dependent drift. The 2012 row is built without 2012. No detrending (the
  1980-2018 warming stays in both).
* **Threshold reference (detection; decided in 01)**: *own-climate* (`model` in the event table, used by 10-32):
  T_m - mu_m > Q90_m - mu_m, the hindcasts' own percentile and climatology, drift removed: heat unusual for the
  model's own evolving climate. Own percentiles fix the exceedance frequency near 10 % of days by construction, so
  the test is the clustering, persistence and severity of unusual heat, not the frequency of exceedance. *ERA5
  threshold* (`observed`, 01 only): raw model T2m above ERA5's percentile, T_m > Q90_ERA5: exceedance of observed
  heat levels, which combines the drift, the climatological bias and differences in variability and persistence.
  The event table keeps both; `HeatwaveHistory` products downstream of it select `PRIMARY_THRESHOLD` (their stamps
  carry `thr=model`), and only `threshold_choice` (01) reads both.
* **Heat wave definition** (`heatwave_definition`): the temperature behind the detection and every T2m metric.
  **Main: CTX90** (since 2026-12-15), the CTX90pct of Perkins and Alexander (2013): daily maximum T2m (model
  TREFHTMX; ERA5 the UTC-day maximum of the hourly mx2t, `ERA5/1x1/daily`) above its calendar-day 90th percentile,
  estimated over a centered 15-day window, on at least 3 consecutive days. Sensitivity: study-specific CTM90 (daily
  mean TREFHT, the study-specific daily-mean definition used before; outputs in `CTM90/`) and CTN90 (daily minimum, based on the published
  CTN90pct). Same window, percentile and minimum duration. Everything not computed from the event
  temperature (drift of other variables, the ridge, land and energy series) is the same for all definitions. The
  2012 F20TR study uses the same switch (`HeatwaveSettings.heatwave_definition`, main CTX90 since 2026-12-15), and
  its bridge (`hind_heatwave_2012` 15) reads the coefficients of its own definition
  (`util/heatwave_bridge.s2s_coefficients(output_root, definition)`).
* **Detection and diagnostic references** (`event_metrics`, `event_table`). The threshold only selects the event
  days. Every event diagnostic (T2m peak, onset-phase and pre-onset anomaly, warming across the onset, and all
  process anomalies) and every composite is against the series' own climatology; `accumulated_exceedance` is above
  the detection threshold. With the own-climate reference the `*_detect` columns equal the plain ones; they differ
  only for the ERA5-threshold rows used in 01.
* **Events**: at least 3 consecutive days above the threshold, onset 1 June-31 July. Metrics as in `hind_heatwave_2012` notebooks 04/11: event duration,
  peak, onset-phase anomaly (onset to peak), pre-onset anomaly (7 days), warming across the onset, cumulative
  threshold exceedance (K days); rain over the 30 days before, soil water over the 3 days before, EF, SHFLX and the
  ridge over the pre-onset week, the ridge over the onset phase. Process anomalies are against each one's own climatology.
* **Ridge indices** (as in the 2012 study): the *ridge-box* Z500 anomaly (35-50N, 110-80W), the *CONUS mean*
  (map box 24.5-50.5N, 125.5-65.5W) and the *eddy ridge* (box minus CONUS mean). The box index cannot separate a
  stronger wave from a domain-wide height rise (a column 1 K warmer between 1000 and 500 hPa is about 20 m
  thicker); the eddy ridge can.
* **Representation** (dates ignored): statistics of ERA5 events against member events; ratio (heat metrics) or
  difference (process anomalies) with the interval from the same resampled years. One cached table per metric
  (`EVENT_METRICS`, `HeatwaveHistory.event_metric`; `history_metric_<name>.csv`, 11, 12, 21, 22); every metric uses the same
  resampled years, so the values equal those of the combined `history_representation.csv` read by 30. Onset-aligned composites compare
  ERA5 and model events selected by the same threshold crossing (like with like).
* **Five heat-wave aspects** (`heatwave_aspects`, `aspect_summary`, `HeatwaveHistory.aspect`; since 2026-12-15) use the Perkins-Alexander
  labels with study-specific choices: HWN is events per season; HWF is the total participating event days; HWD is
  the duration of the longest event in that season; HWM is the equal-weight mean of each event's mean daily T2m
  anomaly; HWA is the peak daily anomaly in the event with the highest mean anomaly. The event-level mean duration
  (11) is a different metric from HWD. HWM and HWA are anomalies against each
  series' own climatology, not absolute temperatures; HWN, HWF and HWD average every season (zero if there is no
  event), while HWM and HWA average seasons with an event. Ratios to ERA5 use the same resampled years. The
  cumulative threshold exceedance (K days) used to rank the 2012 event is separate from HWM. Products:
  `history_aspects.csv` (per season, 10), `history_aspect_<HWx>.csv` (10, one per aspect) and figures
  `history_aspects.pdf` (all five with the ratio to ERA5) and `history_aspect_years.pdf` (year by year).
* **Verification target** (01; since 2026-12-20): from a 1 May start June-July is a 1-3-month lead, beyond the
  memory of the initial atmosphere; what slow boundary forcing (soil moisture, SST, the seasonal circulation) can
  carry is a shift in the odds of a heat-wave-prone season, not the calendar dates of its events. The primary forecast
  quantities are therefore the season's HWF and HWN (onset 1 June-31 July, each event kept whole), verified from the
  ensemble distribution; onset dates are anchors for compositing (10-12, 20-23) and date matching is reported only as
  matched - chance (24).
* **Seasonal skill and rank** (`util/heatwave_method.py`: `seasonal_skill`, `seasonal_rank`; `HeatwaveHistory`
  methods of the same names, from `history_aspects.csv`): per source (own-climate threshold) and statistic, ACC and
  detrended ACC of the ensemble mean against ERA5, MSSS against ERA5's leave-one-year-out mean, CRPSS of the members
  against ERA5's other 38 summers, ROC area of the share of members above their upper tercile (2/3 quantile of the
  other summers) for ERA5 above its own; year-resampled 5-95 %. Per year: `forecast_rank` (share of the other years'
  ensemble means below), `era5_rank`, `obs_in_ensemble` (share of members below ERA5, ties half), `p_upper`, `p_any`.
  HWF here counts whole events with onset in the window; the activity `heat wave days, Jun-Jul` of 14 counts event
  days inside the window, so the two differ slightly. Products: `history_seasonal_skill.csv`,
  `history_seasonal_rank.csv`; figures `history_seasonal_HWF.png`, `history_seasonal_HWN.png` (14),
  `history_2012_seasonal_rank.pdf` (30).
* **Method checks and criteria sensitivity** (01; `detection_examples`, `criteria_seasons`, `criteria_summary`):
  the detection drawn step by step on ERA5 2012, 1980, 1988, 1995, 2006 and 2011 and on member 0 of each source in 2012
  (`history_method_detection.csv`; with both references for `history_method_thresholds.pdf`); seasonal HWN / HWF recomputed under one change at a time of the rules
  (`method_percentiles` 0.85 / 0.95, `method_min_days` 2 / 5, `method_definitions` CTM90 / CTN90; each with its own
  leave-one-year-out thresholds, own-climate for the sources; `history_method_criteria_seasons.csv`), and per rule
  ERA5's mean, year-ranking Spearman r with the main rule and 2012 rank, the model/ERA5 HWF ratio, the seasonal skill
  and 2012's place in the ensemble (`history_method_criteria.csv`). The main rule reproduces `history_aspects.csv`
  exactly. Figures `history_method_detection.pdf`, `history_method_thresholds.pdf`, `history_method_catalogue.pdf`,
  `history_method_criteria.pdf`, and, after McKinnon et al. (2016, Fig. 1), `history_method_target_year_maps.pdf`
  (Tmax anomaly of ERA5 and of each source's member mean on the peak day of each counted 2012 ERA5 event, outlined
  where ERA5 is above its own 90th percentile or at least 30 % of the members are above theirs;
  `history_method_event_maps.nc`, from the local reference of 12) and `history_method_year_distributions.pdf` (the
  daily June-July regional anomaly of every year, ERA5 and each source with members pooled). At the three largest
  2012 peaks 77-89 % of the central-U.S. area is above its local threshold; the E3SM-Reanalysis mean is +0.9 to
  +1.8 K there (17-22 % of members above threshold), E3SM-FOSIRL near normal. 2012 is the only ERA5 summer whose
  median June-July day (3.5 K) is above the mean threshold anomaly (3.3 K); E3SM-Reanalysis's 2012 median (1.5 K)
  ties its highest, E3SM-FOSIRL's ranks 7th. `history_method_year_hot_days.pdf` and `history_method_year_hwf.pdf`
  count, per year and member, the days above the own 90th percentile and the heat-wave days: ERA5's 2012 (36 and 33
  days) is above every member of both forecasts (E3SM-Reanalysis medians 11.5 and 9, second of 39 years;
  E3SM-FOSIRL 6.5 and 4, eleventh). `history_method_event_composites.pdf` and `history_method_hot_day_composites.pdf`
  composite each system on its own heat waves (peak day) and its own central-U.S. hot days, so no forecast is
  matched to an observed date: the model patterns correlate with ERA5's at r = 0.95-0.98 and cover the same area
  (central U.S. 62-65 % above the local threshold at an event peak, 50-51 % on a hot day), but are about 1 K
  (20-25 %) too strong (+6.0 to +6.2 K against +5.0 K at the peaks, +5.2 against +4.2 K on hot days).
* **Threshold reference** (01; `threshold_choice`, `history_method_threshold_choice.csv/.pdf`): the five aspects of
  every source on both references against ERA5's own, with the lead-dependent drift of daily-maximum T2m; the basis
  of the decision (own-climate) taken there.
* **Skill**: daily member fraction above the threshold and inside a heat wave; BSS against the leave-one-year-out
  climatological frequency, ROC area, by half-month window and for June-July; ACC of the window-mean ensemble-mean
  anomaly. Per observed event: matched (an event within +-7 days) minus the chance rate of the member series
  (`onset_metrics`, `hind_heatwave_2012` notebook 04), and the member warming at the observed onset (notebook 24).
* **Land-atmosphere coupling** (`util/heatwave_grid_skill.py`, notebook 13; since 2026-12-17, season 1 June-31
  July): on each 1-degree CONUS land cell (`map_box`, 817 cells), the same way for ERA5 / ERA5-Land and for each
  hindcast member (`180x360_aave` daily `LHFLX`, `SHFLX`, `SOILWATER_10CM`): EF-T = minus the correlation over
  1980-2018 of the detrended June-July mean evaporative fraction and the definition's temperature (EF undefined where
  SH + LH <= 10 W m-2), and the terrestrial coupling index TCI = cov(SM', LH') / sd(SM') of daily anomalies (0-10 cm
  soil water; W m-2; Dirmeyer 2011). ERA5 anomalies are from the calendar-day climatology, the model's from its
  lead-day climatology over years and members (drift is not coupling). Model maps and region values are member means
  with the member range; bias and pattern correlation against ERA5 per NOAA NCEI climate region. ERA5's latent heat is
  a reanalysis-model product and the soil layers differ in definition. Products: `history_grid_coupling.nc`,
  `history_grid_coupling_summary.csv`; figures `history_coupling_maps.png`, `history_coupling_regions.png`.
* **Gridded skill** (`util/heatwave_grid_skill.py`, notebook 14): the June-July hot days, heat wave days (3-day
  filter) and mean anomaly on each 1-degree CONUS land cell, each cell with its own leave-one-year-out climatology and
  calendar-day 90th percentile (own-climate for the members); ACC over 1980-2018 of the member-mean target
  against ERA5, raw and detrended. Cells are grouped by the nine NOAA NCEI climate regions (by state) and, within each
  region, into terciles of the coupling of notebook 13 on two bases: the observed coupling (ERA5, independent of the
  forecasts) and each source's own member-mean coupling (`_modelbasis`). Welch t-test of each tercile against the
  other two; neighbouring cells are spatially correlated, so the p-values are nominal. The per-cell correlation of ACC
  with coupling is reported over CONUS (between climates) and as its mean within regions. Products:
  `history_grid_skill.nc`, `history_grid_skill_cells.csv`, `history_grid_skill_summary.csv`,
  `history_grid_skill_coupling_correlation.csv`; figures `history_skill.png` (hot days, observed EF-T),
  `history_skill_<target>_<coupling>[_detrended][_modelbasis].png`, `history_skill_maps.png`.
* **Clustering**: members share the verifying year; every interval (5-95 %) resamples start years with all their
  members, never members as independent events.
* **2012 placement**: the observed 2012 event (largest cumulative threshold exceedance in K days from June against the 1980-2018
  threshold) ranked among all ERA5 events; the 2012 forecast (matched - chance, member warming) among the forecasts
  of the other observed events.
* **Implication** (`implication`): onset warming systematically too weak (model-threshold warming ratio, 95 % bound
  below 0.8) -> a common forecast-system / process deficiency; otherwise realistic warming but observed events poorly
  timed (matched - chance, 5 % bound at or below 0) -> predictability, atmospheric evolution and probability skill;
  otherwise represented in general but not in 2012 (2012 matched - chance below the 10th percentile of the other
  events) -> the 2012 circulation and land preconditioning. The table reports the evidence; the reading is ours.
* **Transfer of the reference**: the May-1 drift is compared with the AMIP bias (`model_climatology`) that `hind_heatwave_2012`
  notebooks 04-14 remove from the F20TR hindcasts (2001-2014 without 2012; the definition temperature, Tmax from the AMIP
  monthly `tasmax` for CTX90, and ridge-box Z500). Both studies take the same three AMIP members
  (`v3.LR.amip_0101`, `_0151`, `_0201`) and the same region, boxes, event rules and overlap years from one place
  (`HEATWAVE_*` in `configs/hind_lead_eval_cases.py`). Two forms: daily (AMIP - ERA5 as removed, monthly climatologies
  interpolated to the day) and like for like (May, June and July means of the drift and of AMIP - ERA5, from
  calendar-month means over the same years), so the gap measures drift, not a difference of construction. A different system (fully coupled, interactive
  ocean and sea ice, initialized 1 May) drifts differently, so the May-1 reference is not used for the May 16-31 F20TR starts unless the two agree.
* **Not done**: a May-1 reanalysis-atmosphere / DART-land experiment (no May-1 DART land state exists: the May
  cycling starts on 16 May); the May 16-31 factorial stays the controlled design.

## 2. Results

**Results (2026-12-15, 1980-2018, both sources; 5-95 % year-resampled intervals).** Daily maximum (CTX90); the
last column gives the daily mean (CTM90, E3SM-Reanalysis / E3SM-FOSIRL) where it differs.

| Aspect | ERA5 | E3SM-Reanalysis | E3SM-FOSIRL | Reading | CTM90 |
|---|---|---|---|---|---|
| events per June-July season | 0.87 | 0.85 | 0.86 | realistic frequency | ERA5 0.80; 0.85 / 0.85 |
| mean event duration (days) | 5.2 | 4.8 (ratio 0.92, 0.78-1.11) | 4.6 (0.88, 0.74-1.06) | realistic | ERA5 4.8; 5.0 / 4.8 |
| warming across the onset (K, median) | 3.14 | 3.63 (ratio 1.16, 1.04-1.33) | 3.58 (1.14, 1.02-1.33) | **14-16 % too strong** | 2.83; 3.02 (1.07, 0.91-1.21) / 3.09 (1.09, 0.92-1.23): realistic |
| onset-phase / peak anomaly (K, median) | 4.27 / 4.83 | 5.29 / 6.03 | 5.30 / 5.91 | 22-25 % too strong | 3.84 / 4.46; 15-20 % too strong |
| antecedent rain / pre-onset EF anomaly | -0.55 mm/day / -0.04 | -0.41 / -0.03 | -0.51 / -0.03 | same preconditioning as ERA5 | |
| pre-onset soil water anomaly (kg m-2, 0-10 cm) | -2.4 | -1.2 | -1.5 | about half of ERA5's drying | -2.7; -1.3 / -1.5 |
| ridge-box Z500 anomaly pre-onset / onset phase (m) | +17 / +38 | +24 / +53 | +22 / +52 | onset-phase box +15 / +14 m (significant) | +22 / +42; +25 / +59, +23 / +58 |
| eddy ridge pre-onset / onset phase (m) | +5 / +30 | +13 / +35 | +13 / +36 | wave close to ERA5 (onset phase +5 / +6 m, 1 to 12) | +11 / +34; +14 / +39, +13 / +37 (-4 to +10) |
| CONUS-mean Z500 pre-onset / onset phase (m) | +9 / +9 | +12 / +16 | +12 / +14 | **domain-wide rise +6-7 m**: about half of the box excess | +9 / +9; +14 / +17, +12 / +17 |
| composites (days -20 to +10) | | | | soil drying starts later (ERA5 -1.5 kg m-2 at day -20, model -0.3); model EF keeps falling through the event | ERA5 -1.3, model -0.4 |
| pre-onset EF (raw) | 0.72 | 0.63 | 0.63 | the coupled model is drier in absolute terms | 0.74; 0.63 / 0.63 |
| matched - chance, 34 observed events | | -0.04 (-0.07 to -0.01) | +0.01 (-0.01 to +0.05) | **no timing information** | 31 events; -0.05 / +0.02 |
| member warming at the observed onsets (K, median over events) | 3.1 | about 0 | +0.3 | observed onsets not forecast | about 0 / +0.2 |
| event-day BSS / ROC area, June-July (own-climate threshold) | | -0.03 / 0.57 | -0.05 / 0.55 | no probabilistic skill beyond climatology; 16-30 Jun ROC 0.69 (0.55-0.82) / 0.59 | -0.09 / 0.54, -0.10 / 0.53 |
| ACC of the June-July mean anomaly | | 0.35 (0.11-0.56) | 0.37 (0.14-0.56) | some seasonal-mean skill | 0.31 / 0.35 |

* **Land-atmosphere coupling** (13, June-July; ERA5 against E3SM-Reanalysis / E3SM-FOSIRL member mean): EF-T 0.62 against
  0.50 / 0.51 over CONUS (members 0.46-0.55; pattern r 0.49 / 0.52), too weak in the humid East (Ohio Valley 0.66
  against 0.31 / 0.33, Northeast 0.58 against 0.26 / 0.31, Southeast 0.80 against 0.48 / 0.51, Upper Midwest 0.34
  against 0.13 / 0.19), close in the South, Plains and Southwest. TCI 9.5 against 16.3 / 16.3 W m-2 (members
  15.6-16.7; pattern r 0.65 / 0.66), too strong almost everywhere (Plains 8.8 against 21.5, Southwest 15.6 against
  28.2, South 12.4 against 20.8, Upper Midwest 2.2 against 9.1), too weak only in the Southeast (7.8 against 4.9 /
  5.7). ERA5 lies outside the member range for TCI in nearly every region and for EF-T in the humid East and the two sources agree: a model-physics error, not an
  initial-state one.
* **Where the June-July skill is** (14, CTX90, own-climate threshold; E3SM-Reanalysis / E3SM-FOSIRL): per-cell hot-day ACC averages
  0.28 / 0.17 over CONUS (detrended 0.21 / 0.08), highest in the Southwest (region mean 0.54 / 0.52) and West (0.43 /
  0.40), lowest in the Upper Midwest, Ohio Valley, Northeast and Southeast (0.02-0.16). Across CONUS it follows TCI
  (cell r 0.55 / 0.43 with ERA5's, 0.61 / 0.44 with each source's own; detrended 0.39 / 0.22 and 0.47 / 0.21).
  Within regions, the observed coupling stratifies the raw skill (strongest EF-T tercile above the weakest in 8 / 7 of
  9 regions, median +0.09 / +0.06) but little of the detrended skill (TCI: 4 / 4 regions, median about 0), so much of
  it is the warming trend. The model's own TCI does better and survives detrending (6 / 6 regions, median +0.06 /
  +0.03; mean within-region r 0.17 / 0.20 against 0.02 / 0.11 for ERA5's TCI). This is an association: skill is
  higher where the model's own coupling, too strong in the interior (13), is strong. It does not show that the
  coupling produces the skill (both may follow the same land and SST conditions, and cells are not independent);
  that needs land-initialization or land-perturbation experiments. Heat wave days and the mean anomaly show the same
  pattern, weaker.
* **Adapted five aspects** (own-climate threshold, mean over seasons; ERA5 / E3SM-Reanalysis / E3SM-FOSIRL, ratio and 5-95 %): HWN
  0.87 / 0.85 / 0.86 (0.98-0.99, 0.71-1.48); HWF 4.5 / 4.1 / 3.9 days (0.87-0.90, 0.58-1.41); HWD 2.9 / 2.8 / 2.7
  days (0.91-0.96, 0.63-1.46); HWM 4.2 / 5.3 / 5.2 K (1.23-1.25, 1.16-1.31); HWA 5.2 / 6.4 / 6.3 K (1.22-1.25,
  1.13-1.34). The model's error is severity (anomalies against its own climatology, not temperatures), not
  number, frequency or duration. On ERA5's threshold (raw model, 01 only) HWN is 3.5-3.7 x, HWF 5.1-5.5 x and HWD
  4.3-4.7 x ERA5's, HWM half of it and HWA 0.96-0.98: exceedance of observed heat levels mixes the warm drift,
  climatological bias and variability differences, and the HWA agreement is consistent with compensating effects,
  not evidence of realistic peaks. On the own climatology with ERA5's threshold height (`obs_height`, 01 only; the
  construction `hind_heatwave_2012` has to use) HWN is 1.37-1.48 x, HWF 1.38-1.40 x and HWD 1.33-1.39 x ERA5's (HWM
  1.11, HWA 1.17): the model's wider upper tail alone inflates event counts by about 40 %, the bias the 2012 study's
  match and early-event rates carry (read against their chance rate; its notebook 09 uses the model height). 2012: ERA5 4 events, 33 heat
  wave days, longest 15 days, HWM 4.7 K, HWA 7.4 K; the 2012 members (own-climate threshold) 1.8 / 1.0 events and 9.9 /
  4.3 days (E3SM-Reanalysis / E3SM-FOSIRL). Daily mean (CTM90): HWN, HWF, HWD ratios 1.06-1.12 (intervals including 1), HWM
  and HWA 16-19 % too strong (1.07-1.27); 2012 ERA5 3 events, 24 days, longest 11.
* **Implication: the onset is represented (too strongly with the daily maximum), observed events are poorly timed**
  for both sources. With its own threshold the model has ERA5's frequency, duration, rain/EF preconditioning and
  a somewhat stronger eddy ridge; the warming across the onset is 14-16 % too strong for the daily maximum (1.07-1.09
  with intervals including 1 for the daily mean) and the onset-phase intensity 22-25 % (15-20 %) too strong. On the
  isolated onsets (Part 2) the onset-phase eddy ridge is +7 m stronger (intervals excluding 0) and the box (+14 m) and
  CONUS-mean (+3-4 m) excesses include 0; with every onset the box excess (+14-15 m) is half a CONUS-wide height rise
  (+6-7 m), consistent with a warmer, thicker column when onsets follow earlier events. With the daily mean the
  isolated onsets give the other split: box +16 m and CONUS mean +6-7 m with intervals excluding 0, eddy ridge
  +7-9 m with intervals including 0. Robust across definitions is a stronger onset-phase ridge (+7-16 m); how it
  divides between the wave and a domain-wide rise is not. Before
  onset the model soil dries later than ERA5's (most of it in the final week): model onsets lean on the atmosphere
  more than on weeks of land drying. It does not place the observed events at 1-3-month leads: matched - chance is
  zero, BSS below zero, members do not warm at the observed onsets. The implication rule of section 1 classifies both
  definitions as "realistic warming, observed events poorly timed" (its only intensity test is for warming that is too
  weak).
* **Role: supporting, not calibrating.** The May-1 hindcasts are a different system (fully coupled with interactive
  ocean and sea ice where the F20TR runs prescribe SST and sea ice; one start on
  1 May, BruteForce / E3SM-FOSIRL initial states, 10 members, a different drift) from the F20TR 2012 hindcasts of
  `hind_heatwave_2012`. They show that the model *family* can produce realistic onsets and that observed onsets are rarely placed
  at these leads, which makes weak timing in 2012 unsurprising; they do not set thresholds, references or expected
  skill for the 2012 experiments, and they do not show why the 2012 hindcasts miss the onset (`hind_heatwave_2012/METHODS.md` sections 4b and 5).
  The boundary conditions also differ in information: the F20TR runs are given the observed SST and sea ice of the
  forecast period (information about the target dates), while the coupled runs must predict them and can drift
  (the +2.4 to +3.0 K warm drift of daily maximum T2m by 27 June, below). Coupled skill is therefore not an upper or
  lower bound for the F20TR runs, and ocean-atmosphere feedbacks present here are absent from the F20TR runs.
* **Onset calendar and phases (23, 2026-12-16;** `history_calendar_matched.csv`, `history_phase_fluxes.pdf`). Member
  events reweighted to ERA5's onset calendar (10-day bins, weights p_ERA5 / p_source, recomputed in every resample)
  differ from the unweighted ones by less than their intervals (warming ratio by 0.02 [CTM90 0.01] at most): no
  difference above is a seasonal shift. EF realism is limited to the pre-onset anomaly (+0.01, interval including
  0). Absolute EF is 0.09-0.10 lower than ERA5's in the week before, the onset week and the week after (ERA5's fluxes
  are model products too). In the onset week the model's EF anomaly is -0.08 / -0.06 against ERA5's -0.01 and its
  latent heat anomaly -13 / -12 against +1 W m-2 (difference intervals exclude 0); the week after, the anomalies agree.
  Isolated onsets; with every onset the flux results are the same (ERA5 onset-week EF -0.03).
  The model's stronger onset warming comes with a stronger drop in evaporation.
  Daily mean (isolated onsets, 26 ERA5): the same (onset-week EF -0.08 / -0.05 against -0.00, calendar-matched).
* **2012 is not an exceptional forecast failure**: its forecast sits near the median of the other observed events
  (matched - chance percentile 0.47 E3SM-Reanalysis, 0.30 E3SM-FOSIRL). What is exceptional is **the observed event**
  (`history_2012_ranking.csv`). One population: the 31 ERA5 events with onset in June-July, i.e. the 30 events of
  the other 18 event years plus the main 2012 event (34 in all; 2012 has four). Rank 1 = most extreme in the heat
  wave direction. With the daily maximum it starts on 23 June and lasts to 7 July (15 days, rank 2 of 31). It has
  the highest peak (+7.4 K, rank 1) and the largest cumulative threshold exceedance (K days; rank 1), but only ordinary onset
  warming (rank 23).

  | 2012 among 31 events [daily mean: 29] | value | rank | percentile (share of other events below) |
  |---|---|---|---|
  | antecedent rain anomaly | -1.49 mm/day | 1 [1] | 0.00 |
  | root-zone soil water anomaly, week before | -58 kg/m2 | 1 [1] | 0.00 |
  | root-zone soil water, absolute | 242 kg/m2 (median 280) | 4 [3] | 0.10; driest of 39 years for that calendar week |
  | soil water 0-10 cm anomaly | -6.7 kg/m2 | 2 [2] | 0.03 |
  | EF anomaly / absolute, week before | -0.116 / 0.655 (median 0.730) | 2 [2] | 0.03 |
  | sensible heat anomaly, week before | +19.6 W/m2 | 2 [1] | 0.97 |
  | eddy ridge, week before / onset phase | +3.6 / +52 m | 17 / 3 [5 / 15] | 0.47 / 0.93 |
  | ridge box Z500, week before / onset phase | +5 / +44 m | 21 / 15 | 0.33 / 0.53 |
  | CONUS map-box mean Z500, onset phase | -8.8 m | 27 | 0.13 |

  The ridge is ordinary in the week before the onset and strong in the onset phase under low CONUS-wide heights:
  the wave built with the onset, over land preconditioned to an extreme. With the daily mean the event starts on
  27 June (11 days), when the eddy ridge is already in place (+28.5 m, rank 5 of 29, in 20-26 June): the
  definitions differ by four days of onset, and the ridge reading of "an early wave" belongs to the daily-mean
  onset date, not to the event.
* **Transfer of the reference: no.** In May the coupled drift is close to the AMIP bias that `hind_heatwave_2012`
  notebooks 04-14 remove (monthly means, E3SM-Reanalysis / E3SM-FOSIRL against AMIP: Tmax +0.1 / +0.3 against -0.2 K;
  Z500 +8 / +11 against +3 m), then outgrows it: Tmax +1.9 / +1.4 against +0.6 K in June and +4.3 / +4.1 against
  +2.7 K in July (27 June daily: +3.0 / +2.4 against +1.5 K; daily mean T2m +2.8 / +2.3 against +1.0 K); ridge-box
  Z500 +27 / +19 against +21 m in June and +56 / +52 against +39 m in July. The excess belongs to the coupled system
  (interactive ocean and sea ice) and its initialization; the F20TR runs (prescribed SST) should sit closer to the
  AMIP bias, but their own drift is not measured. The May-1 reference is used only within this directory. A third
  AMIP member changes the AMIP bias by at most 0.14 K and 0.6 m.
* **What cannot be matched.** The AMIP output has no daily Tmax or Z500, so it has no own 90th percentile: the 2012
  study keeps the observed threshold on AMIP-referenced anomalies, while the model's upper tail is wider (June-July
  threshold height 3.9-4.0 against 3.2 K). Its anomalies keep whatever F20TR drift exceeds the AMIP bias.
* **Symmetric reference test** (25 section 5c; `history_reference_test_*.csv`, `history_reference_test.png`). The
  2012 study's construction (AMIP climatology, ERA5 threshold; `none`: ERA5 climatology) applied to the coupled runs,
  whose drift D is known. *Drift by lead*: from week 1 the Tmax drift is at or above the AMIP bias B; at the 2012
  study's onset leads (weeks 4-7) the excess D - B is -0.2 to +0.6 K by week and source, by late June (2012 onset
  phase, lead 54-61) +1.3 / +1.0 K (D +2.8 / +2.5 against B +1.5 K) [daily mean, 27 Jun window: +2.2 / +2.1 K
  against B +1.2 K]. *Events*, all 39 years, against ERA5's (HWN / HWF ratio): own 0.94-0.98 / 0.90-0.91, ERA5 margin
  1.28-1.38 / 1.33-1.37, `amip` 1.85-1.96 / 2.0-2.2, `none` 2.75-2.79 / 4.0-4.2 [own 1.02-1.04 / 1.05-1.08, `amip`
  2.4-2.5 / 3.0-3.2, `none` 3.1 / 4.9-5.1]: the 2012 construction doubles the model's events and triples its
  heat-wave days, which is why the 2012 study reads its rates against the members' own chance rate. *2012 bridge 2 on
  the coupled members* (23 June window, pooled within a and b; ridge part -2.7 K, EF part -0.5 K on every
  reference): error -4.8 K own, -3.9 K `amip`, -2.4 K `none`; residual -1.7, -0.75, +0.7 K; ridge share 55, 69,
  111 % [daily mean, 27 June: -4.4 / -2.9 / -1.75 K; residual -1.85 / -0.4 / +0.8 K; ridge 51 / 76 / 127 %]. Over
  the other overlap years the mean error is +0.3 K own, +1.2 K `amip`, +2.6 K `none` [+0.8 / +2.2 / +3.3 K]. Reading:
  in the coupled runs the drift-free answer lies beyond the `amip` end of the 2012 study's bracket, and the
  `amip` reference leaves about 1 K of drift at late-June leads. At the 2012 study's onset leads the coupled runs
  already carry the full AMIP bias plus +0.28 K on average [+0.80 K]; applied there (`hind_heatwave_2012` 15
  section 5b) this supports its `amip` end and rules out its `none` end, under the assumption that the F20TR runs
  adjust at least as fast as the coupled ones (without the ocean part of the excess). That study has since replaced
  the assumption with a drift-free control (15 section 5c: E3SM-CLIM/CLIM starts from a branch of an AMIP member,
  so `amip` is exact for it; the runs from observed states are never colder than it): ridge 60-70 % [40 %],
  residual 1.0-1.5 K [2.1-2.5 K], `none` excluded, consistent with this test. Its synthesis (16, bridge 3) puts
  most of the Tmax residual in the shortwave the runs miss beyond the ridge (ERA5 +54 W/m2 against +5 to +10, both
  against interpolated monthly climatologies; ERA5 +44 against a daily one, CERES +38; -1.75 to -1.9 K [-0.7 to
  -0.9 K], -1.5 to -1.65 K [-0.3 to -0.5 K] with the observed anomaly from CERES). Results of this directory are unaffected (own reference).
* **Caveats**: 34 observed events (31 with the daily mean) in 39 years; E3SM-FOSIRL soil water missing in 9 years; no
  detrending.

### 2b. Part 1 and Part 2 additions (local heat waves, event metrics, soil layers, observed-onset assessment)

* **Event metrics (11).** Median event-mean anomaly 4.17 K (ERA5) against 5.16 / 5.17 K (ratio 1.24, 1.20-1.28);
  peak 4.83 against 6.03 / 5.91 K (1.23-1.25); cumulative exceedance 4.3 against 5.4 / 4.7 K day (ratio 1.26,
  1.03-1.72 / 1.09, 0.91-1.55).
* **Local heat waves (12; central-U.S. cos-lat means per cell and season).**

  | | HWN | HWF (d) | HWD (d) | mean duration (d) | HWM (K) | HWA (K) | exceedance (K d) |
  |---|---|---|---|---|---|---|---|
  | ERA5 | 0.78 | 3.60 | 2.31 | 4.51 | 5.78 | 7.24 | 15.0 |
  | E3SM-Reanalysis | 0.79 | 3.46 | 2.44 | 4.36 | 7.08 | 8.65 | 13.8 |
  | E3SM-FOSIRL | 0.78 | 3.37 | 2.32 | 4.29 | 7.12 | 8.72 | 14.3 |

  Occurrence is realistic per cell; the amplitude excess (+1.3 K) is that of the regional events. Seasonal maximum
  coverage: median 0.25 (ERA5) against 0.33 (models).
* **Local seasonal skill (14).** Cell-mean local HWF ACC 0.28 / 0.13 and HWN 0.26 / 0.25 (regional HWF 0.27 / 0.11,
  HWN 0.21 / 0.21); `COVERAGE_MAX` 0.07 / 0.10 with MSSS < 0: the season's largest heat-wave area is not predicted.
  Per-cell skill is highest in the Southwest and southern Plains (in part the warming trend).
* **Onset-aligned evolution (20; isolated onsets).** Coverage is 0.04-0.07 from day -7 to -2, 0.29 (ERA5) /
  0.31-0.32 (models) at onset and largest 1-2 days later (0.38 against 0.41-0.43). The build-up starts 1.0 / 1.3-1.4
  days before onset; the first 10 % of the linked area 1.7 / 1.5-1.6 days before; the median linked local onset falls
  on the regional onset. ERA5's heated area moves east from 101-102°W (days -5 to -2) to 99.3°W at onset and
  93-94°W at +3 to +5. The model's is at 96.7-97.0°W at onset (+2.3-2.6°, 5-95 % 0.4-4.5) and about 1 K warmer on
  every day. Linked local onsets go from west and north to east and south in all three. Robust in every variant
  except June onsets alone (track offset).
* **Soil layers (21; isolated onsets, pre-onset week, lags -7..-1, median).** ERA5-Land 0-100 cm -5.1 kg m-2 (37th
  percentile; 27 events in 18 years) against -3.5 / -4.3 (37th / 33rd); 0-10 cm -1.7 (32nd) against -0.7 / -1.0 (36th
  / 31st). Percentiles are comparable; the kg m-2 anomalies are about two-thirds (ELM's root zone varies less).
  Common sample: ERA5 -5.3 kg m-2. With every onset ERA5-Land is drier (-9.9 kg m-2, 34th): the onsets that follow an
  earlier event are the driest.
* **Observed-onset assessment (24).** At +-7 days P = 0.21 / 0.24 against a calendar chance of 0.18 / 0.19
  (P - chance +0.02 [-0.04, 0.08] / +0.06 [-0.00, 0.11]); mistimed 0.38 / 0.30, no event 0.42 / 0.46: misses
  dominate. Secondary pair -0.04 / +0.02. 2012: E3SM-Reanalysis 0.6 (23 June; chance 0.17) and 0.5 (16 July) at +-7 days
  but 0.2 / 0.1 at +-3; E3SM-FOSIRL 0.3 / 0.5 with 4 of 10 members without an event. One season, not skill.
* **2012 locally (32).** ERA5 20.9 local heat-wave days per central-U.S. cell (coverage up to 0.90), the most of 39
  years; E3SM-Reanalysis member mean 6.9 (0.7-13.0), also its most; E3SM-FOSIRL 3.7 (15th). No member-season of any year
  reaches 20.9.

## 3. The onset sensitivity: a bridge to the 2012 study (Part 2C, notebook 25)

**Purpose.** Link the two directories through a property of the shared atmosphere-land model rather than through
skill: how strongly the onset-phase temperature depends on the ridge and on the pre-onset land state. Estimated
here from many member-years; applied to the 2012 factorial in `../hind_heatwave_2012` notebook 15 (METHODS
section 5b there).

**Design.** Fixed calendar windows, no event selection (as the fixed-date design of the 2012 study): onset days
every 5 days from 1 June to 21 July, plus 27 June (the fixed 2012 window) and the detected 2012 onset of the
definition (`bridge_event_onset`: 23 June for CTX90, 27 June for CTM90; "2012 onset window", the coefficients
`hind_heatwave_2012` 15 uses); the "all windows" fits and the cross-validation use the regular grid only; onset phase = the onset day and 7 after, pre-onset
week = the 7 days before. Per member-year and window, anomalies against the leave-one-year-out climatology:
onset-phase T2m; ridge-box Z500 and the eddy ridge (minus the CONUS map-box mean, read for every member,
`history_z500dom_*.nc`); pre-onset EF = LH / (LH + SH) of the regional means (anomaly and absolute), sensible heat,
soil water; 30-day antecedent rain. Fit `T2m(onset) = a ridge / 10 m + b EF / 0.1` after fixed effects: `within`
(year x window x source; member departures from the year's ensemble mean, the analogue of the 2012 member
departures from their configuration-and-start mean) and `total` (window x source; comparable with ERA5). Intervals
5-95 %, start years resampled. Nonlinearity: b within terciles of absolute EF; T2m residual after the ridge binned
by absolute EF.

**Results (2026-12-15).** Daily maximum (CTX90, the coefficients `hind_heatwave_2012` 15 uses for its main
definition) and daily mean (CTM90, those of its sensitivity run).

| | a, eddy ridge (K / 10 m) | a, box ridge | b (K / 0.1 EF), eddy ridge | CTM90: a eddy / b |
|---|---|---|---|---|
| coupled S2S, within, all windows (sources pooled) | 0.68 (0.67-0.69) | 0.46 | -0.40 (-0.47 to -0.34) | 0.65 / -0.30 (-0.35 to -0.24) |
| coupled S2S, within, 2012 window (27 Jun) | 0.66 (0.61-0.70) | | -0.37 (-0.51 to -0.21) | 0.62 / -0.29 (-0.42 to -0.17) |
| coupled S2S, within, 2012 onset window (23 Jun; CTM90 27 Jun) | 0.65 (0.61-0.69) | 0.43 | -0.49 (-0.63 to -0.32) | 0.62 / -0.29 (-0.43 to -0.17) |
| coupled S2S, total, all windows | 0.68 | 0.46 | -0.47 (-0.54 to -0.41) | 0.65 / -0.35 |
| ERA5, total, all windows (39 years) | 0.57 (0.49-0.65) | 0.44 | -0.72 (-1.07 to -0.29) | 0.55 / -0.40 (-0.71 to -0.03) |

* At the CTX90 2012 onset (23 June) b is larger (-0.49) than on 27 June (-0.37), within the seasonal range below;
  the sources differ more there (E3SM-Reanalysis / E3SM-FOSIRL -0.36 / -0.62, intervals overlapping). ERA5 on that window:
  a = 0.53, b = -0.96 (-1.79 to +0.08), 39 years.
* The sensitivity is stable: the two sources agree (E3SM-Reanalysis / E3SM-FOSIRL b -0.42 / -0.38), `within` and `total`
  agree, and the model's a is close to ERA5's. The land term is about a third larger for the daily maximum than for
  the daily mean (b -0.40 against -0.30): the land state acts more on the daytime maximum. ERA5's b is larger still
  (-0.72) but uncertain. The ridge explains most of the spread (fit r = 0.72; daily mean 0.77).
* b is negative from 6 June on (-0.33 to -0.54 for the daily maximum; daily mean -0.17 on 6 June to -0.48 on
  11 July); the 1 June window is positive (+0.18; daily mean +0.32), before the evaporative regime sets in.
* Close to linear in absolute EF over 0.54-0.75 (binned residual +0.51 K to -0.44 K); tercile slopes -0.38, -0.20
  (interval includes 0), -0.38 (wettest, EF 0.69-0.84).
* ERA5 2012: pre-onset EF 0.644 (anomaly -0.124, the driest part of the model's range), ridge +40 m (eddy +36 m),
  27 Jun-4 Jul T2m +6.2 K (daily mean +5.0 K).

**Out-of-sample prediction (section 5b, 2026-12-16).** The coefficients alone do not say whether the model's
weaker land term matters for prediction. Each year is left out in turn on the fixed windows (the extra 27 June
window excluded). The slopes are fitted to the other years: ERA5's own, each source's, and the two sources pooled
with source x window intercepts. ERA5's held-out rows are then predicted with ERA5's own training intercepts and
each set of slopes. Scores: RMSE and mean residual, overall, in ERA5's dry tail (pre-onset EF anomaly below its
10th percentile) and for 2012; differences from ERA5's own slopes, start years resampled
(`history_bridge_crossvalidation*.csv`). Support is the fraction of member windows inside ERA5's dry tail
(`history_bridge_dry_tail_support.csv`).

| | RMSE, all (ERA5 / model slopes) | RMSE, dry tail | mean residual, dry tail: model minus ERA5 slopes | 2012 residual (ERA5 / model slopes) |
|---|---|---|---|---|
| daily maximum (CTX90) | 1.44 / 1.44 K | 1.54 / 1.49 K | +0.06 K (-0.05 to +0.20) | +1.63 / +1.42 K |
| daily mean (CTM90) | 1.26 / 1.26 K | 1.43 / 1.39 K | -0.11 K (-0.20 to +0.09) | +1.33 / +0.95 K |

* Model slopes predict ERA5 as well as ERA5's own, also in the dry tail. The larger ERA5 land term (b -0.72
  against -0.47 in-sample) does not improve prediction of ERA5 out of sample. Members reach ERA5's dry tail often
  (19 % of member windows against ERA5's 10 %), so the model's response there is supported by data, not
  extrapolated.
* ERA5 2012 is warmer than either set predicts (+1.4 to +1.6 K, daily mean +1.0 to +1.3 K). This is a residual of
  the linear relation, not evidence of a model-specific response deficit.

## 4. Every observed event, member by member (Part 2C, notebook 26; the all-event reference for the 2012 case)

**Method** (`util/heatwave_member_diagnosis.all_event_diagnosis`, `event_diagnosis_summary`; rules of 31, fixed
before): for each ERA5 event with onset 1 June-31 July, the reference is its own onset, peak and end; the 20 members
of its year get 31's member table (timing within +-5 days against each member's chance rate, warming across the
observed onset, onset-phase eddy ridge, pre-onset EF and soil water; ridge member >= 75 % of ERA5's eddy ridge, land
member <= half of ERA5's EF anomaly), and 31's regression T2m(onset day + 7) = alpha + a eddy ridge + b EF(week
before) is fitted on that calendar window over all other years (sources pooled) and applied to ERA5 and the members.
**Selection control**: ERA5 is hot on its event dates by construction, so its residual is positive; members matched
to the event are selected the same way, and ERA5's residual minus their median (`era5_excess_residual`) is what the
model's relation misses. 31's alignment views and other-year chance baseline are not repeated per event.
Across-event relations: Spearman r with permutation p (events share years: indicative).

**Results (2026-12-21, isolated onsets).** Daily maximum, the 27 isolated ERA5 onsets [daily mean, the 26 isolated of
31]; median and 5-95 % over events, 2012 (23 Jun event [27 Jun]) and its percentile against them. The 2012 event is
isolated under neither definition (CTX90: a 17-20 June event two days before; CTM90: 18-20 June, six days before): a
reference, not a sample member. With every event
(34) the medians move by at most 0.2 K and the 2012 percentiles by at most 0.06.

| Metric | Events | 2012 | Reading |
|---|---|---|---|
| matched - chance (+-5 d) | -0.03 (-0.13 to +0.15) [-0.03] | +0.11, 87th [+0.11, 90th] | no timing information in general; 2012 among the better |
| member median warming at the observed onset | 0.2 K [0.3 K] | 0.96 K [-0.40 K] | observed onsets are not forecast |
| ridge members of 20 | 4 (0-10); none in 3 of 23 events [3; none in 6 of 25] | 0, 6th [2, 36th] | 2012's circulation miss is rare; its ERA5 eddy ridge +52 m is at the 93rd percentile |
| land members of 20 | 5 (2-11) [6.5] | 5 [8] | typical, although ERA5 2012 EF and soil water are at the 7th and 11th [5-8th] percentile |
| ridge and land members | 1; none in 13 of 27 events [0; 16 of 26] | 0 | the joint state is rare everywhere |
| ERA5 residual (ridge + EF) | +1.46 K (-0.7 to +3.6) [+1.08 K] | +2.2 K, 74th [+2.3 K, 89th] | |
| matched members' residual | +1.77 K [+1.41 K] | +1.6 K [+1.3 K] | selection gives as much as ERA5's residual |
| ERA5 beyond the matched members | -0.50 K (-2.6 to +2.2) [-0.28 K] | +0.59 K, 83rd [+0.94 K, 91st] | |
| r(ERA5 excess, pre-onset EF / soil water) | -0.07 / -0.16 (p 0.7 / 0.4) [+0.22 / +0.12] | | no sign of a too-weak land response |
| r(ERA5 residual, ERA5 eddy ridge) | -0.41 (p 0.04) [-0.40] | | stronger ridges leave less unexplained |

* **Reading.** The features of the 2012 forecast are those of most observed events (chance timing, little warming at
  the observed onset, land members as often as elsewhere), except the circulation: 2012 needs one of the strongest
  observed eddy ridges and no member produces 75 % of it. The ERA5 residual of 31 (+3.3 K on the fixed 27 Jun-4 Jul
  window) and of 32 (+0.8 K with root-zone water and shortwave) includes the selection of a hot observed event; on the
  event's own window and against matched members 2012 exceeds the model's relation by +0.6 K [+0.9 K]. Across events
  this excess does not grow with pre-onset dryness: the 2012 forecast lacks the land state (31, 32), not the land
  response.
**Selection controls (5b of 26).** Residual of the onset-phase T2m against the model's regression, median and
year-resampled 5-95 %; difference from ERA5's events on the same resampled years; isolated onsets [daily mean, isolated onsets].

| Sample | n | Median residual | Minus ERA5 events | r(residual, pre-onset EF) |
|---|---|---|---|---|
| ERA5 events | 27 [26] | +1.46 K (1.00-2.04) [+1.04] | | -0.06 [+0.12] |
| all members, observed dates (no selection) | 540 [520] | +0.28 K [+0.19] | -1.18 (-1.77 to -0.91) [-0.85] | -0.00 [-0.04] |
| matched members, observed dates | 78 [71] | +1.74 K [+1.41] | +0.27 (-0.35 to +0.63) [+0.37, 0.04-0.68] | +0.25 [+0.09] |
| model own events | 533 [531] | +1.80 K [+1.37] | +0.33 (-0.29 to +0.77) [+0.33, 0.05-0.55] | +0.24 [+0.19] |
| own events, season-matched (+-7 d) | (weighted) | +1.79 K [+1.36] | +0.32 (-0.31 to +0.75) [+0.32, 0.02-0.52] | +0.27 [+0.22] |
| own events, intensity-matched | 371 [427] | +1.58 K [+1.32] | +0.11 (-0.51 to +0.54) [+0.28, -0.05 to +0.47] | +0.28 [+0.23] |

With every event (34 ERA5, all own events): ERA5 +1.64 K, own events +1.84 K (+0.20, -0.23 to +0.65), intensity-matched +1.66 K (+0.02).

Rules: matched - chance near 0 at +-3 / 5 / 7 days (2012 +0.04 / +0.11 / +0.14); ridge members at 50 / 75 / 90 % of
ERA5's eddy ridge: median 6 / 4 / 3, 2012 4 / 0 / 0, events with none 0 / 3 / 3 (of 23).

* **Reading (H4 supported, H3 not contradicted).** Selected the same way, the model's events exceed its regression
  as much as ERA5's do; the apparent deficit appears only against unselected members. Within ERA5 and within the
  model, the residual does not grow for dry onsets (it rises slightly toward wet onsets in the model). In the ridge
  box, 2012's circulation miss is an amplitude shortfall of a strong ridge (members reach half of it as often as
  elsewhere, not three quarters); the maps of 32 show what lies behind it: for a third of the members a wave of
  ERA5's strength displaced by 800-1400 km, for half no observed-like wave at all.
* Caveats: events share years and members; the ridge and land criteria are relative to ERA5 (easier when ERA5's
  anomaly is small, harder for 2012's strong ridge); the regression window starts at each event's onset (8 days),
  31 uses the fixed 27 June window.

## 5. Why the 2012 onset signal is weak: member-by-member diagnosis (Part 3, notebook 31)

**Question.** Wrong circulation, wrong land state, wrong timing, or a wrong temperature response given those?
**Design (fixed before the analysis; `diag_*` settings, `util/heatwave_member_diagnosis.py`).** Reference: the
ERA5 event of 2012 that covers 27 June (`diag_event`; 1980-2018 threshold). Daily maximum: 23 June-7 July (15 days,
peak 28 June); daily mean: 27 June-7 July (11 days, peak 4 July). Pre-onset week: the 7 days before the onset; onset
phase: onset to peak; soil water the 3 days before. Anomalies against the leave-2012-out, lead-dependent
climatology, absolute values alongside. Timing: each member's nearest onset in 1 June-31 July; matched within +-5
days (primary; +-3 and +-7 as sensitivity); chance rate = fraction of reference days the member's onsets would
match. Alignments: the same trajectories on the observed onset, on each member's nearest onset, and on matched
members only; chance baseline = the same selection and shift for every other year's members on the 2012 dates.
Regression: notebook 25's `T2m = alpha + a eddy ridge/10 m + b EF/0.1` on the fixed 27 June window (27 Jun-4 Jul,
EF over 20-26 Jun), fitted without 2012 (per source, pooled with one intercept per source, ERA5), leave-one-year-out
cross-validated, applied to ERA5 and the 2012 members.

**Results (2026-12-15).** Daily maximum; daily mean in the last column.

| Aspect | ERA5 2012 | 20 members (E3SM-Reanalysis + E3SM-FOSIRL) | Reading | CTM90 |
|---|---|---|---|---|
| matched within +-5 days | | 7 (4 + 3); 7 outside, 6 none | above all 38 other years (median 0.10, at most 0.30 of members) | 7 (5 + 2); median 0.15 |
| warming at own onset, matched (K) | 2.5 | 2.9 | amplitude right when an event occurs | 2.6 / 2.4 |
| event days within the observed event, matched | 15 | 4.3 (other years 5.3) | **too short** | 11 / 4.9 |
| onset-phase eddy ridge (m) | +52 (23-28 Jun) | -23 to +34, mean +4.6; none >= 75 % | **circulation absent in most members** | +36 (27 Jun-4 Jul); 2 members >= 75 % |
| pre-onset EF anomaly / soil water anomaly (kg m-2) | -0.12 / -6.7 | 5 members <= -0.06 / one <= -3.4 | **no member has the land drying** | -0.12 / -8.3; 8 / none |
| ridge and land across members | | r = -0.15 (soil water), -0.26 (EF) | ridge and land never together | r = -0.11 |
| regression fitted vs actual T2m (members) | | r = 0.86, mean residual +0.5 SD, none > 2 SD | response consistent with the predictors | r = 0.87, +0.4 SD |
| ERA5 with the model coefficients (K) | fitted 2.9 (ridge 2.5, EF 0.5), actual 6.2 | | **residual +3.3 K (2.1 SD)** | 2.7 of 5.0; +2.3 K (1.7 SD) |

* **Diagnosis** (both definitions): the 2012 failure is mainly circulation spread (most members have no late-June
  ridge; none sustains it at ERA5's strength with dry land), with the observed land preconditioning absent in every
  member. Timing among members with an event and the temperature response to a given ridge and EF are not the cause.
* **The residual needs its selection control (section 4).** Selected events exceed the regression in ERA5 and in
  the model alike (median +1.5 K at ERA5's isolated onsets, +1.8 K at model members' own, difference +0.3 K with an
  interval including 0; every onset +1.6 / +1.8 K); unselected members on the observed dates exceed it by +0.4 K. The +3.3 K is to be read
  against the selected-event level, not against zero: against its own matched members ERA5 2012 is +0.6 K warmer.
  It is not evidence of missing physics. The held-out root-zone/sunshine extension (32, section 6) reduces ERA5's
  event residuals from +1.4 to +0.7 K and the model's from +1.8 to +1.3 K (isolated onsets).
* Caveats: one event, 20 members; regional means; 0-10 cm soil water only; statistical associations. The onset date
  and so the 31 windows depend on the definition (23 or 27 June); notebook 32 uses fixed windows instead.

## 6. The 2012 circulation and land state (Part 3, notebook 32)

**Question.** Is the members' ridge too weak, misplaced, short-lived or mistimed; how dry is the root zone and how
is the surface energy partitioned; does a deeper soil or radiation term account for ERA5's residual?
**Design (fixed before the analysis; `field_box`, `rootzone_depth_cm`, `circ_*`, `diag_ridge_fraction`;
`util/heatwave_member_fields.py`).** Fixed calendar windows, the same for every heat wave definition: the
diagnosis window 27 June-4 July 2012 (notebook 25's 2012 window and the regression window), the week before
(20-26 June) and the rest of the observed event (5-7 July); the observed event itself (definition dependent) only
enters the event-mean pattern correlation. Daily anomalies of Z500, T2m and 850 hPa
wind over 20-60N, 170-50W for ERA5 and every 2012 member against each one's leave-2012-out daily climatology
(+-7 days); eddy Z500 = Z500 anomaly minus its CONUS mean each day (the field of the eddy ridge index). Per member,
over CONUS in the diagnosis window: pattern correlation with ERA5 (cos-lat, centred), amplitude (projection on ERA5's
pattern), the ridge maximum after a 5-point running mean and its distance from ERA5's, the best-matching 8-day
window within +-10 days. Classes in order: ERA5-like (r >= 0.5, amplitude >= 0.75), weak (r >= 0.5), mistimed
(r >= 0.5 at |lag| >= 3), misplaced (maximum >= 0.75 of ERA5's, > 1000 km away), other. Land: 0-100 cm soil water
from ELM `H2OSOI` and from ERA5-Land on the same ELM layers and depth weights; FSDS, FSNS, FLNS, RN = FSNS - FLNS,
LH, SH; regional means for every year and member, leave-one-year-out anomalies, 2012 percentiles among the other
years (model: all members). Residual: 31's pooled regression with root-zone soil water (3 days before, standardized
by each source's SD), window FSDS, RN, and soil water + FSDS. Map rows: ERA5, the members whose
eddy ridge in the window reaches 75 % of ERA5's (E3SM-Reanalysis 02, E3SM-FOSIRL 00), the matched members, ensemble means.

**Results (2026-12-15).** Circulation, land and energy do not depend on the definition (fixed windows); the
residual rows are for the daily maximum with the daily mean in brackets.

| Aspect | ERA5 2012 | 20 members | Reading |
|---|---|---|---|
| circulation classes (27 Jun-4 Jul) | | 0 ERA5-like, 2 weak, 5 mistimed (+-3-10 d), 12 misplaced (7 on the CONUS edge), 1 other | ridges exist but are not anchored over the central US |
| ensemble pattern correlation / amplitude | 1 / 1 | 0.00 / 0.00 | no shared 2012 circulation signal |
| displacement and amplitude separately (best shift onto ERA5's pattern; `history_2012_ridge_shift.csv`) | | 7 ERA5-strength waves 780-1410 km away, 2 weaker and displaced, 1 weaker in place, 10 no matching wave at any shift (13 of 20 shifts at the search limit) | displacement for a third; no observed-like wave for half |
| absolute EF / RN / SH, week before (W m-2) (`history_2012_energy_summary.csv`) | 0.64 / 171 / 57 | 0.64-0.65 / 155-159 / 50 | equally evaporation-limited in absolute terms, with less energy |
| EF / RN / SH anomaly, week before | -0.12 / +8 / +22 | -0.02 / -1 to +3 / +3 | ERA5's anomaly partly reflects its wetter climatology |
| root-zone soil water, 1 May (percentile) | 8th (-23 kg m-2) | 45th, one state for all members (spread 0.02 kg m-2) | **the land initial state missed the spring deficit** |
| root-zone, 3 days before the window | 0th (-60 kg m-2, -3.0 SD) | 5 of 20 below the 10th; deficits at most 17 kg m-2 | |
| model vs ERA5-Land 1 May root zone, 1980-2018 | | r = 0.71 (E3SM-Reanalysis), 0.74 (E3SM-FOSIRL) | the initial state usually follows the observed anomaly |
| window FSDS / RN / SH / LH (W m-2) | +38 (100th) / +13 / +15 / -7.5 | +5 / 0 / +4 / -3 | sunniest late June of 39 years |
| ERA5 27 Jun-4 Jul T2m anomaly | +6.2 K (+5.0 K), 100th percentile | mean +0.9 K (+0.6 K) | |
| ERA5 residual: ridge + EF | +3.3 K (2.1 SD), CV R2 0.50 [+2.3 K (1.7 SD), 0.56] | | |
| + root-zone soil water / + FSDS / + RN | +2.4 / +1.6 / +2.9 K [+1.6 / +1.2 / +2.1 K] | | |
| + root-zone soil water + FSDS | **+0.8 K (0.6 SD)**, CV R2 0.67 [+0.5 K (0.4 SD), 0.68] | | ERA5 2012 consistent with the extended regression |
| coefficients: soil water (K per SD) / FSDS (K per 10 W m-2) | -0.60 / +0.55 [-0.50 / +0.36] | | land and radiation act more on Tmax |

* **Diagnosis**: two failures that never meet in a member: ridges that are misplaced or mistimed and do not
  persist over the central US through the observed event (to 7 July), and a land initial state without the observed root-zone
  deficit. With the observed deep-soil dryness and sunshine the observed onset is within the model's statistics.
* Caveats: window FSDS is partly a response to the ridge (the 0.8 K residual, 0.5 K for the daily mean, is an
  upper bound on the agreement); ELM and ERA5-Land soil water are compared by percentile or own-SD standardization; E3SM-FOSIRL `H2OSOI` is
  missing for 1980, 1982, 1983 and 2004-2009 (not in the model's daily ELM output of those runs: their `elm.h1` stream carries 9 variables, without soil water, in every member; root-zone fits use 670 of 760 rows); edge maxima
  only bound the ridge position; one event, 20 members.

## 7. Synthesis: hypotheses, CTM90 robustness and the paper figures (2026-12-16)

**Hypotheses (section 0).**

| | Test | Result (daily maximum) | Status |
|---|---|---|---|
| H1 aggregation | 14, 24: seasonal HWF / HWN, weekly hot days, June-July hot days, heat wave days, mean anomaly | seasonal HWF ACC 0.27 / 0.11 (without 2012 0.03 / 0.12), ROC 0.62 / 0.52, HWN ACC 0.21 / 0.21 (without 2012 0.08 / 0.21), CRPSS about 0; June-July hot days ACC 0.32 / 0.24 (detrended 0.28 / 0.18), mean anomaly 0.35 / 0.37; weekly hot days positive in June (peak week of 22 Jun, 0.41 / 0.31), none in July; CRPSS 0.01-0.07; onset timing matched - chance -0.02 | supported: weak seasonal information, which for E3SM-Reanalysis rests on 2012 (hind 17); no onset timing |
| H2 conditional representation | 10-12, 20-23: events on the model's own threshold, calendar-matched | frequency and duration as ERA5; onset warming 14-17 % stronger, onset-phase and peak T 22-25 % warmer; eddy ridge +7 m (isolated onsets), heated area 2.5° east of ERA5's at onset (20); pre-onset EF anomaly as ERA5, onset-week evaporation drop larger; absolute EF 0.1 lower throughout | supported, with excessive warming |
| H3 state vs response | 25 cross-validation, 32 land and circulation, 26 per event | model slopes predict ERA5 out of sample as well as ERA5's own (RMSE 1.44 / 1.44 K; dry tail 1.49 / 1.54 K) with members covering the dry tail; 2012 members lack the observed ridge (none at 75 %) and the observed root-zone deficit (initial +1.4 SD, evolution +1.3 SD) | supported: missing state; no clear evidence of a deficient response |
| H4 selection | 26 selection controls (isolated onsets) | ERA5 events +1.46 K above the regression, model own events +1.80 K (difference +0.33, -0.29 to +0.77), unselected members +0.28 K; every event: +1.64 / +1.84 K | supported |

**CTM90 sensitivity** (daily mean; a bounded check in `CTM90/`, not a parallel storyline: the manuscript uses
CTX90). Rows on 2012 depend on its onset date (23 June CTX90, 27 June CTM90), so the 01 criteria summary does not by
itself establish the robustness of the 2012 physical interpretation; the rows from 25-32 below do that.

| Result | CTX90 (main) | CTM90 | Robust? |
|---|---|---|---|
| ERA5 events / 2012 onset and duration | 34; 23 Jun, 15 days | 31; 27 Jun, 11 days | onset date differs by 4 days (section 0 anchors) |
| onset warming ratio, model / ERA5 (11) | 1.15-1.17 (lower bounds 0.97-1.03) | 1.07-1.09 (intervals include 1) | excess smaller for the daily mean |
| HWM / HWA excess (10) | 22-25 % | 16-19 % | yes |
| calendar matching changes (23) | <= 0.02 in the warming ratio (isolated onsets; 0.005 every onset) | <= 0.02 (isolated; 0.03 every onset) | yes |
| onset-week EF anomaly, model / ERA5 (23) | -0.08 / -0.06 against -0.01 (isolated; -0.03 every onset) | -0.08 / -0.05 against -0.00 (isolated; -0.03 every onset) | yes |
| isolated onsets, ERA5 / model; 2012 main event isolated? (20) | 27 of 34 / 268, 265; no (2 clean days) | 26 of 31 / 271, 260; no (6 clean days) | yes: 2012 a reference under both |
| heated area at onset: centre east of ERA5 / warmer (20) | 2.3-2.6 deg / about 1 K | 1.7-2.2 deg (E3SM-FOSIRL interval includes 0) / 0.7-0.8 K | yes |
| pre-onset soil water and EF anomaly, model - ERA5 (21) | within the intervals; absolute EF -0.09 | within the intervals; absolute EF -0.12 | yes |
| onset-phase ridge excess, eddy / box / CONUS mean (22, isolated) | +6.7-7.6 m (excluding 0) / +13.6-13.9 / +2.9-4.2 (including 0) | +7.4-8.9 m (including 0) / +15.7-16.3 / +5.7-6.8 (excluding 0) | stronger ridge yes; its split between wave and domain-wide rise no |
| seasonal HWF ACC (14; 01 criteria) | 0.27 / 0.11 | 0.27 / 0.13 | yes (E3SM-Reanalysis 0.21-0.28 under every rule change, E3SM-FOSIRL -0.02-0.23) |
| 2012 seasonal forecast rank, HWF (30; 01 criteria) | 1.00 / 0.63; ERA5 above every member | 0.99 / 0.58; ERA5 above every member | yes, under every rule change |
| June-July hot days ACC (14) | 0.32 / 0.24 | 0.28 / 0.24 | yes |
| mean anomaly ACC (14) | 0.35 / 0.37 | 0.31 / 0.35 | yes (same target, the definition only sets the threshold days) |
| heat wave days ACC (14) | 0.33 / 0.14 | 0.32 / 0.15 | yes |
| weekly hot days, best June week (14) | 22 Jun: 0.41 / 0.31 | 8 Jun 0.33, 15 Jun 0.33 (E3SM-FOSIRL) | June-only skill robust, its week not |
| 2012 rank: rain, root-zone anomaly (30) | 1, 1 of 31 | 1, 1 of 29 | yes |
| 2012 eddy ridge, week before (30) | rank 17 (ordinary) | rank 5 | no: depends on the onset date |
| b, K per 0.1 EF, within / ERA5 (25) | -0.40 / -0.72 | -0.30 / -0.40 | land term weaker for the daily mean |
| out-of-sample RMSE, ERA5 slopes / model slopes, all and dry tail (25) | 1.44 / 1.44; 1.54 / 1.49 K | 1.26 / 1.26; 1.43 / 1.39 K | yes |
| 2012 residual on the fixed window (31) | +3.3 K (2.1 SD) | +2.3 K (1.7 SD) | yes |
| 2012 members reaching 75 % of the ridge (31) | 0 | 2 | near the rule's edge |
| circulation, land and energy on fixed windows (32) | | | identical by design |
| symmetric reference test: coupled 2012 residual own / `amip` / `none` (25) | -1.7 / -0.75 / +0.7 K | -1.85 / -0.4 / +0.8 K | yes: beyond the `amip` end under both; the 2012 study's drift-free control agrees (`none` excluded) |
| held-out extension, ERA5 / model event residual, isolated onsets (32) | +1.43 to +0.72 / +1.79 to +1.33 K | +1.08 to +0.65 / +1.35 to +1.10 K | yes |
| model own events minus ERA5 events (26) | +0.33 K (-0.29 to +0.77) isolated; +0.20 K (-0.23 to +0.65) every onset | +0.33 K (0.05 to 0.55) isolated; +0.42 K (0.10 to 0.66) every onset | same size; interval excludes 0 only for the daily mean |
| intensity-matched minus ERA5 events (26) | +0.11 K isolated; +0.02 K (-0.39 to +0.46) every onset | +0.28 K (-0.05 to 0.47) isolated; +0.29 K every onset | yes, within intervals |
| residual vs pre-onset EF, ERA5 / model own events (26) | -0.06 / +0.24 (isolated) | +0.12 / +0.19 (isolated) | no growth for dry onsets in either |

* The conclusions hold for both definitions. The excess onset warming is smaller with the daily mean. The model's
  onset-phase ridge is stronger under both, but whether the excess sits in the wave (daily maximum) or in a
  domain-wide rise (daily mean) depends on the definition: "mainly in the wave" is a daily-maximum result. The selection
  control leaves a small model excess (+0.3-0.4 K) with the daily mean, in the direction of a stronger, not weaker,
  model response. The pre-onset ridge reading of 2012 follows the onset date, not the event.

**Part 2 onset sample** (daily maximum; 2026-12-21). Isolated onsets (no regional heat-wave day in the 7 days
before; the main sample) against every onset, model / ERA5 or model - ERA5 per source (E3SM-Reanalysis /
E3SM-FOSIRL), year-resampled 5-95 %. From `history_onset_robustness_*.csv`, `history_onset_evolution_robustness.csv`
and `history_events_diagnosis_onset_robustness.csv`.

| Result (notebook) | Isolated onsets (main) | Every onset | Changed? |
|---|---|---|---|
| sample, ERA5 / E3SM-Reanalysis / E3SM-FOSIRL | 27 / 268 / 265 | 34 / 332 / 336 | 2012 (23 Jun) leaves the sample and becomes a reference |
| duration ratio (20) | 1.04 / 0.97 (including 1) | 0.92 / 0.88 (including 1) | no |
| onset warming ratio (20) | 1.17 / 1.21 (excluding 1) | 1.16 / 1.14 (excluding 1) | no |
| peak and event-mean anomaly ratio (20) | 1.22-1.24 (excluding 1) | 1.22-1.25 (excluding 1) | no |
| heat-wave area at onset: warmer / centre east of ERA5 (20) | +1.0 / +1.2 K; 2.6 / 2.3 deg | +1.0 / +1.1 K; 2.9 / 2.8 deg | no |
| central-U.S. coverage at onset (20) | +0.03 / +0.02 (including 0) | +0.03 / +0.03 (E3SM-FOSIRL excluding 0) | marginal |
| start of the build-up (20) | -0.4 / -0.4 days (E3SM-FOSIRL excluding 0) | +0.1 / -0.1 days (including 0) | marginal: an earlier build-up only in the isolated sample |
| pre-onset 0-100 cm soil water (21) | +0.9 / +0.6 kg m-2 (including 0) | +1.1 / +0.8 kg m-2 (excluding 0) | yes: the later model drying is significant only with every onset |
| pre-onset EF anomaly / absolute EF (21) | +0.02 / +0.01 (including 0); -0.09 | +0.01 / +0.01 (including 0); -0.09 to -0.10 | no |
| ERA5-Land root-zone anomaly before onset, common sample (21) | -5.3 kg m-2 | -9.9 kg m-2 | ERA5 drier when onsets follow an earlier event |
| onset-phase eddy-ridge excess (22) | +6.7 / +7.6 m (excluding 0) | +4.6 / +5.5 m (excluding 0) | no (larger on isolated onsets) |
| ridge-box / CONUS-mean excess (22) | +13.9 / +13.6; +4.2 / +2.9 m (including 0) | +14.6 / +13.5 (excluding 0); +7.0 / +5.6 m (E3SM-Reanalysis excluding 0) | yes: the domain-wide rise comes with onsets that follow an earlier event |
| onset-week EF anomaly, model against ERA5 (23) | -0.08 / -0.06 against -0.01 | about -0.08 / -0.06 against -0.03 | no; the E3SM-FOSIRL difference excludes 0 only for isolated onsets |
| calendar matching, largest change of the warming ratio (23) | 0.02 | 0.005 | no |
| residual above the ridge-EF regression, ERA5 / model own events / difference (26) | +1.46 / +1.80 / +0.33 K (-0.29 to +0.77) | +1.64 / +1.84 / +0.20 K (-0.23 to +0.65) | no |
| 2012 percentile: matched - chance, ridge members, ERA5 eddy ridge (26) | 87th, 6th, 93rd | 88th, 7th, 93rd | no |

* What the sample changes is the part of the onset state that earlier events leave behind: the domain-wide
  height rise, the drier ERA5-Land root zone and the significance of the model's later soil drying belong to onsets
  that follow an earlier event. The event properties, the heat-wave area, the flux and ridge-wave excesses and the
  selection controls do not depend on it. With the daily mean the isolated sample gives the ridge split the other
  way (above), so the onset sample and the definition both move the box and CONUS-mean verdicts; only the stronger
  onset-phase ridge is robust to both.

**Paper figure order** (main text; supplements in brackets).

0. *Method and target* (01 `history_method_detection.pdf`, `history_method_catalogue.pdf`; [`history_method_thresholds.pdf`,
   `history_method_criteria.pdf`]): the detection finds the known heat summers, robustly; the target is the season.
1. *2012 among the observed events* (30 `history_2012.pdf`, `history_2012_seasonal_rank.pdf`, ranking table
   `history_2012_ranking.csv`): an exceptional event in duration, peak and land dryness, ordinary in the ridge before
   the onset; the E3SM-Reanalysis ensemble ranked the season first but every member stayed below the observed 33 days.
2. *Model heat waves on their own dates* (11 `history_event_temperature.pdf`, 23 `history_phase_fluxes.pdf`; [10 `history_aspects.pdf`,
   20 `history_composites_model.pdf`, 22 ridge]): plausible, somewhat excessive transitions; pre-onset EF anomaly as ERA5, onset
   evaporation drop larger.
3. *Land-atmosphere coupling* (13 `history_coupling_maps.png`; [`history_coupling_regions.png`]): the soil
   water-latent heat leg too strong, the EF-T leg too weak in the East, beyond the member spread.
4. *Forecast information across aggregation levels* (14 `history_seasonal_HWF.png`, `history_activity_skill.png`, `history_skill_maps.png`,
   `history_skill_hot_days_tci_detrended_modelbasis.png`; 24 `history_onset_skill.pdf`; [`history_seasonal_HWN.png`, `history_skill.png`, other
   `history_skill_<target>_<coupling>` figures]): weak seasonal heat wave information, no onset timing; skill highest in the
   West and Southwest and, within regions, where the model's own TCI is strong.
5. *Conditional relationships with selection controlled* (26 `history_events_conditioning.pdf`, 25
   cross-validation table; [`history_events_diagnosis.pdf`, 25 coefficient figures]): no clear response deficiency.
6. *What the 2012 members lack* (32 `history_2012_circulation.pdf`, `history_2012_land_evolution.pdf`,
   `history_2012_energy_summary.pdf`; [31 figures, `history_2012_maps.pdf`, `history_2012_hovmoller.pdf`]): the
   observed ridge (displaced or absent) and the root-zone deficit (half initial, half evolution).

[Supplement: 00 `history_reference_drift.pdf`, `history_reference_threshold.pdf`, `history_reference_compatibility.pdf` (drift, threshold height, AMIP context), `history_absolute_climatology.pdf`; 01 `history_method_threshold_choice.pdf` (threshold
reference); the CTM90 sensitivity summarised above.]

**Conclusion, with its limit.** E3SMv3 generates persistent central U.S. heat-wave events with broadly observed-like
frequency and duration relative to its own evolving climatology, but exhibits warm temperature drift and excessive
CTX90 event severity. These distributional similarities do not establish successful prediction of observed events
or fidelity of the underlying physical mechanisms. Its heat wave transitions are plausible but somewhat excessive; from 1 May its
ensemble carries weak information on how active a June-July heat wave season will be and none on the event dates.
In 2012 the E3SM-Reanalysis ensemble pointed to an unusually active season but no member reached the observed 33 heat-wave
days; the forecasts lacked the observed
circulation development and the exceptionally dry land state. After controlling for event selection there is no
clear evidence that an insufficient conditional temperature response to dryness is the principal failure. This is
a statistical statement about conditional relationships, not a demonstration that the model's land-atmosphere
coupling is correct; that would need land-perturbation experiments (the 2012 F20TR factorial of `hind_heatwave_2012`).

## 8. Circulation before the model's own heat waves (notebook 33; since 2026-12-22)

**Question.** Does E3SMv3 generate central-U.S. heat waves through an observed-like circulation evolution, and is
2012's pathway a common one? This is representation, not prediction. Each dataset is aligned on its own onsets.

**Sample and weights.**
- The isolated-onset sample of Part 2: ERA5 27 events, E3SM-Reanalysis 268, E3SM-FOSIRL 265, model events on the
  model threshold.
- Model events are reweighted to ERA5's onset calendar: 10-day bins from 1 June, weight
  p_ERA5(bin) / p_source(bin), recomputed in each resample.
- Intervals resample start years (1000 times; members and events of a year together).
- Checks (`history_precursor_checks.csv`): unweighted, all onsets, and without the strongest 20 % of events (by
  event-mean anomaly).

**Fields.**
- Eddy Z500: the anomaly against each dataset's leave-one-year-out daily climatology (members pooled; smoothed
  +-`half_window`), minus its cos-lat mean over the sector 20-76N, 140E-30W on the same day, at 2 degrees
  (`history_precursor_z500_<group>.nc`, main data directory).
- Windows from the onset: d-14 to d-8, d-7 to d-3, d-2 to d0, d+1 to d+5. Longitude-time diagrams over 35-50N, lags
  -20 to +10.

**Measures.**
- **Upstream score.** Pattern correlation over 30-66N, 180-110W in d-7 to d-3, with:
  - the event's own composite, with its year left out (`r_own`);
  - ERA5's composite (`r_era5`, and the amplitude along it, `amp_era5`);
  - the ERA5 2012 event (`r_2012`).

  Shares at r >= 0.5.
- **Ridge.** The eddy ridge of Part 2 (ridge box minus the CONUS mean):
  - before onset (d-7 to d-1) and at onset (d0 to d+5);
  - persistence: days from d0 at or above 0.5 SD of the dataset's onset-season ridge;
  - build-up start: the first day of the run of positive ridge ending at d0.

**Results** (upstream box; model values E3SM-Reanalysis / E3SM-FOSIRL).
- Composite pattern correlation with ERA5:

  | window | E3SM-Reanalysis | E3SM-FOSIRL |
  |---|---|---|
  | d-14 to d-8 | 0.12 | 0.43 |
  | d-7 to d-3 | 0.74 | 0.80 |
  | d-2 to d0 | 0.94 | 0.95 |
  | d+1 to d+5 | 0.96 | 0.95 |

  Unchanged under the checks, apart from the noisy early window.
- Ridge: onset 28 / 28 m against ERA5's 24 m; persistence 7.2 / 7.3 against 7.4 days; build-up start d-2.1 / d-2.3
  against d-3.2 (difference +0.9 to +1.1 days, interval -0.5 to +2.7). None significant. Ridge SD 31 vs 28 m.
- `r_own`: median 0.14-0.15 everywhere. Share above 0.5: 26 % ERA5, 28 / 23 % model.
- 2012:
  - correlation with ERA5's composite -0.17;
  - onset ridge 52 m, 11 days of persistence;
  - share of events with a 2012-like precursor: 4 % ERA5 (1 of 27), 12 / 10 % model (difference +0.09, +0.01 to
    +0.15; +0.06, -0.02 to +0.11).
- Reading: *multiple pathways, 2012 uncommon*. There is no missing or biased precursor beyond timing.
- CTM90 (daily mean, onset 27 June 2012):
  - model composites 0.60 / 0.59 in d-7 to d-3 and 0.91 / 0.94 in d-2 to d0; persistence and build-up as in CTX90;
  - 2012 correlates +0.65 with ERA5's composite; 2012-like shares 19 % ERA5, 16 / 10 % model;
  - ERA5 events more diverse (8 % above 0.5 with their own composite).
- Robust under both definitions: the wave train, the diversity of events, and the model's 2012-like rate being
  about ERA5's. The rarity of 2012's precursor holds only for the daily-maximum onset.

## 9. What keeps the ridge in place (notebook 34; since 2026-12-23)

**Question.** Once a central U.S. ridge forms, what goes with it lasting: a ridge downstream (blocking), the trough
upstream, a stalled wave train, the clear-sky and subsidence feedback, or dry land? Does E3SMv3 keep its ridges for the
same reasons as ERA5?

**Episodes.** Ridge-box eddy Z500 of 33 (sector-mean removed, leave-one-year-out climatology). Start on a day at or
above 18 m (`HEATWAVE_RIDGE_DAY_M`, 0.5 SD of ERA5 June-July) after two days below, between 1 June and 15 July; one-day
dips bridged; cap 21 days; episodes reaching 31 July censored.

**Predictors.** First-day ridge (control); downstream (40-60N, 80-50W) and upstream (35-55N, 140-115W) eddy Z500; phase
speed of the 35-50N wave train (130E-50W) over d-3 to d0, from the best-correlating daily shift; `clear` = mean z-score
of FSDS, minus CLDTOT and minus OMEGA500 over the `CENTRAL_US` box; `dry` = minus the mean z-score of EF and 0-10 cm
soil water over d-5 to d-1.

**Statistics.** Standardized OLS of length per dataset; year bootstrap (5-95 %), model minus ERA5 on the same
resamples. Daily survival: linear probability OLS of "ends after day k" on the state of day k (ridge, its change,
downstream, upstream, clear, dry). Long (>= 6 days) minus short (<= 3 days) composite maps.

**Results.**
- Episodes: ERA5 102 (2.7 per season, 4.8 days, 30 % >= 6 days); model 1102 / 1087 (2.85 per season, 5.3-5.4 days,
  33-35 %).
- Length on first-day state (days per SD): downstream +0.96 (0.37 to 1.45) in ERA5, +0.29 / +0.46 in the model
  (difference -0.67 / -0.50, upper bounds 0.01 / 0.04); upstream -0.40 (ns) / -0.61 / -0.63; clear +0.62 (-0.10 to 1.51)
  / -0.07 / +0.36; dry about 0; phase speed -0.37 (ns) in ERA5, +0.08 / +0.29 in the model (E3SM-FOSIRL minus ERA5
  +0.66, 0.07 to 1.37). ERA5's fastest third of episodes lasts 3.1 days against about 5.
- Daily end probability (percentage points per SD; daily rate 0.18-0.21): upstream +6.4 (3.9 to 9.5) in ERA5,
  +4.3 / +5.5 in the model; downstream -2.2 / -2.2 / -3.1; clear -1.4 (ns) / -0.8 / -0.7; dry -2.0 (ns) / -1.8 / -0.9.
  No model term differs from ERA5.
- 2012 (ERA5 episode 24 June, 15 days, 95th percentile): first-day upstream -100 m (1st percentile), ridge 86th,
  downstream 74th, clear 89th, dry 96th percentile. Predicted 7.5-7.7 days. The upstream trough stayed at -17 to -100 m
  for 13 days (13-day mean -50 m, 1.8th percentile of June-July 1980-2018) and the episode ended when it filled.
- Reading: the ridge is held by an anchored, amplified wave (upstream trough first, downstream ridge second), in ERA5
  and the model alike. Land and cloud feedbacks do not measurably prolong it. The model's start-day downstream link and
  the shortening of fast-moving episodes are weaker. 2012 lasted because the trough stayed; hind 18 section 6.3 tests
  the forecasts.

## 10. Circulation bias or predictability limit (notebook 35; since 2026-12-23)

**Question.** The 2012 forecasts miss the stalled upstream trough (34; hind 18 section 6.3). Is E3SMv3 biased against
such states, or are they not predictable at these leads?

**Methods.** Eddy Z500 of 33 in the upstream (35-55N, 140-115W), ridge and downstream (40-60N, 80-50W) boxes, June-July
1980-2018. Daily and 13-day SD, autocorrelation (e-folding), share of 13-day windows beyond each depth (2012, daily means:
-50 m; 10 of 13 days at or below -30 m), year bootstrap. Mean state: June-July Z500 of ERA5, each 1 May source (members and
years pooled) and the AMIP climatology of the 2012 hindcasts (2001-2014, monthly interpolated); stationary waves Z500*
(minus the mean over the sector's longitudes at each latitude) and the 500-hPa geostrophic zonal wind. Predictability:
weekly box means at lead weeks 5-13; actual skill = 9-member mean against ERA5 (mean over the 10 leave-one-out subsets),
perfect-model skill = each member against the mean of the other 9.

**Results.**
- SD 16-25 % above ERA5 (upstream 53 against 42 m daily); autocorrelation identical (e-folding 3 days).
- Upstream 13-day mean at or below -50 m: ERA5 1.8 % (0.7-3.4), model 5.5-5.7 %; 10 of 13 days at or below -30 m:
  2.9 % against 4.9-5.3 %. Downstream highs at or above +50 m: 5.2 % against 8.4-8.5 %.
- 2012 prescribed-SST members: 7.8 % as deep, 6.2 % as persistent (about the model's climatological rate or slightly
  above it). Before 2026-12-29 the 2012 trough was taken from hind 18, which read ERA5 one day early (-58 m).
- Jet (220-290E): ERA5 12.3 m s-1 at 45N; coupled 13.3-13.4 m s-1 at 47N; AMIP 12.5 m s-1 at 47N. Z500* box biases
  +1.5 to +5.4 m (upstream, ridge), downstream -1.4 to +0.9 m (AMIP -10.2 m); AMIP ridge bias up to +25 m off the
  West Coast.
- Perfect-model skill -0.13 to +0.25 (about 0.08); actual skill within the noise of 39 years except upstream in
  week 5 (0.29-0.36).
- Reading: not a bias that suppresses the 2012 state; at leads of a month or more the circulation that decides the
  onset is not predictable within the model. Caveats: perfect-model skill is within E3SMv3; weeks 3-4 are not covered;
  the 2012 and climatological rates come from different systems; the jet is geostrophic.

