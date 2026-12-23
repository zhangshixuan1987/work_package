# `s2s_heatwave_history`

Heat-wave onset over the central U.S. (35-45N, 105-85W land) in the 1980-2018 May-1 fully coupled E3SMv3 S2S
hindcasts (WCYCL20TR; E3SM-Reanalysis = BruteForce and E3SM-FOSIRL = JRA55_FOSIRL; 39 years x 10 members, daily output
1 May-31 July), against ERA5 and ERA5-Land. This analysis is the first three steps of a broader story; the fourth,
targeted initialization tests, is in [`hind_heatwave_2012`](../hind_heatwave_2012/README.md).

## Storyline

0. **Method and verification target (01).** Heat waves follow the CTX90pct rules (daily Tmax above the calendar-day
   90th percentile for >= 3 days) on the central-U.S. mean, with leave-one-year-out thresholds and the model's own
   lead-dependent threshold. Applied to ERA5 the detection ranks 2012, 1980 and 2011 as the most active summers, and
   2012 stays first under every change of percentile, duration and temperature. From a 1 May start June-July is a
   1-3-month lead, so the forecast target is the season's heat wave statistics (HWF: heat-wave days, HWN: heat waves
   per June-July season) judged from the ensemble distribution, not the calendar dates of individual events; onset dates anchor
   the composites and are verified only against chance.
1. **Heat-wave representation (00, 10-13).** Does E3SMv3 reproduce the clustering, persistence and severity of
   locally unusual central-U.S. heat, after accounting for its evolving climatological temperature distribution?
   Every result uses the configuration decided in 01 (CTX90, own-climate lead-dependent thresholds, evaluated year
   left out). Own percentiles fix the exceedance frequency near 10 % of days by construction, so matching event
   counts and durations is a narrower achievement than matching observed absolute extremes.
   - *Temperature drift* (00): the model's daily-maximum climatology drifts warm with lead (+2.4 to +3.0 K by 27
     June); absolute exceedance of observed heat levels is a mean-state result and stays there and in 01.
   - *Occurrence and persistence* (10, 11): HWN 0.85-0.86 against ERA5's 0.87 events per June-July season, HWF 3.9-4.1 against
     4.5 days, HWD 2.7-2.8 against 2.9 days, mean event duration 4.6-4.8 against 5.2 days (intervals including 1).
   - *Severity* (10, 11), as temperature anomalies against each dataset's own climatology: peak magnitude is too large
     (per-event peak anomaly 5.9-6.0 against 4.8 K, ratio 1.23-1.25; HWA 6.3-6.4 against 5.2 K; HWM, the mean event
     anomaly, 5.2-5.3 against 4.2 K); accumulated exceedance above the own threshold is closer (ratio 1.26 for
     E3SM-Reanalysis, 1.09 for E3SM-FOSIRL with an interval including 1). These are percentages of anomalies, not of
     temperature.
   - *Spatial characteristics* (12): grid-point CTX90pct heat waves have realistic local HWN and HWF, local event-mean
     anomalies about 1.3 K too warm, a larger share of the central U.S. at their peak and a faster decay.
   - *Coupling* (13): soil water drives latent heat too strongly (TCI) and temperature follows evaporative fraction too
     weakly in the humid East (EF-T), beyond the member spread.
   - *Robustness* (01): with the daily mean (CTM90) the HWM / HWA excess is 16-19 %; event counts, HWF skill and the
     2012 placement hold under every one-at-a-time rule change.

   E3SMv3 generates persistent central U.S. heat-wave events with broadly observed-like frequency and duration
   relative to its own evolving climatology, but exhibits warm temperature drift and excessive CTX90 event severity.
   These distributional similarities do not establish successful prediction of observed events or fidelity of the
   underlying physical mechanisms.
2. **Seasonal heat-wave prediction (14) and onset timing (24).** Does realistic event generation translate into prediction of the
   observed seasons? Weakly: the ensemble-mean HWF has ACC 0.27 (E3SM-Reanalysis) and 0.11 (E3SM-FOSIRL), ROC area 0.62 / 0.52
   for an upper-tercile summer (without 2012 the E3SM-Reanalysis ACC is 0.03: its skill rests on 2012; hind 17), and no probabilistic skill (CRPSS about 0) (14). Other June-July aggregates are
   similarly weak, highest in the West and Southwest and, within regions, where the model's own coupling is strong
   (14). Grid-point HWF and HWN have about the regional skill, but the seasonal maximum heat-wave area does not
   (MSSS < 0). Onset dates carry no skill beyond chance (24), as expected at these leads: anchored on the 34 observed
   onsets with every member kept, the onset probability within +-7 days is 0.21 / 0.24 against a calendar chance of
   0.18 / 0.19, and missing events (no onset in the season) outnumber mistimed ones.
3. **Physical diagnosis: 2012 (Part 3: 30-32, against the all-event diagnosis of Part 2C: 25-26).** Which conditions associated with the observed 2012 event were missing?
   Seasonally the E3SM-Reanalysis ensemble ranked 2012 as its most heat-wave-prone summer of 1980-2018, but ERA5's 33
   heat-wave days exceeded every member (largest 22): the direction was right, the magnitude missed (E3SM-FOSIRL did not
   stand out); ERA5 above every member also happened in 1980 and 2011. The event was exceptional in observed land
   dryness and peak intensity, while the timing miss was typical. Forecasts lacked the observed ridge and dry land state; after controlling for event selection, there is
   no clear evidence of a deficient conditional temperature response.
4. **Targeted DART initialization (follow-on).** Can alternative initialization improve conditions associated with
   onset? The later-May prescribed-SST experiments in [`hind_heatwave_2012`](../hind_heatwave_2012/README.md)
   modestly alter land-surface partitioning but do not recover the observed ridge. An exploratory same-date check
   puts DART-land root-zone means below all other-year values in both 1980-2018 S2S ELM source distributions at
   all four late-May starts; ERA5-Land 2012 is also below all other-year values in its own distribution. Because these are separate system-specific
   distributions, they suggest a very dry DART state but do not confirm root-zone storage recovery. These are
   targeted experiments, not a controlled comparison of historical forecast skill with the coupled May-1 hindcasts.

The shared EAM/ELM physics motivates the connection, but the two hindcast systems differ in ocean boundary
conditions, initialization and lead time. Treat stages 1-3 as background for stage 4: skill, drift and thresholds
do not transfer between the systems. The interpretation boundaries are also important: event statistics do not
validate mechanisms, forecast skill does not measure intrinsic predictability, and conditional relationships are
not causal evidence of land-atmosphere coupling.

Data, definitions, hypotheses and detailed results: [`METHODS.md`](METHODS.md) (section 0: scope and frozen
definitions; section 7: hypothesis status, CTM90 robustness and paper figure order). Run 00 first (it reads the
hindcasts once and caches the regional series), then 10 (the event table and the per-season aspects) and the others in any order (01's method figures, 14's seasonal skill and 30's 2012 rank read 10's tables); each notebook reads or rebuilds what it
needs.

## Notebook map

The notebooks are numbered by part and share the event definitions and the leave-one-year-out reference. **Shared**:
00 (reference and drift), 01 (method and verification target). **Part 1, heat-wave representation and seasonal
prediction**: 10-14. **Part 2, onset and physical development (isolated onsets)**: A, conditional onset representation
(each series on its own onset): 20-23; B, observed-onset forecast assessment (observed onsets as fixed anchors, all
members kept): 24; C, onset response and member diagnosis with selection controls: 25-26. **Part 3, the 2012
case**: 30-32. Heat-wave activity (HWF, HWN) and onset are separate targets. The regional-mean event catalogue is
the primary event set; local (grid-point) heat waves describe spatial extent and development, and a grid cell's
local onset is not the regional onset (definitions: `METHODS.md` section 0).

### Shared: reference and method (00-01)

- `00_compute_and_plot_reference_and_drift.ipynb` - the reference every later notebook is measured against (leave one
   year out, lead dependent): climatology and threshold (`history_reference_threshold`), drift by lead
   (`history_reference_drift`), compatibility with the AMIP bias of the 2012 study (`history_reference_compatibility`)
   and the absolute land-surface state (`history_absolute_climatology`), ending in the decision to measure 01-32
   against each dataset's own reference. *Message*: the coupled runs drift warm with lead (daily maximum +2.5 / +2.4 K
   by 27 June and +5.0 / +4.8 K by 31 July in the 1980-2018 reference; in the 2001-2014 compatibility
   years close to the AMIP bias in May, then above it: Tmax +1.9 / +1.4 against +0.6 K in June, +4.3 / +4.1 against +2.7 K
   in July, Z500 +56 / +52 against +39 m in July; three AMIP members, shared with the 2012 study); the model's 90th percentile sits higher above its mean than
   ERA5's (June-July 3.9-4.0 against 3.2 K); the May-1 reference stays in this directory, and the AMIP check is
   context, not a correction of the F20TR runs.
   Absolute context: model EF about 0.1 below ERA5's from the first days; ELM root-zone water varies less than half
   as much as ERA5-Land's (soil-water anomalies are compared in SD units).
- `01_compute_and_plot_method_and_target.ipynb` - the method and the verification target: the definition and the
   study adaptations, the detection step by step on ERA5 example years (2012, 1980, 1988, 1995, 2006, 2011;
   `history_method_detection`), the ERA5 catalogue of
   1980-2018 (`history_method_catalogue`), why a May-1 start is judged on seasonal HWF / HWN, the threshold reference
   (own-climate against ERA5's percentile on raw model Tmax: `history_method_thresholds`,
   `history_method_threshold_choice`), criteria sensitivity (85th / 95th percentile, >= 2 / 5 days, CTM90, CTN90;
   `history_method_criteria`), 2012 in context for ERA5 and both forecasts (peak-day maps of its four events and every year's
   June-July distribution, after McKinnon et al. 2016 Fig. 1; `history_method_target_year_maps`,
   `history_method_year_distributions`, with the hot-day and heat-wave-day counts per year `history_method_year_hot_days`,
   `history_method_year_hwf`, and each system's own heat waves and hot days composited on the map,
   `history_method_event_composites`, `history_method_hot_day_composites`) and the decision every
   later notebook uses.
   *Message*: the detection finds the known heat summers (2012 33 days, 1980 23, 2011 14) and 2012 is first under
   every rule (24-35 days; year-ranking Spearman r 0.76-0.93); model/ERA5 HWF, HWF skill and the 2012 placement are
   about the same under every rule. On ERA5's threshold the drifting model would have 3.5-3.7 times ERA5's events
   and 5.1-5.5 times its heat-wave days (HWA close to ERA5's, consistent with compensating effects): own-climate
   thresholds are the decided reference, the ERA5-threshold numbers stay in 01 as the mean-state complement. ERA5's
   threshold height on the model's own climatology (the 2012 study's construction) still gives about 1.4 times ERA5's
   events, heat-wave days and duration: the model's wider upper tail.

### Part 1. Heat-wave representation and seasonal prediction (10-14)

- `10`-`12`: event representation (dates ignored, heat wave events with onset 1 June-31 July against ERA5, each on
   its own-climate threshold), grouped by topic. Each notebook reads the regional series, the reference and the event table,
   then has one section per metric: compute and save its table (read back when saved with the same settings, unless
   `FORCE_COMPUTE`), a short figure-setup block and the plot; shared figure settings (PDF by default) come first.
   - `10_compute_and_plot_heatwave_aspects.ipynb` - the five heat wave aspects, Perkins-Alexander labels with
     study-specific definitions (`history_aspect_<HWx>.csv`; figures `history_aspects.pdf`: the five
     aspects and their ratio to ERA5, `history_aspect_years.pdf`: year by year); also builds
     the event table (`history_events.csv`) and the per-season aspects (`history_aspects.csv`). *Message*: HWN
     0.85-0.86 against 0.87, HWF 3.9-4.1 against 4.5 days, HWD 2.7-2.8 against 2.9 days; HWM 23-25 % and HWA 22-25 %
     larger (+1.0 to +1.3 K; anomalies against each dataset's own climatology, not exceedances above the threshold):
     severity, not occurrence (daily mean CTM90: 16-19 %).
   - `11_compute_and_plot_event_temperature.ipynb` - event metrics, each labeled separately: mean event duration
     (distinct from HWD), event-mean T2m anomaly, peak anomaly, cumulative threshold exceedance (K day), warming
     across the onset and onset-phase T2m (`history_metric_<name>.csv`; one figure
     `history_event_temperature.pdf`: box plots of every event and model minus ERA5 in %). *Message*: duration 4.6-4.8 against
     5.2 days (intervals including 1); event-mean anomaly 5.2 against 4.2 K (ratio 1.24) and peak 6.0 / 5.9 against
     4.8 K; cumulative exceedance closer (ratio 1.26 E3SM-Reanalysis, 1.09 E3SM-FOSIRL, intervals including 1 for E3SM-FOSIRL);
     onset warming 14-16 % stronger.
   - `12_compute_and_plot_local_heatwaves.ipynb` - local (grid-point) CTX90pct heat waves on the 1-degree CONUS
     land cells, each cell with its own leave-one-year-out (ERA5) or lead-dependent (model) threshold: per-cell
     seasonal climatology maps (local HWN, HWF, HWD, HWM; `history_local_climatology`), distributions over the
     central-U.S. cells, the daily central-U.S. area fraction in a local heat wave (coverage) and its seasonal
     maximum, and local against regional counts. *Message*: local HWN 0.78-0.79 and HWF 3.4-3.6 days per cell match
     ERA5; local event-mean anomaly 7.1 against 5.8 K; seasonal maximum coverage median 0.33 against 0.25. The
     cell-mean local HWN is the heat waves per cell, not the number of distinct region-wide events.
- `13_compute_and_plot_coupling_representation.ipynb` - June-July land-atmosphere coupling on the 1-degree CONUS
   cells for ERA5 / ERA5-Land and every member: EF-T (minus the correlation of evaporative fraction and temperature)
   and TCI (soil water to latent heat), maps, NOAA climate-region means with the member range, bias and pattern
   correlation. *Message*: TCI too strong almost everywhere (CONUS 16.3 against 9.5 W m-2, most in the Plains,
   Southwest and South), EF-T too weak in the humid East (Ohio Valley, Northeast, Southeast, Upper Midwest); ERA5 is
   outside the member range for TCI almost everywhere and for EF-T in the East and both sources agree, so it is model physics, not initialization.
- `14_compute_and_plot_seasonal_skill.ipynb` - headline: seasonal HWF and HWN of every summer from the 10 members
   against ERA5 (`history_seasonal_skill.csv`, `history_seasonal_rank.csv`, `history_seasonal_HWF/HWN`: ACC, detrended
   ACC, MSSS, CRPSS, upper-tercile ROC area); then skill across aggregation levels (weekly hot days, June-July hot days
   and heat wave days, mean anomaly: ACC, detrended ACC, MSSS, CRPSS) and where it is: per-cell June-July ACC by NOAA
   climate region and by observed or the model's own coupling tercile. *Message*: weak seasonal information (HWF ACC 0.27 / 0.11, 0.03 / 0.12 without 2012,
   ROC 0.62 / 0.52; HWN 0.21 / 0.21, CRPSS about 0; hot days ACC 0.32 / 0.24, mean anomaly 0.35 / 0.37), weekly hot days skilful in June only; highest in the West and
   Southwest; within regions the observed coupling contrast is largely the warming trend, but cells where the model's
   own TCI is strong keep higher skill after detrending (an association, not a demonstration that the model's too
   strong coupling produces the skill). Local skill (`history_local_seasonal_skill.csv`, `history_local_cell_skill`):
   cell-mean local HWF ACC 0.28 / 0.13, local HWN 0.26 / 0.25, seasonal maximum coverage 0.07 / 0.10 with MSSS < 0;
   per-cell skill is highest in the Southwest and southern Plains.

### Part 2. Onset and physical development, isolated onsets (20-26)

Day 0 of every Part 2 analysis is the regional onset. The main sample is the *isolated* onsets: no regional
heat-wave day in the `onset_isolation_days` (7) days before (`heatwave_history.onset_sample`; about 80 % of the
events in ERA5 and the model). The robustness variants are every onset, 1-day gaps bridged, June and July onsets,
and events ending by 31 July (`onset_robustness`).

*A. Conditional onset representation (20-23).*

- `20`-`23`: onset development on each series' own onsets (dates ignored, the same events, thresholds and per-metric
   layout as 10-12: one section per metric with its cached table, figure-setup block and plot).
   - `20_compute_and_plot_onset_evolution.ipynb` - onset-aligned evolution: how the local heat waves of 12 build
     toward the regional onset (overlap rule: a local heat wave linked to a regional event covers one of its days),
     the area, centre and warmth of the heated area, per-event timing, onset-aligned maps, local-onset lags, the
     onset composites and the onset robustness table (`history_onset_evolution`, `history_onset_buildup`,
     `history_onset_timing`, `history_onset_maps_*`, `history_local_onset_lags`, `history_composites_model`).
     *Message*: the build-up is near-synchronous and the model times it like ERA5 (coverage 0.05 two days before,
     0.29-0.32 at onset, largest 1-2 days later), but ERA5's heated area arrives from the west (centre 102°W two
     days before, 99°W at onset) while the model's sits 2.3-2.6° further east at onset and about 1 K warmer
     throughout; model soil dries later and the ridge is stronger.
   - `21_compute_and_plot_preonset_land.ipynb` - 30-day antecedent rain, 0-10 cm surface soil water,
     0-100 cm soil water (root-zone proxy) with its LOYO percentile (full and common samples), EF and sensible heat.
     *Message*: rain deficit and EF anomaly realistic; pre-onset week root-zone percentiles comparable (ERA5 37th,
     models 33rd-37th) while kg m-2 anomalies are about two-thirds of ERA5-Land's (within the interval; significant
     only with every onset); absolute EF about 0.09 lower, sensible heat weaker (within the interval).
   - `22_compute_and_plot_ridge.ipynb` - ridge-box, eddy-ridge and CONUS-mean Z500. *Message*: on isolated onsets
     the excess is mainly in the wave (eddy ridge +6.7-7.6 m, intervals excluding 0); the box excess (+13.6-13.9 m)
     and the CONUS-mean rise (+2.9-4.2 m) include 0 and become significant only with every onset (+5.6-7.0 m
     domain-wide), i.e. with onsets that follow an earlier event. With the daily mean (CTM90) the split reverses
     (box +16 m and CONUS mean +6-7 m significant, eddy ridge +7-9 m not): the stronger ridge is robust, its
     location in the wave is a daily-maximum result.
   - `23_compute_and_plot_phase_fluxes.ipynb` - calendar-matched comparison and EF / sensible / latent heat before,
     during and after the onset. *Message*: no difference is a seasonal shift of the onsets; absolute EF is about 0.1
     lower throughout and the onset-week evaporation drop is larger (EF anomaly -0.08 / -0.06 against -0.01).
   - The ERA5 2012 event (23 June) follows a 17-20 June event by two days and is not isolated: in 20-26 it is a
     marked reference against the sample (`target_event`), never pooled with it.

*B. Observed-onset forecast assessment (24).*

- `24_compute_and_plot_onset_timing.ipynb` - onset probability (BSS, ROC by half-month) and matched - chance per
   observed event; the Part 2B observed-onset assessment (`history_onset_forecast*.csv`, `history_onset_forecast`):
   each observed onset a fixed anchor, every member matched / mistimed / no event within +-3, +-7 (primary) and
   +-14 days, against the calendar chance of the other years. *Message*: no onset timing (event-day BSS -0.03 /
   -0.05; P - chance at +-7 days +0.02 / +0.06, intervals including 0); 42-46 % of members have no onset in the
   season, 30-38 % one at another time; a hint only for late June (E3SM-Reanalysis ROC 0.69). 2012: 6 of 10 E3SM-Reanalysis
   members within +-7 days of 23 June (chance 0.17), 2 within +-3; one season, not skill.

*C. Onset response and member diagnosis (25-26).*

- `25_compute_and_plot_onset_sensitivity.ipynb` - the bridge to the 2012 study: T2m(onset) = a ridge + b EF(pre-onset)
   on fixed calendar windows (no event selection), within and across years, against ERA5; its seasonality and
   linearity in EF. *Message*: 0.68 K per 10 m of eddy ridge and -0.40 K per 0.1 EF for Tmax (daily mean 0.65 /
   -0.30), close to ERA5; out of sample the model's slopes predict ERA5 as well as ERA5's own, in the dry tail too
   (RMSE 1.49 against 1.54 K), which members populate (19 % of windows). `../hind_heatwave_2012` notebook 15 reads the coefficients of its own heat wave definition
   (main CTX90, Tmax; CTM90 as the sensitivity) on the window at the definition's detected 2012 onset ("2012 onset
   window": 23 June, a = 0.65, b = -0.49 for Tmax; 27 June, 0.62 / -0.29 for the daily mean). Symmetric reference
   test (5c, `history_reference_test.png`): the 2012 study's construction on the coupled runs doubles their events,
   and their own 2012 residual (-1.7 K drift-free) becomes -0.75 K (`amip`) / +0.7 K (`none`); at that study's onset
   leads the coupled runs already carry the AMIP bias plus +0.28 K [+0.8 K], which places its bracket at the `amip` end;
   its drift-free control (15 section 5c) confirms this (residual 1.3-1.8 K [2.0-2.4 K], `none` excluded).
- `26_compute_and_plot_event_member_diagnosis.ipynb` - the member diagnosis of 31 (begun as step 5 of the 2012 diagnosis) and its
   regression without the event's year for every observed event 1980-2018, with a selection control (members
   matched to the event). *Message*: timing is at chance in general (2012 at the 88th percentile); 2012 stands out
   in circulation (no member with 75 % of a top-decile eddy ridge, 4 of 30 events alike), not in land response; the
   ERA5 residual beyond ridge and EF is mostly selection (matched members exceed the regression by +1.9 K, ERA5 by
   +1.65 K; 2012 +0.6 K beyond its matched members) and does not grow with pre-onset dryness.

### Part 3. The 2012 case (30-33)

- `30_compute_and_plot_2012_placement.ipynb` - 2012 in its seasonal forecast (`history_2012_seasonal_rank`: forecast
   rank, ERA5 in the ensemble, P(upper tercile)), 2012 among the observed events and their forecasts; the implication
   table; 2012 ranked among one population of 31 events (`history_2012_ranking.csv`: rank, n, direction, root-zone
   absolute and calendar percentile). *Message*: E3SM-Reanalysis ranked 2012 first of 39 summers (ensemble-mean HWF 9.9 days, 6 of 10
   members upper tercile) but ERA5's 33 days exceeded every member; E3SM-FOSIRL rank 0.63. The 2012 timing miss is typical; the observed 2012 event (Tmax: 23 June-7 July, the highest peak and
   largest cumulative threshold exceedance (K days) of 1980-2018) is extreme in land preconditioning, with the eddy ridge building with
   the onset (93rd percentile in the onset phase) under low CONUS-wide heights.
- `31_compute_and_plot_2012_member_diagnosis.ipynb` - why the 2012 onset signal is weak, member by member on the
   fixed observed onset (Tmax 23 June; daily mean 27 June): timing (+-3/5/7 days, chance rate), circulation, land, three alignments against
   the other years' chance baseline, the onset regression fitted without 2012. *Message*: mostly the wrong
   circulation (no member reaches 75 % of ERA5's ridge with Tmax, 2 of 20 with the daily mean; none sustains it) with no member getting the land drying; timing
   is better than chance and members' T2m follows their own ridge and EF; ERA5 2012 is +3.3 K (daily mean +2.3 K)
   warmer than its ridge and EF imply, but selected events exceed the regression in the model too (26), so this is
   mostly selection (+0.6 K above its own matched members).
- `32_compute_and_plot_2012_circulation_and_land.ipynb` - the circulation fields and the land and energy state
   behind 31 on fixed windows (27 Jun-4 Jul and the week before, independent of the definition): eddy Z500 / T2m / 850 hPa wind anomaly maps and a Hovmoller, member circulation classes (weak,
   mistimed, misplaced), root-zone (0-100 cm) soil water and the surface energy budget, and 31's regression with
   root-zone soil water and FSDS; ridge displacement against amplitude (shift search); absolute and anomaly surface
   energy; the land error from 1 May; a held-out test of the extended regression. *Message*: a third of the members
   have a wave of ERA5's strength 800-1400 km away, half have no observed-like wave, none persists over the central
   US; the root-zone error is half initial (one land state at the 45th percentile against ERA5-Land's 8th) and half
   later re-wetting; members are as evaporation-limited as ERA5 in absolute EF but get less radiation; root-zone
   dryness and sunshine improve held-out predictions in all years, and ERA5 2012 is then consistent with the
   extended regression (Tmax residual +3.3 -> +0.8 K; daily mean +2.3 -> +0.5 K). Local 2012 view
   (`history_2012_local`): ERA5 20.9 local heat-wave days per central-U.S. cell (coverage up to 0.90), the most of 39
   years; E3SM-Reanalysis member mean 6.9, also its most, but a third of ERA5's. The regression terms are statistical
   associations, not causal land sensitivities.
- `33_compute_and_plot_precursor_circulation.ipynb` - circulation before the heat waves the model generates (the
   Part 2 representation question, with 2012 placed among the events). Each dataset is aligned on its own isolated
   onsets, and the model events are reweighted to ERA5's onset calendar. Contents: eddy Z500 composites and maps by
   window (d-14 to d+5); longitude-time diagrams at 35-50N; ridge build-up, amplitude and persistence; each event's
   upstream pattern score against its own composite, ERA5's and 2012's, with the shares above r = 0.5. Year-resampled
   intervals, with checks: unweighted, all onsets, and without the strongest 20 % (`util/heatwave_precursor.py`; the
   sector fields are cached for `hind_heatwave_2012` 18). *Message*: the model makes heat waves through ERA5's wave
   train. Composite correlation over the upstream box is 0.74-0.80 in d-7 to d-3 and 0.94-0.95 in d-2 to d0, with the
   same persistence (7.2-7.3 vs 7.4 days). The early signal is weaker, and the build-up is about a day later. Single
   events are diverse everywhere: 23-28 % resemble their own composite. A 2012-like precursor (anti-correlated with
   ERA5's composite) precedes 4 % of ERA5 events and 10-12 % of model events. This gives the reading *multiple
   pathways, 2012 uncommon*. Under CTM90 (onset 27 June) 2012's precursor is typical (r +0.65, 19 % of ERA5 events),
   so its rarity depends on the onset definition. The wave train, the event diversity and the model's 2012-like rate
   hold under both definitions.
- `34_compute_and_plot_ridge_persistence.ipynb` - what keeps a central U.S. ridge in place. Ridge episodes (ridge-box
   eddy Z500 >= 18 m, starting 1 June-15 July) in ERA5 and the 1 May hindcasts. Their length is regressed on the
   first-day state (downstream and upstream eddy Z500, phase speed, a clear-sky/subsidence index from FSDS, CLDTOT and
   OMEGA500, a dry-land index), and the daily end probability on the state of each day. Also long-minus-short maps and
   the 2012 episode (`util/heatwave_persistence.py`). *Message*: a ridge lasts while the trough upstream stays deep:
   +6.4 percentage points of daily end probability per SD of upstream Z500 in ERA5, +4.3 to +5.5 in the model; the
   downstream ridge helps less; clear sky and dry land are weak day to day; no model term differs from ERA5. On the
   first day ERA5's episodes last longer with a ridge downstream (+0.96 days per SD), a link the model has more weakly.
   2012's upstream trough stayed deep for 13 days (1.8th percentile) and the episode ended when it filled. Run after 33.
- `35_compute_and_plot_circulation_bias.ipynb` - is the missed 2012 stall a circulation bias or a predictability
   limit? June-July eddy Z500 variability, persistence and the frequency of deep 13-day troughs and highs (with the 2012
   trough and the 2012 member rate of hind 18); the mean state (stationary waves Z500* and the 500-hPa geostrophic jet)
   of both sources and the AMIP reference minus ERA5; actual and perfect-model skill of weekly box means at lead weeks
   5-13 (`util/heatwave_circbias.py`). *Message*: the model makes 2012-like troughs more often than ERA5 (3.1-3.2 % of
   13-day windows against 0.6 %), varies 16-25 % too much and persists as long; the 2012 members made the trough at
   about that climatological rate (5.0 %). The jet is 2 degrees poleward; stationary-wave biases are a few metres.
   Perfect-model skill is 0-0.25 from week 5 on and actual skill is near zero: a predictability limit, not a bias.
   Run after 33, 34 and `hind_heatwave_2012` 18.

## Running

Parameter cell (tagged `parameters`): `DIAGNOSTIC_OUTPUT_ROOT`, `OBSERVATION_ROOT`, `S2S_HINDCAST_ROOT` (hindcast
root, `<case>/<ENxx>/post`), `ERA5LAND_ROOT`, `AMIP_ROOT` (compatibility check), `WORKFLOW_NAME =
"s2s_heatwave_history"`, `CASE_OVERRIDES` (changes to the `HeatwaveHistorySettings` defaults), `FORCE_COMPUTE` /
`FORCE_INPUTS`. Products are saved with the settings they were computed from and read back when unchanged; the first
run reads 2 x 390 members (about an hour with 16 workers). In 10-12 and 20-23 `FORCE_COMPUTE` recomputes only that notebook's
products (`PRODUCTS`, passed as `HeatwaveHistory(..., force_products=...)`); `FORCE_INPUTS` re-reads and recomputes
everything. Their shared figure settings (`FIGURE_FORMAT`, default `"pdf"`, DPI, fonts) and the
per-plot setup lines (`FIGSIZE`, file name, title) can be edited and the plot cells rerun without recomputing; each
section names its metric with `ASPECT` (`HH.ASPECTS`) or `METRIC` (`HH.EVENT_METRICS`).

**Heat-wave definition** (`heatwave_definition`): the primary `"CTX90"` uses daily maximum T2m (TREFHTMX) and the
Perkins-Alexander CTX90pct criterion: at least 3 consecutive days above the calendar-day 90th percentile, estimated
with a centered 15-day window. Detecting events in the central-U.S. regional-mean series is our spatial adaptation.
`"CTM90"` (daily mean, TREFHT) is a study-specific sensitivity, not a named Perkins-Alexander index; `"CTN90"`
(daily minimum, TREFHTMN) is another sensitivity based on their CTN90pct definition. EHF is not evaluated. Set a
sensitivity with
`CASE_OVERRIDES={"heatwave_definition": "CTM90"}`; definitions other than the main one write to the subfolder
`<definition>/` of the data and figure folders, and every figure names its definition in the bottom-right corner. The ERA5 TREFHTMX /
TREFHTMN files (`ERA5/1x1/daily`) are the UTC-day extremes of the hourly 2-m maximum / minimum temperature.
