# `s2s_heatwave_history`

Heat-wave onset over the central U.S. (35-45N, 105-85W land) in the 1980-2018 May-1 fully coupled E3SMv3 S2S
hindcasts (WCYCL20TR; Reanalysis = BruteForce and FOSIRL = JRA55_FOSIRL; 39 years x 10 members, daily output
1 May-31 July), against ERA5 and ERA5-Land. This analysis is the first three steps of a broader story; the fourth,
targeted initialization tests, is in [`hind_heatwave_2012`](../hind_heatwave_2012/README.md).

## Storyline

1. **Heat-wave and process representation (01-03).** Can E3SMv3 reproduce central U.S. heat-wave characteristics? In the
   study's adapted five-aspect metrics, HWN (event count), HWF (total event days) and HWD (longest event duration)
   are broadly represented; HWM (mean daily anomaly across events) and HWA (hottest-day anomaly in the highest-mean
   event) are about 22-25% too high for CTX90 (the CTM90 sensitivity is smaller). The land-atmosphere coupling is
   misrepresented beyond the member spread: soil water drives latent heat too strongly (TCI), and temperature follows
   evaporative fraction too weakly in the humid East (EF-T). This establishes what the model can generate, not whether
   it can forecast the observed events.
2. **Observed-event onset prediction (04-05).** Does realistic event generation translate into prediction of observed
   onsets? No reliable onset-timing skill emerges (05); weekly hot-day skill is limited to June and June-July aggregate
   skill is weak, highest in the West and Southwest and, within regions, where the model's own coupling is strong (04).
3. **Physical diagnosis: 2012 (06-10).** Which conditions associated with the observed 2012 event were missing?
   The event was exceptional in observed land dryness and peak intensity, while the overall forecast miss was
   typical. Forecasts lacked the observed ridge and dry land state; after controlling for event selection, there is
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
definitions; section 7: hypothesis status, CTM90 robustness and paper figure order). Run 01 first (it reads the
hindcasts once and caches the regional series), then 02-10 in any order; each notebook reads or rebuilds what it
needs.

## Notebook map

### 1. Heat-wave representation

- `01_compute_and_plot_reference_and_drift.ipynb` - lead-dependent reference, drift and 90th percentile (leave one
   year out); compatibility of the May-1 drift with the AMIP bias of the 2012 study. *Message*: the coupled runs drift
   warm with lead (daily maximum +2.4 to +3.0 K, daily mean +2.3 to +2.8 K by 27 June against +1.0 K AMIP); the
   May-1 reference stays in this directory, and the AMIP check is context, not a correction of the F20TR runs.
   Absolute context: model EF about 0.1 below ERA5's from the first days; ELM root-zone water varies less than half
   as much as ERA5-Land's (soil-water anomalies are compared in SD units).
- `02_compute_and_plot_event_representation.ipynb` - heat wave events 1 June-31 July against ERA5 (model and observed
   thresholds) and onset-aligned composites, with the box, CONUS-mean and eddy ridge; calendar-matched comparison and
   EF / sensible / latent heat before, during and after the onset. *Message*: frequency, duration, antecedent rain,
   the pre-onset EF anomaly and the eddy ridge are realistic (unchanged by matching ERA5's onset calendar); absolute EF
   is about 0.1 lower throughout and the onset-week evaporation drop is larger; onsets are too strong (Tmax warming
   across the onset +14-16 %, onset-phase intensity +22-25 %; daily mean: warming realistic, intensity +15-20 %),
   with a CONUS-wide height rise rather than a much stronger wave; model soil dries later than ERA5's. The five heat
   wave aspects adapted from Perkins and Alexander's labels (HWN, HWF, HWD, HWM, HWA): event count, total event days and
   longest-event duration are broadly represented; HWM (mean of event-mean daily anomalies) and HWA are 22-25 % too
   high (daily mean 16-19 %). The
   event-level mean duration reported above is distinct from HWD, the longest event in each season.

- `03_compute_and_plot_coupling_representation.ipynb` - June-July land-atmosphere coupling on the 1-degree CONUS
   cells for ERA5 / ERA5-Land and every member: EF-T (minus the correlation of evaporative fraction and temperature)
   and TCI (soil water to latent heat), maps, NOAA climate-region means with the member range, bias and pattern
   correlation. *Message*: TCI too strong almost everywhere (CONUS 16.3 against 9.5 W m-2, most in the Plains,
   Southwest and South), EF-T too weak in the humid East (Ohio Valley, Northeast, Southeast, Upper Midwest); ERA5 is
   outside the member range for TCI almost everywhere and for EF-T in the East and both sources agree, so it is model physics, not initialization.

### 2. Observed-event onset prediction

- `04_compute_and_plot_forecast_skill.ipynb` - skill across aggregation levels (weekly hot days, June-July hot days
   and heat wave days, mean anomaly: ACC, detrended ACC, MSSS, CRPSS) and where it is: per-cell June-July ACC by NOAA
   climate region and by observed or the model's own coupling tercile. *Message*: weak June-July information (hot
   days ACC 0.32 / 0.24, mean anomaly 0.35 / 0.37), weekly hot days skilful in June only; highest in the West and
   Southwest; within regions the observed coupling contrast is largely the warming trend, but cells where the model's
   own TCI is strong keep higher skill after detrending (an association, not a demonstration that the model's too
   strong coupling produces the skill).
- `05_compute_and_plot_onset_timing.ipynb` - onset probability (BSS, ROC by half-month) and matched - chance per
   observed event. *Message*: no onset timing (event-day BSS -0.03 / -0.05, matched - chance -0.04 / +0.01); a hint
   only for late June (Reanalysis ROC 0.69).

### 3. Physical diagnosis: 2012

- `06_compute_and_plot_2012_placement.ipynb` - 2012 among the observed events and their forecasts; the implication
   table; 2012 ranked among one population of 31 events (`history_2012_ranking.csv`: rank, n, direction, root-zone
   absolute and calendar percentile). *Message*: the 2012 forecast miss is typical; the observed 2012 event (Tmax: 23 June-7 July, the highest peak and
   largest cumulative threshold exceedance (K days) of 1980-2018) is extreme in land preconditioning, with the eddy ridge building with
   the onset (93rd percentile in the onset phase) under low CONUS-wide heights.
- `07_compute_and_plot_onset_sensitivity.ipynb` - the bridge to the 2012 study: T2m(onset) = a ridge + b EF(pre-onset)
   on fixed calendar windows (no event selection), within and across years, against ERA5; its seasonality and
   linearity in EF. *Message*: 0.68 K per 10 m of eddy ridge and -0.40 K per 0.1 EF for Tmax (daily mean 0.65 /
   -0.30), close to ERA5; out of sample the model's slopes predict ERA5 as well as ERA5's own, in the dry tail too
   (RMSE 1.49 against 1.54 K), which members populate (19 % of windows). `../hind_heatwave_2012` notebook 15 reads the coefficients of its own heat wave definition
   (main CTX90, Tmax; CTM90 as the sensitivity) on the window at the definition's detected 2012 onset ("2012 onset
   window": 23 June, a = 0.65, b = -0.49 for Tmax; 27 June, 0.62 / -0.29 for the daily mean).
- `08_compute_and_plot_2012_member_diagnosis.ipynb` - why the 2012 onset signal is weak, member by member on the
   fixed observed onset (Tmax 23 June; daily mean 27 June): timing (+-3/5/7 days, chance rate), circulation, land, three alignments against
   the other years' chance baseline, the onset regression fitted without 2012. *Message*: mostly the wrong
   circulation (no member reaches 75 % of ERA5's ridge with Tmax, 2 of 20 with the daily mean; none sustains it) with no member getting the land drying; timing
   is better than chance and members' T2m follows their own ridge and EF; ERA5 2012 is +3.3 K (daily mean +2.3 K)
   warmer than its ridge and EF imply, but selected events exceed the regression in the model too (10), so this is
   mostly selection (+0.6 K above its own matched members).
- `09_compute_and_plot_2012_circulation_and_land.ipynb` - the circulation fields and the land and energy state
   behind 08 on fixed windows (27 Jun-4 Jul and the week before, independent of the definition): eddy Z500 / T2m / 850 hPa wind anomaly maps and a Hovmoller, member circulation classes (weak,
   mistimed, misplaced), root-zone (0-100 cm) soil water and the surface energy budget, and 08's regression with
   root-zone soil water and FSDS; ridge displacement against amplitude (shift search); absolute and anomaly surface
   energy; the land error from 1 May; a held-out test of the extended regression. *Message*: a third of the members
   have a wave of ERA5's strength 800-1400 km away, half have no observed-like wave, none persists over the central
   US; the root-zone error is half initial (one land state at the 45th percentile against ERA5-Land's 8th) and half
   later re-wetting; members are as evaporation-limited as ERA5 in absolute EF but get less radiation; root-zone
   dryness and sunshine improve held-out predictions in all years, and ERA5 2012 is then consistent with the
   extended regression (Tmax residual +3.3 -> +0.8 K; daily mean +2.3 -> +0.5 K).
- `10_compute_and_plot_all_event_diagnosis.ipynb` - step 5 of the 2012 diagnosis: 08's member diagnosis and its
   regression without the event's year for every observed event 1980-2018, with a selection control (members
   matched to the event). *Message*: timing is at chance in general (2012 at the 88th percentile); 2012 stands out
   in circulation (no member with 75 % of a top-decile eddy ridge, 4 of 30 events alike), not in land response; the
   ERA5 residual beyond ridge and EF is mostly selection (matched members exceed the regression by +1.9 K, ERA5 by
   +1.65 K; 2012 +0.6 K beyond its matched members) and does not grow with pre-onset dryness.

## Running

Parameter cell (tagged `parameters`): `DIAGNOSTIC_OUTPUT_ROOT`, `OBSERVATION_ROOT`, `S2S_HINDCAST_ROOT` (hindcast
root, `<case>/<ENxx>/post`), `ERA5LAND_ROOT`, `AMIP_ROOT` (compatibility check), `WORKFLOW_NAME =
"s2s_heatwave_history"`, `CASE_OVERRIDES` (changes to the `HeatwaveHistorySettings` defaults), `FORCE_COMPUTE` /
`FORCE_INPUTS`. Products are saved with the settings they were computed from and read back when unchanged; the first
run reads 2 x 390 members (about an hour with 16 workers).

**Heat-wave definition** (`heatwave_definition`): the primary `"CTX90"` uses daily maximum T2m (TREFHTMX) and the
Perkins-Alexander CTX90pct criterion: at least 3 consecutive days above the calendar-day 90th percentile, estimated
with a centered 15-day window. Detecting events in the central-U.S. regional-mean series is our spatial adaptation.
`"CTM90"` (daily mean, TREFHT) is a study-specific sensitivity, not a named Perkins-Alexander index; `"CTN90"`
(daily minimum, TREFHTMN) is another sensitivity based on their CTN90pct definition. EHF is not evaluated. Set a
sensitivity with
`CASE_OVERRIDES={"heatwave_definition": "CTM90"}`; definitions other than the main one write to the subfolder
`<definition>/` of the data and figure folders, and every figure names its definition in the bottom-right corner. The ERA5 TREFHTMX /
TREFHTMN files (`ERA5/1x1/daily`) are the UTC-day extremes of the hourly 2-m maximum / minimum temperature.
