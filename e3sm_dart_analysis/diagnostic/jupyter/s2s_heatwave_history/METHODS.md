# `s2s_heatwave_history`: heat wave onset in the 1980-2018 May-1 coupled E3SMv3 S2S hindcasts

**Purpose: background for the 2012 study** ([`../hind_heatwave_2012`](../hind_heatwave_2012/METHODS.md)): does
E3SMv3 represent heat wave onset over the central U.S. in general (frequency, duration, warming across the onset,
intensity, antecedent rain / soil water / evaporative fraction, the ridge), does it forecast the observed events at
1-3-month leads, and is 2012 an exceptional or an ordinary case?

**A different system from the 2012 hindcasts.** These are fully coupled WCYCL20TR hindcasts (interactive ocean and
sea ice, one start on 1 May, BruteForce / FOSIRL initial states, 10 members); the 2012 study uses F20TR hindcasts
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

Notebooks: `01_compute_and_plot_reference_and_drift.ipynb` (reference and compatibility), `02_compute_and_plot_event_representation.ipynb` (representation), `03_compute_and_plot_forecast_skill.ipynb` (skill), `04_compute_and_plot_2012_placement.ipynb` (2012 placement and implication) for sections 1-2; `05_compute_and_plot_onset_sensitivity.ipynb` (section 3, the bridge to the 2012 study); `06_compute_and_plot_2012_member_diagnosis.ipynb` (section 4, the 2012 onset member by member); `07_compute_and_plot_2012_circulation_and_land.ipynb` (section 5, the 2012 circulation and land state). Settings `HeatwaveHistorySettings`
(`configs/hind_lead_eval_cases.py`), methods and products `util/heatwave_history.py`; outputs `data/` and
`figure/s2s_heatwave_history/`. Region, ridge box and event rules are those of the 2012 study.

## 1. Data and methods

* **Hindcasts**: the E3SMv3 S2S hindcasts (`HeatwaveHistorySettings`; fully coupled WCYCL20TR with interactive ocean
  and sea ice, ne30pg2/r05/IcoswISC30E3r5; the 2012 F20TR hindcasts instead prescribe SST and sea ice),
  two sources: Reanalysis (BruteForce) and FOSIRL (JRA55_FOSIRL); start 1 May 1980-2018, 10 members (EN00-EN09),
  daily output 1 May-31 July (lead 1-92; 2-year runs, only the first summer used). 390 integrations per source; FOSIRL
  has no daily land output in 9 years (its land variables are NaN there). Root: notebook input `S2S_HINDCAST_ROOT`.
* **Observations**: ERA5 1-degree daily means (TREFHT, PRECT, LHFLX, SHFLX, Z500) and ERA5-Land soil water above
  10 cm (joint_v1, ELM layers, summed over 0-10 cm; model SOILWATER_10CM).
* **Series**: regional daily means over the land of 35-45N, 105-85W (Z500 over the ridge box 35-50N, 110-80W, all
  points), as in `hind_heatwave_2012`; EF = LHFLX / (LHFLX + SHFLX) of the regional means.
* **Reference (leave one year out)**: for scored year Y, the climatology and the 90th percentile of every calendar day
  (= lead day) come from the other 38 start years, pooled over +-7 days (and over members for the model). The model
  climatology minus ERA5's is the lead-dependent drift. The 2012 row is built without 2012. No detrending (the
  1980-2018 warming stays in both).
* **Thresholds (detection)**: *observed*: raw model T2m above ERA5's percentile, T_m - mu_ERA5 > Q90_ERA5 - mu_ERA5
  (can the model reach the observed magnitude?); *model*: T_m - mu_m > Q90_m - mu_m, the hindcasts' own percentile
  and climatology, drift removed (an unusual event for the model's own climate). Both kept.
* **Heat wave definition** (`heatwave_definition`): the temperature behind the detection and every T2m metric.
  Default CTM90 (daily mean TREFHT; the results below). CTX90 (daily maximum: model TREFHTMX, ERA5 the UTC-day maximum
  of the hourly mx2t) is the CTX90pct of Perkins and Alexander (2013); CTN90 uses the daily minimum. Same window,
  percentile and minimum duration; outputs in the subfolder `<definition>/`.
* **Detection and diagnostic references are separate** (`event_metrics`, `event_table`; since 2026-12-15).
  The threshold only selects the event days. Every event diagnostic without suffix (T2m peak, onset-phase and
  pre-onset anomaly, warming across the onset, and all process anomalies) and every composite is against the
  series' own climatology for both thresholds. `accumulated_exceedance` and the `*_detect` columns (peak,
  onset-phase, pre-onset T2m and warming) use the detection reference; for the observed threshold they include the
  lead-dependent drift (it changes by about 0.4 K over the pre-onset week, so even the warming differs). Before
  this, the observed-threshold T2m metrics and the T2m composite were against the ERA5 climatology while the
  process anomalies and titles said each one's own.
* **Events**: at least 3 days above the threshold, onset 1 June-31 July. Metrics as in `hind_heatwave_2012` notebooks 04/11: duration,
  peak, onset-phase anomaly (onset to peak), pre-onset anomaly (7 days), warming across the onset, accumulated
  exceedance; rain over the 30 days before, soil water over the 3 days before, EF, SHFLX and the ridge over the
  pre-onset week, the ridge over the onset phase. Process anomalies are against each one's own climatology.
* **Ridge indices** (as in the 2012 study): the *ridge-box* Z500 anomaly (35-50N, 110-80W), the *CONUS mean*
  (map box 24.5-50.5N, 125.5-65.5W) and the *eddy ridge* (box minus CONUS mean). The box index cannot separate a
  stronger wave from a domain-wide height rise (a column 1 K warmer between 1000 and 500 hPa is about 20 m
  thicker); the eddy ridge can.
* **Representation** (dates ignored): statistics of ERA5 events against member events; ratio (heat metrics) or
  difference (process anomalies) with the interval from the same resampled years. Onset-aligned composites compare
  ERA5 and model events selected by the same threshold crossing (like with like).
* **Skill**: daily member fraction above the threshold and inside a heat wave; BSS against the leave-one-year-out
  climatological frequency, ROC area, by half-month window and for June-July; ACC of the window-mean ensemble-mean
  anomaly. Per observed event: matched (an event within +-7 days) minus the chance rate of the member series
  (`onset_metrics`, `hind_heatwave_2012` notebook 04), and the member warming at the observed onset.
* **Clustering**: members share the verifying year; every interval (5-95 %) resamples start years with all their
  members, never members as independent events.
* **2012 placement**: the observed 2012 event (largest accumulated exceedance from June against the 1980-2018
  threshold) ranked among all ERA5 events; the 2012 forecast (matched - chance, member warming) among the forecasts
  of the other observed events.
* **Implication** (`implication`): onset warming systematically too weak (model-threshold warming ratio, 95 % bound
  below 0.8) -> a common forecast-system / process deficiency; otherwise realistic warming but observed events poorly
  timed (matched - chance, 5 % bound at or below 0) -> predictability, atmospheric evolution and probability skill;
  otherwise represented in general but not in 2012 (2012 matched - chance below the 10th percentile of the other
  events) -> the 2012 circulation and land preconditioning. The table reports the evidence; the reading is ours.
* **Transfer of the reference**: the May-1 drift is compared with the AMIP bias (`model_climatology`) that `hind_heatwave_2012`
  notebooks 04-14 remove from the F20TR hindcasts (2001-2014 without 2012). A different system (fully coupled, interactive
  ocean and sea ice, initialized 1 May) drifts differently, so the May-1 reference is not used for the May 16-31 F20TR starts unless the two agree.
* **Not done**: a May-1 reanalysis-atmosphere / DART-land experiment (no May-1 DART land state exists: the May
  cycling starts on 16 May); the May 16-31 factorial stays the controlled design.

## 2. Results

**First results (2026-12-15, 1980-2018, both sources; 5-95 % year-resampled intervals).**

| Aspect | ERA5 | Reanalysis | FOSIRL | Reading |
|---|---|---|---|---|
| events per summer, model threshold (ERA5 threshold) | 0.80 | 0.85 (3.09) | 0.85 (3.04) | model threshold: realistic frequency; raw model: about 4 x too many (drift) |
| duration (days), model threshold | 4.8 | 5.0 | 4.8 | realistic |
| ERA5-threshold events: onset-phase T2m, own climatology (detection reference) (K, median) | 3.84 | 1.86 (4.87) | 2.07 (4.84) | against the model's own climate these "events" are half of ERA5's: drift, not heat waves |
| warming across the onset (K, median) | 2.83 | 3.02 (ratio 1.07, 0.91-1.21) | 3.09 (1.09, 0.92-1.23) | **realistic** |
| onset-phase / peak anomaly (K, median) | 3.84 / 4.46 | 4.59 / 5.14 | 4.58 / 5.20 | 15-20 % too strong |
| antecedent rain / pre-onset EF anomaly | -0.48 mm/day / -0.027 | -0.40 / -0.024 | -0.50 / -0.029 | same preconditioning as ERA5 |
| pre-onset soil water anomaly (kg m-2, 0-10 cm) | -2.7 | -1.3 | -1.5 | half of ERA5's drying |
| ridge-box Z500 anomaly pre-onset / onset phase (m) | +22 / +42 | +25 / +59 | +23 / +58 | onset-phase box +17 / +15 m (significant) |
| eddy ridge pre-onset / onset phase (m) | +11 / +34 | +14 / +39 | +13 / +37 | **wave as in ERA5** (onset phase +5 / +4 m, -4 to +10) |
| CONUS-mean Z500 pre-onset / onset phase (m) | +9 / +9 | +14 / +17 | +12 / +17 | **domain-wide rise +8 m** (2 to 14): most of the box excess |
| composites (days -20 to +10) | | | | soil drying starts later (ERA5 -1.3 kg m-2 at day -20, model -0.4); model EF keeps falling through the event |
| pre-onset EF (raw) | 0.74 | 0.63 | 0.63 | the coupled model is drier in absolute terms |
| matched - chance, 31 observed events | | -0.05 (-0.08 to -0.02) | +0.02 (-0.01 to +0.05) | **no timing information** |
| member warming at the observed onsets (K) | 2.8 | about 0 | about 0 | observed onsets not forecast |
| event-day BSS / ROC area, June-July (model threshold) | | -0.09 / 0.54 | -0.10 / 0.53 | no probabilistic skill beyond climatology |
| ACC of the June-July mean anomaly | | 0.31 (0.07-0.53) | 0.35 (0.09-0.56) | some seasonal-mean skill |

* **Implication: realistic warming, observed events poorly timed** for both sources. The model represents
  heat wave onset (frequency, duration, warming, rain/EF preconditioning and the ridge all as in ERA5, the onset-phase
  intensity even 15-20 % too strong). The eddy ridge (the wave) is as in ERA5; the onset-phase excess of the box
  index (+15-17 m) is mostly a CONUS-wide height rise (+8 m) that grows through the event, consistent with a
  warmer, thicker column over a wider area rather than a stronger wave. Before onset the model soil dries later
  than ERA5's (most of it in the final week): model onsets lean on the atmosphere more than on weeks of land drying. It does not place the observed events at 1-3-month leads: matched - chance is
  zero, BSS below zero, members do not warm at the observed onsets.
* **Role: supporting, not calibrating.** The May-1 hindcasts are a different system (fully coupled with interactive
  ocean and sea ice where the F20TR runs prescribe SST and sea ice; one start on
  1 May, BruteForce / FOSIRL initial states, 10 members, a different drift) from the F20TR 2012 hindcasts of
  `hind_heatwave_2012`. They show that the model *family* can produce realistic onsets and that observed onsets are rarely placed
  at these leads, which makes weak timing in 2012 unsurprising; they do not set thresholds, references or expected
  skill for the 2012 experiments, and they do not show why the 2012 hindcasts miss the onset (`hind_heatwave_2012/METHODS.md` sections 4b and 5).
  The boundary conditions also differ in information: the F20TR runs are given the observed SST and sea ice of the
  forecast period (information about the target dates), while the coupled runs must predict them and can drift
  (the +2.3 to +2.8 K warm drift by 27 June, below). Coupled skill is therefore not an upper or lower bound for the
  F20TR runs, and ocean-atmosphere feedbacks present here are absent from the F20TR runs.
* **2012 is not an exceptional forecast failure**: its forecast sits at the median of the other observed events
  (matched - chance percentile 0.50 Reanalysis, 0.46 FOSIRL). What is exceptional is **the observed event**: with the
  1980-2018 threshold it also starts on 27 June (to 7 July, 11 days); among the 31 ERA5 events of 1980-2018 it is
  the longest but one (96th percentile), has the largest accumulated exceedance (100th), the driest antecedent rain
  (0th), soil water (4th) and EF (4th) and the largest pre-onset sensible heat (100th). The ridge depends on the
  index: the box index is ordinary before the onset (54th) and weak in the onset phase (36th), but the CONUS mean is
  low (onset phase 32nd), and the **eddy ridge is strong before the onset (+28.5 m, 86th percentile, 5th of 31)** and
  median in the onset phase (50th). The 2012 onset was land-preconditioned to an extreme with the wave already in
  place a week earlier, not under an ordinary circulation: both the land and an early ridge set it up.
* **Transfer of the reference: no.** The May-1 coupled hindcasts drift warm faster than the AMIP bias that `hind_heatwave_2012`
  notebooks 04-14 remove: TREFHT +2.8 K (Reanalysis) / +2.3 K (FOSIRL) on 27 June against +1.0 K for AMIP; ridge-box Z500
  +39 / +33 m against +28 m. The May-1 reference is used only within this directory.
* **Caveats**: 31 observed events in 39 years; FOSIRL soil water missing in 9 years; no detrending.

## 3. The onset sensitivity: a bridge to the 2012 study (notebook 05)

**Purpose.** Link the two directories through a property of the shared atmosphere-land model rather than through
skill: how strongly the onset-phase temperature depends on the ridge and on the pre-onset land state. Estimated
here from many member-years; applied to the 2012 factorial in `../hind_heatwave_2012` notebook 15 (METHODS
section 5b there).

**Design.** Fixed calendar windows, no event selection (as the fixed-date design of the 2012 study): onset days
every 5 days from 1 June to 21 July, plus 27 June (the 2012 onset); onset phase = the onset day and 7 after, pre-onset
week = the 7 days before. Per member-year and window, anomalies against the leave-one-year-out climatology:
onset-phase T2m; ridge-box Z500 and the eddy ridge (minus the CONUS map-box mean, read for every member,
`history_z500dom_*.nc`); pre-onset EF = LH / (LH + SH) of the regional means (anomaly and absolute), sensible heat,
soil water; 30-day antecedent rain. Fit `T2m(onset) = a ridge / 10 m + b EF / 0.1` after fixed effects: `within`
(year x window x source; member departures from the year's ensemble mean, the analogue of the 2012 member
departures from their configuration-and-start mean) and `total` (window x source; comparable with ERA5). Intervals
5-95 %, start years resampled. Nonlinearity: b within terciles of absolute EF; T2m residual after the ridge binned
by absolute EF.

**Results (2026-12-15).**

| | a, eddy ridge (K / 10 m) | a, box ridge | b (K / 0.1 EF), eddy ridge |
|---|---|---|---|
| coupled S2S, within, all windows (sources pooled) | 0.65 (0.64-0.66) | 0.43 | -0.30 (-0.35 to -0.24) |
| coupled S2S, within, 2012 window | 0.62 (0.59-0.66) | 0.41 | -0.29 (-0.42 to -0.17) |
| coupled S2S, total, all windows | 0.65 | 0.44 | -0.35 (-0.41 to -0.30) |
| ERA5, total, all windows (39 years) | 0.55 (0.48-0.63) | 0.43 | -0.40 (-0.71 to -0.03) |

* The sensitivity is stable: the two sources agree (Reanalysis / FOSIRL b -0.31 / -0.28), `within` and `total`
  agree, and the model's a and b are within the ERA5 intervals. The ridge alone explains most of the spread
  (standardized 0.76 against -0.10 for EF; ridge and EF nearly uncorrelated, r = -0.04; fit r = 0.77).
* b is negative from 6 June on and strengthens into July (-0.17 on 6 June, -0.30 late June, -0.48 on 11 July); the
  1 June window is positive (+0.32), before the evaporative regime sets in.
* Close to linear in absolute EF over 0.54-0.75 (binned residual +0.40 K to -0.31 K); tercile slopes -0.30, -0.14
  (interval includes 0), -0.25 (wettest, EF 0.69-0.85).
* ERA5 2012: pre-onset EF 0.644 (anomaly -0.124, the driest part of the model's range), ridge +40 m (eddy +36 m),
  onset-phase T2m +5.0 K.

## 4. Why the 2012 onset signal is weak: member-by-member diagnosis (notebook 06)

**Question.** Wrong circulation, wrong land state, wrong timing, or a wrong temperature response given those?
**Design (fixed before the analysis; `diag_*` settings, `util/heatwave_member_diagnosis.py`).** Reference: the
ERA5 event of 27 June-7 July 2012 (1980-2018 threshold; peak 4 July). Pre-onset week 20-26 June; onset phase
27 June-4 July; soil water the 3 days before. Anomalies against the leave-2012-out, lead-dependent climatology,
absolute values alongside. Timing: each member's nearest onset in 1 June-31 July; matched within +-5 days (primary;
+-3 and +-7 as sensitivity); chance rate = fraction of reference days the member's onsets would match. Alignments:
the same trajectories on the observed onset, on each member's nearest onset, and on matched members only; chance
baseline = the same selection and shift for every other year's members on the 2012 dates. Regression: notebook 05's
`T2m = alpha + a eddy ridge/10 m + b EF/0.1` on the 27 June window, fitted without 2012 (per source, pooled with one
intercept per source, ERA5), leave-one-year-out cross-validated, applied to ERA5 and the 2012 members.

**Results (2026-12-15).**

| Aspect | ERA5 2012 | 20 members (Reanalysis + FOSIRL) | Reading |
|---|---|---|---|
| matched within +-5 days | | 7 (5 + 2); 8 outside, 5 none | above all 38 other years (median 0.15 of members) |
| warming at own onset, matched (K) | 2.6 | 2.4 | amplitude right when an event occurs |
| event days within 27 Jun-7 Jul, matched | 11 | 4.9 (other years 5.3) | **too short** |
| onset-phase eddy ridge (m) | +36 | -33 to +46, mean +0.5; 2 members >= 75 % | **circulation absent in most members** |
| pre-onset EF anomaly / soil water anomaly (kg m-2) | -0.12 / -8.3 | 8 members <= -0.06 / none <= -4.2 | **no member has the land drying** |
| members with both ridge and dry EF | | 0 (r = -0.11) | ridge and land never together |
| regression fitted vs actual T2m (members) | | r = 0.87, mean residual +0.4 SD, none > 2 SD | response consistent with the predictors |
| ERA5 with the model coefficients (K) | fitted 2.7 (ridge 2.3, EF 0.4), actual 5.0 | | **residual +2.3 K (1.7 SD)** |

* **Diagnosis**: the 2012 failure is mainly circulation spread (most members have no late-June ridge, the few
  that do neither sustain it nor have dry land), with the observed land preconditioning absent in every member.
  Timing among members with an event and the temperature response to a given ridge and EF are not the cause.
* **Open**: about half of ERA5's 2012 warmth is outside the ridge-EF framework (persistence, deeper soil,
  advection, radiation), which the members cannot test because none has the observed predictors.
* **Next (targeted)**: done in notebook 07 (section 5). The generalization over all observed events is open.
* Caveats: one event, 20 members; regional means; 0-10 cm soil water only; statistical associations.

## 5. The 2012 circulation and land state (notebook 07)

**Question.** Is the members' ridge too weak, misplaced, short-lived or mistimed; how dry is the root zone and how
is the surface energy partitioned; does a deeper soil or radiation term account for ERA5's residual?
**Design (fixed before the analysis; `field_box`, `rootzone_depth_cm`, `circ_*`, `diag_ridge_fraction`;
`util/heatwave_member_fields.py`).** Notebook 06's reference and windows. Daily anomalies of Z500, T2m and 850 hPa
wind over 20-60N, 170-50W for ERA5 and every 2012 member against each one's leave-2012-out daily climatology
(+-7 days); eddy Z500 = Z500 anomaly minus its CONUS mean each day (the field of the eddy ridge index). Per member,
over CONUS in the onset phase: pattern correlation with ERA5 (cos-lat, centred), amplitude (projection on ERA5's
pattern), the ridge maximum after a 5-point running mean and its distance from ERA5's, the best-matching 8-day
window within +-10 days. Classes in order: ERA5-like (r >= 0.5, amplitude >= 0.75), weak (r >= 0.5), mistimed
(r >= 0.5 at |lag| >= 3), misplaced (maximum >= 0.75 of ERA5's, > 1000 km away), other. Land: 0-100 cm soil water
from ELM `H2OSOI` and from ERA5-Land on the same ELM layers and depth weights; FSDS, FSNS, FLNS, RN = FSNS - FLNS,
LH, SH; regional means for every year and member, leave-one-year-out anomalies, 2012 percentiles among the other
years (model: all members). Residual: 06's pooled regression with root-zone soil water (3 days before, standardized
by each source's SD), onset-phase FSDS, RN, and soil water + FSDS.

**Results (2026-12-15).**

| Aspect | ERA5 2012 | 20 members | Reading |
|---|---|---|---|
| circulation classes (onset phase) | | 0 ERA5-like, 2 weak, 5 mistimed (+-3-10 d), 12 misplaced (7 on the CONUS edge), 1 other | ridges exist but are not anchored over the central US |
| ensemble pattern correlation / amplitude | 1 / 1 | 0.00 / 0.00 | no shared 2012 circulation signal |
| root-zone soil water, 1 May (percentile) | 8th (-23 kg m-2) | 45th, one state for all members (spread 0.02 kg m-2) | **the land initial state missed the spring deficit** |
| root-zone, 3 days before onset | 0th (-60 kg m-2, -3.0 SD) | 5 of 20 below the 10th; deficits at most 17 kg m-2 | |
| model vs ERA5-Land 1 May root zone, 1980-2018 | | r = 0.71 (Reanalysis), 0.74 (FOSIRL) | the initial state usually follows the observed anomaly |
| onset-phase FSDS / RN / SH / LH (W m-2) | +38 (100th) / +13 / +15 / -7.5 | +5 / 0 / +4 / -3 | sunniest late June of 39 years |
| ERA5 residual: ridge + EF | +2.3 K (1.7 SD), CV R2 0.56 | | |
| + root-zone soil water / + FSDS / + RN | +1.6 / +1.2 / +2.1 K | | |
| + root-zone soil water + FSDS | **+0.5 K (0.4 SD)**, CV R2 0.68 | | ERA5 2012 fits the model's statistics |

* **Diagnosis**: two failures that never meet in a member: ridges that are misplaced or mistimed and do not
  persist over the central US for the observed 11 days, and a land initial state without the observed root-zone
  deficit. With the observed deep-soil dryness and sunshine the observed onset is within the model's statistics.
* Caveats: onset-phase FSDS is partly a response to the ridge (the 0.5 K residual is an upper bound on the
  agreement); ELM and ERA5-Land soil water are compared by percentile or own-SD standardization; FOSIRL `H2OSOI` is
  missing for 1980, 1982, 1983 and 2004-2009 (not post-processed; root-zone fits use 670 of 760 rows); edge maxima
  only bound the ridge position; one event, 20 members.

