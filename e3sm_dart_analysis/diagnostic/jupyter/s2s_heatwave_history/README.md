# `s2s_heatwave_history`

Heat wave onset over the central U.S. (35-45N, 105-85W land) in the 1980-2018 May-1 fully coupled E3SMv3 S2S
hindcasts (WCYCL20TR; Reanalysis = BruteForce and FOSIRL = JRA55_FOSIRL; 39 years x 10 members, daily output
1 May-31 July), against ERA5 and ERA5-Land. Background for the 2012 heat wave study
([`../hind_heatwave_2012`](../hind_heatwave_2012/README.md)): how E3SMv3 represents heat wave onset in general and
where 2012 sits among the observed events. The coupled system differs from the 2012 F20TR hindcasts (prescribed SST
and sea ice): onset representation is used as background, skill and drift are not transferred. Data, methods and
results: [`METHODS.md`](METHODS.md). One diagnostic and one message per notebook; run 01 first (it reads the
hindcasts once and caches the regional series), then 02-08 in any order (each reads or rebuilds what it needs).

1. `01_compute_and_plot_reference_and_drift.ipynb` - lead-dependent reference, drift and 90th percentile (leave one
   year out); compatibility of the May-1 drift with the AMIP bias of the 2012 study. *Message*: the coupled runs drift
   warm with lead (daily maximum +2.4 to +3.0 K, daily mean +2.3 to +2.8 K by 27 June against +1.0 K AMIP); the
   May-1 reference stays in this directory.
2. `02_compute_and_plot_event_representation.ipynb` - heat wave events 1 June-31 July against ERA5 (model and observed
   thresholds) and onset-aligned composites, with the box, CONUS-mean and eddy ridge. *Message*: frequency,
   duration, the rain/EF preconditioning and the eddy ridge are realistic; onsets are too strong (Tmax warming
   across the onset +14-16 %, onset-phase intensity +22-25 %; daily mean: warming realistic, intensity +15-20 %),
   with a CONUS-wide height rise rather than a much stronger wave; model soil dries later than ERA5's. The five heat
   wave aspects of Perkins and Alexander (HWN, HWF, HWD, HWM, HWA): number, heat wave days and longest event
   realistic, magnitude 22-25 % too strong (daily mean 16-19 %).
3. `03_compute_and_plot_forecast_skill.ipynb` - BSS, ROC area, ACC and matched - chance per observed event.
   *Message*: no timing information at 1-3-month leads; some skill in the June-July mean.
4. `04_compute_and_plot_2012_placement.ipynb` - 2012 among the observed events and their forecasts; the implication
   table. *Message*: the 2012 forecast miss is typical; the observed 2012 event (Tmax: 23 June-7 July, the highest peak and
   largest accumulated exceedance of 1980-2018) is extreme in land preconditioning, with the eddy ridge building with
   the onset (93rd percentile in the onset phase) under low CONUS-wide heights.
5. `05_compute_and_plot_onset_sensitivity.ipynb` - the bridge to the 2012 study: T2m(onset) = a ridge + b EF(pre-onset)
   on fixed calendar windows (no event selection), within and across years, against ERA5; its seasonality and
   linearity in EF. *Message*: 0.68 K per 10 m of eddy ridge and -0.40 K per 0.1 EF for Tmax (daily mean 0.65 /
   -0.30), close to ERA5. `../hind_heatwave_2012` notebook 15 reads the coefficients of its own heat wave definition
   (main CTX90, Tmax; CTM90 as the sensitivity).
6. `06_compute_and_plot_2012_member_diagnosis.ipynb` - why the 2012 onset signal is weak, member by member on the
   fixed observed onset (Tmax 23 June; daily mean 27 June): timing (+-3/5/7 days, chance rate), circulation, land, three alignments against
   the other years' chance baseline, the onset regression fitted without 2012. *Message*: mostly the wrong
   circulation (no member reaches 75 % of ERA5's ridge with Tmax, 2 of 20 with the daily mean; none sustains it) with no member getting the land drying; timing
   is better than chance and members' T2m follows their own ridge and EF; ERA5 2012 is +3.3 K (daily mean +2.3 K)
   warmer than its ridge and EF imply, but selected events exceed the regression in the model too (08), so this is
   mostly selection (+0.6 K above its own matched members).
7. `07_compute_and_plot_2012_circulation_and_land.ipynb` - the circulation fields and the land and energy state
   behind 06 on fixed windows (27 Jun-4 Jul and the week before, independent of the definition): eddy Z500 / T2m / 850 hPa wind anomaly maps and a Hovmoller, member circulation classes (weak,
   mistimed, misplaced), root-zone (0-100 cm) soil water and the surface energy budget, and 06's regression with
   root-zone soil water and FSDS. *Message*: members' ridges are misplaced or mistimed rather than absent, and none
   persists over the central US; every member starts from one land state at the 45th percentile while ERA5-Land
   is at the 8th (0th by June); with root-zone dryness and sunshine ERA5 2012 fits the model's statistics (Tmax residual
   +3.3 -> +0.8 K; daily mean +2.3 -> +0.5 K).
8. `08_compute_and_plot_all_event_diagnosis.ipynb` - step 5 of the 2012 diagnosis: 06's member diagnosis and its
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

**Heat wave definition** (`heatwave_definition`, after Perkins and Alexander 2013): `"CTX90"` (default and main,
daily maximum T2m, TREFHTMX, the paper's CTX90pct), `"CTM90"` (daily mean, TREFHT; the sensitivity test, as in
`../hind_heatwave_2012`) or `"CTN90"` (daily minimum, TREFHTMN): at least 3 days above the
calendar-day 90th percentile (15-day window) of that temperature. Set it with
`CASE_OVERRIDES={"heatwave_definition": "CTM90"}`; definitions other than the main one write to the subfolder
`<definition>/` of the data and figure folders, and every figure names its definition in the bottom-right corner. The ERA5 TREFHTMX /
TREFHTMN files (`ERA5/1x1/daily`) are the UTC-day extremes of the hourly 2-m maximum / minimum temperature.
