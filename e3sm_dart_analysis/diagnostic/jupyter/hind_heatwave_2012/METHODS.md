# `hind_heatwave_2012`: data, methods and plan

**Sensitivity of land-atmosphere interactions and heat wave onset to atmospheric and land initialization in
E3SM: the 2012 central U.S. heat wave.** A focused application of the land-atmosphere initialization framework of
[`../hind_lead_eval/METHODS.md`](../hind_lead_eval/METHODS.md). The experiments, members and initial states, the
factorial design and its attribution terms, what else differs between the factorial runs, the time conventions, the
observations, the climatologies and the bias treatments are defined there (sections 1-5) and used unchanged here.
Code: settings `HeatwaveSettings` (`configs/hind_lead_eval_cases.py`), products `util/heatwave_workflow.py`, methods
`util/heatwave_case.py`; outputs `data/hind_heatwave_2012/` and `figure/hind_heatwave_2012/`. Last revised 2026-12-21.

## 1. Question, hypotheses and scope

**Question.** How do atmospheric and land initialization influence the subsequent evolution of land-atmosphere
interactions and the onset of the 2012 central U.S. heat wave? *Subsequent evolution*: the experiments change the
initial states, not the model's coupling formulation.

**Three linked questions.**

1. **How does initialization change the antecedent environment?** Circulation, precipitation and surface radiation;
   root-zone soil moisture and its persistence; near-surface temperature and humidity: what information survives
   from the initialization to the onset (10, 11).
2. **How do those changes affect land-atmosphere interactions?** The pathway soil moisture -> evaporation and
   sensible heating -> boundary-layer temperature and humidity -> atmospheric response: latent and sensible heat
   fluxes, evaporative fraction, boundary-layer development (LCL; PBL height not yet in the post-processed
   streams) and the circulation (14, section 5). Different temperatures, or a nonzero factorial interaction, do not
   by themselves show a change of coupling strength; a claim about coupling needs the land-flux-atmosphere
   *relationships* to change (per-configuration slopes and their differences, 11). Hence "changes in land-atmosphere
   interactions", not "changes in coupling strength".
3. **Do these pathways affect the onset?** Onset timing and event probability, the rapid warming across the onset,
   the onset-phase intensity, the early false events (04, 06), with diagnostics aligned on the observed onset and on
   each member's own onset, to separate timing errors from weak event development (11).

**How the experiments answer them** (main set: E3SM-CLIM/CLIM, E3SM-ERA5/DATM, E3SM-DART/DART; secondary: E3SM-DART/CLIM, E3SM-CLIM/DART):

| Comparison | Question |
|---|---|
| CLIMO_LND - CLIM_BASE (E3SM-DART/CLIM - E3SM-CLIM/CLIM) | what does the DART atmosphere change, with a climate-state land? |
| CLIMO_ATM - CLIM_BASE (E3SM-CLIM/DART - E3SM-CLIM/CLIM) | what does the DART land change, with a climate-state atmosphere? |
| DA_COUPLED - CLIMO_LND (E3SM-DART/DART - E3SM-DART/CLIM) | what does the DART land change, under the DART atmosphere? |
| DA_COUPLED - CLIMO_ATM (E3SM-DART/DART - E3SM-CLIM/DART) | what does the DART atmosphere change, under the DART land? |
| DA_COUPLED - ERA5CLIMFILL (E3SM-DART/DART - E3SM-ERA5/DATM) | do the combined changes improve the onset relative to the CAPT-like reference? |

The factorial interaction (CLIM-DART 2 x 2) tests whether the effect of the land initialization depends on the
atmospheric initialization, and vice versa; process diagnostics explain that dependence physically. E3SM-DART/DATM and
E3SM-ERA5/DART (`heatwave_2012_strategy`) are supplementary: they ask whether the land response depends on an ERA5 vs a
DART atmosphere.

**Central hypothesis.** Atmospheric initialization sets the meteorological forcing that maintains or erodes the land
memory, while land initialization sets the surface-energy partitioning; their combined evolution decides whether
initialization contributes to realistic onset warming. The results may support this pathway, show that it breaks
down, or show that the atmospheric trigger dominates; each is a result, whether or not E3SM-DART/DART outperforms
E3SM-ERA5/DATM.

**Bounded objective.** The EAM-DART analyses exist for May 2012 only (the cycled DART run ends on 1 June), so the
onset of 27 June cannot be tested at short range. The defensible objective is: *assess whether EAM-DART
initialization provides subseasonal heat-wave-onset information through atmospheric evolution and land-surface
memory*. It is not a test of whether EAM-DART can predict the onset at short range. Section 4b asks whether DART adds
information in May, whether it persists, and whether it reaches the onset through the land.

**Scope.** One event, the four May 2012 starts (the December starts stay in `hind_lead_eval` and its 08a-08d storm
study): a case study of initialization sensitivity, not a climatological evaluation of subseasonal skill. The
2012-2013 AMIP hindcasts (Jan 2012 starts) give SST-forced context only and are kept out of the statistics; the DART
May 2012 cycle and the DATM-forced land run characterize the initial states.

## 2. Experiments and comparison matrix

Four starts (00Z 16, 21, 26, 31 May 2012) x 7 configurations x 20 members = 560 runs of 61 days (to 00Z 16, 21, 26,
31 July). The seven configurations are not one factorial; they form two 2 x 2 designs that share E3SM-DART/DART:

| Design | Y00 | Y10 (DART atmosphere) | Y01 (DART land) | Y11 | A and L measure |
|---|---|---|---|---|---|
| strategy (`dart_vs_capt`) | E3SM-ERA5/DATM ERA5CLIMFILL | E3SM-DART/DATM DA_ATM | E3SM-ERA5/DART DA_LND_CLIMFILL | E3SM-DART/DART DA_COUPLED | what DART adds over the ERA5 strategy |
| information (`lnd_vs_atm`) | E3SM-CLIM/CLIM CLIM_BASE | E3SM-DART/CLIM CLIMO_LND | E3SM-CLIM/DART CLIMO_ATM | E3SM-DART/DART DA_COUPLED | what DART adds over free-running states (close to each component's total contribution) |

Atmospheric effect A = Y10 - Y00, land effect L = Y01 - Y00, interaction I = Y11 - Y10 - Y01 + Y00, total
Y11 - Y00 = A + L + I. I is the non-additivity of the model response, not by itself evidence of more consistent
states. A contrast is read as an atmospheric or land effect only where the initial states differ in that component
alone:

| Component | strategy design | information design |
|---|---|---|
| atmosphere (T, U, V, Q, PS, clouds) | ERA5 vs DART: the factor | CLIM vs DART: the factor |
| land (ELM restart) | DATM-forced ensemble vs DART: the factor | one CLIM state (no land spread) vs DART: the factor |
| ozone, linoz gases, aerosols, chemistry | from CLIM_BASE (ERA5 states) vs DART's own: **enters A** | CLIM vs DART's own: part of the atmosphere factor |
| sea ice (hybrid reference case) | DATM run for Y00, Y10, Y01; DART case for Y11: **enters I and total** (polar) | to check |
| land spread | DATM ensemble (20 states) vs DART (20 states): both ensembles | one CLIM state in Y00 and Y10 vs 20 DART states: **L mixes land information and land spread** |
| namelists (resolved), SST | identical (checked, 21 May EN03) | identical (checked, 21 May EN03) |
| build | same source commit (1542db2265) and modules (gcc-native 12.3, cray-mpich 8.1.30); Y00, Y01 built 11 Nov from the CFS copy (at 1542db2265 until its 14 Nov rebase), Y10, Y11 in Jul-Sep from a scratch copy of the same commit. Not tested bit for bit | same; Y10, Y01 (CLIMO) built 11 Nov, Y00, Y11 in Sep |
| sea ice | as above | each CLIMO set has its own restart set; not resolved (polar only, far from the box) |
| members | BASE EN01-EN20 (Y00) vs the season's 20 DART numbers; exchangeable, used whole | CLIM_BASE EN01 unperturbed + 19 perturbations, CLIMO_ATM 20 perturbations |

### June starts (option, added 2026-12-29)

`HeatwaveSettings.start_set` (`HEATWAVE_START_SETS`): `"may"` (default, the four starts above; every result in this file)
or `"may_june"`, which adds 4 and 9 June 2012 (same members, 61 days, to 4 and 9 August) and extends `obs_period` to
8 August. Status: complete, 20 members of all seven experiments, run and published 2026-12-30 (results in section 7i).
The observed event, first episode and study period are the same for both sets (checked, CTX90 and CTM90).
Outputs go to `may_june/`; the notebooks stop until every configuration of the group has its June post-processing.
The June starts sample shorter leads (17 June, the start of the study period, is lead day 14 and 9; day 33 to 18 for
the May starts), so report May and June separately next to the six-start pool.

### Initial-state sources (checked 2026-12-22)

* **DATM land**: offline ELM runs (`20241109.v3-LR.DATM...`, data atmosphere with active land, ocean and sea ice)
  forced by ERA5 6-hourly streams (`datm.streams.txt.ERA56HR.*` in the archived case: t2m, d2m, sp, 10-m wind,
  convective and large-scale precipitation rates, direct and diffuse downward shortwave, downward longwave), the
  20th-century CO2 series and prescribed aerosol deposition; ELM and MOSART on the 0.5-degree grid
  (`surfdata_0.5x0.5_simyr1850_c200609_with_TOP.nc`).
* **DART**: atmosphere-only ensemble assimilation, 6-hourly, in a coupled EAM-ELM cycle
  (`run_script/3_ne30pg2_dart_atm_en40`): the land restart is passed through each cycle unchanged
  (`rpointer.lnd`), so "DART land" is the ELM state of the cycled ensemble under the analysed atmosphere, not a land
  analysis. Observation files (`observations/NCEP+ACARS+GPS+AIRS/YYYYMM_6H_CESM`, May 2012: 22 kinds): NCEP PREPBUFR
  radiosonde, aircraft, ACARS, satellite winds, marine surface and altimeter, AIRS temperature and humidity, GPS RO
  refractivity. **Not confirmed**: the assimilated subset and the updated state variables of the May 2012 cycle
  (its `eam_dart_input.nml` ran on Compy and is not on Perlmutter; the DART template
  `models/eam-se/work/input.nml` assimilates the upper-air kinds, AIRS and GPS RO, no surface kinds, and updates
  T, U, V, Q, CLDLIQ, CLDICE, PS).

### Hindcast selection

| Set | Use | Reason |
|---|---|---|
| ERA5CLIMFILL, DA_ATM, DA_LND_CLIMFILL, DA_COUPLED (May starts) | **primary**: onset prediction and the A, L, I attribution | the cleanest design: only the atmosphere and land initial states differ by intent; the remaining differences (trace constituents in A, sea ice in I) are named above |
| CLIM_BASE | **primary baseline** | the same model without information about the target dates beyond the prescribed SST: the reference for "does initialization help at all" |
| CLIMO_ATM, CLIMO_LND | **secondary**: the information design | complete states, same namelists, but L mixes land information with land spread (one CLIM land state); report next to, not pooled with, the strategy design |
| HYB_BASE, the removed DA_LND | **excluded** | ERA5 atmosphere without radiative tracers, ozone, aerosols: 6-7 K too cold over land for weeks (`hind_lead_eval/METHODS.md` section 8) |
| December 2011 starts | **excluded** (general evaluation, storm study) | other season and event |
| 2012-2013 AMIP runs (single member, 1 Jan 2012 starts: CTRL1, DART1, ERA51, ERA5BL, ERA5DL, DARTBL, DARTBA, DARTAE, CAPT01) | **context only** | one member each, 6-month lead; the ERA5 ones (ERA51, ERA5BL, ERA5DL) start from the Betacast ERA5 state without tracers and 60-85 K too warm near the ground over high terrain |
| DART May 2012 cycle, DATM-forced land run | **initial-state characterization** | the analyses the initial states come from |

The notebooks select these with `CONFIG_GROUP = "heatwave_2012"` (`CONFIG_GROUPS`: CLIM_BASE, the four strategy
configurations, CLIMO_ATM, CLIMO_LND); `HeatwaveSettings.configs` has the same default. Checked 2026-12-14: no
hindcast in `eam_hindcast` changed after 15 Nov 2026 apart from post-processing.

## 3. Event definition, periods and coverage

* **Region**: land of 35-45N, 105-85W (`HeatwaveSettings.region`; `CENTRAL_US` in the `hind_lead_eval` land
  notebooks).
* **Observed event** (01; heat wave definition `heatwave_definition`, section 3b): ERA5 daily maximum T2m
  (CTX90, main since 2026-12-15; the daily mean TREFHT for CTM90), area-weighted over the region, above its
  calendar-day 90th percentile (2001-2014 without 2012, +-7 days) for at least 3 days; the event is the run from June
  on with the largest accumulated exceedance. **CTX90: 23 June-7 July 2012** (15 days), peak **28 June, +7.64 K**,
  event mean +5.91 K. CTM90 (sensitivity, in brackets below): **27 June-7 July 2012** (11 days), regional
  anomaly peak **4 July, +6.22 K**, event mean +5.32 K. The anomaly is against the observed climatology of `hind_lead_eval/METHODS.md` section 4 (2001-2014
  without 2012, monthly means interpolated to the day); against a calendar-day mean (+-7 days) the peak is +5.94 K.
  ("+5.1 K" in earlier notes is superseded.) ERA5 also exceeds the threshold on 26-28 May, 18-20 June, 16-19 July and
  22-25 July (shorter events).
* **Periods** (they follow the observed event of the definition): antecedent from the start to 15 June [19 June],
  pre-onset week 16-22 June [20-26 June], onset phase 23-28 June, onset to peak [27 June-4 July], peak 28 June
  [4 July], end 7 July.
* **Study period** (since 2026-12-22; `HeatwaveSettings.spell_max_gap_days` = 10, `period_windows`): the main
  target is no longer the event alone but **17 June-7 July [18 June-7 July]**, from the onset of the last observed
  event ending at most 10 days before the main onset (the first heat episode) to the end of the main event: wk 3-8
  over the starts (31 May wk 3-6, 26 May and 21 May wk 4-7, 16 May wk 5-8). It is split by observed phases, not
  calendar weeks: **first episode** 17-20 June [18-20 June] (every day above the threshold, by 0.3-2.4 K; mean +4.39 K [+4.44 K], peak +5.5 K on 18 June), **below-threshold
  break** 21-22 June [21-26 June] (+0.9 and +1.6 K Tmax: above climatology, 1.5-2.3 K below the threshold; the period's wettest
  day, 4.0 mm on 21 June) [21-26 June: 4 of 6 days below, 24-25 June above, too short for an event], **onset phase** 23-28 June [27 June-4 July] (onset to peak), **sustained heat** 29 June-7 July [5-7 July].
  Every phase and the whole period are measured by their mean anomaly (`{w}_anomaly`), no event matching; the
  onset is the sharpest phase, measured by the onset-phase anomaly and the **onset jump** (onset minus break
  anomaly, `add_onset_jump`). Two preconditions: **before the period** 10-16 June [11-17 June] (`preperiod`, mean
  +1.96 K [+1.05 K]) and **before the onset** = the below-threshold break. The 16-22 June [20-26 June] pre-onset week (the week before the sustained episode; it holds the
  first episode and the break, so it is no quiet background) stays for
  the bridges (15, 16 step 3) and for continuity with earlier results; the two episodes are verified separately with the same matching, with the episode structure
  (separate, merged, break days below the threshold; 04 section 6.4). Antecedent GPCP before the first episode: 1-16 June 31 mm, 46 % (2nd driest), 1 May-16 June 97 mm, 54 %
  (driest) [to 17 June: 34 mm, 48 %; 100 mm, 54 %]. Coverage of the phases: `coverage_spell.csv`,
  `coverage_period.csv` (01); attribution by phase and lead week: 16 section 6.6.
* **Antecedent conditions** (01 section 6.2, `antecedent_precipitation.csv`, `antecedent_soil_water.csv`; region
  land, against 2001-2014 without 2012, ranks among 1998-2025): GPCP V3.3 March-April 92 % of normal (10th driest
  of 28), May 58 % (driest), 1-22 June 46 % [1-26 June 43 %], 1 May-22 June 53 %, -96 mm [1 May-26 June 51 %,
  -106 mm], both the driest; ERA5-Land root-zone (0-100 cm) water near normal in March (-6 kg m-2), the lowest of the
  28 years from April (-19, May -32, June -55 kg m-2). A deficit that developed in May, not an established drought.
* **Coverage** (`coverage.csv`): every start covers the whole event. Onset at lead day 39, 34, 29, 24 [43, 38, 33,
  28], peak at lead day 44, 39, 34, 29 [50, 45, 40, 35], end at lead day 53, 48, 43, 38 (lead day 1 = start date).
* The definition is fixed from the observations and applied unchanged to every configuration, start and member; the
  forecast anomaly is against the AMIP (`amip`, **main since 2026-12-20**) or the observed (`none`, sensitivity)
  climatology. The four 2012 starts give no lead-dependent model climatology, so the AMIP climatology is the model
  reference: it removes the model's mean bias (about +0.6 K in Tmax in June and +1.5 K by late June), which under
  `none` passes into every anomaly, exceeds the observed threshold for most members (matched and chance rates near
  0.9) and offsets part of the onset deficit. `none` answers the absolute question (did the forecasts reach the
  observed heat levels) and stays as the sensitivity. The two bracket the truth for quantities measured against
  ERA5: `none` assumes the runs carry none of the model's warm bias at these leads, `amip` that they carry all of it;
  started from observed states, they have probably acquired part of it (the coupled May-1 runs reach the AMIP bias
  by June, `../s2s_heatwave_history` 00), and these four starts cannot measure how much. Contrasts between configurations of the same quantity are the
  same under both (the climatology cancels); thresholded counts, anomalies against ERA5's and the bridge change.
* **AMIP reference** (`amip`): calendar-month means of the three free-running E3SMv3 AMIP members `v3.LR.amip_0101`,
  `_0151` and `_0201` (observed SST and sea ice, same grid; the definition temperature from their monthly `tas` /
  `tasmax`), 2001-2014 without 2012, interpolated to the day like the observed climatology. It removes the model's mean
  bias, not the drift of the initialized runs (no multi-year F20TR hindcasts exist to measure it); the AMIP output has
  no daily Tmax, so the observed threshold is applied to the AMIP-referenced anomalies. Region, boxes, event rules,
  overlap years and AMIP members are shared with `../s2s_heatwave_history` (`HEATWAVE_*` in
  `configs/hind_lead_eval_cases.py`). Until 2026-12-20 two members (0101, 0151) were used; the third changes the
  AMIP bias by at most 0.14 K (Tmax) and 0.6 m (ridge-box Z500).

## 3b. Heat wave definition: daily maximum (CTX90) since 2026-12-15

The heat wave temperature is a setting (`HeatwaveSettings.heatwave_definition`, as in `../s2s_heatwave_history`):
**CTX90** (main), the CTX90pct of Perkins and Alexander (2013), daily maximum T2m (model TREFHTMX, daily output of
every configuration; ERA5 the UTC-day maximum, `ERA5/1x1/daily`); **CTM90** (sensitivity), the daily mean TREFHT
used before. Same percentile, window and minimum duration. Run a notebook with
`CASE_OVERRIDES={"heatwave_definition": "CTM90"}` for the sensitivity; its outputs are in the `CTM90/` subfolder
of `data/` and `figure/` (the main definition writes to the folders themselves). Only what is computed from the event
temperature changes (thresholds, event, T2m anomalies and scores); the land, flux, circulation and verification fields
are the same, but **every phase window follows the observed event**, so it moves with the definition:

| | CTX90 (main) | CTM90 (sensitivity) |
|---|---|---|
| observed event | 23 Jun-7 Jul, 15 days, peak 28 Jun +7.64 K, mean +5.91 K | 27 Jun-7 Jul, 11 days, peak 4 Jul +6.22 K, mean +5.32 K |
| pre-onset week / onset phase (10-15) | 16-22 Jun / 23-28 Jun | 20-26 Jun / 27 Jun-4 Jul |
| onset lead day (16, 21, 26, 31 May starts) | 39, 34, 29, 24 | 43, 38, 33, 28 |
| ERA5 warming across the onset; onset-phase anomaly | 2.58 K; 5.74 K | 2.64 K; 5.29 K |
| ERA5 ridge-box / eddy ridge, pre-onset (12) | +7 / +5 m | +28 / +33 m |
| ERA5 ridge-box / eddy ridge, onset phase (12; maps of 14, used by 15, 16 and the paper: eddy +56 [+38] m) | +50 / +53 m | +39 / +35 m |
| matched - chance, pooled over starts (04, `amip`) | initialized -0.03 to +0.01 (at chance); E3SM-CLIM/CLIM +0.04 | -0.04 to +0.05; E3SM-CLIM/CLIM +0.06 |
| early false events per member | initialized 0.36-0.66; E3SM-CLIM/CLIM 0.19 | 0.30-0.50; 0.05 |
| member warming across the onset, minus ERA5's (`amip`) | -2.5 to -2.9 K; E3SM-CLIM/CLIM -2.0 K | -2.3 to -2.8 K; -2.4 K |
| onset-phase anomaly, minus ERA5's (`amip`; `none` in brackets) | -4.0 to -5.2 K [-2.6 to -3.8 K] | -3.8 to -4.8 K [-2.7 to -3.6 K] |
| eddy ridge, onset phase, ensemble median (12) | +4 to +13 m against +53 m | +7 to +14 m against +35 m |
| coupled bridge coefficients, s2s window at the detected onset (15) | a = 0.65 K / 10 m, b = -0.49 K / 0.1 EF (23 Jun window) | 0.62 / -0.29 (27 Jun) |
| onset-phase error = ridge part + EF part + residual (15, mean of the starts, `amip`) | -4.0 to -5.2 K = -2.8 to -3.4 (63-70 %) + -0.18 to -0.41 + -1.0 to -1.5 | -3.8 to -4.8 K = -1.5 to -2.0 (37-44 %) + -0.17 to -0.31 + -2.1 to -2.5 |
| same, `none` (the other end of the bracket) | -2.6 to -3.8 K = -2.8 to -3.4 (87-108 %) + -0.18 to -0.41 + -0.1 to +0.4 | -2.7 to -3.6 K = -1.5 to -2.0 (51-59 %) + -0.17 to -0.31 + -0.9 to -1.3 |
| ridge share / unexplained residual, bracket (`amip` to `none`) | 63-108 % / -0.4 to 1.5 K | 37-59 % / 0.9 to 2.5 K |
| same, coupled-like drift (D = B + X, 15 section 5b; X at the onset leads +0.28 K [+0.80 K]) | -4.3 to -5.5 K; 60-65 % / 1.3 to 1.8 K | -4.6 to -5.6 K; 32-37 % / 2.9 to 3.3 K |
| event probability, main threshold, ERA5 / model threshold height (09, `amip`) | 0.36-0.57 / 0.20-0.43 | 0.24-0.46 / 0.11-0.31 |

Reading. With the daily maximum the event starts on 23 June, four days before the mean-temperature event, with a
weak pre-onset ridge and an eddy ridge that builds to +53 m in the onset phase (+56 m on the 1-degree maps of
14, whose ERA5 climatology is monthly means interpolated to the day; 12 uses a 31-day running calendar-day
climatology on the daily box means. Same index, about 3 m apart; the bridge (15), the synthesis (16) and the paper
use the maps value, +56 m). All configurations miss this ridge
(by 43-52 m), and with it 2.8-3.4 K of the missing onset warming, the same amount under both references. Its share
depends on how much of the model's warm bias the runs carry at these leads, which they cannot measure: 63-70 %
with all of it removed (`amip`, residual 1.0-1.5 K) and 87-108 % with none removed (`none`, residual about 0), so the
ridge explains 63-100 % and 0-1.5 K is unexplained [daily mean: 37-59 %, 0.9-2.5 K]. The symmetric reference test
(`../s2s_heatwave_history` 25 section 5c, 15 section 5b) favours the `amip` end: at these leads the coupled May-1
runs carry the whole AMIP bias and 0.3 K [0.8 K] more, which would leave 1.3-1.8 K [2.9-3.3 K] unexplained and the
ridge at 60-65 % [32-37 %]. The drift-free E3SM-CLIM/CLIM (a continuation of an AMIP member, for which `amip` is
exact) settles it within the study (15 section 5c, section 5b): ridge 63 % [41 %], residual 1.51 K [2.49 K], and the
runs started from observed states are never colder than it, so 60-70 % [40 %] and 1.0-1.5 K [2.1-2.5 K] is the
supported reading and `none` (no residual) is excluded. Notebook 16 (section 7) attributes the residual to the
missed clear-sky shortwave beyond the ridge (-1.75 to -1.9 K [-0.7 to -0.9 K]), which slightly exceeds it with the daily maximum. Onset timing is not better than chance in the initialized runs, which exceed the Tmax
threshold more often in June. The land results do not change sign (the EF part is 0.2-0.4 K). With the coupled
model's own (wider) threshold height the event probabilities fall by 0.1-0.3 (09): ERA5's height on AMIP-referenced
anomalies inflates model events, as `../s2s_heatwave_history` 01 measures (about 1.4 times ERA5's events).

**Windows (decided 2026-12-16).** Every hind window follows the observed event of the definition, as above: the
onset questions (warming across the onset, pre-onset land, phase composites, 10-14) and the bridge (15). The bridge
reads the coupled coefficients of the s2s window at the same detected onset (`bridge_event_onset`: 23 June for
CTX90, 27 June for CTM90; `../s2s_heatwave_history` 25, window "2012 onset window"), so both sides use the same
calendar onset. Pinning everything to 27 June would put the CTX90 "pre-onset" week (20-26 June) inside the event
that began on 23 June. `../s2s_heatwave_history` 31-32 keep their fixed 27 June-4 July window by design (results
independent of the definition there).

**Sections 4-5b give the daily maximum (CTX90) first and the daily mean [CTM90] in brackets.** Verification by lead
window (days 1-5, 6-10, 11-20) and day-1 land states do not depend on the definition; every pre-onset, onset-phase
and event number does. Strategy-design results that need `DA_ATM` / `DA_LND_CLIMFILL` (`heatwave_2012_strategy`)
were computed with the daily-mean windows and are marked so. Executed notebooks of both runs: `run_logs` (not in the
repository).

## 4. Onset prediction (WP2)

| Diagnostic | Notebook |
|---|---|
| regional TREFHT series of all members by start (ensemble mean, 10-90 %), observed series and threshold | 03 |
| **onset**: member events over the whole run; **matched** when overlapping the observed window +- `onset_tolerance_days` (7), else **miss**; **onset error** of matched members; **chance match** (the same widened window slid over the member's own run after week 1: the rate expected from how often the member is hot, so matched - chance is the timing information); **early (false) events**; onset-phase and pre-onset anomalies and the **warming across the onset**; daily member fraction above the threshold | 04 |
| event-window metrics: event-mean and peak anomaly, peak-date error (exact and +-7 days), exceedance days, longest run, accumulated exceedance, area fraction, event precipitation; maps by start | 05 |
| event probability (exact and timing-tolerant), Brier score, CRPS of the event-mean anomaly | 06 |
| lead-window scores (bias, RMSE, CRPS) by start (lead-centred, secondary) | 07 |
| two-configuration contrasts with bootstrap intervals: the single-factor effects against each Y00 (strategy: total, A, L against E3SM-ERA5/DATM; information: total, A = CLIMO_LND, L = CLIMO_ATM against E3SM-CLIM/CLIM) and E3SM-ERA5/DATM − E3SM-CLIM/CLIM | 08 |
| threshold sensitivity (percentile, threshold years) | 09 |

**First results** (04, 08, 12; the primary configurations, 20 members, `amip`; 20 Dec 2026):

* Onset timing: the initialized configurations match the event at the chance rate (matched - chance -0.03 to
  +0.01 pooled over the starts [-0.04 to +0.05]); onset timing at 24-39 days carries no information. E3SM-CLIM/CLIM is
  +0.04 [+0.06] above its (low) chance rate only because its members exceed the threshold less often.
* The initialized runs exceed the threshold through June (0.36-0.66 early false events per member [0.30-0.50];
  E3SM-CLIM/CLIM 0.19 [0.05]): with the daily maximum the model's June is hot more often, even with its mean bias
  removed (the observed threshold height is narrower than the model's spread, `../s2s_heatwave_history` 01).
* No configuration captures the abrupt onset: ERA5 warms by +2.6 K across the onset, the member medians -0.2 to
  +0.6 K [-0.1 to +0.3 K]; the onset-phase anomaly is 4.0-5.2 K too weak [3.8-4.8 K] in all (against the observed
  climatology, 2.6-3.8 K [2.7-3.6 K]).
* Event-mean anomaly and CRPS (08, bootstrap 90% intervals, * = excludes 0): E3SM-ERA5/DATM is warmer and better than
  E3SM-CLIM/CLIM at every start (+0.95 to +1.67 K*, significant at 21, 26, 31 May; CRPS -0.99 to -1.91 K,
  significant at 21, 26, 31 May) [+0.75 to +1.35 K; CRPS -0.76 to -1.55 K]. The anomaly differences are the same
  under both references; the CRPS differs by up to 0.3 K. E3SM-DART/DART is warmer than E3SM-CLIM/CLIM at 16 and 21 May
  (+1.23* and +0.81 K) [+0.85*, +0.92* K]. In the information design the gain is atmospheric (CLIMO_LND - E3SM-CLIM/CLIM
  +0.64 to +1.28 K, significant at 16 and 26 May [+0.19 to +0.93 K]), not land (CLIMO_ATM - E3SM-CLIM/CLIM +0.13 to
  +0.33 K, not significant [+0.03 to +0.50 K]). Strategy design (daily-mean windows): no single factor significant
  at 16 or 21 May; at 26 May E3SM-DART/DART and E3SM-ERA5/DART colder and worse than E3SM-ERA5/DATM (-1.37 K, -0.85 K).
* The continuous diagnostics (onset-phase anomaly, warming across the onset, pre-onset anomaly) are therefore
  primary, the binary event metrics secondary.

To add: separate onset (27-30 June) and intensification (1-4 July) phases; maps around 27 June and 4 July; the
four-configuration A/L/I of the onset metrics (section 7).

## 4b. May information, its persistence and the land pathway (notebooks 10, 11)

With May-only DART analyses three outcomes are possible and are told apart by verifying the early leads, not only
the heat wave:

| Outcome | Interpretation |
|---|---|
| DART improves the early forecasts, the advantage is gone by the onset | an initial benefit that does not persist to the onset |
| no early advantage is detected | this setup has not shown an initial benefit relevant to these forecasts |
| some variables improve, the onset does not | better atmospheric prediction need not give better extreme-event prediction |

**10, early verification.** Ensemble-mean RMSE, mean error and member spread for lead days 1-5, 6-10, 11-20, the
pre-onset week and the onset phase; 2-m temperature, column water vapour, T/Q/U/V at 850 hPa, Z500, U200 (ERA5),
precipitation (GPCP V3.3 and IMERG) and OLR (NOAA CDR); CONUS box and central U.S. land. Contrasts at matched initial
land (E3SM-DART/DATM - E3SM-ERA5/DATM; E3SM-DART/DART - E3SM-ERA5/DART) and matched atmosphere (E3SM-ERA5/DART - E3SM-ERA5/DATM; E3SM-DART/DART -
E3SM-DART/DATM), the total and the information design; RMSE pooled over the starts, member-resampling intervals; an outcome
class per contrast and variable (`early_outcomes.csv`). **Reference neutrality:** ERA5 favours the ERA5-started runs
for the first days (they start on it), a DART analysis would favour the DART runs; GPCP, IMERG and the NOAA OLR are
independent of both and carry the days 1-10 comparison. A symmetric check against the DART analysis (posterior
`eam.i` of the cycled run, daily to 1 June) is possible for the first 1-16 days of the 16-26 May starts but not built.
Withheld observations (radiosondes or surface stations not assimilated) are not available in the archive.

Dating of the pressure-level fields (Z500, T/Q/U/V at 850 hPa, U200): the model gives the 00Z state ending each day,
and ERA5 is read at the same instant and labelled by the same day (`observed_box`). Until 2026-12-29 ERA5 was labelled
by the day its 00Z begins, one day early against the model.

**11, land pathway.** Over the central U.S. land points, per member: rain in days 1-10, day-1 soil water (top 1 m and
5 cm), accumulated rain and mean shortwave from the start to 19 June, pre-onset-week soil water, evaporative fraction
(ELM and EAM) and sensible heat, onset-phase sensible heat and the temperature metrics of 04. (a) Ensemble-mean
differences along the chain for the contrasts of 10; (b) member-level links within each configuration and start
(rain -> soil water -> evaporative fraction -> sensible heat and temperature -> onset warming); (c) the chain against
GPCP/IMERG, ERA5 fluxes and shortwave (model products) and ESA CCI surface soil moisture. ESA CCI may be among the
soil-moisture retrievals the DART land analysis assimilated (its land obs_seq files carry `SMAP_A_SOIL_MOISTURE` and
`MODIS_LEAF_AREA_INDEX`; the 2012 source was not confirmed): it is not counted as independent for the DART-land runs.
Root-zone soil water has no reference here.

**The land-state exchange is already in the matrix.** The 31 May start of E3SM-ERA5/DART vs E3SM-ERA5/DATM (and E3SM-DART/DART vs
E3SM-DART/DATM) exchanges land states of documented, different origin (DART land analysis vs ERA5-forced DATM spin-up)
under the same atmosphere, which is what a 31 May restart swap would build. It is analysed first (10, 11). A new
restart experiment that swaps the land states *generated along the forecasts* is worth running only if 11 finds a
persistent DART-related land signal; if it does, check the surface energy and water budgets after the swap
(adjustment), and read the result as sensitivity to the exchanged land state, not as the whole land-atmosphere
coupling.

**Results** (10, 11; 7 configurations, 20 members, pooled over the four May starts, central U.S. land; 15 Dec 2026).
RMSE changes are (a - b) / b; "significant" means the 5-95 % member-resampling interval excludes zero.

Recomputed on 2026-12-29 with ERA5's 00Z Z500, T850, Q850 and winds dated by the day they end (above); T2m, TMQ, OLR and
precipitation did not change. Ranges below are the two land states (DATM, DART).

*DART vs ERA5 atmosphere at matched land* (E3SM-DART/DATM - E3SM-ERA5/DATM; E3SM-DART/DART - E3SM-ERA5/DART gives the same picture;
strategy design: the pre-onset and onset-phase rows use the daily-mean windows):

* Days 1-5: precipitation is worse against both independent references (GPCP and IMERG +4 to +5 %, significant);
  OLR is neutral. Against ERA5, Z500 (+42 to +50 %), T850 (+18 to +20 %), V850 (+11 to +13 %), TMQ (+5 to +6 %) and Q850
  (+5 %) are worse (partly the reference favouring the ERA5 starts); U850 and U200 do not differ, and 2-m temperature
  is slightly better (-4 to -5 %).
* Days 6-10: T850 (+30 to +31 %), 2-m temperature (+23 to +25 %; the DART runs warm to a +0.5 K mean error while the
  ERA5 runs stay near 0), TMQ (+13 to +14 %), V850 (+10 to +13 %) and Q850 (+8 to +10 %) are worse; Z500, U850 and U200 do
  not differ.
* Days 11-20: DART is better in the large-scale fields (Z500 -14 to -19 %, U850 -8 to -12 %, U200 -11 %, TMQ -6 to -8 %) and
  slightly in IMERG precipitation (-4 %, DATM land) and OLR (-5 %, DART land): a benefit that appears after the first
  ten days.
* Pre-onset week: Z500 is worse with the DART land (+22 %) and OLR better with the DATM land (-10 %); nothing else differs.
* Onset phase: Z500 is much worse (+54 to +59 %): the DART-started runs have a -33 m Z500 mean error where the
  ERA5-started runs have +6 m. This is mostly a domain-wide height offset, not a weaker ridge: with the domain mean
  removed the DART-started ridge is as strong as the ERA5-started one (4c, section 5). The total (E3SM-DART/DART - E3SM-ERA5/DATM,
  onset phase over the region) is worse in 2-m temperature (+12 % [+12 %]) and Z500 (+90 % [+57 %]); in precipitation
  +5 %, not significant [IMERG +8 %, OLR +9 %].
* Outcome: by the planning table, *some variables improve (large-scale circulation at days 11-20), the onset does
  not*; the first ten days show a degradation, the independent precipitation included, not a benefit.

*Land at matched atmosphere* (E3SM-ERA5/DART - E3SM-ERA5/DATM, E3SM-DART/DART - E3SM-DART/DATM; daily-mean windows): no detectable effect on any verified
variable in any window, apart from one isolated difference (OLR +8 % pre-onset under the DART atmosphere). *Information design:* the DART atmosphere against climate states (E3SM-DART/CLIM - E3SM-CLIM/CLIM) improves
everything at days 1-10 (-13 to -64 %), and 2-m temperature, T850, U200 and OLR still in the onset phase (-10 to -15 %),
where Z500 is worse (+43 %, the height offset).
The DART land against climatological land (E3SM-CLIM/DART - E3SM-CLIM/CLIM) improves 2-m temperature by 4-10 % through the
pre-onset week. Land initialization matters against a climatological land state (-18.7 kg m-2 of root-zone water
at day 1), not between the two analysed land states.

*Land pathway (11):*

* The initial land difference is small: the DART land is +0.4 to +0.6 kg m-2 wetter in the top 1 m than the DATM land
  at the 16-26 May starts and +5.1 kg m-2 at 31 May, while the member spread of the pre-onset root-zone water is 6-13
  kg m-2.
* Memory is a two-part result (pre-onset values for the daily-mean week 20-26 June; 4d gives the DART - CLIM land
  contrast for both weeks). *Ensemble-mean memory:* the DART - CLIM land difference (-10 to -28 kg m-2 at day 1)
  keeps 20-52 % of its day-1 value in the pre-onset week under the climatological atmosphere and 2-42 % under the
  DART atmosphere, per start (`land_memory_ensemble.csv`); the DART vs DATM difference is small from the start and
  not significant pre-onset (31 May: +0.9 and +4.4 kg m-2). *Member-level persistence:* r(day 1, pre-onset) of
  root-zone water within a configuration and start is -0.21 to +0.45 (pooled 0.09), but the day-1 member s.d. is
  0.01-0.9 kg m-2 against 6-13 kg m-2 pre-onset (spread ratio 0.001-0.14, `land_memory_members.csv`): the
  perturbations are too small to rank the members, so this says little about land memory. Reading: initial
  land-state differences retain ensemble-mean memory, while member-level soil-water rankings have little predictive
  persistence to the pre-onset period. Pre-onset soil water within a configuration is set by the rain (r = 0.86) and
  shortwave (r = -0.80) after the start.
* The pathway is active in the model: soil water -> evaporative fraction r = 0.57 [0.56], soil water -> sensible
  heat r = -0.52 [-0.51], soil water -> turbulent flux (LH + SH, an available-energy proxy) r = 0.02 [0.04],
  evaporative fraction -> pre-onset T2m anomaly r = -0.18 [-0.18], pre-onset soil water -> onset-phase anomaly
  r = -0.21 [-0.24] (all but the turbulent flux significant); antecedent rain -> pre-onset soil water 0.86 [0.86],
  shortwave -0.79 [-0.80]: drier members repartition a nearly unchanged available energy toward sensible heat. Evaporative
  fraction -> sensible heat (r = -0.98) is no longer used: EF = LH / (LH + SH) makes it largely definitional. The
  last link, evaporative fraction -> warming across the onset, is absent (r = 0.08 [0.04]).
* The DART atmosphere does leave a land imprint through this pathway (E3SM-DART/DATM - E3SM-ERA5/DATM, daily-mean pre-onset week): +2.5 W
  m-2 shortwave, drier surface soil (-0.008 m3 m-3), lower evaporative fraction (-0.019) and +2.9 W m-2 sensible
  heat, all significant. It does not improve the onset: the warming across the onset is 0.54 K weaker (significant).
* A common model bias dominates: antecedent rain is 1.28-1.66 times GPCP [1.32-1.66] (to 15 [19] June), the
  pre-onset evaporative fraction 0.04-0.08 [0.06-0.10] too high and the sensible heat 4-11 [8-16] W m-2 too low
  against ERA5 (12, `onset_fidelity.csv`), and none reproduces the late-June surge of surface shortwave in ERA5.
* The 31 May land-state exchange already in the matrix shows no persistent DART-land signal. By the criterion above,
  a new restart swap is not warranted. The model's antecedent rain and flux bias is the larger obstacle to the onset.

*Start-resolved* (daily-mean windows; `pathway_contrasts_by_start.csv`, figure `pathway_contrasts_by_start.pdf`; each start separately
with 5-95 % member-resampling intervals, which are conditional ensemble-sampling uncertainty for this one event, not
uncertainty across independent events; the mean of the starts is descriptive, with the number of starts sharing its
sign). Rain is also compared over the common calendar period 31 May-19 June:

* DART atmosphere against climate states (E3SM-DART/CLIM - E3SM-CLIM/CLIM): common-period rain -0.6 to -13.5 mm (mean -7.1,
  4/4 starts), shortwave +1.9 to +17.4 W m-2 (4/4), pre-onset root-zone water -5.9 to -20.6 kg m-2 (4/4, every start
  significant), pre-onset T2m +0.98 K (3/4), onset-phase T2m +0.3 to +0.8 K (4/4, none significant alone).
* DART land under the climatological atmosphere (E3SM-CLIM/DART - E3SM-CLIM/CLIM): root-zone water -3.7 to -14.9 kg m-2 (4/4),
  sensible heat +3.3 to +9.7 W m-2 (4/4), turbulent flux +0.5 W m-2 (2/4), onset-phase T2m -0.13 to +0.55 K (mean
  +0.31, 3/4, none significant). Under the DART atmosphere (E3SM-DART/DART - E3SM-DART/CLIM): root-zone water -0.2 to -7.4
  (4/4), sensible heat +1.5 to +6.5 (4/4), onset-phase T2m -0.77 to +0.24 K (mean -0.05).
* The single starts disagree in sign for several contrasts (e.g. E3SM-DART/DART - E3SM-CLIM/DART rain: -13.5, -2.1, +8.0,
  -13.5 mm): the pooled intervals of the tables above understate how much one start can differ from another.

**Interpretation (11), defensible readings:**

| Finding | Reading |
|---|---|
| The DART atmosphere lowers rain, raises shortwave and dries the root zone at every start | Atmospheric initialization substantially shapes the pre-onset land state |
| DART land lowers soil water and latent heat and raises sensible heat through the pre-onset week | Initial land differences affect surface energy partitioning |
| No onset-phase T2m land contrast excludes zero at any start | No clearly detected regional temperature benefit under the simulated atmospheric evolution |
| E3SM-DART/DART dries less than the sum of the two single changes | The combined drying is less than additive |
| Members warm 2.1-2.7 K around their own onset, 0.2-0.9 K around the observed one | Inflated by event selection; supplementary (`onset_supplement.csv`) |
| All configurations are too wet | A weak temperature response does not show that land is unimportant; the perturbations may not span the observed preconditioning |

Wetness evidence differs by variable (daily-mean windows): rain has a wet bias against GPCP (+17 to +37 mm from the start to 19 June;
+17 to +24 mm over the common period); evaporative fraction is too high (+0.06 to +0.11) and sensible heat too low
(-8 to -16 W m-2) relative to ERA5, a reanalysis; root-zone soil water has no independent verification; surface soil
moisture is mixed against ESA CCI (climatological land too wet, DART land too dry), which may not be independent of
the DART land analysis.

**Conclusion (11).** Atmospheric initialization strongly influences antecedent precipitation, radiation, and
soil-water evolution. DART land initialization produces persistent changes in surface energy partitioning, but these
changes yield little detectable regional temperature response around the observed onset. The results indicate that
correcting the initial land state alone is insufficient to recover the observed heatwave onset in these simulations.
Circulation errors, together with excessive antecedent precipitation, are leading explanations for the weak warming
on the observed dates (tested in section 5).

## 4c. Onset fidelity: the first analysis (notebook 12)

What each configuration captures decides which question the experiments can answer; it is not a pass/fail gate.
Member-level and ensemble, `amip` reference (`onset_fidelity.csv`, `onset_fidelity.pdf`; T2m rows, the Z500 and land rows do not depend on it):

Daily maximum (CTX90; pre-onset 16-22 June, onset phase 23-28 June); daily mean [CTM90] in the last column.

| | E3SM-CLIM/CLIM | E3SM-ERA5/DATM | E3SM-DART/DART | E3SM-DART/CLIM | E3SM-CLIM/DART | ERA5 | [CTM90: initialized / E3SM-CLIM/CLIM / ERA5] |
|---|---|---|---|---|---|---|---|
| matched - chance (5-95 %) | 0.04 (-0.01-0.08) | 0.01 (-0.03-0.04) | -0.03 (-0.08-0.02) | 0.00 (-0.04-0.04) | -0.00 (-0.04-0.04) | | -0.04 to 0.05 / 0.06 |
| member fraction above threshold, onset phase / early June | 0.14 / 0.13 | 0.30 / 0.30 | 0.22 / 0.34 | 0.25 / 0.26 | 0.22 / 0.20 | | 0.19-0.28 / 0.13-0.23; 0.13 / 0.06 |
| early false events per member | 0.19 | 0.49 | 0.66 | 0.49 | 0.36 | | 0.30-0.50 / 0.05 |
| warming across the onset, member median (K) | 0.64 | -0.25 | -0.16 | 0.13 | 0.06 | 2.58 | -0.14 to 0.28 / 0.34 / 2.64 |
| onset-phase anomaly, member median (K) | 0.22 | 1.70 | 1.34 | 1.64 | 0.84 | 5.74 | 0.86-1.54 / 0.49 / 5.29 |
| ridge Z500 anomaly (box), pre-onset / onset phase (m) | -5 / +10 | +26 / +27 | -15 / -12 | -18 / -14 | -1 / +10 | +7 / +50 | ERA5 +28 / +39 |
| domain-mean Z500 anomaly (map box), onset phase (m) | +4 | +14 | -21 | -26 | +6 | -3 | ERA5 +4 |
| eddy ridge (box minus domain), pre-onset / onset phase (m) | -7 / +6 | +10 / +13 | +8 / +9 | +7 / +13 | -7 / +4 | +5 / +53 | +7 to +14 against +35 |
| members reaching half of ERA5, onset phase, box / eddy | 0.30 / 0.18 | 0.51 / 0.35 | 0.16 / 0.19 | 0.12 / 0.26 | 0.38 / 0.20 | | eddy 0.30-0.50 |
| antecedent rain / GPCP | 1.64 | 1.36 | 1.28 | 1.28 | 1.66 | 1 | 1.32-1.66 |
| pre-onset evaporative fraction error (EAM vs ERA5) | +0.08 | +0.04 | +0.04 | +0.07 | +0.05 | | +0.06 to +0.10 |

Ridge: box-mean Z500 over 35-50N, 110-80W; model anomalies against the free-running AMIP climatology (mean bias
removed; against the ERA5 climatology E3SM-CLIM/CLIM would show a spurious +35 m "ridge"), ERA5 against its own. Eddy
ridge: the same anomaly minus the domain-mean anomaly over the CONUS map box (24.5-50.5N, 125.5-65.5W), which removes
a domain-wide height offset; the `ridge` verdict of `onset_fidelity.csv` needs half of ERA5 on both indices
(otherwise "heights high, shape weak" or "shape present, heights low").

* **Occurrence and timing:** with the daily maximum the initialized runs match the onset at the chance rate
  (-0.03 to +0.01 [-0.04 to +0.05]); E3SM-CLIM/CLIM is slightly above chance (+0.04 [+0.06]) because it rarely exceeds
  the threshold. The initialized runs exceed it as often in early June as at the onset (false events 0.36-0.66 per
  member). No timing signal.
* **Rapid warming and intensity:** not reproduced by any configuration (warming -0.2 to +0.6 K against 2.6 K;
  onset-phase anomaly 0.2-1.7 K against 5.7 K [0.5-1.5 against 5.3 K]; 5-15 % [3-6 %] of members reach 75 % of the
  ERA5 anomaly). Against the observed climatology (`none`) the model anomalies are about 1.4 K larger (its mean bias).
* **Physical evolution:** with the daily maximum the observed onset phase (23-28 June) has ERA5's eddy ridge at
  +53 m under near-normal CONUS-wide heights (-3 m): the ridge builds with the onset, from +5 m in the week before.
  On the box index E3SM-ERA5/DATM has a ridge (+27 m against +50 m) and the DART-atmosphere runs have none (-12 to -14 m),
  mostly a domain-wide offset (-21 to -26 m over the map box; E3SM-ERA5/DATM +14 m) that at the 26 and 31 May starts
  begins 40-60 m low and is never recovered. The ridge shape (eddy index) is weak in *every* configuration: +4 to
  +13 m against +53 m [+7 to +14 against +35 m], the DART-atmosphere runs (+9 to +13 m) as strong as E3SM-ERA5/DATM
  (+13 m) and stronger than the climatological atmosphere (+4 to +6 m); 18-35 % of members reach half of ERA5's eddy
  ridge. Every configuration is too wet before the onset (rain 1.3-1.7 x GPCP) with too much evaporation
  (evaporative fraction +0.04 to +0.08).
* **Framing that follows:** the onset is not reproduced, so the study asks *how atmospheric and land
  initialization affect the processes leading toward the onset, and where the simulated evolution departs from the
  observed event*, a diagnosis of onset failure, not an attribution of the observed onset. In no configuration does
  the ridge reach the observed strength, so the weak warming cannot be attributed mainly to the land in any of
  them; in all, the soils stay too wet and evaporation too strong, where a land-amplification deficit is also
  plausible. The DART-atmosphere runs add a domain-wide height deficit whose cause is not established.
* **Member-onset-aligned composites** (11, `onset_aligned_warming.csv`; daily-mean values): members with a matched event warm 2.1-2.7 K
  around their own onset (ERA5 2.5 K) but 0.2-0.9 K around the observed onset. These members are *selected* by their
  threshold crossing, which builds warming into the composite: exploratory only, not primary evidence; the
  full-ensemble factorial comparisons stay primary.

## 4d. The land initialization questions and member correspondence (notebook 11)

DART land minus another land state at the same atmosphere (`land_contrast_windows.csv`; members unpaired; pooled
over the May starts; * = 5-95 % interval excludes 0). Pre-onset and onset phase: daily maximum (16-22 June,
23-28 June) [daily mean (20-26 June, 27 June-4 July)]; the first three windows do not depend on the definition:

| | day 1 | days 6-10 | days 11-20 | pre-onset | onset phase |
|---|---|---|---|---|---|
| root-zone water (kg m-2), DART - CLIM land, CLIM atm | -18.7* | -13.2* | -9.8* | -7.5* [-7.8*] | -7.2* [-5.6*] |
| same, DART atm | -18.5* | -13.0* | -9.1* | -5.3* [-4.3*] | -3.2* [-1.5] |
| latent heat (W m-2), CLIM atm / DART atm | +5.0* / -4.8* | -6.1* / -6.1* | -5.0* / -4.4* | -4.2* / -3.3* [-5.5* / -2.5*] | -7.2* / -2.4* [-6.3* / -0.6] |
| sensible heat (W m-2), CLIM atm / DART atm | +8.8* / +12.3* | +8.0* / +7.7* | +4.1* / +5.7* | +6.4* / +5.9* [+6.1* / +4.1*] | +5.4* / +2.9* [+5.4* / +0.7] |
| root-zone water, DART - DATM land, ERA5 atm / DART atm (supplementary; daily-mean windows) | +1.6* / +1.6* | +1.3* / +1.5* | +0.1 / +1.6* | -1.7 / +1.6 | -0.1 / +2.3 |

With the daily-maximum windows the land contrast is still significant in the onset phase under the DART atmosphere
(the window is 4 days earlier and shorter).

1. **Meaningful initial contrast?** DART vs climatological land: yes, -18.7 kg m-2 in the top 1 m (about 48 member
   s.d.), -0.042 m3 m-3 at 5 cm. DART vs DATM-forced land: small, +1.6 kg m-2 (4 s.d. at day 1, but well below the
   6-13 kg m-2 spread the atmosphere builds by June).
2. **Survives to the onset?** DART vs climatological land: partly, -7.5 [-7.8] kg m-2 in the pre-onset week under
   the climatological atmosphere, -5.3 [-4.3] under the DART atmosphere, and -3.2 [-1.5, not significant] in the
   onset phase under the DART atmosphere. DART vs DATM land: no, gone after day 10 under the ERA5 atmosphere.
3. **Changes latent and sensible heating?** Yes, the drier DART land lowers latent heat by 3-6 W m-2 and raises
   sensible heat by 4-9 W m-2 through the pre-onset week (evaporative fraction -0.02 to -0.05).
4. **Depends on the atmosphere?** Yes, significant interactions: under the DART atmosphere the land contrast decays
   faster (root-zone interaction +2.2, not significant, pre-onset and +4.0 onset [+3.5, +4.1]; latent heat +0.8,
   not significant, and +4.8 W m-2 [+3.0, +5.7]): the DART
   atmosphere's meteorology erodes the land memory, as the central hypothesis puts it.
5. **More realistic?** Against ERA5 fluxes (model products), yes: every configuration's latent heat is too high and
   sensible heat too low, and DART land moves both toward ERA5 (e.g. pre-onset sensible heat error -16 W m-2
   E3SM-CLIM/CLIM vs -10 E3SM-CLIM/DART). Against ESA CCI at 5 cm, mixed: the climatological land is too wet (+0.026 at day 1),
   the DART land too dry (-0.025); ESA CCI may have been assimilated by the DART land analysis.

**Do the relationships change?** (`relationship_slopes.csv`): the soil water -> evaporative fraction slope differs
between configurations (steeper with the DART atmosphere and the climatological land, +0.0014 per kg m-2; flatter
with the DART land, -0.0014; both significant), evaporative fraction -> sensible heat is steeper under E3SM-DART/DART than
E3SM-DART/CLIM (-11 W m-2 per unit EF). Because the configurations sample different soil-water ranges (raw scatter,
`relationship_scatter.pdf`), the slopes are recompared only over the overlapping 5-95 % range of absolute soil water
(`relationship_overlap.csv`; start fixed effects): the single-change differences of the soil water -> EF slope are
no longer significant there (E3SM-CLIM/DART - E3SM-CLIM/CLIM -0.0016, E3SM-DART/CLIM - E3SM-CLIM/CLIM +0.0015 per kg m-2), while
E3SM-DART/DART stays flatter than both single changes (-0.0025 to -0.0028, significant) and has a weaker soil water ->
sensible heat slope (+0.47 to +0.49 W m-2 per kg m-2). These are supporting diagnostics and hypotheses: part of the
full-range differences is the operating point on a nonlinear evaporation curve (the DART land is drier), and a
different slope within the overlap is a hypothesis about coupling strength, not a change of the model's coupling
formulation.

**Member correspondence** (`member_correspondence.csv`; checked from the initial-state metadata before any paired
inference):

* The member labels do not define correspondence across configurations. The DART-based runs (DA_ATM, DA_COUPLED,
  DA_LND_CLIMFILL, CLIMO_ATM, CLIMO_LND) use 20 of the 40 DART members (labels = DART members; a different subset
  in May and December). ERA5CLIMFILL and HYB_BASE are EN01-EN20: EN01 the unperturbed control, EN<j> carries the
  centred perturbation of DART member `output_to_dart_member[EN<j>]` (EN04 <- DART EN05, ...;
  `ic_atm_era5climfill_dartpert20/<date>/dart_perturbation_metadata.json`). DA_LND_CLIMFILL reads the ERA5
  perturbation file of the matching DART member (consistent, though its file labels differ). CLIMO_ATM's
  atmosphere is FREE_CLIM plus the DART perturbation of the same member; CLIMO_LND's land is one FREE_CLIM state.
  CLIM_BASE members are independent free-running FREE_CLIM states and correspond to none.
* Empirically (r of member departures with the corresponding E3SM-DART/DART members, regional T2m): same DART atmosphere
  0.9-0.99 to day 10, 0.2-0.4 at days 11-20, about 0 after day 20; E3SM-ERA5/DATM with the metadata mapping 0.8 at days
  1-5, by label 0.1 (only 11 labels overlap); E3SM-CLIM/CLIM about 0. Member pairing adds power only in the first 10
  days and none at the onset (leads 28-43). **All inference in these notebooks is unpaired** (members resampled
  independently per configuration; `init_benefit` pairs start dates, not members).

## 4e. Background: heat wave onset in the coupled E3SMv3 S2S hindcasts (`../s2s_heatwave_history`)

Moved to its own directory ([`../s2s_heatwave_history/METHODS.md`](../s2s_heatwave_history/METHODS.md)): the
1980-2018 May-1 fully coupled WCYCL20TR hindcasts (interactive ocean and sea ice; 2 sources x 39 years x 10
members). A different system from the F20TR hindcasts here (prescribed SST and sea ice), with the same atmosphere and
land components (EAM v3 and ELM with identical physics and tuning namelists, the same grid, topography and
land-use timeseries; the configuration check is in that METHODS), used as **background for how E3SMv3 represents
heat wave onset**, not to calibrate these experiments. Both directories define heat waves on daily maximum T2m
(CTX90pct of Perkins and Alexander 2013, section 3b) and keep the daily mean as a sensitivity [in brackets]:

* E3SMv3 produces plausible, somewhat excessive onsets: frequency and duration as ERA5, warming across the onset
  14-17 % too strong and onset-phase intensity 22-25 % [16-19 %] too strong, the pre-onset EF anomaly and the eddy
  ridge close to ERA5's; absolute EF about 0.1 lower throughout and a larger drop of evaporation in the onset week.
  A weak 2012 onset is therefore not a general inability of the atmosphere-land model to produce onsets;
* it does not place the observed events at 1-3-month leads (matched - chance about 0); June-July hot-day counts
  carry weak information (ACC 0.24-0.32). The 2012 forecast is typical of the other events;
* the observed 2012 event (23 June-7 July [27 June-7 July]) ranks 1-2 of 31 observed events in peak, duration and
  land dryness (antecedent rain and root-zone anomaly rank 1, EF rank 2) but only 23rd in onset warming; its eddy
  ridge is ordinary in the week before (rank 17 [5]) and builds with the onset (rank 3);
* selected the same way, model events exceed the model's ridge-EF regression as much as ERA5's do (+1.8 against
  +1.6 K): there is no clear evidence of a deficient conditional temperature response; the 2012 members lack the
  observed ridge (a third have it displaced 800-1400 km, half have none) and the root-zone deficit (half from the
  initial state, half from later re-wetting);
* skill and drift do not transfer: the coupled May-1 runs drift +2.4 to +3.0 K in Tmax by 27 June against the +1.5 K AMIP
  bias removed here, and they predict the SST and sea ice the F20TR runs are given.

## 5. Circulation on the observed dates and the circulation-conditioned land response (notebook 14)

Question: is the weak warming on the observed dates associated mainly with a failure to develop the observed
circulation, and does the land sensitivity depend on that circulation? Every member on the same calendar periods,
those of the observed event (pre-onset week 16-22 June, onset phase 23-28 June, peak day 28 June [20-26 June,
27 June-4 July, 4 July]), no event selection; ERA5 1x1 daily for the
reference; `util/heatwave_circulation.py`.

**Step 1, fixed-date circulation.** On the CONUS map box: Z500 anomaly (models against the AMIP calendar-day
climatology, ERA5 against its own) and its pattern correlation and RMSE against ERA5 (centred, cos-lat); the ridge
(box-mean Z500 anomaly over 35-50N, 110-80W, `ridge_box`, the index of 12); the domain-mean Z500 anomaly and the
**eddy ridge** (ridge box minus domain mean); the anomaly-weighted centroid of the positive Z500 anomaly. Over the
region's land: T850 anomaly, V850, 850-hPa temperature advection -(u dT/dx + v dT/dy) from the daily states,
downward shortwave (raw, and as an anomaly against the AMIP climatology for the model and the ERA5 climatology for
ERA5: the AMIP late-June shortwave is about 12 W m-2 above ERA5's) and the 500-hPa vertical velocity (OMEGA500,
hPa day-1, positive = subsidence; EAM 6-hour means, ERA5 daily means; raw, no AMIP climatology is archived). The ridge box and region were fixed from the observed event before this analysis (01, 12).

**Step 2, continuous relationships** within each configuration and start (member departures), pooled and per
configuration, bootstrap 5-95 %: pre-onset and onset ridge, eddy ridge, pattern, advection and shortwave ->
onset-phase T2m; ridge -> shortwave; pre-onset ridge -> soil water; soil water and EF -> onset T2m; standardized joint
coefficients (ridge + soil water) as a descriptive partial association.

**Step 3, exploratory circulation-conditioned land effect.** Predefined criterion: a member builds the ridge when
its onset-phase index reaches `ridge_fraction` = 50 % of ERA5's. Counts per configuration and start; the land
contrasts within ridge and no-ridge members (starts with at least 3 members on both sides); the continuous
land x ridge interaction with start fixed effects over the overlapping 5-95 % ridge range only. Repeated with the box
and the eddy index. Membership in the ridge group is itself an outcome of the initialization (selection on an
outcome), so step 3 generates hypotheses.

**Results** (14; 5 configurations of `heatwave_2012`, 4 starts x 20 members; 16 Dec 2026; daily maximum [daily mean]):

* *No configuration develops the observed circulation.* ERA5 onset phase: ridge +50 m, eddy ridge +56 m under
  near-normal CONUS-wide heights (+2 m), T850 +6.7 K, V850 3.8 m s-1, shortwave 333 W m-2, T2m +5.7 K [ridge +39,
  eddy +38 m, T850 +7.1 K, shortwave 323 W m-2, T2m +5.3 K]. Ensemble means per start: ridge -44 to +35 m, eddy
  ridge -5 to +22 m, Z500 pattern correlation with ERA5 -0.10 to 0.32, T850 +0.5 to +2.8 K, shortwave 287-305
  W m-2, T2m -0.1 to +2.5 K [+0.2 to +1.8 K]. Temperature advection is close to ERA5 (-1.2 to +0.1 vs -0.9 K day-1): the deficit is
  in the ridge and the cloud / shortwave, not in the advection. Subsidence: ERA5 +31 hPa day-1 on the onset phase
  [+5], every configuration mean ascent (-10 to -13 [-6 to -11] hPa day-1); shortwave anomaly ERA5 +54 W m-2 [+43],
  configurations +5 to +10 [+6 to +12] (against the interpolated monthly climatologies; ERA5 +44 [+34.5] against a
  daily one, section 7).
* *A domain-wide height offset in the DART-atmosphere runs.* E3SM-DART/DART and E3SM-DART/CLIM have a domain-mean Z500 anomaly
  of -7 to -45 m in the onset phase (CLIM and ERA5 atmospheres 0 to +17 m; ERA5 +2 m) and a ridge centroid up to 2
  degrees north of ERA5's. Their low box-mean ridge (the "weaker ridge" of 10 and 12) is mostly this uniform offset:
  their eddy ridge (1-21 m) is as large as the other configurations'. The cause of the offset (a column-mean
  temperature drift of the DART-started atmosphere, or the AMIP reference) is not established.
* *The onset temperature goes with the circulation.* Within configuration and start, r(onset ridge, onset T2m) =
  0.61 (0.56-0.66) [0.64], eddy ridge 0.67 [0.74], Z500 pattern 0.57 [0.69], shortwave 0.61 [0.56], T850 0.96
  [0.95], advection -0.11 [-0.09]; pre-onset ridge 0.32 [0.33]. Land: r(pre-onset soil water, onset T2m) = -0.21
  [-0.24], EF -0.09 [-0.15]. Jointly (standardized), ridge +0.60 [+0.62], soil water -0.18 [-0.19] (predictors
  nearly uncorrelated, r = -0.06): the circulation accounts for most of the member spread of the onset
  temperature, with a smaller, separate soil-water association.
* *Circulation-conditioned land response (exploratory) is not robust to the definition.* Members building the
  ridge (box / eddy index, half of ERA5's: 25 / 28 m [20 / 19 m], of 80): E3SM-CLIM/CLIM 24 / 13, E3SM-ERA5/DATM 41 / 25,
  E3SM-DART/DART 13 / 14, E3SM-DART/CLIM 10 / 20, E3SM-CLIM/DART 30 / 14. Under the climatological atmosphere DART land is warmer
  among ridge members on the box index (+0.50 K, -0.70 to +1.59) but not on the eddy index (-0.75 K, -2.11 to
  +0.50; only 11 against 11 members at 3 starts), against no-ridge members -0.31 / +0.41 K. With the daily mean the
  same contrast was +0.58 K (0.05 to 1.09) and +0.56 K (0.05 to 1.06) among ridge members on both indices. The
  continuous interaction over the overlapping ridge range is +0.15 K per 10 m (-0.07 to +0.37) on the box index
  and +0.27 (0.01 to 0.53) on the eddy index [+0.19 (0.05 to 0.33) and +0.12 (-0.10 to 0.32)]. Under the DART
  atmosphere no land effect appears with either index or definition. The hypothesis that DART land warms the onset
  only where a ridge develops is therefore weak: one interaction coefficient per definition excludes 0, and the
  group contrasts change sign between indices with the daily maximum.
* *Reading.* The circulation explanation is supported under both definitions: the observed-date warming is weak
  mainly because the observed ridge, its cloud-free shortwave and the low-level heat are not reproduced, at any
  start; land initialization changes partitioning, and its temperature signal is at most a few tenths of a kelvin.
  Whether that signal depends on a ridge is not established.

The three findings of the study: (1) atmospheric initialization reshapes antecedent rain and drying (4b); (2) land
initialization changes partitioning without recovering the observed-date warming (4b, 4d); (3) circulation and
timing errors limit the expression of land effects (this section; a hypothesis consistent with the within-group
relationships, while the exploratory conditioning is not robust to the definition).

## 5b. The model's own onset sensitivity applied to 2012 (notebook 15; bridge to `../s2s_heatwave_history`)

The coupled S2S hindcasts share the EAM v3 / ELM physics with these runs, so their onset sensitivity
`T2m(onset phase) = a ridge / 10 m + b EF(pre-onset) / 0.1`, fitted on fixed calendar windows over 2 sources x 39
years x 10 members (`../s2s_heatwave_history/METHODS.md` section 3), is used as an external sensitivity. Default:
the s2s window at the detected 2012 onset of the definition (`bridge_event_onset`; "2012 onset window"), sources
pooled, eddy ridge, `within` (member departures): a = 0.65 K / 10 m, b = -0.49 K / 0.1 EF on the 23 June window
with the daily maximum [a = 0.62, b = -0.29 on the 27 June window with the daily mean]. The windows here follow
the same observed event (section 3b), so both sides use the same calendar onset; the s2s onset phase is the onset
day and 7 after, here onset to peak (23-28 June; 27 June-4 July for the daily mean). The fixed 27 June s2s window
gives a = 0.66, b = -0.37 with the daily maximum. Same definitions here (EF of EAM, `EF_ATM_pre`; ridge indices of
14); `util/heatwave_bridge.s2s_coefficients(output_root, definition)` reads the coefficients of the definition.

* **Same sensitivity in the 2012 runs.** The same fit on the 400 members here (departures from the configuration-
  and-start mean): a = 0.66 (0.60-0.73), b = -0.42 (-0.69 to -0.14) [0.61, -0.35], both inside the coupled-model
  range; per configuration a = 0.49-0.75, b = -0.67 to +0.05 (wide intervals, 80 members each). The 2012 factorial
  has the model's usual onset sensitivity, estimated far more precisely from the coupled set.
* **Bridge 1, expected land effect** (`bridge_expected_contrasts.csv`). DART land lowers pre-onset EF by 0.03-0.04
  (mean of the starts), so the expected land part of the onset-phase T2m is b x dEF = +0.17 K (0.12-0.22) under the
  climatological atmosphere (E3SM-CLIM/DART - E3SM-CLIM/CLIM; simulated +0.18 K, -0.41 to +0.75) [+0.11 K; simulated +0.31 K]
  and +0.15 K (0.10-0.20) under the DART atmosphere (E3SM-DART/DART - E3SM-DART/CLIM; simulated -0.31 K, -0.80 to +0.18)
  [+0.06 K; simulated -0.05 K]; at most +0.45 K [+0.24 K] at one start. The member-resampling intervals of one start
  are +-0.8 to 1 K, of the mean of the starts +-0.4 to 0.6 K: an effect of 0.1-0.2 K is below what these ensembles
  can detect, so its non-detection (section 4b) is what the model's physics implies for the EF change DART land
  produces, not evidence that the land state is unimportant. Detecting 0.15 K (5 % test, 90 % power) from the mean
  of the four starts needs a standard error near 0.05 K against about 0.25-0.3 K now: about 25-35 times the members
  (several hundred per configuration and start). The start-to-start swings of the simulated differences follow the
  circulation part a x dridge (-1.0 to +1.35 K by start [-1.0 to +0.9 K]), not the land part.
* **Bridge 2, error decomposition** (`bridge_error_decomposition.csv`, `amip` reference since 2026-12-20, the
  reference the coupled coefficients correspond to: own-climate anomalies, mean bias removed). The onset-phase T2m
  anomaly is 4.0-5.2 K below ERA5's [3.8-4.8 K] (mean of the starts). With the coupled coefficients: the ridge
  deficit (eddy ridge 43-52 m below ERA5's [25-31 m]) accounts for 2.8-3.4 K (63-70 % [37-44 %]), the too-wet
  pre-onset surface (EF +0.04 to +0.08 above ERA5's 2012 value) for 0.18-0.41 K [0.17-0.31 K] (0.14-0.32 K with the
  wettest-tercile slope), and 1.0-1.5 K is left [2.1-2.5 K]. E3SM-ERA5/DATM has the smallest error (-4.0 K) because of
  its smaller ridge and EF deficits; E3SM-CLIM/CLIM the largest (-5.2 K). Against the observed climatology (`none`)
  the errors are 2.6-3.8 K [2.7-3.6 K] and the residual -0.1 to +0.4 K [-0.9 to -1.3 K]; the ridge and EF parts are the
  same. The two references differ by the model's warm mean bias (about +1.5 K in late-June Tmax) and bracket the
  answer: `amip` assumes the runs carry all of it at these leads, `none` none of it. The ridge part is therefore
  63-100 % of the error and the residual 0-1.5 K [37-59 %, 0.9-2.5 K]; the four starts alone cannot say which end
  applies (the drift-free control below does).
* **Symmetric reference test** (section 5b of 15, `bridge_reference_bracket.csv`; `../s2s_heatwave_history` 25
  section 5c). The May-1 coupled runs have a known drift D, so the construction here can be tested on them. Scored
  this way, their own 2012 members (23 June window, pooled) have an onset-phase error of -3.9 K (`amip`) and -2.4 K
  (`none`) against -4.8 K drift-free, and a residual of -0.75 and +0.7 K against -1.7 K: in the coupled runs the
  drift-free answer lies beyond the `amip` end, because by late June (54-65-day leads) they carry about 1 K [1.5 K] more than the AMIP bias
  [daily mean: -2.9 / -1.75 against -4.4 K; residual -0.4 / +0.8 against -1.85 K]. At this study's onset leads
  (24-44 days; weeks 4-7) the excess X = D - B is smaller: +0.28 K on average (-0.1 to +0.7 by start, the longest
  lead largest) [+0.80 K, +0.2 to +1.4]. With D = B + X (`coupled-like`) the errors are 4.3-5.5 K [4.6-5.6 K], the
  ridge part 60-65 % [32-37 %] and the residual 1.3-1.8 K [2.9-3.3 K]. The coupled runs thus reach the AMIP bias
  before these leads, so the `amip` end is the better-supported one; the excess comes partly from the interactive
  ocean, which the F20TR runs (prescribed SST) do not have, so `coupled-like` is a bound beyond `amip`, not an
  estimate. Range from this test alone: ridge part 60-70 % [32-44 %], residual 1.0-1.8 K [2.1-3.3 K]; it assumes
  F20TR adjusts at least as fast as the coupled atmosphere-land system. The drift-free control below narrows it.
* **Drift-free control** (section 5c of 15; `bridge_drift_control.csv`, `bridge_drift_excess.csv`). E3SM-CLIM/CLIM
  starts from `FREE_CLIM`, a branch of the AMIP member `v3.LR.amip_0101` on 1 January 2011: its states are the
  model's own climate on the start dates, so its anomaly against the AMIP climatology carries no drift (D = B
  exactly; checked: -0.2 to +0.4 K over the region at weeks 3-8 while B grows to 2.6 K) and `amip` is exact for it.
  Its bridge 2 needs no drift assumption: error -5.2 K [-4.75], ridge part 63 % [41 %], EF part -0.4 K [-0.3],
  residual -1.51 K [-2.49 K]. The configurations started from observed states are warmer than this control at every
  lead week from week 3 and on the onset phase (region: +0.2 to +1.2 K [+0.3 to +0.9], 3-4 of 4 starts; CONUS land
  +0.2 to +0.6 K), never colder: a run still lacking part of B would be colder, unless its own 2012 information
  warmed it by more. For `none` that information would have to be +1.6 to +2.6 K on the onset phase, of which their
  ridge and EF differences from the control give 0.04-0.7 K. Their excess beyond the ridge and EF parts,
  X = +0.14 to +0.48 K [-0.02 to +0.38] (member-resampling 5-95 % of the mean of the starts within -0.3 to +0.9),
  is an upper estimate of their drift beyond B (it also holds any other 2012 information), close to the coupled
  runs' +0.28 K. With D = B + X (`control-based`) every configuration's residual equals the control's by
  construction, so `amip` and `control-based` are the two ends the control allows: ridge part 60-70 % [37-44 %],
  residual 1.0-1.5 K [2.1-2.5 K]. `none` is excluded. A pattern estimate (regressing the CONUS error map on the
  AMIP-bias map, single year) was tested on the 39 coupled years first and rejected: over the region it misses the
  known drift by -0.3 to -0.8 K at weeks 3-9 (`bridge_pattern_drift_validation.csv`).
* **Reading.** The missing onset warming is mainly a circulation deficit: the missed ridge costs 2.8-3.4 K under
  either reference, 63-100 % of the deficit with the daily maximum [37-59 % with the daily mean]. Whether a
  substantial part is left unexplained depended on how much of the model's warm bias the runs carry at 24-39-day
  leads; the drift-free control settles it within the study: 60-70 % [40 %] from the ridge and 1.0-1.5 K
  [2.1-2.5 K] left (the symmetric test with the coupled runs points the same way). Section 7 (bridge 3) attributes
  that residual: with the daily maximum it is the shortwave deficit beyond the ridge. Candidates for that residual are cloud and radiation and processes the two predictors miss; the wet bias costs 0.2-0.4 K, and DART land initialization is expected to add about
  0.15 K [0.1 K]. Land matters in the model at about 0.4-0.5 K per 0.1 EF for the daily maximum [0.3 K for the
  daily mean], so recovering the observed 2012 preconditioning (EF 0.66, against 0.70-0.74 simulated) would add
  about 0.2-0.4 K, but only a ridge of the observed strength recovers most of the observed warming.
* **Caveats.** Within-model associations (EF and T2m share the same weather), not causal effects; b applied to a
  mean-state bias assumes linearity across EF 0.64-0.75 (supported by the coupled binned curve); the coupled runs
  carry ocean feedback; the residual's size is bounded with the drift-free control (`amip` to `control-based`), and
  the control's own initial states differ from the others' (the AMIP reference is exact for it alone); the s2s and
  hind onset phases differ in length (8 days against onset to peak).

## 6. Land preconditioning and energy partitioning (WP4)

From the `hind_lead_eval` land-atmosphere notebooks on `CENTRAL_US`: initial soil water and soil temperature, their
spread and the day-1 verification against ESA CCI (`hind_lead_eval` 01); evapotranspiration and its parts, sensible
and latent heat, evaporative fraction, net radiation and the budget residuals (`hind_lead_eval` 04); ensemble
SM-LH-LCL coupling (`hind_lead_eval` 05). Stage A: is the observed late-May soil-moisture deficit in each initial
state, and does it overlap the heat wave region? Stage B: soil-moisture depletion in June and the flux evolution
before the onset. To build here: the same quantities **on calendar days by start** (`LandAtmCase.summary` keeps them
per start and member), and the Bowen ratio. Pathway to test, not to assume: soil moisture -> ET and energy partition
-> sensible heating and T2m -> onset and intensification; the circulation acts on every step.

## 7. Attribution and synthesis (notebook 16)

`util/heatwave_synthesis.py`; outputs `attribution.csv`, `relations_coefficients.csv`, `relations_r2.csv`,
`bridge3_residual.csv`. Model anomalies against the AMIP climatology; daily maximum [daily mean in brackets].

* **Attribution** (`attribution`). A, L, I and the total of the information design (Y00 E3SM-CLIM/CLIM, Y10
  E3SM-DART/CLIM, Y01 E3SM-CLIM/DART, Y11 E3SM-DART/DART), and E3SM-DART/DART - E3SM-ERA5/DATM, per start and the
  mean of the starts (members unpaired, starts independent; 90 %). The strategy design is computed when its two
  mixed configurations are in `CONFIG_GROUP` (`heatwave_2012_strategy`); its runs are not read in the main set
  (results below, after the reading).
  L here mixes land information with land spread (one CLIM land state, section 2). Mean of the starts:

| Metric | A (DART atmosphere) | L (DART land) | I | total | DART/DART - ERA5/DATM |
|---|---|---|---|---|---|
| root-zone water, pre-onset (kg m-2) | -10.9 [-11.2] | -7.5 [-7.8] | +2.2 [+3.5] | -16.2 [-15.5] | -1.2 [-1.0] |
| EF, pre-onset | -0.01 [-0.02] | -0.04 [-0.04] | 0.00 [+0.01] | -0.04 [-0.04] | 0.00 [+0.01] |
| sensible heat, pre-onset (W m-2) | +1.7 [+3.3] | +6.4 [+6.1] | -0.5 [-2.0] | +7.7 [+7.4] | +0.3 [-0.5] |
| eddy ridge, onset (m) | +6.9 [+4.9] | -2.0 [+0.1] | -1.2 [+0.7] | +3.7 [+5.6] | -3.7 [-0.9] |
| subsidence, onset (hPa day-1) | +0.7 [+0.2] | +2.0 [+0.7] | -1.9 [+1.6] | +0.8 [+2.5] | -2.7 [-2.4] |
| shortwave anomaly, onset (W m-2) | +2.8 [+4.4] | -2.4 [+0.4] | -1.2 [-4.8] | -0.8 [0.0] | -3.5 [-5.1] |
| T, pre-onset week (K) | +1.6 [+1.0] | +0.6 [+0.2] | -0.7 [-0.3] | +1.5 [+0.9] | -0.4 [-0.2] |
| T, onset phase (K) | +1.0 [+0.5] | +0.2 [+0.3] | -0.5 [-0.4] | +0.7 [+0.5] | -0.5 [-0.5] |
| onset warming (K) | -0.6 [-0.5] | -0.4 [+0.1] | +0.2 [-0.1] | -0.9 [-0.5] | -0.2 [-0.2] |
| T, observed event (K) | +1.0 [+0.7] | +0.3 [+0.2] | -0.6 [-0.4] | +0.6 [+0.5] | -0.6 [-0.5] |
| onset matched (fraction) | +0.24 [+0.30] | +0.16 [+0.14] | -0.17 [-0.17] | +0.22 [+0.26] | -0.04 [+0.06] |

  Reading (90 % intervals excluding 0 under both definitions unless stated): the DART atmosphere dries the root
  zone, warms the pre-onset week and the onset phase and raises the match rate, with a smaller jump across the
  onset (daily maximum only): it warms early rather than sharpening the onset. DART land dries the root zone, lowers EF and raises sensible heat (the
  partitioning change of 4b) and raises the match rate by 0.14-0.16; its onset-phase temperature effect is not
  detectable (+0.2 [+0.3] K, intervals across 0), as bridge 1 expects. The interaction is negative for the match
  rate (-0.17; the interval reaches 0 with the daily mean) and small elsewhere: the two components are not additive for the event, the land effect being smaller
  under the DART atmosphere (4d). Against E3SM-ERA5/DATM, E3SM-DART/DART gains nothing (event mean -0.6 [-0.5] K,
  onset phase -0.5 K). Neither component changes the onset-phase subsidence detectably, and none brings the
  shortwave anomaly near ERA5's.
* **Strategy design** (supplementary; notebooks 11, 14, 15, 16 run with `CONFIG_GROUP = "heatwave_2012_strategy"`,
  outputs in the separate workflow tree `hind_heatwave_2012_strategy/`, so the main products keep the main set; run
  2026-12-21, executed copies in `run_logs`). Its information-design and contrast rows equal the main tree's exactly.
  Y00 E3SM-ERA5/DATM, Y10 E3SM-DART/DATM, Y01 E3SM-ERA5/DART, Y11 E3SM-DART/DART; its total is the
  E3SM-DART/DART - E3SM-ERA5/DATM contrast above. Mean of the starts, 90 %:

| Metric | A (DART vs ERA5 atmosphere) | L (DART vs DATM land) | I | total |
|---|---|---|---|---|
| root-zone water, pre-onset (kg m-2) | -1.8 [-2.6] | -1.5 [-1.7] | +2.1 [+3.3] | -1.2 [-1.0] |
| EF, pre-onset | -0.01 [-0.02*] | -0.01 [-0.01] | +0.02 [+0.03*] | 0.00 [+0.01] |
| sensible heat, pre-onset (W m-2) | +0.9 [+2.9*] | +1.6 [+1.3] | -2.2 [-4.8*] | +0.3 [-0.5] |
| eddy ridge, onset (m) | +2.4 [-1.8] | -2.3 [+1.0] | -3.9 [-0.2] | -3.7 [-0.9] |
| shortwave anomaly, onset (W m-2) | +1.6 [-4.3*] | -3.9 [-0.5] | -1.2 [-0.3] | -3.5 [-5.1*] |
| T, pre-onset week (K) | +0.4 [+0.4] | -0.1 [-0.3] | -0.6 [-0.3] | -0.4 [-0.2] |
| T, onset phase (K) | +0.2 [-0.1] | -0.5 [-0.3] | -0.3 [-0.1] | -0.5 [-0.5*] |
| onset warming (K) | -0.2 [-0.5] | -0.4 [0.0] | +0.4 [+0.3] | -0.2 [-0.2] |
| T, observed event (K) | -0.1 [-0.2] | -0.3 [-0.2] | -0.2 [-0.1] | -0.6* [-0.5*] |
| onset matched (fraction) | 0.00 [+0.14*] | +0.02 [+0.10] | -0.06 [-0.17] | -0.04 [+0.06] |

  (* = 90 % interval excludes 0.) Reading: replacing the ERA5 atmosphere by DART's, or the DATM-forced land by
  DART's, changes nothing detectable for the onset with the daily maximum; every term's interval spans 0 except the
  total over the observed event (-0.6 K: E3SM-DART/DART colder than the CAPT-like reference). The starts disagree
  (onset-phase total +0.4, -0.4, -1.2, -1.0 K from 16 to 31 May): the deficit is at the 26 and 31 May starts, split
  between A and L at 26 May (-0.8, -0.8 K), the starts whose DART atmosphere begins with the domain-wide height
  deficit of section 4c (a coincidence in timing, not tested). The two land analyses differ too little (pre-onset EF
  0.01, root-zone water 1.5 kg m-2) for L to be detectable, consistent with bridge 1; the information design's land
  effect is therefore about having a dry 2012 land at all, not about which 2012 land analysis. With the daily mean the
  DART atmosphere raises the match rate (+0.14) and the pre-onset sensible heat but dims the onset (-4.3 W m-2), and
  its total is 0.5 K colder. Figure `synthesis_attribution_strategy.pdf` (strategy tree); its relations and bridge 3
  pool the 7 configurations and are not used (the main tree's 5-configuration ones stand).
* **Member relations** (`member_relations`; 400 members, departures from their configuration-and-start mean).
  Onset-phase T per within-SD: eddy ridge +1.15 K (1.06-1.25) [+1.03], shortwave anomaly +1.51 (1.40-1.63) [+0.94],
  subsidence -0.91 (-1.04 to -0.79) [-0.73], root-zone water -0.30 [-0.25], EF -0.02 [+0.03]; the same in every
  configuration. Variance explained: ridge 45 % [55 %], + EF 1 %, + shortwave 17 % [7 %], + subsidence 10 % [12 %],
  + root-zone water 1 %; together 74 % [76 %]. Subsidence covaries with the shortwave (r = 0.66) and hardly with the
  temperature on its own (r = 0.16): its negative partial coefficient is conditional on the shortwave (subsidence
  that does not clear the sky goes with a cooler onset) and is not read as a subsidence effect. The member spread of
  the onset warming is circulation and cloud; land state and EF add about 1 % each.
* **Bridge 3: the residual** (`residual_decomposition`). Within the model the onset-phase shortwave anomaly rises
  +2.8 W m-2 per 10 m of ridge (2.2-3.4) and +2.8 per 0.1 of EF; its part orthogonal to ridge and EF raises the
  onset-phase T by +0.54 K per 10 W m-2 (0.47-0.60) [+0.32]. ERA5's 2012 onset phase had +54 W m-2 [+43]; the runs
  +5 to +10. Beyond what their ridge and EF deficits imply they lack 33-35 W m-2 [23-28], which costs -1.75 to -1.9 K
  (5-95 % -1.5 to -2.2) [-0.7 to -0.9 K]. With the daily maximum this is more than the whole bridge-2 residual: the
  three parts exceed the shortfall by 0.35 to 0.75 K under `amip` (0.35 K for the drift-free control, 0.25 to 0.40 K
  under `control-based`), so they overlap slightly; with the daily mean 1.4-1.7 K is left (the shortwave
  acts mainly on the afternoon maximum; the night-time part of the daily-mean deficit is not explained by these
  predictors).
* **Satellite check of the observed shortwave** (step 4 of 16, `synthesis_shortwave_check.pdf`,
  `shortwave_check_*.csv`, `bridge3_residual_ceres.csv`; region land; anomalies against 2001-2014 without 2012).
  *Monthly* (CERES EBAF Ed4.1, 2001-2018): ERA5's surface downward shortwave anomalies follow CERES (June r = 0.94,
  May 0.96, July 0.94); June 2012 is the sunniest June of 2001-2018 in both, +29 W m-2 in ERA5 against +32 in CERES
  (May +27 / +28, July +15 / +13), nearly all of it cloud (clear-sky +4.6 / +6.2, cloud effect +25 / +26 W m-2).
  ERA5 is 5-6 W m-2 brighter than CERES in the mean, which cancels in anomalies. *Daily* (CERES SYN1deg-Day Ed4B,
  1 May-31 August 2001-2018, `CERES_SYN1deg/1x1/daily` in the reference archive): the daily anomalies agree
  (r = 0.95 all-sky, 0.96 cloud effect, 0.73 clear-sky; RMSE 10.5 W m-2; 2012 alone r = 0.93). On the onset phase
  ERA5 is brighter than CERES: 23-28 June +44 against +38 W m-2 (cloud effect +36 / +31, clear-sky +7.4 / +6.8)
  [27 June-4 July: +34.5 against +21; cloud effect +31 / +28, clear-sky +3.5 / -7.1]. After the onset phase CERES has
  a clear-sky dimming that ERA5 lacks, so the daily-mean window, which runs into July, loses more. *Clear-sky
  dimming* (step 4b, `synthesis_clear_sky_check.pdf`, `clear_sky_check_windows.csv`; SYN1deg clear-sky split into the
  pristine flux, no cloud and no aerosol, and the aerosol effect, clear minus pristine, with the MATCH aerosol optical
  depth and the precipitable water of the CERES flux calculation): from 29 June to about 5 July the clear sky is
  12-15 W m-2 darker than normal (30 June-3 July), nearly all aerosol effect (-12 to -15 W m-2; pristine -0.2 to
  -2.8); AOD 0.17 on 27 June, 0.44 on 1 July (climatology 0.29); precipitable water near normal. 27 June-7 July:
  CERES clear-sky -6.7 W m-2 (16th of 18 years), ERA5 +2.4 (fixed aerosol climatology). The onset phase is bright and
  clean in both (clear-sky +6.8 / +7.4 W m-2, AOD -0.07, precipitable water -0.45 cm, 16th of 18), so the Tmax bridge
  is not affected and ERA5's brighter onset phase is cloud; the daily-mean window (27 June-4 July) takes in the
  aerosol event. The source of the aerosol (for example the late-June Colorado fires) is not examined. *Climatology*: the
  study's climatologies (ERA5 and AMIP alike, `reference_climatology` / `model_climatology`) are monthly means
  interpolated between mid-month values, which near the solstice run below a daily climatology: by 10 W m-2 for
  ERA5 on the onset phase (+54 against +44 W m-2 [+43 against +34.5]; CERES +49 against +38 [+30 against +21]),
  4 W m-2 clear-sky (the insolation peak) and 6 cloud. The runs' anomalies are against an AMIP climatology built
  the same way, so the ERA5 - model deficit is affected only by the difference between the two seasonal cycles
  near the solstice (not measurable here: no daily AMIP shortwave is archived); absolute anomalies of every side
  are about 10 W m-2 too large. *Bridge 3 with CERES* (ERA5's onset-phase anomaly lowered by ERA5 - CERES under
  the study's climatology, 4.6 W m-2 [12.9]): the orthogonal deficit is 28-31 W m-2 [10-15], the shortwave part
  -1.50 to -1.65 K (31-38 % of the error) [-0.33 to -0.48 K, 8-11 %], and the left part +0.10 to +0.50 K under
  `amip`, 0.00 to +0.15 K under `control-based` [-1.8 to -2.1 / -2.0 to -2.2 K]. With the daily maximum the
  shortwave deficit still accounts for the whole residual; with the daily mean it accounts for less than with ERA5,
  and about 2 K of night-time deficit is left unexplained.
* **Synthesis** (`synthesis_onset_error.pdf`). The onset-phase Tmax shortfall of 4.0-5.2 K against ERA5 is, in the
  model's own sensitivities, about two thirds the missed ridge (60-70 %), 4-8 % the too-wet surface and about 40 % the
  missed clear-sky shortwave beyond the ridge (36-44 %); nothing is left, and the parts add up to 7-18 % more than the
  shortfall [daily mean: 37-44 %, 4-7 %, 17-21 %, 33-38 % left]. Initialization moves the first two only slightly: DART land closes about half of
  E3SM-CLIM/CLIM's EF excess over ERA5 (0.04 of 0.08; bridge 1, +0.15 K) and the DART atmosphere adds about 7 m of
  eddy ridge (+0.45 K at a = 0.65 K per 10 m), against a 43-52 m ridge
  deficit and a 33-35 W m-2 shortwave deficit that no configuration closes. The limit on the 2012 onset in these runs is
  therefore the circulation and its clear skies, not the land initial state; the land states DART provides are
  drier and act in the expected direction, at the size the model's coupling implies. These are within-model
  associations applied to the ERA5 departures: the shortwave deficit is not independent of the circulation and the
  land (clear skies follow subsidence and dry soils). Taking the observed anomaly from CERES instead of ERA5
  (satellite check above) lowers the shortwave share to 31-38 % [8-11 %] and the excess to 2-12 %.
* **Comparison with DeAngelis et al. (2020)** (J. Climate 33, 6229-6253, doi:10.1175/JCLI-D-19-0863.1; SubX
  hindcasts of the 2012 Great Plains flash drought, 1999-2015 reference). Their abstract: skillful predictions are
  restricted to the first two forecast weeks in most models, better (3-4 weeks or more) for certain models and
  start dates, the enhanced skill coming from accurate soil-moisture initialization once dry soils are established
  and from a satisfactory representation of the quasi-stationary cross-Pacific Rossby wave train. In their GEOS
  experiments (from the authors' AMS 2020 presentation; not checked against the paper body), land initialized from a
  different year removes the predicted anomalies after about two weeks, and the wave train and the ridge over North
  America are reasonably predicted only from starts after about 8 June 2012. The two studies agree: the 16-31 May
  starts here precede that date, and none develops the ridge (section 5); the DART land states are drier and the
  model responds to them in the expected direction. They differ in the land contrast: theirs replaces the land with
  another year's (a large perturbation), ours compares two 2012 analyses (DART against the DATM-forced or free
  land), whose EF differs by only 0.03-0.04, so a land effect of 0.15 K is expected and not detectable with 20
  members (bridge 1). Their land result is therefore about having the dry soil at all; ours is about which
  analysis of it. A direct comparison of skill is not possible (one event, one model, different reference period).

## 7b. The study period, weeks 3-8, by phase (16 section 6.6; 04 section 6.4; since 2026-12-22)

Target: 17 June-7 July [18 June-7 July] (section 3), first episode, below-threshold break, onset phase, sustained
heat; mean anomalies; information design, mean of the starts, 90 %; AMIP reference. Outputs `period_attribution.csv`,
`period_relations_*.csv`, `onset_break_relations_*.csv`, `period_links.csv`, `episode_scores.csv`; figures
`synthesis_period_attribution`, `synthesis_lead_decay`, `synthesis_period_relations`, `heatwave_episode_structure_<BIAS>`.

| T anomaly (K) | ERA5 | A | L | I | total |
|---|---|---|---|---|---|
| before the period, 10-16 June [11-17 June] | +1.96 [+1.05] | +1.16 [+1.08] | **+0.99** (0.41, 1.58) [+0.90] | -0.39 [-0.49] | +1.77 [+1.49] |
| first episode | +4.39 [+4.44] | +1.73 [+1.58] | **+0.65** (0.05, 1.26) [+0.50] | -0.82 [-0.70] | +1.57 [+1.38] |
| below-threshold break | +1.22 [+2.54] | +1.19 [+0.88] | +0.41 (-0.25, 1.07) [+0.16] | -0.07 [-0.22] | +1.53 [+0.82] |
| onset phase | +5.74 [+5.29] | +0.97 [+0.51] | +0.18 (-0.43, 0.80) [+0.31] | -0.49 [-0.36] | +0.66 [+0.46] |
| sustained heat (after the peak) | +6.02 | +0.94 [+1.09] | +0.31 (-0.24, 0.87) [+0.08] | -0.62 [-0.45] | +0.63 [+0.72] |
| whole period | +5.17 | +1.12 [+0.87] | +0.35 (-0.06, 0.76) [+0.26] | -0.57 [-0.38] | +0.90 [+0.74] |
| onset jump (onset phase - break) | +4.52 | -0.22 [-0.37] | -0.23 [+0.15] | -0.42 [-0.14] | -0.87 (-1.49, -0.24) [-0.36] |

* **Reach.** The DART atmosphere warms every phase (A +0.9 to +1.7 K), with the eddy ridge strongest in the first
  episode (+17 m [+16 m]). DART land warms the week before the period and the first episode, then fades, although its
  drier root zone (L -5 to -8 kg m-2) and lower EF (-0.03 to -0.04) persist through every phase. The +0.6 K of L in
  the 16-22 June week (section 7 table) is the first episode's. Against the lead week, L is not a smooth decay: it
  sits in the first episode and break of single starts and is near zero in the onset phase at every lead.
* **The break.** In ERA5 the eddy ridge is weak through the first episode and the break and builds only with the onset
  (+4, +6, +56 m [+6, +42, +38 m]); the break comes under still-sunny skies (shortwave +29, +28, +54 W m-2), with the period's wettest day (4.0 mm on 21 June). The members
  stay flat through it (E3SM-ERA5/DATM +1.9, +1.6, +1.7 K; E3SM-DART/DART +1.5, +1.7, +1.2 K).
* **Episodes verified separately** (04 section 6.4, configuration means over the starts): first episode matched
  0.20-0.54 against chance 0.21-0.47 [0.19-0.56 against 0.22-0.51], sustained episode 0.54-0.80 against 0.50-0.79;
  two separate events in 1-34 % of members [5-31 %], one merged event in 4-18 % [0-2 %]. The members miss the heat
  rather than bridge the break, so the break days below the threshold (1.4-1.7 of 2) say little.
* **Member relations.** Period anomaly: eddy ridge R2 0.51 [0.58], + shortwave 0.70, + subsidence 0.80; EF and
  root-zone water before the period add 0.01 or less. Onset phase with the land state of the break: ridge 0.45
  [0.55], break EF and root-zone water +0.02 each. Carry-over (r, pooled 400 members): first episode to break 0.54
  [0.48], break to onset 0.48 [0.34], first episode to onset 0.34 [0.20], onset to sustained 0.34 [0.46]; break rain
  to onset-phase root zone 0.40 [0.59]; break root zone to onset anomaly -0.28 [-0.24].
* **Strategy design** (DART vs ERA5/DATM, `hind_heatwave_2012_strategy`, CTX90): no term detectable in any phase
  except A in the break (+0.77 K, 0.09 to 1.45); the two 2012 land states differ little (root zone -0.5 to -1.7 kg
  m-2, EF 0.00 to -0.01), so the strategy L is near zero throughout (-0.5 to +0.0 K). E3SM-DART/DART is colder than
  E3SM-ERA5/DATM over the whole period (-0.49 K, -0.91 to -0.07) and the sustained heat (-0.61 K).

## 7c. Robustness checks for the paper (notebook 17; since 2026-12-22)

Five checks asked by the paper review, on the saved products of 04, 11, 14, 15 and 16 (`util/heatwave_robustness.py`;
CTM90 in brackets where it differs).

* **Initialization effect against the observational error** (`robustness_error_budget.csv`). Matched references:
  root-zone water at the same depth on both sides (`SM_1M` counts the ELM layers whose bottom lies within 1 m,
  0-82.9 cm; ERA5-Land is on the ELM layers, so its layers 1-7 are summed; the s2s study's 0-100 cm is not used here),
  each against its own 2001-2014 climatology without 2012 (ERA5-Land monthly; the three AMIP members' monthly SOILLIQ +
  SOILICE), both interpolated between mid-month values as the temperature references, and standardized by each
  system's own interannual s.d.; EF anomalies against each system's monthly LH and SH climatology (ERA5; AMIP). ERA5-Land
  is 3.1-3.5 SD below normal over 10 June-7 July; E3SM-CLIM/CLIM is near normal. Share of the E3SM-CLIM/CLIM error
  removed: root zone A 26-31 %, L 11-23 %, total 28-47 % (E3SM-DART/DART still +1.7 to +2.6 SD); EF A 7-36 %, L
  14-45 %, total 29-51 %; T total 93 % before the period, 13 % in the onset phase, 11 % sustained, 19 % over the
  period. Episodes (`robustness_episode_budget.csv`): first and sustained episode matched at chance in every
  configuration; separate episodes 1 % (E3SM-CLIM/CLIM) to 18 % (E3SM-DART/DART) and 34 % (E3SM-ERA5/DATM).
* **Transfer of the s2s bridge** (`robustness_bridge_transfer.csv`, `robustness_predictor_overlap.csv`,
  `robustness_ridge_tail.csv`, `robustness_coefficient_sensitivity.csv`). The s2s coefficients (pooled within fit,
  2012 onset window, eddy ridge) applied without refitting: F20TR member departures slope 1.01, r 0.68 [0.98, 0.75];
  by configuration 0.74 (E3SM-DART/DART) to 1.14; the 20 ensemble means slope 1.12, r 0.80 [0.91, 0.70]. Overlap:
  F20TR ensemble means at the 55-70th (ridge) and 25-48th (EF anomaly) percentiles of the 10140 s2s members; ERA5's
  2012 eddy ridge (+56 m) at the 99th, its EF anomaly at the 8th. The s2s fit is linear to its 99th ridge percentile and
  overpredicts the top 1 % (mean +60 m) by 0.38 K (+-0.30); the upper-quarter slope 0.59 instead of 0.68 makes the
  ridge part of bridge 2 about 10 % smaller (E3SM-CLIM/CLIM -3.0 instead of -3.3 K). Coefficient uncertainty
  (a, b drawn from their 5-95 %) +-0.2 K on the ridge part; each configuration's own F20TR fit -2.3 to -4.0 K.
* **Transitions** (`robustness_transitions.csv`, `robustness_episode_structure.csv`). ERA5: -3.2 K into the break,
  +4.5 K into the onset phase [-1.9, +2.7], eddy ridge +2 then +50 m [+36, -4], shortwave -1 then +26 W m-2, EF anomaly -0.06
  then +0.06. Member changes centre on zero (means -0.5 to +0.4 K, 5-95 % about +-4 K); 8-19 % of members cool as
  much into the break, 1-8 % warm as much into the onset phase, 4-6 % reach the ridge jump. Members with separate
  episodes do not carry the observed transition (onset change -2.9 to +0.7 K).
* **Ordering of the accounting** (`robustness_ordering.csv`, `robustness_ordering_r2.csv`). "Shortwave beyond the
  ridge and EF" (bridge 3) is the shortwave anomaly left after regressing it on ridge and EF across member departures.
  All six orderings of ridge, EF and shortwave (Gram-Schmidt on the F20TR member departures, configurations pooled)
  and their average (Shapley); 5-95 % from resampling members within configuration and start. Variance explained:
  ridge 45 % first, 24 % after the shortwave (Shapley 35 %); shortwave 16-38 % (27 %); EF at most 2 %. Shortfall of
  E3SM-CLIM/CLIM (-5.2 K): ridge -3.3 K first, -1.5 to -1.6 K after the shortwave (Shapley -2.4); ridge + shortwave
  -5.2 K (-5.5 to -4.9) under every ordering, -4.9 K with CERES; left 0.0 to +0.8 K (AMIP or control-based reference),
  +1.5 to +2.2 K against the observed climatology (the model's 1.4 K warm mean state). CTM90: ridge + shortwave -2.3
  to -2.75 K (-1.9 to -2.3 K with CERES), 1.4-2.2 K left. The paper states the combined circulation-radiation part, not separate shares.
* **Influence and dependence** (`robustness_seasonal_influence.csv`, `robustness_seasonal_years.csv`,
  `robustness_start_dependence.csv`). s2s seasonal HWF ACC (main definition, 39 years, 5-95 % from resampling years):
  E3SM-Reanalysis 0.27 with all years, 0.03 without 2012 (2012 the most influential year; HWN 0.21 to 0.08);
  E3SM-FOSIRL 0.11 to 0.12 (HWN 0.21 to 0.21). Starts: the pooled interval of 16 (members only, starts independent)
  against a start-level t interval (the four start values as the sample, 3 d.o.f.) and the leave-one-start-out range.
  A stays detectable before the period, in the first episode, sustained heat and whole period, not in the break or
  the onset phase; L stays detectable before the period (+0.99 K, 0.26 to 1.72; the 16 May start +0.08) and over the
  whole period (+0.35 K, 0.05 to 0.65), not in the first episode (+0.65 K, -0.45 to +1.76, two of four starts).

## 7d. The circulation trajectory: precursor, ridge and initialization (notebook 18; since 2026-12-22)

**Question.** Do the members follow the observed upstream circulation into the sustained episode? Does a member's
precursor tell whether it builds the ridge? Which initialization terms move the circulation measures?

**Data and windows.**
- F20TR members (5 configurations x 4 starts x 20), the 1 May 2012 coupled members (`s2s_heatwave_history` 33) and
  ERA5, all on 1 June-10 July.
- Eddy Z500 as in 33: sector 20-76N, 140E-30W, minus its daily mean, at 2 degrees. F20TR anomalies are against the
  AMIP climatology, ERA5 against its own 2001-2014 climatology. Removing the sector mean also removes the
  DART-atmosphere height offset.
- Windows are 33's, counted from 23 June: 9-15, 16-20, 21-23 and 24-28 June, and late 29 June-7 July.

**Measures.**
- **Upstream score.** `r_up` and `amp_up` against ERA5 over 30-66N, 180-110W. Also `r_era5c` and `r_e3smc` against
  33's composites.
- **Ridge days.** Days of 23 June-7 July with the ridge-box eddy Z500 at or above `ridge_day_m` = 18 m (0.5 SD of
  ERA5 June-July 1980-2018, 35 m); also the longest run and the mean.
- **Placement.** Longitude of the 35-50N maximum within 130-60W.

**Statistics.**
- Member links: within-group correlation (configuration and start means removed), 5-95 % from resampling members.
- A, L, I: as in section 7, per start, then averaged over the starts (90 %).

**Results.**
- **ERA5.** 13 ridge days (longest run 7), +40 m. Placed at 97W in 24-28 June and 89W late. Its 16-20 June upstream
  pattern correlates -0.03 with ERA5's historical composite and 0.41 with E3SM's (33: -0.17 and 0.25-0.27).
- **Configurations.**
  - Ridge days 5.2-7.2, mean ridge +4 to +15 m, placement 89-95W.
  - Members' `r_up` in 16-20 June: 0.13-0.25 (16-28 % at >= 0.5).
  - Ensemble-mean `r_up`: 0.48-0.82, with amplitude 0.18-0.31.
- **Member links.** Precursor in 16-20 June against ridge days: -0.03 (-0.12 to +0.05). The same with the composites
  as templates. Only 21-23 June goes with the ridge (0.12-0.15).
- **A, L, I.**
  - A: `r_up` (16-20 June) +0.08 (-0.01 to +0.18, 3/4), ridge days +1.4 (4/4), mean ridge +7.8 m (4/4).
  - L: about zero for every measure.
  - I: -0.07 on `r_up` (3/4, ns).
  - E3SM-DART/DART minus E3SM-ERA5/DATM: `r_up` -0.11 and `r_e3smc` -0.17 (4/4); ridge unchanged.
- **1 May 2012.** E3SM-Reanalysis `r_up` 0.32 (2 of 10 at >= 0.5), 4.5 ridge days. E3SM-FOSIRL -0.14, 3.9 days.
- **Reading, with 33.** Representation is adequate. (2012's precursor is uncommon only when anchored to the CTX90 onset, 23 June; anchored to CTM90's 27 June it is typical, see 33.) The 2012 pathway is uncommon and is not predicted, and the ridge
  does not follow from the precursor member by member. The atmospheric initialization raises the ridge, but not
  through the measured precursor.

## 7e. What keeps a member's ridge in place (notebook 18 section 6.3; since 2026-12-23)

- **Episodes.** As in `s2s_heatwave_history` 34, in every member: start 12-30 June after two days below 18 m, cap 12
  days. Shortwave, EF and root-zone water as departures from the configuration-and-start mean.
- **Member persistence** (551 episodes; within configuration and start; days per SD): first-day ridge +0.73 (0.49 to
  0.98), downstream +0.57 (0.35 to 0.81), upstream -0.62 (-0.85 to -0.39); speed, shortwave and dry land not
  significant (-0.24 for dry land).
- **Downstream in 23-28 June.** ERA5 +20 m; 39 % of members reach it; A -8.6, L +5.6 (ns); E3SM-DART/DART minus
  E3SM-ERA5/DATM +14.6 m (3.4 to 25.9).
- **Anchoring trough, 24 June-6 July** (window from ERA5's 2012 episode in 34). ERA5 -49 m, <= -30 m on 11 of 13 days
  (34, daily means: -50 m, 1.8th percentile of June-July 13-day means). Configurations -5 to -16 m, 4-5 trough days; 1 May members +1 / +10 m.
  8.8 % of members as deep, 3.5 % as many trough days. A -2.5, L +0.1 (ns), I +10.2 m (0.8 to 19.6); total +7.8 m
  (1.0 to 14.7), -1.15 trough days.
- **Reading.** The forecasts miss the stalled wave after onset, not only the precursor before it. The model holds its
  ridges the way ERA5 does, but the 2012 runs do not produce the persistent trough, and the initial states do not
  change that.

## 7f. The central and eastern Pacific jet (notebook 19; since 2026-12-29)

**Why.** In a separate check (29 Dec 2026, not in the notebooks), the 9 June 2012 starts with the DART atmosphere follow
the observed wave train to about 15 June and then lose it, first over East Asia, then across the Pacific. GEOS keeps it
from starts on or after 9 June (DeAngelis et al. 2020). The 200 hPa jet over the central and eastern Pacific is too
weak in the same runs. Notebook 19 asks whether that is a bias of the model, how fast it appears, and whether it
depends on the horizontal resolution.

**Method** (`util/heatwave_jet.py`).

* June-mean U200 of each year of 2001-2014 on a common grid (1 deg latitude, 2 deg longitude), averaged over 42-48N,
  180-110W. ERA5; the three E3SMv3 AMIP members (their mean); one member (lowest r, i, p, f with files) of every CMIP6
  `amip` and HighResMIP `highresSST-present` run of the NERSC mirror that covers all 14 years. Runs left out are listed.
* Bias: mean of the 14 yearly differences from ERA5, with its 5-95 % Student-t range. The years are paired because all
  runs use observed SST.
* Resolution: the files' `nominal_resolution`, with seven wrong entries corrected from the grids. Families run at two or more resolutions
  under the same protocol are compared by paired years (fine minus coarse).
* Hindcasts: ensemble-mean U200 minus ERA5 on the same dates (00Z ending the day for both), by lead, May starts.

**Results.** E3SMv3 -6.0 m/s (-7.6 to -4.5) against ERA5's 26.1; v1 -9.2, v2 -6.4, v2.1 -5.3. CMIP6 median -5.2 (52
models), HighResMIP -4.1 (22). Rank correlation of grid spacing with the size of the bias: -0.05 and +0.12. To 25 km:
CMCC-CM2 +4.0, ECMWF-IFS +3.8, MRI-AGCM3-2 +3.0 (all clear), FGOALS-f3 +2.5 (not clear). 100 to 50 km: MPI-ESM1-2 and
HadGEM3-GC31 no change, EC-Earth3P -2.9. Hindcasts, days 6-10 / 11-20: E3SM-ERA5/DATM -2.7 / -4.7, E3SM-DART/DART -4.1 / -8.0 m/s.

**Reading.** The weak jet is a bias of the model, shared by most models, that the initial state does not cause. A 25 km
grid would probably reduce it, but physics and tuning matter at least as much. Holding the Pacific winds to ERA5 brings
most of the 2012 ridge back (section 7g); that run corrects the day-to-day wind errors together with the mean jet, so it
does not single out the jet bias.

## 7g. Regional wind nudging of the 9 June start (notebook 20; since 2026-12-30)

**Why.** The free 9 June 2012 starts lose the observed wave train after about 15 June (section 7f). Nudging one region at a
time asks where the error that costs the ridge enters.

**Runs.** E3SM-DART/DART from 00Z 9 June, members EN02, 03, 05, 07, 11-16; same initial states, SST and executable. U and
V relaxed to ERA5 (6 h; 3-hourly, linear in time; levels 26-66 of 80, about 50-850 hPa) with half-weight edges at 20-70N,
150E-145W (Pacific) or 0-65N, 60-140E (Asia), 5 degree taper. Temperature, moisture, the boundary layer and North America are
free. Setup: `run_script/v3_hindcat_lac/README_NUDGE.md`; winds: `ERA5_PL/e3sm_l72_to_l80` of the data archive.

**Method** (`util/heatwave_nudging.py`). Eddy Z500, ridge index and trough box as in section 7e and notebook 18; Tmax anomaly
of the region against the AMIP climatology, ERA5 against its own. Nudged minus free paired by member, 5-95 % range from
10,000 resamples of the pairs.

**Results** (free / Asia / Pacific / ERA5). Ridge, 23 June-7 July: -0.5 / 19 / 28 / 40 m; ridge days 4.5 / 7.5 / 9.7 / 13;
trough, 24 June-6 July: -15 / -34 / -49 / -49 m; Tmax, 23-28 June: 0.3 / 3.7 / 3.0 / 5.7 K, 23 June-7 July: 0.5 / 2.8 / 2.9 /
5.9 K. All effects exclude zero but the Asia run's trough (-39 to 0 m). ERA5's climatology minus the model's is -13 m on the
ridge index, so removing the mean bias alone would act the other way.

**Reading.** The miss is mainly an error that grows upstream after the start; about half of it traces back to Asia. With a
nearly correct onset ridge (41 of 43 m) the Tmax anomaly is still 2.7 K too low, so part of the heat error is not a matter of
ridge strength. The error in actual temperature is smaller, because the model's climatology is too warm (section 7h). Ten members, one start, one event.

## 7h. The heat deficit left by the nudged runs (notebook 21; since 2026-12-30)

**Why.** Section 7g brings back most of the ridge but not all of the heat. This section measures what is left, when it occurs
and which errors occur with it.

**Method** (`util/heatwave_deficit.py`). Region means of every member from the raw output; Tmax, T700, V850: daily maximum or
00Z state ending the day; fluxes, cloud and rain: 00Z-24Z means. References: ERA5, CERES SYN1deg (shortwave and cloud effect),
GPCP (rain), ERA5-Land (root zone, standardized anomalies only). Two baselines: *actual* (E3SM minus reference) and *anomaly*
(each side against its own climatology, the model's from AMIP); they differ by the model's climatological bias. Ridge in
actual values: index plus the difference of the two climatologies (-12.7 m). Phases 23-26 June, 27 June-1 July, 2-7 July,
chosen after seeing the error. May relation: Tmax on ridge and shortwave (also with evaporative fraction or V850), fitted
per phase to the departures of 400 May-start members from their configuration-and-start mean, applied to nudged minus free and
to ERA5 minus nudged; range of implied minus simulated from 2,000 resamples of groups, members and nudged members.

**Results.** Tmax error 23 June-7 July (free / Asia / Pacific): actual -3.6 / -1.4 / -1.3 K, anomaly -5.4 / -3.1 / -3.0 K
(climatology bias +1.7 K). By phase, actual: Asia 0.0, -1.2, -2.4; Pacific -0.6, -2.8, -0.5 K. Pacific, 27 June-1 July against
2-7 July: ridge -19 and -19 m (anomaly), T700 -1.7 and +1.3 K, shortwave -18 and 0 W m-2 against ERA5 but +3 and +7 against
CERES, cloud effect -23 and -9 (ERA5), -14 and -15 (CERES). T700 error of the first phase: -2.9 K east of 95W, -0.5 K west of
it. Rain 9 June-7 July 79-85 mm (free 107, GPCP 44); root zone 1.8-2.0 SD too wet; evaporative fraction within 1 point of ERA5
(free +7). May relation: gain 2.0 of 2.4 K (Pacific), 1.6 of 2.3 K (Asia); left, Pacific, 0.4 of 1.3 K (actual), 1.8 of 3.0 K
(anomaly).

**Reading.** Ridge strength does not separate the Pacific run's cool and warm phases; the displaced low and its cold air do.
The role of shortwave depends on the reference. Land is too wet but shows no excess evaporative share in the nudged runs. These
are errors that occur together, not causes: that needs runs with one factor changed. One start, one event, 10 members.

## 7i. May against June starts (notebook 22; since 2026-12-30)

The 4 and 9 June starts of all seven experiments (20 members each, 280 in all) meet 23 June-7 July at lead day 15-20,
against 24-39 for the May starts. Measures as in 18 (ridge, trough) and 04/05 (Tmax, `amip` reference). A group value is
the mean of its starts, each with the same weight; 90 % intervals resample members within each experiment and start, so
the starts are fixed (`util/heatwave_starts.py`; tables `starts_means.csv`, `starts_reach.csv`, `starts_effects.csv` and
figure `starts_may_june.pdf` in `hind_heatwave_2012_strategy/may_june/`).

| mean of the seven experiments | May | June | ERA5 |
|---|---|---|---|
| ridge days / ridge, 23 June-7 July | 6.5 / +11.4 m | 6.0 / +7.1 m | 13 / +39.8 m |
| upstream trough, 24 June-6 July | -10.5 m | -12.7 m | -49.2 m |
| Tmax anomaly, 23-28 June / 23 June-7 July | +1.3 / +1.2 K | +1.1 / +0.9 K | +5.7 / +5.9 K |
| members reaching ERA5: ridge / ridge and trough / Tmax 23 June-7 July | 56 / 11 / 1 of 560 | 22 / 3 / 0 of 280 | |

| effect, 23 June-7 July | May | June |
|---|---|---|
| observed - free atmosphere, ridge (m) | +10.5 (+7.0 to +13.9) | +3.7 (-1.0 to +8.6) |
| observed - free atmosphere, Tmax (K) | +0.85 (+0.57 to +1.11) | +0.25 (-0.15 to +0.65) |
| DART - ERA5 atmosphere, ridge (m) | -0.4 (-4.5 to +3.9) | -0.7 (-5.9 to +4.4) |
| DART - ERA5 atmosphere, Tmax (K) | -0.21 (-0.55 to +0.12) | -0.46 (-0.88 to -0.04) |
| DART - DATM land, Tmax (K) | -0.36 (-0.69 to -0.05) | -0.18 (-0.61 to +0.24) |

* A closer start does not recover the ridge or the heat, and the gain from an observed atmosphere is smaller in June
  (ridge by 6.8 m, 0.6 to 12.5; Tmax by 0.6 K, 0.1 to 1.1). Part of that is a stronger ridge in E3SM-CLIM/CLIM from the
  June starts (+8 against +4 m).
* This supports the reading that the missed onset is mainly a circulation error that grows quickly after the start;
  section 7g tests it directly.
* Two June starts of one event, and the ridge is weaker from 9 June than from 4 June in all seven experiments.
* The other six-start products (`may_june/`) pool six starts. Three kinds of product differ for the May starts too, by
  design: the "common period" (from the latest start, now 9-15 June), and the bridge fits and drift bounds that pool
  all starts. All other May values are those of the four-start products (checked on every member table).
* DA_LND_CLIMFILL 9 June EN24 is a rerun: the first run failed on 4 August (NaN near the Antarctic coast); the rerun is
  not bit-for-bit, so its heat-wave days differ from the first run's.

## 8. Figures

| Figure | Content | Sources |
|---|---|---|
| 1 | Observed event and antecedent conditions (regional T, threshold, Z500, soil moisture) | 01, ERA5, ESA CCI |
| 2 | Initial land and near-surface differences and factorial contrasts over the box | `hind_lead_eval` 01, 02 |
| 3 | Regional temperature evolution across the four starts and onset metrics | 03, 04 (05, 06) |
| 4 | Circulation on the observed dates and onset T2m, start by start; circulation-conditioned land response | 14, section 5 |
| 4b | Expected land effect and error decomposition from the model's own onset sensitivity | 15, section 5b |
| 5 | Soil moisture and surface energy budget (SM, LH, SH, ET, EF) | `hind_lead_eval` 04, 05; section 6 |
| 4c | Drift-free control: anomaly against the AMIP climatology by lead week and the difference to E3SM-CLIM/CLIM (`bridge_drift_control.pdf`) | 15, section 5b |
| 6 | Attribution: A, L, I, total and DART/DART - ERA5/DATM per start and mean (`synthesis_attribution.pdf`); member relations (`synthesis_relations.pdf`) | 16, section 7 |
| 7 | Onset-phase error under the three references and its ridge, EF, shortwave and leftover parts (`synthesis_onset_error.pdf`) | 16, section 7 |
| 7c | CERES clear-sky budget of 2012: clear-sky, pristine and aerosol-effect anomalies with ERA5 clear-sky, aerosol optical depth, precipitable water (`synthesis_clear_sky_check.pdf`) | 16, section 7 |
| S1 | Strategy-design attribution: A, L, I, total per start and mean (`synthesis_attribution_strategy.pdf`, `figure/hind_heatwave_2012_strategy/`) | 16 (strategy group), section 7 |
| 8 | Initialization effect against the observational error by phase, matched references (`robustness_error_budget.pdf`) | 17, section 7c |
| S2 | Bridge transfer, transitions, ordering, seasonal influence of 2012, start dependence (`robustness_bridge_transfer.pdf`, `robustness_transitions.pdf`, `robustness_ordering.pdf`, `robustness_seasonal_influence.pdf`, `robustness_start_dependence.pdf`) | 17, section 7c |
| 7b | ERA5 against CERES surface shortwave anomalies: June EBAF all-sky and clear-sky, 2012 monthly anomalies, ERA5 and CERES SYN1deg daily series (`synthesis_shortwave_check.pdf`); figure 7 with the observed anomaly from CERES (`synthesis_onset_error_ceres.pdf`) | 16, section 7 |
| 9 | Heat deficit left by the nudged runs: Tmax error by day and phase, error maps, processes, May relation (`deficit_temperature.pdf`, `deficit_maps.pdf`, `deficit_processes.pdf`, `deficit_relation.pdf`) | 21, section 7h |

## 9. Status and order of work

1. Establish the event: definition and onset metric (01, 04), observed evolution (01), coverage and members (all
   starts complete, no missing members): **done**; forecast comparison: all 7 configurations.
2. Initialization sensitivity: comparison matrix (both designs checked: namelists, build, members); ensemble
   means (03, 05), onset timing and magnitude (04), spread and probability (04, 06), contrasts (08): done for the 7
   configurations of `heatwave_2012`.
3. Mechanisms: land-budget post-processing done; land notebooks running (`hind_lead_eval` 01, 02, 04, 05); land
   pathway (11, start-resolved), circulation on fixed dates (14, section 5): done; OMEGA500 (subsidence) and the
   shortwave anomaly added to 14 (2026-12-21).
4. Synthesis: attribution and member relations, bridge 3, comparison with DeAngelis et al. (2020), figures (16,
   section 7): done 2026-12-21; drift of the runs bounded with the drift-free control (15, section 5b).
   Surface shortwave against CERES (16, step 4): EBAF monthly and SYN1deg daily (archived for 1 May-31 August
   2001-2018), bridge 3 with CERES, done 2026-12-21; the clear-sky dimming after the onset phase is aerosol
   (SYN1deg pristine flux, AOD and precipitable water added to the archive), done 2026-12-22.
5. Robustness checks for the paper (17, section 7c): done 2026-12-22.
6. Open: the AMIP seasonal cycle of the shortwave near the solstice (daily AMIP FSDS not archived); an AMIP OMEGA500 climatology for subsidence anomalies. Strategy design in the
   attribution: done 2026-12-21 (section 7, strategy tree).

## 10. Cautions

* One event and four starts 5 days apart: a case study; the starts are not independent samples.
* 20 members per configuration: probabilities are coarse (steps of 0.05); do not over-read them.
* The event definition is fixed from the observations; 09 tests its threshold.
* An atmospheric or land effect is claimed only where section 2 shows the component isolated.
* The initialized runs are warm in June: binary event metrics need the chance baseline (section 4).
* Intervals are conditional ensemble-sampling uncertainty for one event; pooled values over the four starts are
  descriptive. Report start-resolved results first.
* Own-onset composites select on the outcome and inflate the warming; they stay supplementary.
* Conditioning on the ridge selects on an outcome of the initialization (14): exploratory only. The box-mean ridge
  mixes the domain-wide height offset of the DART-atmosphere runs with the ridge; read it with the eddy index.
* The 1980-2018 May-1 coupled hindcasts (`../s2s_heatwave_history`) are a different system: background for
  onset representation, not calibration.
