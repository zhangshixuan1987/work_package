# `hind_heatwave_2012`: data, methods and plan

**Sensitivity of land-atmosphere interactions and heat wave onset to atmospheric and land initialization in
E3SM: the 2012 central U.S. heat wave.** A focused application of the land-atmosphere initialization framework of
[`../hind_lead_eval/METHODS.md`](../hind_lead_eval/METHODS.md). The experiments, members and initial states, the
factorial design and its attribution terms, what else differs between the factorial runs, the time conventions, the
observations, the climatologies and the bias treatments are defined there (sections 1-5) and used unchanged here.
Code: settings `HeatwaveSettings` (`configs/hind_lead_eval_cases.py`), products `util/heatwave_workflow.py`, methods
`util/heatwave_case.py`; outputs `data/hind_heatwave_2012/` and `figure/hind_heatwave_2012/`. Last revised 2026-12-15.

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

**How the experiments answer them** (main set: CLIM/CLIM, ERA5/DATM, DART/DART; secondary: DART/CLIM, CLIM/DART):

| Comparison | Question |
|---|---|
| CLIMO_LND - CLIM_BASE (DART/CLIM - CLIM/CLIM) | what does the DART atmosphere change, with a climate-state land? |
| CLIMO_ATM - CLIM_BASE (CLIM/DART - CLIM/CLIM) | what does the DART land change, with a climate-state atmosphere? |
| DA_COUPLED - CLIMO_LND (DART/DART - DART/CLIM) | what does the DART land change, under the DART atmosphere? |
| DA_COUPLED - CLIMO_ATM (DART/DART - CLIM/DART) | what does the DART atmosphere change, under the DART land? |
| DA_COUPLED - ERA5CLIMFILL (DART/DART - ERA5/DATM) | do the combined changes improve the onset relative to the CAPT-like reference? |

The factorial interaction (CLIM-DART 2 x 2) tests whether the effect of the land initialization depends on the
atmospheric initialization, and vice versa; process diagnostics explain that dependence physically. DART/DATM and
ERA5/DART (`heatwave_2012_strategy`) are supplementary: they ask whether the land response depends on an ERA5 vs a
DART atmosphere.

**Central hypothesis.** Atmospheric initialization sets the meteorological forcing that maintains or erodes the land
memory, while land initialization sets the surface-energy partitioning; their combined evolution decides whether
initialization contributes to realistic onset warming. The results may support this pathway, show that it breaks
down, or show that the atmospheric trigger dominates; each is a result, whether or not DART/DART outperforms
ERA5/DATM.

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
31 July). The seven configurations are not one factorial; they form two 2 x 2 designs that share DART/DART:

| Design | Y00 | Y10 (DART atmosphere) | Y01 (DART land) | Y11 | A and L measure |
|---|---|---|---|---|---|
| strategy (`dart_vs_capt`) | ERA5/DATM ERA5CLIMFILL | DART/DATM DA_ATM | ERA5/DART DA_LND_CLIMFILL | DART/DART DA_COUPLED | what DART adds over the ERA5 strategy |
| information (`lnd_vs_atm`) | CLIM/CLIM CLIM_BASE | DART/CLIM CLIMO_LND | CLIM/DART CLIMO_ATM | DART/DART DA_COUPLED | what DART adds over free-running states (close to each component's total contribution) |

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
  event mean +5.91 K. CTM90 (the numbers in the rest of this section): **27 June-7 July 2012** (11 days), regional
  anomaly peak **4 July, +6.22 K**, event mean +5.32 K. The anomaly is against the observed climatology of `hind_lead_eval/METHODS.md` section 4 (2001-2014
  without 2012, monthly means interpolated to the day); against a calendar-day mean (+-7 days) the peak is +5.94 K.
  ("+5.1 K" in earlier notes is superseded.) ERA5 also exceeds the threshold on 26-28 May, 18-20 June, 16-19 July and
  22-25 July (shorter events).
* **Periods**: antecedent 16 May-26 June (preconditioning), pre-onset 20-26 June, onset 27-30 June, early
  intensification 1-4 July, peak 4 July (secondary target).
* **Coverage** (`coverage.csv`): every start covers the whole event. Onset at lead day 43, 38, 33, 28 (42, 37, 32, 27
  days after the start), end at lead day 53, 48, 43, 38, peak at lead day 50, 45, 40, 35 (lead day 1 = start date).
* The definition is fixed from the observations and applied unchanged to every configuration, start and member; the
  forecast anomaly is against the observed (`none`) or the AMIP (`amip`) climatology.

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
| ERA5 ridge-box / eddy ridge, pre-onset (12) | +14 / +8 m | +26 / +26 m |
| ERA5 ridge-box / eddy ridge, onset phase | +39 / +50 m | +38 / +37 m |
| matched - chance, pooled over starts (04, `none`) | initialized -0.02 to +0.02 (at chance); CLIM/CLIM +0.08 | 0.05-0.07 (beyond chance); CLIM/CLIM +0.17 |
| early false events per member | initialized 0.40-0.70; CLIM/CLIM 0.29 | 0.34-0.57; 0.08 |
| member warming across the onset, minus ERA5's (`none`) | -2.0 to -2.4 K; CLIM/CLIM -1.6 K | -1.8 to -2.4 K; -1.9 K |
| onset-phase anomaly, minus ERA5's (`none`) | -2.6 to -3.8 K | -2.7 to -3.6 K |
| eddy ridge, onset phase, ensemble median (12) | +5 to +12 m against +50 m | +6 to +13 m against +37 m |
| coupled bridge coefficients, 2012 window (15) | a = 0.66 K / 10 m, b = -0.37 K / 0.1 EF | 0.62 / -0.29 |
| onset-phase error = ridge part + EF part + residual (15, mean of the starts) | -2.6 to -3.8 K = -2.6 to -3.2 (82-100 %) + -0.14 to -0.31 + -0.4 to +0.1 | -2.7 to -3.6 K = -1.7 to -2.1 (56-64 %) + -0.17 to -0.31 + -0.8 to -1.2 |

Reading. With the daily maximum the event starts on 23 June, four days before the mean-temperature event, with a
weak pre-onset ridge and an eddy ridge that builds to +50 m in the onset phase. All configurations miss this ridge
(by 40-49 m) and with it nearly all of the missing onset warming: the residual of the bridge drops from about 1 K to a
few tenths. Onset timing is no longer better than chance in the initialized runs, which already exceed the Tmax
threshold more often in June. The land results do not change sign (the EF part stays 0.1-0.3 K). **The result
text of sections 4-5b below gives the CTM90 numbers** (the definition at the time it was written); the table above
gives the main-definition values of the headline results. Executed notebooks of both runs: `run_logs` (not in the
repository).

## 4. Onset prediction (WP2)

| Diagnostic | Notebook |
|---|---|
| regional TREFHT series of all members by start (ensemble mean, 10-90 %), observed series and threshold | 03 |
| **onset**: member events over the whole run; **matched** when overlapping the observed window +- `onset_tolerance_days` (7), else **miss**; **onset error** of matched members; **chance match** (the same widened window slid over the member's own run after week 1: the rate expected from how often the member is hot, so matched - chance is the timing information); **early (false) events**; onset-phase and pre-onset anomalies and the **warming across the onset**; daily member fraction above the threshold | 04 |
| event-window metrics: event-mean and peak anomaly, peak-date error (exact and +-7 days), exceedance days, longest run, accumulated exceedance, area fraction, event precipitation; maps by start | 05 |
| event probability (exact and timing-tolerant), Brier score, CRPS of the event-mean anomaly | 06 |
| lead-window scores (bias, RMSE, CRPS) by start (lead-centred, secondary) | 07 |
| two-configuration contrasts with bootstrap intervals: the single-factor effects against each Y00 (strategy: total, A, L against ERA5/DATM; information: total, A = CLIMO_LND, L = CLIMO_ATM against CLIM/CLIM) and ERA5/DATM − CLIM/CLIM | 08 |
| threshold sensitivity (percentile, threshold years) | 09 |

**First results** (04 and 08, the 7 configurations of `heatwave_2012`, 20 members, `none`; 14 Dec 2026):

* Onset timing: every initialized configuration matches the event at about the chance rate (matched - chance
  0.05-0.07 pooled over the starts; about 0 with `amip`), so onset timing at 27-42 days carries little information.
  CLIM/CLIM is +0.17 above its (low) chance rate only because its members rarely exceed the threshold at all.
* The initialized runs exceed the threshold through June (0.34-0.57 early false events per member; CLIM/CLIM 0.08).
* No configuration captures the abrupt onset: ERA5 warms by +2.6 K across the onset, the members 1.8-2.7 K less; the
  onset-phase anomaly is 2.7-3.6 K too weak in all.
* Event-mean anomaly and CRPS (08, bootstrap 90% intervals, * = excludes 0): ERA5/DATM is warmer and better than
  CLIM/CLIM at every start (+0.75 to +1.35 K, CRPS -0.76 to -1.43 K; significant at 21, 26, 31 May). DART/DART is
  better than CLIM/CLIM at 16 and 21 May (+0.85, +0.92 K). In the information design the gain is atmospheric
  (CLIMO_LND - CLIM/CLIM +0.2 to +0.9 K, significant at 21 and 26 May), not land (CLIMO_ATM - CLIM/CLIM 0.0 to
  +0.5 K, not significant). Within the strategy design no single factor is significant at 16 or 21 May; at 26 May
  DART/DART and ERA5/DART are colder and worse than ERA5/DATM (-1.37 K, -0.85 K; CRPS +1.30, +0.80 K).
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
land (DART/DATM - ERA5/DATM; DART/DART - ERA5/DART) and matched atmosphere (ERA5/DART - ERA5/DATM; DART/DART -
DART/DATM), the total and the information design; RMSE pooled over the starts, member-resampling intervals; an outcome
class per contrast and variable (`early_outcomes.csv`). **Reference neutrality:** ERA5 favours the ERA5-started runs
for the first days (they start on it), a DART analysis would favour the DART runs; GPCP, IMERG and the NOAA OLR are
independent of both and carry the days 1-10 comparison. A symmetric check against the DART analysis (posterior
`eam.i` of the cycled run, daily to 1 June) is possible for the first 1-16 days of the 16-26 May starts but not built.
Withheld observations (radiosondes or surface stations not assimilated) are not available in the archive.

**11, land pathway.** Over the central U.S. land points, per member: rain in days 1-10, day-1 soil water (top 1 m and
5 cm), accumulated rain and mean shortwave from the start to 19 June, pre-onset-week soil water, evaporative fraction
(ELM and EAM) and sensible heat, onset-phase sensible heat and the temperature metrics of 04. (a) Ensemble-mean
differences along the chain for the contrasts of 10; (b) member-level links within each configuration and start
(rain -> soil water -> evaporative fraction -> sensible heat and temperature -> onset warming); (c) the chain against
GPCP/IMERG, ERA5 fluxes and shortwave (model products) and ESA CCI surface soil moisture. ESA CCI may be among the
soil-moisture retrievals the DART land analysis assimilated (its land obs_seq files carry `SMAP_A_SOIL_MOISTURE` and
`MODIS_LEAF_AREA_INDEX`; the 2012 source was not confirmed): it is not counted as independent for the DART-land runs.
Root-zone soil water has no reference here.

**The land-state exchange is already in the matrix.** The 31 May start of ERA5/DART vs ERA5/DATM (and DART/DART vs
DART/DATM) exchanges land states of documented, different origin (DART land analysis vs ERA5-forced DATM spin-up)
under the same atmosphere, which is what a 31 May restart swap would build. It is analysed first (10, 11). A new
restart experiment that swaps the land states *generated along the forecasts* is worth running only if 11 finds a
persistent DART-related land signal; if it does, check the surface energy and water budgets after the swap
(adjustment), and read the result as sensitivity to the exchanged land state, not as the whole land-atmosphere
coupling.

**Results** (10, 11; 7 configurations, 20 members, pooled over the four May starts, central U.S. land; 15 Dec 2026).
RMSE changes are (a - b) / b; "significant" means the 5-95 % member-resampling interval excludes zero.

*DART vs ERA5 atmosphere at matched land* (DART/DATM - ERA5/DATM; DART/DART - ERA5/DART gives the same picture):

* Days 1-5: precipitation is worse against both independent references (GPCP and IMERG +4 to +5 %, significant);
  OLR is neutral. Against ERA5, T850 (+13 %), Z500 (+11 %) and TMQ (+6 %) are worse (partly the reference favouring
  the ERA5 starts), the 850 hPa zonal wind is better (-5 %) despite that, and 2-m temperature is slightly better (-4 %).
* Days 6-10: 2-m temperature is much worse (+25 %; the DART runs warm to a +0.5 K mean error while the ERA5 runs
  stay near 0) and TMQ is worse (+13 %); 850 hPa winds, Z500 and U200 are better (-7 to -12 %).
* Days 11-20: DART is better in the large-scale fields (Z500 -19 %, U850 -6 to -9 %, U200 -7 %, TMQ -8 %) and
  slightly in IMERG precipitation (-4 %) and OLR (-5 %, DART land): a benefit that appears after the first ten days.
* Pre-onset week: no significant difference.
* Onset phase: Z500 is much worse (+49 to +56 %): the DART-started runs have a -31 m Z500 mean error where the
  ERA5-started runs have +8 m. This is mostly a domain-wide height offset, not a weaker ridge: with the domain mean
  removed the DART-started ridge is as strong as the ERA5-started one (4c, section 5). The total (DART/DART - ERA5/DATM) is worse in 2-m temperature (+12 %),
  IMERG precipitation (+8 %) and OLR (+9 %).
* Outcome: by the planning table, *some variables improve (large-scale circulation at days 6-20), the onset does
  not*; the independent precipitation shows an early degradation, not a benefit.

*Land at matched atmosphere* (ERA5/DART - ERA5/DATM, DART/DART - DART/DATM): no detectable effect on any verified
variable in any window, apart from three isolated small differences (T850 and Q850 -1 to -2 % at days 1-5, OLR +8 %
pre-onset). *Information design:* the DART atmosphere against climate states (DART/CLIM - CLIM/CLIM) improves
everything at days 1-10 (-13 to -64 %), and 2-m temperature, T850 and U200 still in the onset phase (-10 to -13 %).
The DART land against climatological land (CLIM/DART - CLIM/CLIM) improves 2-m temperature by 4-10 % through the
pre-onset week. Land initialization matters against a climatological land state (-18.7 kg m-2 of root-zone water
at day 1), not between the two analysed land states.

*Land pathway (11):*

* The initial land difference is small: the DART land is +0.4 to +0.6 kg m-2 wetter in the top 1 m than the DATM land
  at the 16-26 May starts and +5.1 kg m-2 at 31 May, while the member spread of the pre-onset root-zone water is 6-13
  kg m-2.
* Memory is a two-part result. *Ensemble-mean memory:* the DART - CLIM land difference (-10 to -28 kg m-2 at day 1)
  keeps 20-52 % of its day-1 value in the pre-onset week under the climatological atmosphere and 2-42 % under the
  DART atmosphere, per start (`land_memory_ensemble.csv`); the DART vs DATM difference is small from the start and
  not significant pre-onset (31 May: +0.9 and +4.4 kg m-2). *Member-level persistence:* r(day 1, pre-onset) of
  root-zone water within a configuration and start is -0.21 to +0.45 (pooled 0.09), but the day-1 member s.d. is
  0.01-0.9 kg m-2 against 6-13 kg m-2 pre-onset (spread ratio 0.001-0.14, `land_memory_members.csv`): the
  perturbations are too small to rank the members, so this says little about land memory. Reading: initial
  land-state differences retain ensemble-mean memory, while member-level soil-water rankings have little predictive
  persistence to the pre-onset period. Pre-onset soil water within a configuration is set by the rain (r = 0.86) and
  shortwave (r = -0.80) after the start.
* The pathway is active in the model: soil water -> evaporative fraction r = 0.56, soil water -> sensible heat
  r = -0.51, soil water -> turbulent flux (LH + SH, an available-energy proxy) r = 0.04, evaporative fraction ->
  pre-onset T2m anomaly r = -0.18, pre-onset soil water -> onset-phase anomaly r = -0.24 (all but the turbulent flux
  significant): drier members repartition a nearly unchanged available energy toward sensible heat. Evaporative
  fraction -> sensible heat (r = -0.98) is no longer used: EF = LH / (LH + SH) makes it largely definitional. The
  last link, evaporative fraction -> warming across the onset, is absent (r = 0.04).
* The DART atmosphere does leave a land imprint through this pathway (DART/DATM - ERA5/DATM, pre-onset week): +2.5 W
  m-2 shortwave, drier surface soil (-0.008 m3 m-3), lower evaporative fraction (-0.019) and +2.9 W m-2 sensible
  heat, all significant. It does not improve the onset: the warming across the onset is 0.54 K weaker (significant).
* A common model bias dominates: every initialized configuration rains 18-22 mm too much from the start to 19 June
  (GPCP 55 mm; CLIM/CLIM +37 mm) and about twice GPCP by early July. Its pre-onset evaporative fraction is 0.04-0.06
  too high and its sensible heat 5-9 W m-2 too low against ERA5, and none reproduces the late-June surge of surface
  shortwave in ERA5.
* The 31 May land-state exchange already in the matrix shows no persistent DART-land signal. By the criterion above,
  a new restart swap is not warranted. The model's antecedent rain and flux bias is the larger obstacle to the onset.

*Start-resolved* (`pathway_contrasts_by_start.csv`, figure `pathway_contrasts_by_start.png`; each start separately
with 5-95 % member-resampling intervals, which are conditional ensemble-sampling uncertainty for this one event, not
uncertainty across independent events; the mean of the starts is descriptive, with the number of starts sharing its
sign). Rain is also compared over the common calendar period 31 May-19 June:

* DART atmosphere against climate states (DART/CLIM - CLIM/CLIM): common-period rain -0.6 to -13.5 mm (mean -7.1,
  4/4 starts), shortwave +1.9 to +17.4 W m-2 (4/4), pre-onset root-zone water -5.9 to -20.6 kg m-2 (4/4, every start
  significant), pre-onset T2m +0.98 K (3/4), onset-phase T2m +0.3 to +0.8 K (4/4, none significant alone).
* DART land under the climatological atmosphere (CLIM/DART - CLIM/CLIM): root-zone water -3.7 to -14.9 kg m-2 (4/4),
  sensible heat +3.3 to +9.7 W m-2 (4/4), turbulent flux +0.5 W m-2 (2/4), onset-phase T2m -0.13 to +0.55 K (mean
  +0.31, 3/4, none significant). Under the DART atmosphere (DART/DART - DART/CLIM): root-zone water -0.2 to -7.4
  (4/4), sensible heat +1.5 to +6.5 (4/4), onset-phase T2m -0.77 to +0.24 K (mean -0.05).
* The single starts disagree in sign for several contrasts (e.g. DART/DART - CLIM/DART rain: -13.5, -2.1, +8.0,
  -13.5 mm): the pooled intervals of the tables above understate how much one start can differ from another.

**Interpretation (11), defensible readings:**

| Finding | Reading |
|---|---|
| The DART atmosphere lowers rain, raises shortwave and dries the root zone at every start | Atmospheric initialization substantially shapes the pre-onset land state |
| DART land lowers soil water and latent heat and raises sensible heat through the pre-onset week | Initial land differences affect surface energy partitioning |
| No onset-phase T2m land contrast excludes zero at any start | No clearly detected regional temperature benefit under the simulated atmospheric evolution |
| DART/DART dries less than the sum of the two single changes | The combined drying is less than additive |
| Members warm 2.1-2.7 K around their own onset, 0.2-0.9 K around the observed one | Inflated by event selection; supplementary (`onset_supplement.csv`) |
| All configurations are too wet | A weak temperature response does not show that land is unimportant; the perturbations may not span the observed preconditioning |

Wetness evidence differs by variable: rain has a wet bias against GPCP (+17 to +37 mm from the start to 19 June;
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
Member-level and ensemble, `none` reference (`onset_fidelity.csv`, `onset_fidelity.png`):

| | CLIM/CLIM | ERA5/DATM | DART/DART | DART/CLIM | CLIM/DART | ERA5 |
|---|---|---|---|---|---|---|
| matched - chance (5-95 %) | 0.17 (0.12-0.22) | 0.06 (0.01-0.10) | 0.06 (0.02-0.09) | 0.07 (0.04-0.10) | 0.05 (0.02-0.09) | |
| member fraction above threshold, onset phase / early June | 0.29 / 0.08 | 0.48 / 0.25 | 0.39 / 0.27 | 0.39 / 0.19 | 0.35 / 0.15 | |
| early false events per member | 0.08 | 0.50 | 0.58 | 0.39 | 0.34 | |
| warming across the onset, member median (K) | 0.78 | 0.30 | 0.35 | 0.38 | 0.72 | 2.64 |
| onset-phase anomaly, member median (K) | 1.66 | 2.71 | 2.22 | 2.19 | 2.03 | 5.29 |
| ridge Z500 anomaly (box), pre-onset / onset phase (m) | +5 / +12 | +26 / +26 | -13 / -12 | -15 / -17 | +5 / +14 | +26 / +38 |
| domain-mean Z500 anomaly (map box), onset phase (m) | +6 | +13 | -23 | -27 | +8 | +1 |
| eddy ridge (box minus domain), pre-onset / onset phase (m) | +1 / +6 | +11 / +13 | +8 / +12 | +10 / +11 | 0 / +6 | +26 / +37 |
| members reaching half of ERA5, onset phase, box / eddy | 0.39 / 0.26 | 0.57 / 0.48 | 0.15 / 0.35 | 0.14 / 0.38 | 0.42 / 0.35 | |
| antecedent rain / GPCP | 1.66 | 1.40 | 1.33 | 1.32 | 1.66 | 1 |
| pre-onset evaporative fraction error (EAM vs ERA5) | +0.10 | +0.06 | +0.06 | +0.08 | +0.07 | |

Ridge: box-mean Z500 over 35-50N, 110-80W; model anomalies against the free-running AMIP climatology (mean bias
removed; against the ERA5 climatology CLIM/CLIM would show a spurious +35 m "ridge"), ERA5 against its own. Eddy
ridge: the same anomaly minus the domain-mean anomaly over the CONUS map box (24.5-50.5N, 125.5-65.5W), which removes
a domain-wide height offset; the `ridge` verdict of `onset_fidelity.csv` needs half of ERA5 on both indices
(otherwise "heights high, shape weak" or "shape present, heights low").

* **Occurrence and timing:** matched - chance is above zero for every configuration but small (0.05-0.07 for the
  initialized runs); the event probability near 27 June is raised, but so is early June's (false events 0.3-0.6
  per member). Not a distinct timing signal.
* **Rapid warming and intensity:** not reproduced by any configuration (warming 0.3-0.8 K against 2.6 K;
  onset-phase anomaly 1.7-2.7 K against 5.3 K; 15-25 % of members reach 75 % of the ERA5 anomaly).
* **Physical evolution:** on the box index ERA5/DATM builds the ridge (pre-onset +26 m as ERA5; onset phase +26
  against +38 m) and the DART-atmosphere runs have none (-12 to -17 m). Most of that difference is a domain-wide
  offset: the DART-atmosphere runs sit 23-27 m below the AMIP climatology over the whole map box in the onset phase
  (ERA5/DATM +13 m, ERA5 +1 m), and at the 26 and 31 May starts they begin 40-60 m low and never recover it. The
  ridge shape (eddy index) is weak in *every* configuration: +6 to +13 m in the onset phase against +37 m, with the
  DART-atmosphere runs (+11 to +12 m) as strong as ERA5/DATM (+13 m) and stronger than the climatological
  atmosphere (+6 m); ERA5/DATM's box-index ridge is in part its +13 m domain-wide offset. 26-48 % of members reach
  half of the ERA5 eddy ridge. Every configuration is too wet before the onset (rain 1.3-1.7 x GPCP) with too much
  evaporation (evaporative fraction +0.06 to +0.10).
* **Framing that follows:** the onset is not reproduced, so the study asks *how atmospheric and land
  initialization affect the processes leading toward the onset, and where the simulated evolution departs from the
  observed event*, a diagnosis of onset failure, not an attribution of the observed onset. In no configuration does
  the ridge reach the observed strength, so the weak warming cannot be attributed mainly to the land in any of
  them; in all, the soils stay too wet and evaporation too strong, where a land-amplification deficit is also
  plausible. The DART-atmosphere runs add a domain-wide height deficit whose cause is not established.
* **Member-onset-aligned composites** (11, `onset_aligned_warming.csv`): members with a matched event warm 2.1-2.7 K
  around their own onset (ERA5 2.5 K) but 0.2-0.9 K around the observed onset. These members are *selected* by their
  threshold crossing, which builds warming into the composite: exploratory only, not primary evidence; the
  full-ensemble factorial comparisons stay primary.

## 4d. The land initialization questions and member correspondence (notebook 11)

DART land minus another land state at the same atmosphere (`land_contrast_windows.csv`; members unpaired; pooled
over the May starts; * = 5-95 % interval excludes 0):

| | day 1 | days 6-10 | days 11-20 | pre-onset | onset phase |
|---|---|---|---|---|---|
| root-zone water (kg m-2), DART - CLIM land, CLIM atm | -18.7* | -13.2* | -9.8* | -7.8* | -5.6* |
| same, DART atm | -18.5* | -13.0* | -9.1* | -4.3* | -1.5 |
| latent heat (W m-2), CLIM atm / DART atm | +5.0* / -4.8* | -6.1* / -6.1* | -5.0* / -4.4* | -5.5* / -2.5* | -6.3* / -0.6 |
| sensible heat (W m-2), CLIM atm / DART atm | +8.8* / +12.3* | +8.0* / +7.7* | +4.1* / +5.7* | +6.1* / +4.1* | +5.4* / +0.7 |
| root-zone water, DART - DATM land, ERA5 atm / DART atm (supplementary) | +1.6* / +1.6* | +1.3* / +1.5* | +0.1 / +1.6* | -1.7 / +1.6 | -0.1 / +2.3 |

1. **Meaningful initial contrast?** DART vs climatological land: yes, -18.7 kg m-2 in the top 1 m (about 48 member
   s.d.), -0.042 m3 m-3 at 5 cm. DART vs DATM-forced land: small, +1.6 kg m-2 (4 s.d. at day 1, but well below the
   6-13 kg m-2 spread the atmosphere builds by June).
2. **Survives to the onset?** DART vs climatological land: partly, -7.8 kg m-2 in the pre-onset week under the
   climatological atmosphere, -4.3 under the DART atmosphere, and -1.5 (not significant) in the onset phase under
   the DART atmosphere. DART vs DATM land: no, gone after day 10 under the ERA5 atmosphere.
3. **Changes latent and sensible heating?** Yes, the drier DART land lowers latent heat by 5-6 W m-2 and raises
   sensible heat by 4-9 W m-2 through the pre-onset week (evaporative fraction -0.02 to -0.05).
4. **Depends on the atmosphere?** Yes, significant interactions: under the DART atmosphere the land contrast decays
   faster (root-zone interaction +3.5 kg m-2 pre-onset, +4.1 onset; latent heat +3.0 and +5.7 W m-2): the DART
   atmosphere's meteorology erodes the land memory, as the central hypothesis puts it.
5. **More realistic?** Against ERA5 fluxes (model products), yes: every configuration's latent heat is too high and
   sensible heat too low, and DART land moves both toward ERA5 (e.g. pre-onset sensible heat error -16 W m-2
   CLIM/CLIM vs -10 CLIM/DART). Against ESA CCI at 5 cm, mixed: the climatological land is too wet (+0.026 at day 1),
   the DART land too dry (-0.025); ESA CCI may have been assimilated by the DART land analysis.

**Do the relationships change?** (`relationship_slopes.csv`): the soil water -> evaporative fraction slope differs
between configurations (steeper with the DART atmosphere and the climatological land, +0.0014 per kg m-2; flatter
with the DART land, -0.0014; both significant), evaporative fraction -> sensible heat is steeper under DART/DART than
DART/CLIM (-11 W m-2 per unit EF). Because the configurations sample different soil-water ranges (raw scatter,
`relationship_scatter.png`), the slopes are recompared only over the overlapping 5-95 % range of absolute soil water
(`relationship_overlap.csv`; start fixed effects): the single-change differences of the soil water -> EF slope are
no longer significant there (CLIM/DART - CLIM/CLIM -0.0016, DART/CLIM - CLIM/CLIM +0.0015 per kg m-2), while
DART/DART stays flatter than both single changes (-0.0025 to -0.0028, significant) and has a weaker soil water ->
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
* Empirically (r of member departures with the corresponding DART/DART members, regional T2m): same DART atmosphere
  0.9-0.99 to day 10, 0.2-0.4 at days 11-20, about 0 after day 20; ERA5/DATM with the metadata mapping 0.8 at days
  1-5, by label 0.1 (only 11 labels overlap); CLIM/CLIM about 0. Member pairing adds power only in the first 10
  days and none at the onset (leads 28-43). **All inference in these notebooks is unpaired** (members resampled
  independently per configuration; `init_benefit` pairs start dates, not members).

## 4e. Background: heat wave onset in the coupled E3SMv3 S2S hindcasts (`../s2s_heatwave_history`)

Moved to its own directory ([`../s2s_heatwave_history/METHODS.md`](../s2s_heatwave_history/METHODS.md)): the
1980-2018 May-1 fully coupled WCYCL20TR hindcasts (interactive ocean and sea ice; 2 sources x 39 years x 10
members). A different system from the F20TR hindcasts here (prescribed SST and sea ice), with the same atmosphere and
land components (EAM v3 and ELM with identical physics and tuning namelists, the same grid, topography and
land-use timeseries; the configuration check is in that METHODS), used as **background for how E3SMv3 represents
heat wave onset**, not to calibrate these experiments. Both directories define heat waves on daily maximum T2m
(CTX90pct of Perkins and Alexander 2013, section 3b) and keep the daily mean as a sensitivity; the numbers below are
for the daily mean unless stated:

* E3SMv3 represents onset (frequency, duration, warming across the onset; antecedent rain, EF and the ridge as in
  ERA5; onset-phase intensity 15-20 % too strong, with the excess box-ridge height mostly a CONUS-wide rise rather
  than a stronger eddy ridge; with the daily maximum the warming across the onset is also 14-16 % too strong), so a
  weak 2012 onset is not a general inability of the atmosphere-land model to produce onsets;
* it does not place the observed events at 1-3-month leads (matched - chance about 0, BSS below 0); the 2012
  forecast is typical of the other events;
* the observed 2012 event is extreme in land preconditioning (driest antecedent rain, 4th percentile soil water and
  EF, largest pre-onset sensible heat); its ridge-box Z500 is ordinary (54th percentile before onset) but its eddy
  ridge is strong a week before onset (86th) under low CONUS-wide heights; with the daily maximum the event starts
  four days earlier (23 June, 15 days, the highest peak of 1980-2018) and the eddy ridge builds with it (93rd
  percentile in the onset phase);
* skill and drift do not transfer: the coupled May-1 runs drift +2.3 to +2.8 K by 27 June against the +1.0 K AMIP
  bias removed here, and they predict the SST and sea ice the F20TR runs are given.

## 5. Circulation on the observed dates and the circulation-conditioned land response (notebook 14)

Question: is the weak warming on the observed dates associated mainly with a failure to develop the observed
circulation, and does the land sensitivity depend on that circulation? Every member on the same calendar periods
(pre-onset week 20-26 June, onset phase 27 Jun-4 Jul, peak day 4 July), no event selection; ERA5 1x1 daily for the
reference; `util/heatwave_circulation.py`.

**Step 1, fixed-date circulation.** On the CONUS map box: Z500 anomaly (models against the AMIP calendar-day
climatology, ERA5 against its own) and its pattern correlation and RMSE against ERA5 (centred, cos-lat); the ridge
(box-mean Z500 anomaly over 35-50N, 110-80W, `ridge_box`, the index of 12); the domain-mean Z500 anomaly and the
**eddy ridge** (ridge box minus domain mean); the anomaly-weighted centroid of the positive Z500 anomaly. Over the
region's land: T850 anomaly, V850, 850-hPa temperature advection -(u dT/dx + v dT/dy) from the daily states, and
downward shortwave. The ridge box and region were fixed from the observed event before this analysis (01, 12).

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

**Results** (14; 5 configurations of `heatwave_2012`, 4 starts x 20 members; 15 Dec 2026):

* *No configuration develops the observed circulation.* ERA5 onset phase: ridge +38 m, eddy ridge +40 m, T850
  +7.1 K, V850 4.2 m s-1, shortwave 323 W m-2, T2m +5.3 K. Ensemble means per start: ridge -38 to +29 m, eddy ridge
  0 to 19 m, Z500 pattern correlation with ERA5 -0.03 to 0.34, T850 +0.9 to +2.5 K, shortwave 294-306 W m-2, T2m
  +1.4 to +3.0 K. Temperature advection is close to ERA5 (-0.0 to -1.4 vs -0.7 K day-1): the deficit is in
  the ridge and the cloud / shortwave, not in the advection.
* *A domain-wide height offset in the DART-atmosphere runs.* DART/DART and DART/CLIM have a domain-mean Z500 anomaly
  of -11 to -47 m in the onset phase (CLIM and ERA5 atmospheres +1 to +16 m; ERA5 +6 m) and a ridge centroid 1-4
  degrees north of ERA5's. Their low box-mean ridge (the "weaker ridge" of 10 and 12) is mostly this uniform offset:
  their eddy ridge (3-15 m) is as large as the other configurations'. The cause of the offset (a column-mean
  temperature drift of the DART-started atmosphere, or the AMIP reference) is not established.
* *The onset temperature goes with the circulation.* Within configuration and start, r(onset ridge, onset T2m) =
  0.64 (0.59-0.68), eddy ridge 0.74, Z500 pattern 0.65, shortwave 0.56, T850 0.95, advection -0.09; pre-onset ridge
  0.33. Land: r(pre-onset soil water, onset T2m) = -0.24, EF -0.15. Jointly (standardized), ridge +0.62, soil water
  -0.19 (predictors nearly uncorrelated, r = -0.08): the circulation accounts for most of the member spread of the
  onset temperature, with a smaller, separate soil-water association.
* *Circulation-conditioned land response (exploratory).* Members building the ridge (box / eddy index, of 80):
  CLIM/CLIM 31 / 19, ERA5/DATM 46 / 36, DART/DART 12 / 26, DART/CLIM 11 / 29, CLIM/DART 34 / 26. Under the
  climatological atmosphere, DART land is warmer in the onset phase among ridge members (+0.58 K, 0.05 to 1.09, box;
  +0.61 K, 0.05 to 1.14, eddy) and not among no-ridge members (+0.07 / -0.02 K); the continuous interaction is
  +0.19 K per 10 m (0.05 to 0.33) with the box index and +0.12 (-0.10 to 0.32) with the eddy index. Under the DART
  atmosphere no land effect appears with either index (ridge members +0.06 K eddy; box-index ridge group only 10
  vs 9 members at 2 starts). Hypothesis: the DART land's drier, higher-sensible-heat state warms the onset only
  where a ridge develops, and only under the climatological atmosphere, where the land contrast survives best (4d).
* *Reading.* The circulation explanation is supported: the observed-date warming is weak mainly because the
  observed ridge, its cloud-free shortwave and the low-level heat are not reproduced, at any start; land
  initialization changes partitioning, and its temperature signal is at most a few tenths of a kelvin, conditional
  on a ridge. Circulation and timing errors limit the expression of land effects (a hypothesis, not a demonstration).

The three findings of the study: (1) atmospheric initialization reshapes antecedent rain and drying (4b); (2) land
initialization changes partitioning without recovering the observed-date warming (4b, 4d); (3) circulation and
timing errors limit the expression of land effects (this section, a hypothesis supported by the within-group
relationships and the exploratory conditioning).

## 5b. The model's own onset sensitivity applied to 2012 (notebook 15; bridge to `../s2s_heatwave_history`)

The coupled S2S hindcasts share the EAM v3 / ELM physics with these runs, so their onset sensitivity
`T2m(onset phase) = a ridge / 10 m + b EF(pre-onset) / 0.1`, fitted on fixed calendar windows over 2 sources x 39
years x 10 members (`../s2s_heatwave_history/METHODS.md` section 3), is used as an external sensitivity. Default:
the 2012 calendar window, sources pooled, eddy ridge, `within` (member departures; a = 0.62 K / 10 m, b = -0.29 K
/ 0.1 EF, the CTM90 values used in the text below). Same definitions here (EF of EAM, `EF_ATM_pre`; ridge indices
of 14). The notebook reads the coefficients of its own heat wave definition
(`util/heatwave_bridge.s2s_coefficients(output_root, definition)`): CTX90 (main) a = 0.66, b = -0.37 in the 2012
window, with a larger land term; section 3b gives its decomposition.

* **Same sensitivity in the 2012 runs.** The same fit on the 400 members here (departures from the configuration-
  and-start mean): a = 0.61 (0.57-0.65), b = -0.35 (-0.54 to -0.16), both inside the coupled-model range; per
  configuration a = 0.50-0.70, b = -0.03 to -0.81 (wide intervals, 80 members each). The 2012 factorial has the
  model's usual onset sensitivity, estimated far more precisely from the coupled set.
* **Bridge 1, expected land effect** (`bridge_expected_contrasts.csv`). DART land lowers pre-onset EF by 0.02-0.04
  (mean of the starts), so the expected land part of the onset-phase T2m is b x dEF = +0.11 K (0.06-0.15) under the
  climatological atmosphere (CLIM/DART - CLIM/CLIM; simulated +0.31 K, -0.14 to +0.74) and +0.07 K (0.04-0.09) under
  the DART atmosphere (DART/DART - DART/CLIM; simulated -0.05 K, -0.46 to +0.37); at most +0.19 K at one start. The
  member-resampling intervals of one start are +-0.8 to 1 K, of the mean of the starts +-0.4 K: an effect of 0.1 K is
  below what these ensembles can detect, so its non-detection (section 4b) is what the model's physics implies for
  the EF change DART land produces, not evidence that the land state is unimportant. Detecting 0.1 K (5 % test, 90 %
  power) from the mean of the four starts needs a standard error near 0.035 K against about 0.25 K now: about 50
  times the members (of order 1000 per configuration and start). The start-to-start swings of the simulated differences follow
  the circulation part a x dridge (-1.0 to +0.9 K by start), not the land part.
* **Bridge 2, error decomposition** (`bridge_error_decomposition.csv`). The onset-phase T2m is 2.7-3.6 K below ERA5
  (mean of the starts). With the coupled coefficients: the ridge deficit (eddy ridge 27-34 m below ERA5's) accounts
  for 1.7-2.1 K (about 60 %), the too-wet pre-onset surface (EF +0.06 to +0.11 above ERA5's 2012 value) for
  0.17-0.31 K (5-9 %; 0.14-0.27 K with the wettest-tercile slope), and 0.8-1.2 K (about 30 %) is left (clouds and
  shortwave beyond the ridge, advection, the anomaly reference). ERA5/DATM has the smallest error (-2.7 K) because
  of its smaller ridge and EF deficits; CLIM/CLIM the largest (-3.6 K).
* **Reading.** The missing onset warming is mainly a circulation deficit; the wet bias costs a few tenths of a
  kelvin, and DART land initialization is expected to add about a tenth. Land matters in the model at the rate of
  about 0.3 K per 0.1 EF, so recovering the observed 2012 preconditioning (EF 0.64, against 0.70-0.75 simulated)
  would add about 0.2-0.3 K, but only a ridge of the observed strength recovers most of the observed warming.
* **Caveats.** Within-model associations (EF and T2m share the same weather), not causal effects; b applied to a
  mean-state bias assumes linearity across EF 0.64-0.75 (supported by the coupled binned curve); the coupled runs
  carry ocean feedback; the residual is not attributed.

## 6. Land preconditioning and energy partitioning (WP4)

From the `hind_lead_eval` land-atmosphere notebooks on `CENTRAL_US`: initial soil water and soil temperature, their
spread and the day-1 verification against ESA CCI (`hind_lead_eval` 01); evapotranspiration and its parts, sensible
and latent heat, evaporative fraction, net radiation and the budget residuals (`hind_lead_eval` 04); ensemble
SM-LH-LCL coupling (`hind_lead_eval` 05). Stage A: is the observed late-May soil-moisture deficit in each initial
state, and does it overlap the heat wave region? Stage B: soil-moisture depletion in June and the flux evolution
before the onset. To build here: the same quantities **on calendar days by start** (`LandAtmCase.summary` keeps them
per start and member), and the Bowen ratio. Pathway to test, not to assume: soil moisture -> ET and energy partition
-> sensible heating and T2m -> onset and intensification; the circulation acts on every step.

## 7. Attribution and synthesis (WP5, to build)

A, L, I and the total of the section 4 metrics, the section 5 circulation indices and the section 6 land quantities,
per start and pooled, with the standard errors of `hind_lead_eval/METHODS.md` section 10 (members unpaired, starts
independent) or a bootstrap over members within starts (`util/land_atm.combo_stats` for the weighted
four-configuration contrasts; 08 gives two-configuration differences only). Member-level relations over the 80
member-starts of a configuration: June soil moisture, sensible heat, ridge strength against the onset-phase anomaly
(associations, not causes). Comparison with DeAngelis et al. (2020), the SubX prediction of the 2012 Great Plains
flash drought.

## 8. Figures

| Figure | Content | Sources |
|---|---|---|
| 1 | Observed event and antecedent conditions (regional T, threshold, Z500, soil moisture) | 01, ERA5, ESA CCI |
| 2 | Initial land and near-surface differences and factorial contrasts over the box | `hind_lead_eval` 01, 02 |
| 3 | Regional temperature evolution across the four starts and onset metrics | 03, 04 (05, 06) |
| 4 | Circulation on the observed dates and onset T2m, start by start; circulation-conditioned land response | 14, section 5 |
| 4b | Expected land effect and error decomposition from the model's own onset sensitivity | 15, section 5b |
| 5 | Soil moisture and surface energy budget (SM, LH, SH, ET, EF) | `hind_lead_eval` 04, 05; section 6 |
| 6 | Attribution and member relationships (A, L, I per start; regressions) | section 7 |

## 9. Status and order of work

1. Establish the event: definition and onset metric (01, 04), observed evolution (01), coverage and members (all
   starts complete, no missing members): **done**; forecast comparison: all 7 configurations.
2. Initialization sensitivity: comparison matrix (both designs checked: namelists, build, members); ensemble
   means (03, 05), onset timing and magnitude (04), spread and probability (04, 06), contrasts (08): done for the 7
   configurations of `heatwave_2012`.
3. Mechanisms: land-budget post-processing done; land notebooks running (`hind_lead_eval` 01, 02, 04, 05); land
   pathway (11, start-resolved), circulation on fixed dates (14, section 5): done; OMEGA500 (subsidence) not yet in
   the catalog.
4. Synthesis: attribution and member relations (section 7), comparison with DeAngelis et al. (2020), figures.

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
