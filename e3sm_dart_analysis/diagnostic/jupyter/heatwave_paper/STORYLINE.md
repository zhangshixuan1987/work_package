# Heat-wave paper: storyline and the eight main figures (30 December 2026)

Working title: *Heatwave Predictability in E3SMv3: Insights from Long-Term Hindcasts and Circulation Sensitivity
Experiments for the 2012 Great Plains Heatwave*.

Replaces the 14-figure layout of `PAPER_MAP.md`, whose other figures go to the supplement. One notebook per figure, all
in this folder; they read saved results only (figure 5 reads the June runs once), and share `util/heatwave_paper.py`.

## Questions and figures

| Question | Figure | Notebook | Answer |
|---|---|---|---|
| Design | 1 | `fig1_experiment_design` | Event of 23 June-7 July 2012; which run tests which error |
| 1. Can E3SM make and predict heat waves? | 2 | `fig2_realism_skill` | Realistic length and number, peaks 1.1-1.2 K too warm; no detectable skill from 1 May |
| | 3 | `fig3_circulation_persistence` | Observed sequence of circulation; a trough like that of 2012 is within the model's range |
| 2. Which circulation errors cost the 2012 forecast? | 4 | `fig4_dart_effect_by_phase` | DART removes most of the early Tmax error, 11-13 % during the event; 27-30 % of the ridge error |
| | 5 | `fig5_start_date` | A later start does not help; 9 June has the largest error |
| | 6 | `fig6_nudging` | Winds over Asia or the Pacific bring back much of the ridge and 2.3 K |
| 3. Why does a better circulation not bring all the heat back? | 7 | `fig7_heat_against_ridge` | June 2012 was the hottest of 29 events for its ridge; the runs are not short of heat for theirs |
| | 8 | `fig8_processes` | Rain and root-zone water stay far from the reference |

## Common settings

| Item | Choice |
|---|---|
| Tmax | land mean, 35-45N, 105-85W |
| Heat wave | at least 3 days above the source's own calendar-day 90th percentile (CTX90) |
| Ridge | eddy Z500 anomaly (minus the mean of 20-76N, 140E-30W) over 35-50N, 110-80W |
| Upstream trough | the same field over 35-55N, 140-115W |
| Coupled hindcasts | against their own leave-one-year-out climatology, 1980-2018 |
| 2012 runs | against the AMIP climatology 2001-2014 without 2012; Tmax also as model minus ERA5 |
| Root zone | 0-83 cm, standard deviations of each source |
| Intervals | 90 %, resampling years (coupled) or members (2012) |

## Points to keep in the text

- **Ridge definition.** With the wide-sector ridge DART removes 27 % (8 to 43 %) of the ridge error on 23-28 June. The
  December draft's 7-8 % used a mean over the contiguous U.S. Use one definition only.
- **Anomaly reference.** The model's Tmax climatology is 0.5 K too warm on 9-13 June and 1.4-1.7 K during the event.
  Quote both versions: over 23 June-7 July the nudged runs miss 1.3-1.4 K of actual temperature, 3.0-3.1 K in anomalies.
- **Asia against Pacific.** Paired over 23 June-7 July the Pacific run's ridge is 9 m stronger (4 to 15 m); Tmax does not
  differ (0.1 K, -1.0 to 1.0 K). Do not rank the regions for heat.
- **4 June start.** Same settings as the 9 June runs (namelists, DART case, land, SST, executable); used in figure 5.
- **Two climatologies in figure 7.** ERA5's ridge of 23-28 June 2012 is 39 m against 2001-2014 and 34 m against
  1980-2018, worth about 0.3 K.
- **Land.** No run has corrected land from 9 June, so the cost of the wet root zone in Tmax is not known. A free and a
  Pacific-nudged run from 9 June with drier land would test it.
- **GEOS** (DeAngelis et al. 2020): the ridge is predicted from starts on or after 9 June.
- One event does not support a general statement.

## Not made yet

Maps of Z500 anomalies for 1980 and 2011 beside 2012 (optional, supplement).
