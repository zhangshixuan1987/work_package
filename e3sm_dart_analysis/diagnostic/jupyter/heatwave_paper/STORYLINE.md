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
- **Two climatologies in figure 7.** ERA5's ridge of 23-28 June 2012 is 39 m in the 2012 set (interpolated monthly means)
  and 34 m in the coupled set (daily means smoothed over 15 days); the years are not the cause. With the Tmax anomalies
  (5.7 and 5.5 K) the shifts cancel. With 2001-2014 for all, 2012 keeps rank 1 (figS, section 7).
- **Land.** With the same DART atmosphere, DART land (root zone 1.3 s.d. drier in week 1) is 0.9 K warmer over days 1-14,
  but shows no effect during the event (-0.1 K, -0.6 to 0.3 on 23-28 June), when the soil difference has mostly faded.
  Scaled to the dryness the nudged runs lack: 0.7-1.5 K of the 3 K missing, an estimate and not a result (figS, section 5).
- **A run with drier land** from 9 June would test it. With 20 members the event-mean Tmax difference of two free runs is
  known to about 1 K only, so ten free members are too few; nudge the winds in both runs of the pair, over North America
  too, so that they differ in land alone.
- **Not only 2012.** At the observed ridge ERA5's 29 events are 1.6 K hotter than the coupled members (1.2 to 2.0), the
  members' own events 2.2 K: E3SM is not short of heat for its ridges (figS, section 6). Nudging was tested for 2012 only.
- **1980, 2011, 2012.** The 2012 ridge was the weakest of the mapped events, its upstream trough the deepest and its root
  zone 2.5 s.d. dry, against near normal in the others (figS, section 8).
- **Trigger and amplifier.** Ridge and heat rise together within about two days, while the soil is dry weeks before. Dry
  soil adds 0.4-0.5 K per s.d. at any ridge and does not come before a stronger ridge: the ridge starts the heat, dry
  soil raises its level (say "adds to", not "amplifies the ridge"). For 23-28 June 2012: ridge 1.5 K, dryness 1.0-1.3 K,
  2.5-2.9 of 5.5 K left. Associations, 2012 at the edge of the sample (figS_trigger_members, section 6).
- **Why 2012 is missed.** Of 100 members started on 9 June with an observed atmosphere, 92 hold the wave train on 16-18
  June, 9 on 19-21 June, none through 25-28 June; it goes first over East Asia, whichever analysis or land is used.
  A failure the members share, not bad luck of some. Within the ensemble the later ridge follows no state before 22 June,
  so the member spread cannot name the cause; the nudged runs can (figS_trigger_members, section 5).
- **GEOS** (DeAngelis et al. 2020): the ridge is predicted from starts on or after 9 June.
- The nudging and initialization results are for one event and do not support a general statement.

## Supplement

`figS_supplementary_checks`: `figS_land_effect`, `figS_event_gaps`, `figS_event_maps` and the climatology table.

`figS_trigger_members`: `figS_ridge_members` (which earlier error goes with the missing ridge) and `figS_ridge_trigger`
(order of ridge, soil and heat; Tmax by ridge and soil).

## Slides

`sample_figure/slide_figures.ipynb`: one- and two-panel versions with large text for talks, saved as `slide_*.png` in the
figure folder of the paper (`util/heatwave_paper_slides.py`). Run the figure notebooks first.
