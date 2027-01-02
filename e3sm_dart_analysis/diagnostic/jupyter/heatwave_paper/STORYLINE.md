# Heat-wave paper: storyline and figure map

Working title: *Heatwave Predictability in E3SMv3: Insights from Long-Term Hindcasts and Circulation Sensitivity
Experiments for the 2012 Great Plains Heatwave*.

The eight-figure draft of 30 December 2026 below followed the [earlier 14-figure draft](#earlier-14-figure-draft-provenance).
The table maps the later draft to the renamed notebooks; figure numbering remains provisional. The individual notebooks
use cached workflow products where available; see each notebook for its inputs and whether it computes additional fields.

## Questions and figures

| Question | Figure | Notebook | Answer |
|---|---|---|---|
| Design | 1 | [fig_amip_exp_design.ipynb](fig_amip_exp_design.ipynb) | Event of 23 June-7 July 2012; which run tests which error |
| 1. Can E3SM make and predict heat waves? | 2 | [fig_hist_statistic_skill.ipynb](fig_hist_statistic_skill.ipynb) | Realistic length and number, peaks 1.1-1.2 K too warm; no detectable skill from 1 May; additional event-characteristics comparison |
| | 3 | [fig_hist_circulation_persist.ipynb](fig_hist_circulation_persist.ipynb) | Observed sequence of circulation; a trough like that of 2012 is within the model's range |
| 2. Which circulation errors cost the 2012 forecast? | 4 | [fig_amip_init_effect.ipynb](fig_amip_init_effect.ipynb) | DART removes most of the early Tmax error, 11-13 % during the event; 27-30 % of the ridge error |
| | 5 | [fig_amip_start_date.ipynb](fig_amip_start_date.ipynb) | A later start does not help; 9 June has the largest error |
| | 6 | [fig_amip_nudging.ipynb](fig_amip_nudging.ipynb) | Winds over Asia or the Pacific bring back much of the ridge and 2.3 K |
| 3. Why does a better circulation not bring all the heat back? | 7 | [fig_amip_heat_vs_ridge.ipynb](fig_amip_heat_vs_ridge.ipynb) | June 2012 was the hottest of 29 events for its ridge; the runs are not short of heat for theirs |
| | 8 | [fig_amip_processes.ipynb](fig_amip_processes.ipynb) | Rain and root-zone water stay far from the reference |

## Additional diagnostics

| Notebook | Product |
|---|---|
| [fig_era5_tmax_event.ipynb](fig_era5_tmax_event.ipynb) | ERA5 2012 event anomaly and central-U.S. analysis area |
| [fig_hist_heatwave_skill.ipynb](fig_hist_heatwave_skill.ipynb) | Local historical heat-wave skill maps |
| [fig_hist_LA_coupling.ipynb](fig_hist_LA_coupling.ipynb) | Historical land-atmosphere coupling maps |
| [fig_hist_coupling_skill.ipynb](fig_hist_coupling_skill.ipynb) | Historical skill and 2012 anomalies by observed coupling |
| [fig_amip_coupling.ipynb](fig_amip_coupling.ipynb) | F20TR 2012 anomalies and errors by observed coupling and start |
| [01_plot_paper_figures.ipynb](01_plot_paper_figures.ipynb) | Retained composed diagnostics from the earlier 14-figure draft |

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
  2.5-2.9 of 5.5 K left. Associations, 2012 at the edge of the sample (figS_hist_trigger_members, section 6).
- **Why 2012 is missed.** Of 100 members started on 9 June with an observed atmosphere, 92 hold the wave train on 16-18
  June, 9 on 19-21 June, none through 25-28 June; it goes first over East Asia, whichever analysis or land is used.
  A failure the members share, not bad luck of some. Within the ensemble the later ridge follows no state before 22 June,
  so the member spread cannot name the cause; the nudged runs can (figS_hist_trigger_members, section 5).
- **GEOS** (DeAngelis et al. 2020): the ridge is predicted from starts on or after 9 June.
- The nudging and initialization results are for one event and do not support a general statement.

## Supplement

[figS_hist_supp_checks.ipynb](figS_hist_supp_checks.ipynb): `figS_land_effect`, `figS_event_gaps`, `figS_event_maps` and the climatology table.

[figS_hist_trigger_members.ipynb](figS_hist_trigger_members.ipynb): `figS_ridge_members` (which earlier error goes with the missing ridge) and `figS_ridge_trigger`
(order of ridge, soil and heat; Tmax by ridge and soil).

## Slides

`sample_figure/slide_figures.ipynb`: one- and two-panel versions with large text for talks, saved as `slide_*.png` in the
figure folder of the paper (`util/heatwave_paper_slides.py`). Run the figure notebooks first.

## Earlier 14-figure draft provenance

The earlier JGR-Atmospheres draft, "E3SMv3 central U.S. heat waves: from representation to prediction", follows four
steps: representation, prediction, the 2012 evolution and initialization. Its results come from notebooks in
`jupyter/s2s_heatwave_history` (s2s, the 1 May coupled hindcasts of 1980-2018) or `jupyter/hind_heatwave_2012` (hind,
the 2012 prescribed-SST initialization hindcasts). CTX90 is the main definition and CTM90 the sensitivity. The tables
below preserve the earlier draft's section and figure numbering, not the later eight-figure numbering.

### Sections in the earlier draft

| Section | Content | Notebooks |
|---|---|---|
| 2 | Data, experiments and methods | s2s `METHODS.md`; hind `METHODS.md` |
| 3.1 | Detection and target | s2s 00, 01 |
| 3.2 | Seasonal aspects and events | s2s 10, 11, 12 |
| 3.3 | Development toward onset | s2s 20-23 |
| 3.4 | Land-atmosphere coupling | s2s 13 |
| 3.5 | Circulation before onset | s2s 33 |
| 3.6 | What keeps the ridge in place | s2s 34 |
| 4.1-4.2 | Seasonal statistics, aggregation levels, skill by coupling (SI Text S7) | s2s 14 (2012 left out: hind 17) |
| 4.3 | Onset timing | s2s 24 |
| 4.4 | The 2012 season | s2s 30 |
| 5.1 | The observed path | s2s 30; hind 01 |
| 5.2 | What the 2012 members lack | s2s 31, 32 (precursor and ridge days: hind 18) |
| 5.3 | State, not response (the bridge sensitivity) | s2s 25, 26 |
| 6.1 | What the initial states change | hind 02, 10, 11 |
| 6.2 | Heat through the study period | hind 16 (start-level intervals: hind 17) |
| 6.3 | Episodes and the break | hind 04 |
| 6.4 | What sets the spread among members | hind 11, 12, 14, 18 (persistence and trough: 18 section 6.3) |
| 6.5 | What the forecasts miss | hind 15, 16, 17 |
| 6.6 | DART against an ERA5 start | `hind_heatwave_2012_strategy` (CONFIG_GROUP "heatwave_2012_strategy") |
| 6.7 | Initialization effect against the observational error | hind 17 |
| 6.8 | Robustness | hind 17 |
| 7.3 | Three readings of the circulation failure (table); bias or predictability limit | s2s 33, 34, 35, hind 18 |

### Main figures in the earlier draft

| Fig. | Section | Product (notebook) |
|---|---|---|
| 1 | 1 | `heatwave_paper/storyline` (heatwave_paper 01; text in `util/heatwave_storyline.py`) |
| 2 | 3.1 | `history_method_detection` (s2s 01) |
| 3 | 3.2 | `history_event_temperature` (s2s 11) |
| 4 | 3.3, 3.4 | `heatwave_paper/onset_development` (heatwave_paper 01): `history_phase_fluxes` (s2s 23), `history_coupling_maps` (s2s 13) |
| 5 | 3.6 | `heatwave_paper/ridge_persistence` (heatwave_paper 01): `history_persistence_coefficients`, `history_persistence_hazard`, `history_persistence_maps` (s2s 34) |
| 6 | 4.1-4.3 | `heatwave_paper/forecast_information` (heatwave_paper 01): `history_seasonal_HWF`, `history_activity_skill`, `history_skill_hot_days_tci_detrended` (s2s 14), `history_onset_skill` (s2s 24) |
| 7 | 4.4, 5.1 | `heatwave_paper/season_2012` (heatwave_paper 01): `heatwave_coverage` (hind 01), `history_2012`, `history_2012_seasonal_rank` (s2s 30) |
| 8 | 5.2 | `heatwave_paper/members_2012` (heatwave_paper 01): `history_2012_circulation`, `history_2012_land_evolution` (s2s 32) |
| 9 | 5.3 | `history_events_conditioning` (s2s 26) |
| 10 | 6.2 | `synthesis_period_attribution` (hind 16) |
| 11 | 6.3 | `heatwave_paper/episodes_2012` (heatwave_paper 01): `heatwave_onset_outcomes_amip`, `heatwave_episode_structure_amip` (hind 04) |
| 12 | 6.4 | `heatwave_paper/spread_2012` (heatwave_paper 01): `synthesis_relations` (hind 16), `circulation_z500_maps_onset` (hind 14), `precursor_trough` (hind 18) |
| 13 | 6.5 | `synthesis_onset_error_ceres` (hind 16) |
| 14 | 6.7 | `robustness_error_budget` (hind 17) |

Figures 4-8, 11 and 12 are composed by `heatwave_history.compose_figure`: each block keeps its panels, panel letters
continue from block to block, and one legend serves all blocks. The single products stay in their own notebooks.

### Supplement in the earlier draft

The draft's "Supporting Information" tab: Text S1 (drift and reference), S2 (DART against an ERA5 start),
S3 (robustness), S4 (circulation before onset), S5 (what keeps the ridge in place), S6 (circulation bias or
predictability limit), S7 (seasonal skill by coupling).

| Fig. | Product (notebook) |
|---|---|
| S1 | `history_reference_drift` (s2s 00) |
| S2 | `history_aspects` (s2s 10) |
| S3-S5 | `history_local_climatology_maps`, `history_local_distributions`, `history_local_coverage` (s2s 12) |
| S6 | `synthesis_lead_decay` (hind 16) |
| S7 | `hind_heatwave_2012_strategy/synthesis_period_attribution_strategy` (hind 16, CONFIG_GROUP "heatwave_2012_strategy") |
| S8-S12 | `robustness_bridge_transfer`, `robustness_transitions`, `robustness_ordering`, `robustness_seasonal_influence`, `robustness_start_dependence` (hind 17) |
| S13, S14 | `CTM90/synthesis_period_attribution` (hind 16), `CTM90/robustness_error_budget` (hind 17); CTM90 versions of Figures 10 and 14 |
| S15-S17 | `history_precursor_maps`, `history_precursor_hovmoller`, `history_precursor_patterns` (s2s 33) |
| S18-S20 | `precursor_hovmoller`, `precursor_maps`, `precursor_members` (hind 18) |
| S21-S23 | `history_persistence_coefficients`, `history_persistence_maps`, `history_persistence_hazard` (s2s 34) |
| S24 | `precursor_trough` (hind 18) |
| S25-S28 | `history_circulation_variability`, `history_circulation_sd_maps`, `history_circulation_mean_state`, `history_circulation_predictability` (s2s 35) |
| S29 | `history_skill_hot_days_tci_detrended_modelbasis` (s2s 14; the observed-coupling version is the earlier Figure 6i-q) |

Figures render with a non-interactive backend: set `MPLBACKEND=Agg` when a login shell has `DISPLAY` set, or the
plot calls wait on the X server.
