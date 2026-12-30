# Heat-wave paper: where every section and figure comes from

**Since 30 December 2026 the paper is planned with eight main figures: see [`STORYLINE.md`](STORYLINE.md) and the notebooks
`fig1_*` to `fig8_*`. The map below is the 14-figure draft, kept because it links its sections and supplement to notebooks.**

The paper (JGR-Atmospheres draft, Claude Doc "E3SMv3 central U.S. heat waves: from representation to prediction")
follows four steps: representation, prediction, the 2012 evolution and initialization. Every number in it comes
from a notebook of `jupyter/s2s_heatwave_history` (s2s, the 1 May coupled hindcasts of 1980-2018) or
`jupyter/hind_heatwave_2012` (hind, the 2012 prescribed-SST initialization hindcasts). CTX90 is the main
definition, CTM90 the sensitivity. The manuscript text no longer names notebooks; this file keeps the link.

## Sections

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

## Main figures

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

## Supplement

The doc's "Supporting Information" tab: Text S1 (drift and reference), S2 (DART against an ERA5 start), S3 (robustness), S4 (circulation before onset), S5 (what keeps the ridge in place), S6 (circulation bias or predictability limit), S7 (seasonal skill by coupling).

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
| S29 | `history_skill_hot_days_tci_detrended_modelbasis` (s2s 14; the observed-coupling version is Figure 6i-q) |

Figures render with a non-interactive backend: set `MPLBACKEND=Agg` when a login shell has `DISPLAY` set, or the
plot calls wait on the X server.
