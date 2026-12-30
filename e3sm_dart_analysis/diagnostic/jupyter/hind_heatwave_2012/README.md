# `hind_heatwave_2012`

How atmospheric and land initialization influence the subseasonal prediction of the onset and early intensification of
the June-July 2012 central U.S. heat wave (35-45N, 105-85W land), in the May 2012 F20TR initialization hindcasts
(00Z 16, 21, 26, 31 May; 20 members per configuration). Heat waves are defined on daily maximum T2m (CTX90pct of
Perkins and Alexander 2013; observed event 23 June-7 July; the study period 17 June-7 July, wk 3-8, runs from the first heat episode through a below-threshold break and the onset phase to the sustained heat, `METHODS.md` section 3); the daily mean (CTM90; 27 June-7 July) is the
sensitivity, run with `CASE_OVERRIDES={"heatwave_definition": "CTM90"}` into the `CTM90/` output subfolders
(`METHODS.md` section 3b). `CASE_OVERRIDES={"start_set": "may_june"}` adds the 4 and 9 June 2012 starts (six starts,
`may_june/` output subfolders; run and published 2026-12-30 for the main and the strategy sets, May against June in 22, `METHODS.md` sections 2 and 7i). Model temperature anomalies are taken against the E3SMv3 AMIP climatology (three
members, 2001-2014 without 2012; the model's mean bias removed), since four starts allow no lead-dependent model
climatology; the observed climatology (`none`, absolute heat) is the sensitivity. Region, boxes, event rules,
overlap years and AMIP members are shared with `../s2s_heatwave_history` (`HEATWAVE_*` in
`configs/hind_lead_eval_cases.py`). Question, hypotheses, experiment matrix, definitions, first
results, figure plan and status: [`METHODS.md`](METHODS.md). Experiments, attribution terms (A, L, I) and time
conventions: [`../hind_lead_eval/METHODS.md`](../hind_lead_eval/METHODS.md) section 1.

## Notebooks

Each notebook reads the data it needs, computes, saves, then plots; they can run in any order.

1. `01_compute_and_plot_observed_event.ipynb` - observed event, thresholds, reference states and simulation coverage
   (design, event definition).
2. `02_compute_and_plot_init_qc.ipynb` - experiment QC: initial-state error and week 1.
3. `03_compute_and_plot_trajectories.ipynb` - start-resolved regional trajectories of every member.
4. `04_compute_and_plot_onset.ipynb` - onset and early intensification: member events against the observed onset with
   a chance baseline, onset error, early false events, warming across the onset, daily exceedance probability; the
   first heat episode and the sustained episode verified separately, with the episode structure (section 6.4).
5. `05_compute_and_plot_event_metrics.ipynb` - fixed-event-window metrics and maps by start.
6. `06_compute_and_plot_event_probability.ipynb` - event probability, Brier score, CRPS.
7. `07_compute_and_plot_lead_windows.ipynb` - S2S lead-window scores (lead-centred).
8. `08_compute_and_plot_contrasts.ipynb` - two-configuration ensemble contrasts with bootstrap intervals.
9. `09_compute_and_plot_threshold_sensitivity.ipynb` - sensitivity to the event definition: ERA5 threshold periods and percentiles, and the coupled model's own threshold height (from `../s2s_heatwave_history`), for both anomaly references.
10. `10_compute_and_plot_early_verification.ipynb` - does DART add information in May and does it persist: lead days
    1-5, 6-10, 11-20, pre-onset week and onset phase; T, humidity, winds, Z500 (ERA5), precipitation (GPCP, IMERG)
    and OLR (NOAA CDR); matched-land and matched-atmosphere contrasts; outcome classes.
11. `11_compute_and_plot_land_pathway.ipynb` - the land pathway from May to the onset: rain and shortwave -> soil
    water -> evaporative fraction and sensible heat -> onset warming; contrasts along the chain, member-level links,
    verification against references; land contrasts by window (DART vs climatological / DATM land), land-flux
    relationship slopes per configuration (and over the overlapping range), member correspondence; start-resolved
    contrasts, land memory in two parts; onset-aligned composites as a supplement.
12. `12_compute_and_plot_onset_fidelity.ipynb` - the first analysis: what each configuration captures of the onset
    (timing against chance, warming and intensity, ridge, antecedent rain and fluxes); sets the framing.
14. `14_compute_and_plot_circulation.ipynb` - circulation on the observed dates: Z500 ridge (box and eddy index),
    pattern, centroid, T850, V850, 850-hPa advection, shortwave (raw and anomaly) and 500-hPa subsidence per member; within-group circulation -> onset T2m
    relationships, start by start; exploratory circulation-conditioned land response (`util/heatwave_circulation.py`;
    METHODS.md section 5).
15. `15_compute_and_plot_onset_sensitivity_bridge.ipynb` - the model's own onset sensitivity (from
    `../s2s_heatwave_history` 25) applied to 2012: same fit on the 2012 members, expected land effect of each
    initialization contrast, onset-warming error split into ridge, EF and residual parts, and the symmetric
    reference test (the coupled runs' drift at the same leads) and the drift-free control (E3SM-CLIM/CLIM, a
    continuation of an AMIP member, for which `amip` is exact): `none` excluded, ridge about two thirds [40 %], residual
    1.0-1.5 K [2.1-2.5 K]; a single-year pattern estimate of the drift tested on the coupled years and rejected
    (`util/heatwave_bridge.py`; METHODS.md section 5b). Run after 11, 12, 14 and `s2s_heatwave_history` 00 and 25.
16. `16_compute_and_plot_synthesis.ipynb` - attribution and synthesis: A, L, I and total of the information design
    and DART/DART - ERA5/DATM for the land stages, ridge, subsidence, shortwave and onset metrics; member relations
    (ridge, EF, shortwave, subsidence, soil water); bridge 3, the residual split into the shortwave deficit beyond the
    ridge and what is left; the observed shortwave anomaly checked against CERES (EBAF monthly: June 2012 ERA5 +29,
    CERES +32 W/m2, cloud in both; SYN1deg daily r = 0.95, onset phase ERA5 +44 against CERES +38 W/m2 with a daily
    climatology [+34.5 / +21]) and bridge 3 redone with CERES (Tmax residual still explained, by 0.1-0.5 K too much); comparison with
    DeAngelis et al. (2020) in METHODS.md section 7 (`util/heatwave_synthesis.py`). Run after 04, 05, 14 and 15.
    The strategy design (DART vs ERA5 atmosphere, DART vs DATM land; supplementary) comes from 11, 14, 15, 16 run with
    `CONFIG_GROUP = "heatwave_2012_strategy"` and `WORKFLOW_NAME = "hind_heatwave_2012_strategy"` (separate output tree):
    no term detectable for the onset, E3SM-DART/DART 0.6 [0.5] K colder than E3SM-ERA5/DATM over the event.
17. `17_compute_and_plot_robustness.ipynb` - robustness checks for the paper: initialization effect against the
    observational error with matched references (root-zone water 0-83 cm and EF against each system's own
    climatology; A + L remove 28-47 % of the root-zone error, 93 % of the T error before the period, 11-19 % in the
    event); the s2s bridge on the F20TR members without tuning (slope 1.01; ERA5's ridge at the 99th percentile of the
    training sample, ridge part about 10 % smaller with the upper-tail slope); member transitions (1-8 % reach the
    onset warming); the ridge, EF and shortwave accounting under every ordering (ridge -1.5 to -3.4 K, ridge +
    shortwave -5.2 K of -5.2); the s2s seasonal skill without 2012 (E3SM-Reanalysis HWF ACC 0.27 to 0.03) and the
    attribution with the starts as the sample (L before the period and over the period, not the first episode)
    (`util/heatwave_robustness.py`; METHODS.md section 7c). Run after 04, 11, 14, 15, 16 and `s2s_heatwave_history`
    14 and 25.
18. `18_compute_and_plot_precursor_circulation.ipynb` - the circulation trajectory on the observed dates (1 June-10
    July). Windows are those of `s2s_heatwave_history` 33, counted from 23 June. Contents: eddy Z500 maps and
    longitude-time diagrams by configuration; member upstream scores before the sustained episode (against ERA5 2012
    and the historical composites); ridge days, persistence and placement in 23 June-7 July; the member-level link
    of precursor to ridge; A, L and I of every measure; and the 1 May 2012 coupled members on the same measures
    (`util/heatwave_precursor.py`). *Message*: the ridge is in the right place but too weak and brief: 5.2-7.2 ridge
    days and +4 to +15 m, against ERA5's 13 days and +40 m. Members follow the observed upstream pattern only weakly
    (r 0.13-0.25), and that score does not predict their ridge (within-group r -0.03). The atmospheric term A raises
    the ridge (+1.4 days, +7.8 m, 4 of 4 starts), not detectably the score (+0.08), and the land term L is about zero. The 1 May members that match
    the precursor still miss the ridge. Section 6.3 asks what keeps a member's ridge in place
    (`util/heatwave_persistence.py`, with `s2s_heatwave_history` 34): a deep upstream trough and a ridge downstream,
    not the member's shortwave or land. ERA5 2012 kept that trough for 11 of 13 days (24 June-6 July, 1.8th
    percentile); 8.8 % of members are as deep and no initialization produces it (I +10 m, shallower). Run after 14
    and `s2s_heatwave_history` 33 and 34.
19. `19_compute_and_plot_pacific_jet.ipynb` - the June 200 hPa jet over the central and eastern Pacific (42-48N,
    180-110W), which carries the wave train to North America: E3SMv3 and earlier versions, 52 CMIP6 and 22 HighResMIP
    models with prescribed SST (`CMIP6_ROOT`, the NERSC mirror), and the hindcasts by lead day (`util/heatwave_jet.py`;
    METHODS.md section 7f). *Message*: E3SMv3's jet is 6.0 m/s too weak (ERA5 26.1), as in most of CMIP6 (median
    -5.2); in the hindcasts the bias appears by days 6-10 from ERA5 and DART states alike. A 25 km grid reduces it in
    all four model families that have one (clearly in three); 100 to 50 km does not. Stands alone; run in any order.
20. `20_compute_and_plot_nudging_test.ipynb` - the 9 June 2012 start of E3SM-DART/DART, free and with the winds held to
    ERA5 over the North Pacific or over South and East Asia, 10 members each (`util/heatwave_nudging.py`; METHODS.md
    section 7g). *Message*: the ridge returns, from -0.5 m to 28 m (Pacific) and 19 m (Asia) against ERA5's 40 m, so the
    miss is mainly an error that grows upstream after 9 June. The Tmax anomaly recovers
    only half (2.8-2.9 K against 5.9 K); in actual temperature almost two thirds of the error goes (21). Stands alone. The raw output (`RUN_ROOT`, scratch) is read once; the derived fields are kept in `nudging_june9.nc`.
21. `21_compute_and_plot_heat_deficit.ipynb` - the heat still missing in the nudged runs of 20: Tmax error by day and phase
    in actual values and anomalies, error maps, air mass, shortwave and cloud (ERA5 and CERES), rain, root-zone water and
    evaporative fraction, and the ridge-shortwave relation of the May starts applied to the nudged runs
    (`util/heatwave_deficit.py`; METHODS.md section 7h). *Message*: -1.3 to -1.4 K is left in actual temperature (free run
    -3.6 K), -3.0 to -3.1 K in anomalies (-5.4 K). The Pacific run's deficit sits on 27 June-1 July, with a low and cold
    air over the east of the region, not with a weaker ridge than on 2-7 July. The cause is not tested. Run after 04-18
    and 20; the first call reads the raw output (compute node), later ones `deficit_{model,reference}.nc`.
22. `22_compute_and_plot_may_june_starts.ipynb` - the 4 and 9 June starts against the May starts, all seven experiments
    (`util/heatwave_starts.py`; METHODS.md section 7i). *Message*: starting at lead day 15-20 instead of 24-39 does not
    recover the event: ridge +7 m (May +11 m, ERA5 +40 m), Tmax +0.9 K (May +1.2 K, ERA5 +5.9 K); the gain from an
    observed atmosphere, +10 m and +0.9 K in May, is not detectable in June. Reads the `may_june/` tables of the
    strategy tree; run after 04, 05, 14 and 18 with that group and the six starts.

Background, how E3SMv3 represents heat wave onset in the 1980-2018 May-1 fully coupled S2S hindcasts:
[`../s2s_heatwave_history`](../s2s_heatwave_history/README.md) (a different system; not used to calibrate these
experiments).

The land-surface side (initial state, early adjustment, energy and water budget, coupling on the `CENTRAL_US` box) comes
from `../hind_lead_eval` 01, 02, 04 and 05.

## Running

Parameter cell (tagged `parameters`): `INPUT_DATA_ROOT`, `DIAGNOSTIC_OUTPUT_ROOT`, `OBSERVATION_ROOT` and the
directories below it, `WORKFLOW_NAME = "hind_heatwave_2012"`, `CONFIG_GROUP` (experiments analysed), `CASE_OVERRIDES`
(changes to the `HeatwaveSettings` defaults), `FORCE_COMPUTE` / `FORCE_INPUTS`. Every product is saved with the
settings it was computed from and read back when they are unchanged (`util/hind_case_io.py`); the member fields on
the map box are read once per configuration and shared by all notebooks. The model time series must first be made
with `post_process/submit_process_e3sm_post.sbatch`.

## Outputs

`DIAGNOSTIC_OUTPUT_ROOT/data/hind_heatwave_2012/` (observed fields, member box fields, metrics, scores) and
`DIAGNOSTIC_OUTPUT_ROOT/figure/hind_heatwave_2012/`. Until 2026-12-14 these were `hind_lead_eval/heatwave_2012/` and
the notebooks were `hind_lead_eval/07a-07i`.

The notebooks follow the `s2s_heatwave_history` design: a Question / Message header, sections 1-7 (libraries, user
setup, paths and modules, read input, figure settings, compute-save-plot, reading the results), and in section 6 one
subsection per question with its compute cell and a plot cell that starts with the figure setup (`FIGSIZE`, file
name). `FIGURE_FORMAT` is a User setup input, `"pdf"` by default; figure names in `METHODS.md` are given as `.pdf`.
The plotters in `util/heatwave_*` take `cfg` first and `title=None` / `figsize=None`, and share the
`heatwave_history` figure helpers (panel grid, lettered panels, one boxed legend at the bottom, no overall title).
