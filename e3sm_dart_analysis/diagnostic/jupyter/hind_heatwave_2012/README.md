# `hind_heatwave_2012`

How atmospheric and land initialization influence the subseasonal prediction of the onset and early intensification of
the 27 June-7 July 2012 central U.S. heat wave (35-45N, 105-85W land), in the May 2012 F20TR initialization hindcasts
(00Z 16, 21, 26, 31 May; 20 members per configuration). Question, hypotheses, experiment matrix, definitions, first
results, figure plan and status: [`METHODS.md`](METHODS.md). Experiments, attribution terms (A, L, I) and time
conventions: [`../hind_lead_eval/METHODS.md`](../hind_lead_eval/METHODS.md) section 1.

## Notebooks

Each notebook reads the data it needs, computes, saves, then plots; they can run in any order.

1. `01_compute_and_plot_observed_event.ipynb` - observed event, thresholds, reference states and simulation coverage
   (design, event definition).
2. `02_compute_and_plot_init_qc.ipynb` - experiment QC: initial-state error and week 1.
3. `03_compute_and_plot_trajectories.ipynb` - start-resolved regional trajectories of every member.
4. `04_compute_and_plot_onset.ipynb` - onset and early intensification: member events against the observed onset with
   a chance baseline, onset error, early false events, warming across the onset, daily exceedance probability.
5. `05_compute_and_plot_event_metrics.ipynb` - fixed-event-window metrics and maps by start.
6. `06_compute_and_plot_event_probability.ipynb` - event probability, Brier score, CRPS.
7. `07_compute_and_plot_lead_windows.ipynb` - S2S lead-window scores (lead-centred).
8. `08_compute_and_plot_contrasts.ipynb` - two-configuration ensemble contrasts with bootstrap intervals.
9. `09_compute_and_plot_threshold_sensitivity.ipynb` - sensitivity to the event definition.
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
13. `13_compute_and_plot_historical_baseline.ipynb` - the historical baseline: heat wave onset in the 1980-2018 May-1
    fully coupled E3SMv3 S2S hindcasts (WCYCL20TR; the 2012 F20TR runs prescribe SST and sea ice) (2 sources x 39 years x 10 members): lead-dependent reference and drift, event
    representation against ERA5, probability and event skill, 2012 against the historical distributions
    (`HeatwaveHistorySettings`, `util/heatwave_history.py`; METHODS.md section 4e).
14. `14_compute_and_plot_circulation.ipynb` - circulation on the observed dates: Z500 ridge (box and eddy index),
    pattern, centroid, T850, V850, 850-hPa advection and shortwave per member; within-group circulation -> onset T2m
    relationships, start by start; exploratory circulation-conditioned land response (`util/heatwave_circulation.py`;
    METHODS.md section 5).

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
