# `s2s_heatwave_history`

Heat wave onset over the central U.S. (35-45N, 105-85W land) in the 1980-2018 May-1 fully coupled E3SMv3 S2S
hindcasts (WCYCL20TR; Reanalysis = BruteForce and FOSIRL = JRA55_FOSIRL; 39 years x 10 members, daily output
1 May-31 July), against ERA5 and ERA5-Land. Background for the 2012 heat wave study
([`../hind_heatwave_2012`](../hind_heatwave_2012/README.md)): how E3SMv3 represents heat wave onset in general and
where 2012 sits among the observed events. The coupled system differs from the 2012 F20TR hindcasts (prescribed SST
and sea ice): onset representation is used as background, skill and drift are not transferred. Data, methods and
results: [`METHODS.md`](METHODS.md). Run 01 before 02 (02 reuses its cached series).

1. `01_compute_and_plot_historical_baseline.ipynb` - lead-dependent reference and drift (leave one year out),
   event representation against ERA5 (observed and model thresholds), probability and event skill, 2012 against the
   historical distributions, compatibility of the May-1 drift with the AMIP bias of the 2012 study.
2. `02_compute_and_plot_onset_sensitivity.ipynb` - the bridge to the 2012 study: the model's onset sensitivity,
   T2m(onset) = a ridge + b EF(pre-onset), on fixed calendar windows (no event selection), within years and across
   years, against ERA5; its seasonality and linearity in EF. Read by `../hind_heatwave_2012` notebook 15.

## Running

Parameter cell (tagged `parameters`): `DIAGNOSTIC_OUTPUT_ROOT`, `OBSERVATION_ROOT`, `S2S_HINDCAST_ROOT` (hindcast
root, `<case>/<ENxx>/post`), `ERA5LAND_ROOT`, `AMIP_ROOT` (compatibility check), `WORKFLOW_NAME =
"s2s_heatwave_history"`, `CASE_OVERRIDES` (changes to the `HeatwaveHistorySettings` defaults), `FORCE_COMPUTE` /
`FORCE_INPUTS`. Products are saved with the settings they were computed from and read back when unchanged; the first
run reads 2 x 390 members (about an hour with 16 workers).
