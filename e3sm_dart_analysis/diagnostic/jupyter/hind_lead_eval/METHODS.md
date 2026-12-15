# `hind_lead_eval`: data and methods

How the notebooks turn the F20TR initialization hindcasts and the observations into diagnostics and skill
scores, and why each choice was made. Code: `util/fcst_init_data.py` (fields and climatologies),
`util/fcst_init_skill.py` (scores), `util/fcst_init_plotting.py` (figures),
`configs/fcst_init_experiment_config.py` (experiments), `util/land_atm.py` (01, 02, 04, 05), `util/init_benefit.py`
(06a-06c), `util/heatwave_case.py` (`../hind_heatwave_2012`), `util/winter_storm_case.py` (08a-08d), `util/tracer_init.py` (S3); the
case settings of 01, 02 and 04-08 and S3 are in `configs/hind_lead_eval_cases.py` and their shared, cached products in
`util/*_workflow.py`. Last revised 2026-12-14.

## 0. Framework, questions and notebooks

**Framework (all notebooks).** How do atmospheric and land initialization affect the initial-state differences,
the early adjustment, the evolution of the near-surface temperature and the soil state, the surface energy and water
partitioning and the ensemble land-atmosphere coupling of E3SM subseasonal hindcasts? The two strategies compared
are **ERA5 interpolated onto the model grid** over a DATM-forced land (ERA5CLIMFILL, ERA5/DATM) and the **EAM-DART**
atmosphere and land analyses (DA_COUPLED, DART/DART). The mixed experiments DA_ATM (DART/DATM) and DA_LND_CLIMFILL
(ERA5/DART) complete a 2 x 2 factorial that splits their difference into atmosphere, land and interaction parts
(section 1). CLIM_BASE (free-running states) is the no-information baseline. The land state of the ERA5 strategy
comes from an offline DATM-forced ELM run, not from interpolating a land reanalysis.

**Heatwave study (focused application, `../hind_heatwave_2012/`).** How do atmospheric and land initialization influence the
subseasonal prediction of the onset and early intensification of the June-July 2012 central U.S. heat wave? It
uses the May 2012 starts only and the same experiment definitions, time conventions and attribution terms as the
framework; it is a case study of initialization sensitivity, not a climatological evaluation of subseasonal skill.

| Component | Purpose | Notebooks |
|---|---|---|
| Broad initialization evaluation | how the strategies change the model states and their evolution (both start sets) | 01-06 |
| Heatwave case study | how those differences affect one high-impact event (May 2012 starts) | `../hind_heatwave_2012/` 01-09 |
| January storm case study | a complementary event with different processes (December 2011 starts) | 08a-08d |

| Section | Question | Notebooks |
|---|---|---|
| A | How different and how consistent are the initial land and near-surface states? | 01 initial state |
| B | How does the model adjust them in the first days; when do the strategies converge? | 02 early adjustment |
| C | How do the near-surface state and the soil drift over 8 weeks? | 03a lead-day performance, 03b land skill and memory |
| D | How is the difference passed to the surface energy and water exchanges? | 04 surface energy and water budget |
| E | Does the initialization change the land-atmosphere coupling, and for how long? | 05 coupling |
| F | How much comes from the atmosphere, the land and their interaction? | 06a-06c initialization benefits (and the contrasts of 01, 02, 04, 05) |
| G | What does it mean for events in contrasting seasons? | 2012 heat wave (`../hind_heatwave_2012/`, May starts), 08a-08d Jan 2012 storm (Dec starts) |
| S | Supplementary | S1/S1b weekly S2S skill, S2 MJO, S3 tracer initialization |

Section 10 describes the methods of notebooks 01, 02, 04 and 05; the heatwave study is in `../hind_heatwave_2012/`.

## 1. Hindcasts

Eight initialization configurations, 20 members each, run for 2 months from 4 start dates per season
(00Z on 16, 21, 26, 31 December 2011 and 16, 21, 26, 31 May 2012; time conventions below). Every one is listed in `EXPERIMENTS`
(`configs/fcst_init_experiment_config.py`: figure label, initial states, members, case name); figures name them
by `<atmosphere>/<land>` initial state:

| Configuration | Label | Atmosphere | Land | Members |
|---|---|---|---|---|
| CLIM_BASE | CLIM/CLIM | free-running climate state (FREE_CLIM) + DART perturbations | one FREE_CLIM state in every member | BASE |
| ERA5CLIMFILL | ERA5/DATM | ERA5 completed with CLIM_BASE fields + DART perturbations (CAPT-like) | DATM-forced | BASE |
| DA_ATM | DART/DATM | DART analysis | DATM-forced | DA |
| DA_LND_CLIMFILL | ERA5/DART | as ERA5CLIMFILL | DART analysis | DA |
| DA_COUPLED | DART/DART | DART analysis | DART analysis | DA |
| CLIMO_ATM | CLIM/DART | FREE_CLIM + DART perturbations | DART analysis | DA |
| CLIMO_LND | DART/CLIM | DART analysis | one FREE_CLIM state in every member | DA |
| HYB_BASE | ERA5inc/DATM | ERA5 without the radiative/chemical tracers + DART perturbations (superseded) | DATM-forced | BASE |

The ERA5 states of ERA5CLIMFILL and DA_LND_CLIMFILL hold the ERA5 T, U, V, Q, PS, CLDLIQ and CLDICE and take
every other field (ozone, linoz gases, aerosols, chemistry, surface fields) from the CLIM_BASE state
(`ensemble_perturbations/04_ic_era5_climfill_dartpert.ipynb`); HYB_BASE lacks those fields (section 8) and is kept only for question (a). The DA_LND
run (the incomplete ERA5 atmosphere over the DART land) was removed and replaced by DA_LND_CLIMFILL. CLIMO_ATM and
CLIMO_LND replace one component of DA_COUPLED with the CLIM_BASE state (`ic_climoatm_dartpert20`,
`ic_climolnd_dartpert20`).

### Factorial design and attribution terms

The four complete-IC configurations of the two strategies and their mixes form a 2 x 2 factorial of the atmospheric
(ERA5 or DART) and land (DATM-forced ELM or DART) initial states. It is the foundation of every attribution in these
notebooks:

| | DATM-forced land | DART land |
|---|---|---|
| **ERA5 atmosphere** | Y00 = ERA5CLIMFILL (ERA5/DATM) | Y01 = DA_LND_CLIMFILL (ERA5/DART) |
| **DART atmosphere** | Y10 = DA_ATM (DART/DATM) | Y11 = DA_COUPLED (DART/DART) |

For any quantity Y (a field, a flux, a skill score, an event metric):

* atmospheric initialization effect **A = Y10 - Y00**;
* land initialization effect **L = Y01 - Y00**;
* interaction **I = Y11 - Y10 - Y01 + Y00**;
* total (strategy) difference **Y11 - Y00 = A + L + I**.

The interaction measures the **non-additivity** of the model response: how much the effect of one component depends
on the state of the other. It does not by itself show that the DART/DART states are physically more consistent;
that is examined with the process diagnostics (initial imbalance, early adjustment, budgets, coupling: 01, 02, 04,
05). The effects conditional on the other component being DART-initialized are A + I = Y11 - Y01 and L + I =
Y11 - Y10 (06a-06c used these as their "atmosphere" and "land" benefits until 2026-12-14). "Matched" initial states
(ERA5/DATM, DART/DART, CLIM/CLIM) come from one system; "mixed" ones combine two.

In the code the roles are `E00`, `E10`, `E01`, `E11` (first digit atmosphere, second land, 1 = DART; `INIT_BENEFIT_DESIGNS`
in `configs/hind_lead_eval_cases.py`), so E00 = Y00 etc., and `contrasts` follow the definitions above in
`LandAtmSettings` (01, 02, 04, 05: total, atmosphere, land, interaction) and `InitBenefitSettings` (06a-06c).
Outside the factorial: **CLIM_BASE** (CLIM/CLIM) is the baseline without information about the target dates (beyond
the prescribed SST); **CLIMO_ATM** (CLIM/DART) and **CLIMO_LND** (DART/CLIM) are additional references, which with
CLIM_BASE and DA_COUPLED form the second design `lnd_vs_atm` (Y00 = CLIM_BASE, Y10 = CLIMO_LND, Y01 = CLIMO_ATM,
Y11 = DA_COUPLED): the contributions of the DART atmosphere and land against free-running states rather than
against the ERA5 strategy. HYB_BASE is used only in S3.

**What differs between the four factorial experiments** (checked 2026-12-14 for the 21 May 2012 start, member EN03):

* the intended factors: `ncdata` (atmosphere) and `finidat` (land) in `user_nl_eam` / `user_nl_elm`;
* identical: every other line of `user_nl_{eam,elm,docn,mosart,mpassi,cpl}` and the resolved namelists
  (`CaseDocs/{atm_in,lnd_in,docn_in,drv_in,mpassi_in,mosart_in}`); run type (hybrid), start, length (`STOP_N = 2`
  months); the DOCN SST (section "Ocean and sea-ice boundary"); the recorded `MODEL_VERSION` (1542db2265).
* not intended, and to keep in mind when reading A, L, I:
  - **sea ice**: the hybrid reference case is the DATM land run for Y00, Y10, Y01 and the DART case for Y11, so the
    MPAS-seaice restart (and the marginal-ice-zone surface) differs between Y11 and the others. Polar only; it
    enters I and the total but not A or L.
  - **atmospheric trace constituents**: the ERA5 states (Y00, Y01) take ozone, linoz gases, aerosols and chemistry
    from the CLIM_BASE state, the DART states (Y10, Y11) their own. A therefore includes the difference of these
    fields as well as that of T, U, V, Q, PS and the cloud condensate.
  - **ERA5 atmosphere of Y00 and Y01**: the same 20 states in another order of member labels (members are not
    paired, so the order does not matter).
  - **member sets**: Y00 is EN01-EN20 of the BASE numbering (EN01 the unperturbed control), the others the 20 DART
    member numbers of the season. Members are exchangeable; the ensembles are used whole.
  - **build**: Y00 and Y01 (and CLIMO_ATM, CLIMO_LND) were built on 11 Nov 2026 from `code/E3SMv3` on CFS, Y10 and
    Y11 (and CLIM_BASE) in July-September 2026 from a scratch copy, since removed. Both are the same source commit
    (1542db2265; the CFS copy was rebased onto newer maint-3.0 commits only on 14 Nov, after every build: git reflog)
    and the same modules (gcc-native 12.3, cray-mpich 8.1.30, cray-hdf5-parallel 1.14.3.7). Not tested bit for bit,
    but no source or environment difference is known.

### Time conventions

* **Start**: 00Z of the start date; the initial files are dated `<YYYY-MM-DD>-00000` (eam.i `ncdata`, elm.r
  `finidat`). The nominal 15/20/25/30 May launches of earlier notes are 16/21/26/31 May 00Z.
* **Length**: `STOP_OPTION = nmonths`, `STOP_N = 2`: the May runs end at 00Z on 16/21/26/31 July (61 days each);
  the December runs at 00Z on 16/21/26 February (62 days) and 29 February 2012 (60 days, the 31 December start).
* **Lead day**: lead day 1 is the start date (00-24Z of the initial day); lead day n covers 00Z of day n-1 after
  the start to 00Z of day n. A date d verifies at lead day (d - start) + 1, i.e. "k days after the start" is lead
  day k + 1. Daily means are the means of the four 6-hour means of the day (h2); 00Z states are those ending the
  day (section 3). In notebook 02 the 6-hourly lead is in days at the centre of the interval (0.125 = 00-06Z of
  lead day 1).
* **Lead windows** in lead days: scores 1-56 (8 weeks); weeks w = 7(w-1)+1 .. 7w; land-atmosphere windows day 1,
  days 2-5, 6-14, weeks 3-4 (15-28), weeks 5-8 (29-56); heatwave windows week 1, week 2, weeks 3-4, 5-6, 7-8.
* **Heatwave** (`../hind_heatwave_2012/`): the observed event 27 June-7 July 2012 (peak 4 July) falls on lead days 43-53, 38-48,
  33-43 and 28-38 of the 16, 21, 26 and 31 May starts (onset 42, 37, 32, 27 days after the start), so all four
  starts cover the whole event; the peak is lead day 50, 45, 40, 35.

The notebooks pick a group of experiments by question with `CONFIG_GROUP` (`CONFIG_GROUPS`; `select_configs`,
`design_grid`, `experiments_table`); `CASE_NAMES_OVERRIDE` points a selected configuration to another case:

| Group | Question | Configurations |
|---|---|---|
| `tracer_init` | (a) incomplete vs completed ERA5 initial state | CLIM_BASE, HYB_BASE, ERA5CLIMFILL, DA_ATM |
| `lnd_vs_atm` | (b) land vs atmosphere initialization: {CLIM, DART} atmosphere x land | CLIM_BASE, CLIMO_LND, CLIMO_ATM, DA_COUPLED |
| `dart_vs_capt` (default) | (c) DART vs CAPT-like: {ERA5, DART} atmosphere x {DATM, DART} land, + CLIM | CLIM_BASE, ERA5CLIMFILL, DA_ATM, DA_LND_CLIMFILL, DA_COUPLED |
| `coupling_consistency` | (d) consistent vs mixed land-atmosphere initial states | every complete-IC configuration |
| `all` | | all eight |

Both start sets hold the same experiments: each configuration x 4 starts x 20 members. The members of each
ensemble are exchangeable and their numbers are labels only. The BASE configurations (CLIM_BASE, ERA5CLIMFILL, HYB_BASE) are EN01-EN20, with EN01
the unperturbed control and EN02-EN20 the control plus the centred perturbations of 19 of a season's 20
selected DART members (`ensemble_perturbations/02_ic_free_clim_dartpert.ipynb` and `03_ic_era5_dartfill_dartpert.ipynb`, `04_ic_era5_climfill_dartpert.ipynb`). The DA
configurations (DA_*, CLIMO_*) keep the DART numbers of the same 20 members, a different subset of the 40 in each season
(Dec 2011, `DARTEN40`: EN01 EN03 EN04 EN07 EN08 EN09 EN10 EN14 EN17 EN18 EN20 EN21 EN25 EN26 EN28 EN31 EN35
EN36 EN37 EN40; May 2012, `DARTEN40S1`: EN02 EN03 EN05 EN07 EN11 EN12 EN13 EN14 EN15 EN16 EN20 EN22 EN24
EN26 EN27 EN28 EN31 EN32 EN34 EN38), so each configuration's list comes from `members(config, season)`.
Members are never paired across configurations by number.

Lead day 1 is the start date (time conventions above); scores use lead days 1-56 (8 weeks). A
configuration-season is used only when all 20 members report a finished post-processing
(`regen_ts_<stream>.status` OK; zppy's own files stop after 4 days, so `post_process/submit_process_e3sm_post.sbatch`
makes full-length ones). Every configuration must be ready in both seasons (`balanced_runs`); otherwise the
notebooks stop rather than pool an unbalanced set.

### Ocean and sea-ice boundary

All runs are AMIP-type (interactive atmosphere and land) hybrid starts with the same prescribed SST: DOCN
`SSTDATA` mode, the NOAA AVHRR 1x1 file, identical stream settings and records; no run reads a DOCN restart.
Open-ocean TS on the first days is identical across configurations in 99 % of the fully ocean cells within
45S-45N. The reference case differs: the DATM case for ERA5CLIMFILL, HYB_BASE, DA_ATM and DA_LND_CLIMFILL, the DART
case for DA_COUPLED (and the CLIMO sets built on it), FREE_CLIM for CLIM_BASE, so the sea-ice state differs
with it; the remaining TS differences are in
sea-ice and marginal-ice cells (prognostic sea-ice surface temperature).

### What the model output contains

The output is set in each case's `atm_in` (identical for all configurations):

| Stream | Frequency | Contents relevant here |
|---|---|---|
| h1 | daily, one record | **instantaneous** 00Z state (`:I`, `cell_methods = "time: point"`, stamped 00Z at the end of the day) of every pressure-level field (U, V, T, Z, Q, OMEGA at 19 levels) and of TREFHT, PSL, TS, TMQ; daily **means** (`:A`) only of FLUT, PRECT, TCO, SCO |
| h2 | 6-hourly | 6-hour **means** of TREFHT, TS, TMQ, surface fluxes, clouds, radiation; no pressure-level fields |
| h0 | monthly | full 3-D U, V, T, Z3 as monthly means |

So a true daily mean exists for the surface and column fields (from h2) and for FLUT and PRECT (h1), but
**not for any pressure-level field**: those exist only as one 00Z state per day.

## 2. Observations

All observations come from the reference-data archive. Its location is a notebook input
(`OBSERVATION_ROOT` in the setup cell, with `LAND_SUPPORT_DIR` and `AMIP_ROOT` below it); the code holds only
paths relative to it and has no default location.

| Fields | Product | Archive path |
|---|---|---|
| TREFHT, TS, PSL, TMQ, surface fluxes (daily means) | ERA5, daily means of the 6-hourly 1-degree archive: exact for fluxes, trapezoid rule over 00Z..00Z of the next day for states | `ERA5/1x1/daily` |
| Z500, T850, U850, U200 (00Z) | ERA5 00Z analyses | `ERA5/1x1/6hourly` |
| PRECT | GPCP V3.3 daily (2 x 2 area-weighted mean of the 0.5-degree files) | `GPCPv3.3/1x1/daily` |
| FLUT | NOAA OLR Climate Data Record v02r00 | `NOAA_CDR/1x1/daily` |
| Top-5-cm soil moisture | ESA CCI | `ESA_CCI_H2OSOI/1x1/daily` |
| RMM check | BoM RMM index | `MJO_INDEX/rmm.74toRealtime.txt` |

Not used: the 1-degree E3SM Diags file `obs_for_e3sm_diags/time-series/GPCPDAY_3.3/precip_199801_202312.nc`,
whose latitudes are reversed (r = 0.02 with IMERG as stored, 0.86 flipped), and the older GPCP V3.1 files
`GPCPv3.3/1x1/daily/GPCP_daily_<YYYY>_1x1.nc`. GES DISC describes GPCP V3.3 as not yet fully validated and
asks users to contact George Huffman before publishing with it.

## 3. Daily values on the lead days

Every field is put on (start date, lead day, lat, lon), 1-degree grid:

* **Daily-mean fields** (TREFHT, TS, PSL, TMQ, fluxes): model = mean of the four 6-hour means of the day (h2);
  ERA5 = `1x1/daily`. FLUT and PRECT: model daily means (h1); GPCP and NOAA OLR daily.
* **Pressure-level fields** (Z500, T850, U850, U200): the 00Z state ending each day, model and ERA5 at the
  same instant. Instant against instant, so the verification itself is consistent.
* **Land**: ELM daily TSA and top-5-cm soil moisture (layer-thickness weighted) against ERA5 TREFHT and
  ESA CCI.

## 4. Climatologies (notebooks S1 and 03b)

Both climatologies are built the same way, for every variable:

1. calendar-month means over `CLIM_YEARS` = 2001-2014;
2. linear interpolation between mid-month values (day 15) to each verification day (midday for daily means,
   the 00Z instant for 00Z fields). Interpolation avoids steps at month boundaries; the same function is
   applied to both sides.

* **Observed**: monthly means of the same daily observations as above (ERA5 `1x1/daily`, GPCP, NOAA OLR,
  ESA CCI), so the climatology comes from the same product as the verifying days.
* **Model**: monthly means of the free-running E3SMv3 AMIP runs `v3.LR.amip_0101` and `v3.LR.amip_0151`
  (same grid, observed SST and sea ice; `AMIP_ROOT`). Four starts per season are too few for the hindcasts'
  own lead-dependent climatology, the S2S standard.

Both are all-hours means, also for the 00Z fields (the AMIP runs have no 00Z output), so each 00Z anomaly
carries its own system's 00Z departure from the daily mean (ERA5: RMS about 6 m Z500, 0.5 K T850,
0.5 m s-1 U850/U200). This shared pattern slightly raises pattern ACC; it does not affect gridpoint ACC
within a season.

## 5. Weekly anomalies and the two bias treatments

Week w is the mean of lead days 7(w-1)+1 to 7w (weeks 1-8; a week needs all 7 days). The forecast uses the
ensemble mean. The observed anomaly is always observations minus the observed climatology. The forecast
anomaly is computed both ways (`BIASES`):

| `BIAS` | Forecast anomaly | Counts as error |
|---|---|---|
| `none` | ensemble mean minus the **observed** climatology | initialization drift and the model mean bias (the full-field forecast) |
| `amip` | ensemble mean minus the **AMIP** climatology | the drift, but not the model mean bias (the S2S convention of separate climatologies) |

Neither removes the drift. Under `amip` a forecast still close to the observed state (weeks 1-2) is penalized
by the opposite of the model bias. The difference `amip - none` (figures `s2s_bias_impact_*`,
`land_bias_impact_*`) shows the effect of the model mean bias on skill: positive once the forecast has drifted
to the model climate, negative in the first weeks; where it crosses zero indicates each configuration's drift
time scale. `loo` (mean error of the other starts) is kept only for comparison: starts 5 days apart verify on
overlapping days, so it leaks their observed anomalies into the forecast.

## 6. Scores

| Notebook | Scores |
|---|---|
| 03a lead-day performance | per lead day and region, pooled over the 4 starts of a season: ensemble-mean RMSE and bias, spread (unbiased member variance x (N+1)/N), spread/RMSE, fair CRPS; window means (days 1-3, 4-10, weeks 3-4, 5-8). Full fields, no anomalies. |
| S1 weekly S2S skill | per bias treatment: pattern ACC (centred, cos-lat weighted) and MSSS by region and week; gridpoint ACC over the starts (pooled over the available seasons) with a one-sided t-test; ΔACC against `CLIM_BASE`; scorecard; bias impact. |
| 03b land | lead-day scores over land; weekly skill as in S1 for both bias treatments; soil-moisture memory (week-1 with week-w soil moisture) and SM-TSA, SM-LHFLX coupling, correlations over the 80 member-starts of a season (departures from the ensemble mean, so independent of the climatology). |
| S2 MJO | RMM index of each member (section 7); bivariate COR and RMSE of the ensemble mean by lead (Rashid et al. 2011), spread, amplitude error, lead-window skill. |
| 06a-06c initialization benefits | 2 x 2 roles (section 1), one design per `CONFIG_GROUP` (`INIT_BENEFIT_DESIGNS`): `dart_vs_capt` Y00 ERA5CLIMFILL, Y10 DA_ATM, Y01 DA_LND_CLIMFILL, Y11 DA_COUPLED; `lnd_vs_atm` Y00 CLIM_BASE, Y10 CLIMO_LND, Y01 CLIMO_ATM, Y11 DA_COUPLED: pattern ACC S of TREFHT over 30-60N land and the factorial contrasts of S, A = S10 - S00, L = S01 - S00, I = S11 - S10 - S01 + S00 (non-additivity), total S11 - S00 = A + L + I, weekly and on 7-day running means, both bias treatments; paired bootstrap over starts and members; panel against a held-out Y11 member. Benefits of DART over the design's baseline Y00: incremental over the ERA5 strategy in `dart_vs_capt`, close to total component contributions over free-running states in `lnd_vs_atm`. |
| heat wave 2012 | `../hind_heatwave_2012/` (its METHODS.md). |
| 08a-08d winter storm 2012 | case study of the 16-20 Jan 2012 Pacific Northwest storm (Dec starts; WEST_WA_OR and INLAND_PNW land): regional series of the 80 pooled members, member metrics (event and maximum daily precipitation, peak date, event-mean and minimum temperature, precipitation on freezing and near-freezing days, pattern scores), event maps, storm environment (IVT, Z500, PSL); both bias treatments. |
| S3 tracer initialization | `tracer_init` group; contrasts HYB_BASE - ERA5CLIMFILL (the tracer defect), DA_ATM - ERA5CLIMFILL and ERA5CLIMFILL - CLIM_BASE for the variables of `TRACER_CHAIN` (TOZ, SCO, TCO; FLDSC, FSDSC, FLUTC, FSNTOAC; T010, T050, T100; T850, Z500, TMQ, PRECT; TREFHT, TS), by region and lead day, zonal mean and lead window: difference of the ensemble means averaged over the starts, standard error sqrt(sum over starts of var_a/n_a + var_b/n_b) / n_starts (members unpaired, starts independent), member spread, z; recovery = the day after \|Δ\| last exceeds `recovery_k` x member spread; skill (bias, RMSE, spread/RMSE) of the verifiable variables and the lead-window RMSE change against ERA5CLIMFILL. |
| 01, 02, 04, 05 land-atmosphere | section 10. |

## 7. MJO: winds for the RMM index

The Wheeler-Hendon RMM index combines daily-mean OLR, U850 and U200 (15S-15N), projected on the observed
EOFs built by `hind_atm_mjo/03_compute_and_plot_rmm_skill.ipynb` (1986-2017), with the previous-120-day mean
taken from the observations before each start. The winds are required (they carry most of the RMM variance)
and need daily means.

* **Observed index**: true ERA5 daily means (`ERA5/1x1/daily`) and NOAA OLR CDR daily means.
* **Model index**: OLR daily means (h1); U850/U200 exist only as 00Z states (section 1), so the daily mean is
  estimated as the mean of the two 00Z states bounding the day (`open_member_daily(pair_mean=True)`; lead day 1
  uses the initial state). This estimate is centred on midday, like a true daily mean.

How much this matters, tested on the observed index for 2012-2013 (730 days), against the index built from
true daily-mean winds:

| Daily U850/U200 in the index | Bivariate COR | RMSE |
|---|---|---|
| mean of the two 00Z states (used) | 0.9995 | 0.030 |
| single 00Z state ending the day | 0.994 | 0.105 |
| single 00Z state starting the day | 0.995 | 0.098 |

At individual points the two-00Z estimate differs from the true daily mean by RMS 0.9 m s-1 (850 hPa) and
1.8 m s-1 (200 hPa) in 15S-15N, against daily variability of 4.0 and 9.9 m s-1, but with a near-zero mean;
the projection on the large-scale EOFs averages it out. An index RMSE of 0.03 is negligible next to forecast
RMM errors of 0.5-1.5 and the usual skill thresholds (COR 0.5, RMSE about 1.4), so the evaluation is sound.
The observed index keeps the standard true daily means. For future hindcasts, `U850:A` and `U200:A` (and V,
Z500, T850) in the daily stream would give true model daily means at little cost.

## 8. Limitations

* **Incomplete ERA5 initial atmosphere (HYB_BASE; the removed DA_LND).** The
  ERA5 file `DART_INIT/ATM/v3.LR.ne30pg2.ERA5.eam.i.<date>.nc`, and the `HYB_DARTPERT20` files built from it,
  hold 13 variables (U, V, T, Q, PS, CLDLIQ, CLDICE and coordinates) against 129 in the DART and FREE_CLIM
  files: no ozone, no linoz gases (H2OLNZ, CH4LNZ, N2OLNZ), no chemistry, no aerosols, no sea-ice surface
  fields. EAM starts these near zero, and the radiation reads its gases from those tracers
  (`rad_climate = 'A:H2OLNZ:H2O', 'A:O3:O3', 'A:N2OLNZ:N2O', 'A:CH4LNZ:CH4'`), so the runs start
  radiatively dry and without ozone (day 1 against DA_ATM: -190 W m-2 downward longwave over land, -250 DU
  ozone). Global clear-sky downward longwave at the surface (FLDSC) is then
  94 W m-2 on day 1 against 318 in DA_ATM, recovers only over about 8 weeks, and the lower stratosphere
  (50 hPa) cools by 11 K. Over land TREFHT is 6-7 K too cold for 2-4 weeks in both seasons (water vapour
  is normal; the ocean is held by the prescribed SST). Found 2026-11-06 (`hind_ic_test`). The ERA5 runs were
  redone from states completed with CLIM_BASE fields (ERA5CLIMFILL, DA_LND_CLIMFILL), which every default now
  uses; HYB_BASE remains only in `tracer_init` (question a), where this defect is the subject.
* **No initial land spread in the CLIM land**: CLIM_BASE and CLIMO_LND start every member from the same FREE_CLIM
  land state (only their atmosphere is perturbed). In `lnd_vs_atm` the land benefit therefore compares the DART
  land ensemble with one climate land state; the interaction is unaffected to first order (E00 and E10 share it).
* **Drift**: not removed by either bias treatment (section 5); week 1-2 comparisons between configurations
  include it.
* **Verifying analysis**: ERA5 also provides the initial atmosphere of ERA5CLIMFILL and DA_LND_CLIMFILL (and
  HYB_BASE), which favours them in week 1.
* **Significance**: the t-test treats the 8 starts as independent, but starts 5 days apart verify on
  overlapping periods, so significance is overstated. Lead with gridpoint ACC within a season and ΔACC.
* **00Z fields**: verified at 00Z only (no model daily means), with all-hours climatologies (section 4).
* **Factorial confounds** (section 1): the sea-ice restart of Y11 (DART reference case) and the trace
  constituents carried by the atmosphere factor. Polar and
  stratospheric signals in I and A should be read with these in mind.
* **One year, one event per season**: 4 starts per season, 5 days apart; a heatwave result is a case study of
  initialization sensitivity, not an estimate of skill.
* **Precipitation**: GPCP V3.3 is built from IMERG V07B within 55N-55S, so it is not independent of IMERG
  there.
* **Land-atmosphere diagnostics (01, 02, 04, 05)**: the land fluxes (FSH, EFLX_LH_TOT, ET and its parts) have no
  daily observed reference here (ERA5-Land is archived as monthly means only); the EAM-side LHFLX and SHFLX are
  verified against ERA5 instead. The ground heat flux is the residual of the land energy budget (it also holds
  snow melt and storage). The LCL uses 125 m K-1 x the dew-point depression of daily-mean T and q (ERA5: daily-mean
  T and dew point), an approximation. Coupling indices are ensemble statistics over 80 member-starts within
  2 months of one year: they describe the coupling the model expresses with the spread it has, not the
  observed coupling, and the index scales with that spread (compare sigma_x and the slope).

## 9. Outputs and caches

Under `DIAGNOSTIC_OUTPUT_ROOT/{data,figure}/hind_lead_eval/`: `land_atm/` (data of 01, 02, 04, 05; figures in
`initial_state/`, `early_adjustment/`, `surface_budget/`, `coupling/`), `lead_skill/` (03a), `land/` (03b),
`s2s_weekly/` (S1, S1b), `mjo/` (S2), `init_benefit/` (06a-06c; scores, maps and figures in `init_benefit/<design>/`),
`winter_storm_2012/` (08a-08d), `tracer_init/` (S3). The directories are named by topic,
not by notebook number (renumbered 2026-12-14; the caches were kept). In 01, 02, 04-08 and S3 every product
(model and observed fields, metrics, scores) is saved with the settings it was computed from and read back when they are
unchanged; `FORCE_COMPUTE` recomputes a notebook's results and `FORCE_INPUTS` also re-reads the model output and
observations. In 03a, 03b, S1 and S2 climatologies and anomalies are cached and reused unless `FORCE_COMPUTE`; a cached
observed climatology is reused only if it was built from monthly means of the daily series for the current
`CLIM_YEARS`, and an anomaly file only if its `bias` and `clim_years` attributes match. Results built from the
observations used before 2026-11-05 were moved to `data/_stale_obs_20261105/`.

## 10. Land-atmosphere initialization diagnostics (01, 02, 04, 05)

Settings `LandAtmSettings` (`configs/hind_lead_eval_cases.py`), products `util/land_atm_workflow.py`, variables,
statistics and figures `util/land_atm.py`.

**Land output.** Besides the 7 variables of the land daily stream, the land energy and water budget and the
soil profiles come from the ELM daily history (`elm.h1`, `hist_fincl2`), post-processed to 1 degree by
`post_process/e3sm_zppy/ts_lnd_daily_budget_180x360_aave.bash` (same directory, own status
`regen_ts_lnd_daily_budget.status`, stream `("lnd", "daily_budget")`): FSA, FIRA, FSH, EFLX_LH_TOT, FSDS, FSR,
FLDS, FIRE, QVEGT, QVEGE, QSOIL, QRUNOFF, QSNOMELT, RAIN, SNOW, TG, TBOT, QBOT, Q2M, RH2M, PBOT, THBOT, U10, TLAI,
FSNO, H2OSFC, SNOW_DEPTH, HC, HCSOI, TSOI, SOILLIQ, SOILICE.

**Derived variables** (`DERIVED`, computed member by member): land net radiation FSA − FIRA; ground heat flux as
the energy residual FSA − FIRA − FSH − EFLX_LH_TOT; evaporative fraction LH / (LH + SH) where LH + SH > 20 W m-2
(land: EF; EAM: EF_ATM); ET = QVEGT + QVEGE + QSOIL and the transpiration fraction QVEGT / ET where ET > 0.2 mm
day-1; precipitation RAIN + SNOW; dTWS/dt (daily difference); water-budget residual P − ET − R − dTWS/dt;
ground minus 2-m air temperature TG − TSA; soil water of the layers whose bottom lies within 1 m (SOILLIQ +
SOILICE); single soil layers `H2OSOI_L<k>`, `TSOI_L<k>`; EAM net radiation FSNS − FLNS; LCL = 125 m K-1 x
(T2m − dew point), the dew point from QREFHT and PS (ERA5: TREFHT and TD2). The derived EAM variables are
verified against the same formula applied to ERA5 daily means.

**Reductions.** As for S3: every member is reduced as it is read to regional means by lead day, zonal means,
and the ensemble mean and member variance of lead-window means (`lead_windows`: day 1, days 2-5, days 6-14,
weeks 3-4, weeks 5-8), with the regional ensemble-mean error against the reference where one exists. Notebook 02
does the same on the EAM 6-hour means of the first `early_days` days (lead in days at the interval centre,
windows `early_windows`); the 6-hour means are not verified (ERA5 6-hourly states are instants).

**Contrasts.** A contrast is a weighted sum of configurations: the factorial terms of section 1, total Y11 − Y00,
atmosphere A = Y10 − Y00, land L = Y01 − Y00, interaction I = Y11 − Y10 − Y01 + Y00 (total = A + L + I). Statistics as
in S3 generalized to weights: difference of the ensemble means averaged over the starts, standard error
sqrt(Σ_starts Σ_c w_c² var_c / n_c) / n_starts, member spread sqrt(mean member variance of the configurations
involved), z. A contrast has **converged** from the lead after it last exceeds `recovery_k` x member spread.

**Initial state (01).** Lead day 1 is the first daily mean (00-24Z of the start date), the closest daily product
to the initial state. Initial imbalance = day 1 minus the days 6-14 mean of the same run (ensemble mean over the
starts). Initial spread = sqrt of the member variance of the day-1 regional mean, averaged over the starts. Both
initial land states are ensembles (DART: 20 of the 40 analysis members; DATM: one DATM-forced land run per
member, `20241109.v3-LR.DATM...EN<nn>.elm.r`).

**Coupling (05).** Weekly means of each member, as departures from their start's ensemble mean
(`within_start = True`) or from the mean over members and starts; at each point and week, over the members x
starts of a season: r, the slope dy/dx, sigma_x and the coupling index cov(x, y) / sigma_x = sigma_x x slope
(Dirmeyer 2011), for the pairs of `coupling_pairs` (terrestrial leg SM -> LH, atmospheric leg LH -> LCL,
two-legged SM -> LCL, SM -> EF, SM -> T2m, SM -> precipitation), and the soil-moisture memory r(week 1, week w).
Critical |r| at 5 % for 80 − 4 samples: about 0.22. Contrasts of the coupling fields are plain weighted
differences (one estimate per configuration, no standard error).

**Regions** (`LAND_ATM_REGIONS`, land points only): the land and the warm-season hotspots of each start set:
NH mid-latitudes (30-60N), Great Plains (30-50N, 105-90W), central U.S. (35-45N, 105-85W, the heat wave box of
`../hind_heatwave_2012`), Sahel (10-18N, 15W-35E), India (15-30N, 70-88E),
Europe (40-55N, 0-40E) for the May starts; SH land (60-10S), La Plata (35-15S, 65-45W), southern Africa
(30-10S, 15-35E), Australia (35-15S, 115-150E) and tropical land (10S-10N) for the December starts.

## 11. Heatwave case study

Moved to its own directory, [`../hind_heatwave_2012/`](../hind_heatwave_2012/) (README and METHODS there; notebooks
01-09, formerly 07a-07i here; outputs `data/` and `figure/hind_heatwave_2012/`). It uses the experiments, attribution terms
and time conventions of section 1 unchanged.
