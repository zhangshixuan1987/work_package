# ENSO preconditioning study: decision log

Scope: the E3SMv3 S2D hindcasts with two initialization strategies, **FOSIR** (case tag
`JRA55_FOSIRL`) and **Reanalysis** (case tag `BruteForce`): May and November starts, 1980–2018,
10 members (EN00–EN09), 24 monthly leads. The study also uses the free-running E3SMv3 LR large
ensemble (LE). 4DEnVar is out of scope. Lead 0 is the start month.

The configuration lives in `configs/enso_study/`, the library code in `util/enso_study.py` and
`util/enso_cv.py`, and the drivers in `scripts/enso_study/`. Data roots are always command-line
arguments.

Output root (investigator, 2026-12-08): `/global/cfs/cdirs/e3sm/www/zhan391/E3SMv3_S2D/enso_study`, web-readable.
- `data/`: diagnostic data, one folder per driver (`--output-dir /global/cfs/cdirs/e3sm/www/zhan391/E3SMv3_S2D/enso_study/data/<folder>`).
- `figure/<step>/`: figures.
- Executed notebook copies are not kept here: the notebooks are `jupyter/enso_study/`, and executed
  copies go to `/pscratch/sd/z/zhan391/run_logs/enso_study_notebooks/<step>/`.

The outputs were first written to `/global/cfs/cdirs/e3sm/S2S2D/s2d_diag/enso_study` and copied here
unchanged (`diff -r` identical). The original was deleted on 2026-12-08 after a second
`diff -r` showed every file identical; the only difference was `data/masks/`, which exists only here. The notebooks in `jupyter/enso_study/` set `OUT_ROOT` in their
Inputs cell, with no environment variables. `data/masks/` is the `build_region_masks.py` output; its
weights are identical to `data/raw/us_region_weights.nc`.

| # | Decision | Approved | Config | Status |
|---|---|---|---|---|
| 1 | NOAA nine climate regions + CONUS, fractional-overlap area weights | 2026-12-08 | `regions.yaml` | implemented; state membership confirmed by the investigator 2026-12-08 |
| 2 | Cross-validation: exclude y−1, y, y+1 and purge target overlap; LOYO as sensitivity | 2026-12-08 | `cv.yaml` | implemented (folds and membership tables) |
| 3 | Training-only climatologies and thresholds, fitted inside the folds | 2026-12-08 | `cv.yaml` | functions implemented and tested; not yet applied to the archive |
| 4 | Fixed 1981–2010 descriptive baseline; ENSO diagnostics member by member | 2026-12-08 | `cv.yaml` | defined; not yet applied |
| 5 | LE forcing: historical to 2014, SSP2-4.5 2015–2050 | 2026-12-08 | `forcing.yaml` | recorded; hindcast forcing documented separately (incomplete) |
| 6 | ERA5 wind stress from the actual hindcast valid times, inventory first | 2026-12-08 | `experiments.yaml`, `stress.yaml` | done: hindcast TAUX/TAUY extracted for all starts and compared with ERA5 (no months missing) |

## 1. U.S. regions

- **Regions**: the nine NOAA/NCEI climate regions (codes 101–109) plus CONUS (code 110,
  "National (contiguous 48 States)"). The codes and names were checked against NCEI
  `state-readme.txt` (https://www.ncei.noaa.gov/pub/data/cirs/climdiv/state-readme.txt).
- **State membership** follows Karl and Koss (1984) as commonly reproduced. **No NCEI text
  source read on 2026-12-08 lists the states**: the NCEI region map is drawn client-side.
  The investigator confirmed these lists on 2026-12-08 (`regions.yaml`):

  | Region (code) | States |
  |---|---|
  | Northeast (101) | CT DE ME MD MA NH NJ NY PA RI VT |
  | Upper Midwest / East North Central (102) | IA MI MN WI |
  | Ohio Valley / Central (103) | IL IN KY MO OH TN WV |
  | Southeast (104) | AL FL GA NC SC VA |
  | Northern Rockies and Plains / West North Central (105) | MT NE ND SD WY |
  | South (106) | AR KS LA MS OK TX |
  | Southwest (107) | AZ CO NM UT |
  | Northwest (108) | ID OR WA |
  | West (109) | CA NV |

- **Excluded**: AK, HI, DC and the territories (PR, VI, GU, AS, MP, UM). DC is a separate polygon
  in the shapefile, so its ~180 km² are in no region and not in CONUS.
- **Geometry**: Natural Earth 10 m `admin_1_states_provinces_lakes`, from the cartopy cache, with
  the Great Lakes removed. The shapefile path and sha256 are stored in `us_region_weights.nc`.
- **Weights**: the area of each 1°×1° cell inside the region polygon. Each polygon is projected to
  cylindrical equal-area coordinates (λ, sin φ) and intersected exactly with the cell, using
  R = 6,371,000 m. The model post-processing grid and the GPCP v2.3 grid are identical, so one set
  of weights serves both.
- **CONUS** is computed directly from the union of the 48 states, not by averaging the regional
  means.
- **Order of operations**: seasonal totals at each cell → area-weighted regional mean → (later)
  thresholds. Only cells with data enter the mean. The fraction of the weight with data is
  reported, and any missing cell is a QC failure.
- **Coastal cells** carry their land fraction of area. The model value in such a cell is the
  grid-cell mean, so it includes the ocean part. This is accepted, not corrected.
- **Checks** (`scripts/enso_study/build_region_masks.py` → `us_region_checks.csv`, all PASS):
  - all 48 states assigned exactly once;
  - every weighted region lies within 0.22% of its geodesic WGS84 area, and CONUS within 0.09%
    (7,779,849 vs 7,786,533 km²);
  - CONUS equals the sum of the nine regions cell by cell (max diff 3.8e-6 m²);
  - fractions lie in [0, 1], and a cell's fractions over the regions sum to at most 1.
- **Effect of the change**: in the pilot starts the regional DJF totals move by at most 1.3%
  (CONUS) to 5.0% (Southeast) per start, relative to the earlier cell-centre masks.

## 2. Cross-validation

- A **case** is one start: (strategy, start month, start year). All of a case's members share its
  role.
- **Folds** are the start years 1980–2018. In fold y the cases with start year y are evaluated
  (role `verify`). Both start months, both strategies and all members are grouped by start year,
  so the two strategies always have identical folds.
- **Primary scheme** (`exclude_radius: 1`, `purge_target_overlap: true`):
  - Cases with start year y−1 or y+1 are excluded. Near the ends of the archive the years outside
    1980–2018 simply do not exist; nothing wraps around.
  - A training case is also purged if its target interval overlaps the target interval of any
    held-out case. The target interval is the valid months of leads 0–23. In practice this purges
    November y−2 and May y+2. Every exclusion is written with its reason.
- **LOYO** (`exclude_radius: 0`, no purge) is a sensitivity analysis only.
- **Membership tables**:
  - Files: `cv_primary_membership.csv` and `cv_loyo_membership.csv`. Each has one row per fold,
    strategy and case, with columns role, reason and target interval. They are produced by
    `scripts/enso_study/make_cv_folds.py`.
  - Primary sha256: `866cc195…f23bd1f5bb3`. LOYO sha256: `6af62c73…cddbb3a5c3`.
  - Every method must read these tables; none should rebuild the folds.
- **Training-set sizes**: the primary scheme leaves 35–37 starts per fold, strategy and start
  month; LOYO leaves 38. The primary scheme makes 304 radius exclusions and 148 target-overlap
  exclusions.
- **Example folds**: the overlap purges are listed below. Every other excluded start is within
  one year of the fold.

  | Fold | Excluded by radius | Purged by target overlap | Training (May, Nov) |
  |---|---|---|---|
  | 1980 (boundary) | 1981-05, 1981-11 | 1982-05 (overlaps held-out 1980-11, 1982-05 to 1982-10) | 36, 37 |
  | 1981 | 1980-05/11, 1982-05/11 | 1983-05 | 35, 36 |
  | 1999 | 1998-05/11, 2000-05/11 | 2001-05, 1997-11 | 35, 35 |
  | 2017 | 2016-05/11, 2018-05/11 | 2015-11 | 36, 35 |
  | 2018 (boundary) | 2017-05, 2017-11 | 2016-11 (overlaps held-out 2018-05, 2018-05 to 2018-10) | 37, 36 |

## 3. Climatologies and thresholds (cross-validated)

All of these are fitted on the training cases of a fold only. They are then applied to that
fold's `verify` cases. The archive is 1980–2018. There is **no detrending** by default.

- **Model climatology**, defined separately for each strategy *s*, start month *m* and lead *ℓ*:
  `C_mod(s, m, ℓ) = mean over training start years Y of [ mean over members of x(s, m, Y, member, ℓ) ]`.
  Each start year has equal weight. Implemented in `enso_cv.model_climatology`.
- **Observed climatology**, with the same indices:
  `C_obs(s, m, ℓ) = mean over the same training Y of o(valid month of (Y, m, ℓ))`.
  The observations are thus taken at the training target dates. Because folds are identical
  across strategies, C_obs is the same for both. Implemented in `enso_cv.obs_climatology`.
- **CV anomaly**: `x − C_mod` (model) and `o − C_obs` (observed), with indices as above. The
  difference between the two climatologies is the lead-dependent drift that this removes.
- **Seasonal regional series**: DJF totals in mm. The model DJF is the first winter after the
  start (leads 7–9 for May starts, 1–3 for November starts). Each total is the sum of the monthly
  mean rate × the days in that month of the file's own calendar (noleap for the model, standard
  for GPCP), and is formed at each cell before the regional mean.
- **Tercile thresholds**: the 1/3 and 2/3 quantiles from `numpy.quantile(method="linear")`
  (Hyndman–Fan type 7).
  - Observed: one value per training winter.
  - Model: per strategy and start month, with all members of all training starts pooled.
  - The model's thresholds are applied to the model and the observed ones to the observations.
    Below the lower bound is −1, above the upper bound is +1, and anything else is 0; a value equal to
  either bound goes to the middle category (`enso_cv.category`).
- **Three kinds of value are kept apart**, and every file says which it holds
  (`processing_level`):
  - raw values;
  - descriptive anomalies (§4);
  - CV anomalies.
- **Preprocessing**: any further step, such as standardisation or a regression fit, is fitted
  inside the fold with the same membership table.

## 4. Descriptive baseline and ENSO diagnostics

- Descriptive (non-CV) anomalies use a fixed 1981–2010 baseline:
  - Model: per strategy, start month and lead, averaged over the starts of 1981–2010.
  - Observations: per calendar month, over 1981–2010.
  - These anomalies are for figures and description only, never for skill.
- ENSO diagnostics, such as Niño-3.4 amplitude, phase-locking and event counts, are computed
  member by member and then summarised. They are never computed on the ensemble mean first.
- LE members are **not** year-matched forecasts. They are compared statistically with the
  hindcasts and observations, using distributions, seasonality and teleconnection patterns.
  They are never paired by calendar year.

## 5. Forcing

- **LE**: 25 members, `v3.LR.historical_<NNNN>`, 1850–2050. Forcing is CMIP6 historical through
  2014 and SSP2-4.5 for 2015–2050. Provenance: investigator confirmation, 2026-12-08.
  - The supporting zppy configs show one case per member covering 1850–2050.
  - The post-processed time series on disk cover 1850–2049.
  - The `cmip_ts` global attributes (`E3SM-1-0`, `piControl`) are e3sm_to_cmip defaults and are
    **not** metadata.
- **Hindcasts**, documented separately in `forcing.yaml`:
  - Compset WCYCL20TR. The bundle driver appends the SSP245 user_nl files when the start year is
    after 2014.
  - The namelist survey of the surviving case directories (`atm_in`, `bndtvghg`) shows:

    | Strategy | Historical GHG file (0000–2014) | SSP245 | No namelist / no case folder |
    |---|---|---|---|
    | Reanalysis | May/Nov 1980–1995, 2010, 2011, 2013; Feb/Aug ≤ 2010 | May & Nov **2014**, all 2015, Nov 2018 | 2016, 2017 (no atm_in); 1996–2009, 2012, May 2018 (no folder) |
    | FOSIR | May 2011 | — | all other starts |

  - Unresolved:
    - the forcing of the undocumented starts;
    - the 2014 starts use SSP245 although the driver rule says historical;
    - historical-forcing starts run past December 2014 with a GHG file that ends in 2014, and
      what the model does after the file ends was not checked.

## 6. ERA5 wind stress

- **Required months**: the union of hindcast valid months, 1980-05 to 2020-10 (486 months), read
  from `valid_year/valid_month` of the extracted files.
- **Variables**: ERA5 `metss`/`mntss`, "Mean eastward/northward turbulent surface stress".
  - This is the stress exerted on the surface. Downward momentum flux is positive, so it matches
    the easterly trades as negative TAUX: about −0.045 N/m² over the equatorial Pacific.
  - The 6-hourly files say units N m\*\*-2, with `cell_methods` "time: mean (interval: 6 hours,
    from hourly mean rates)". They are mean rates, not accumulations, so no division by time is
    needed.
- **Monthly file** `ERA5/1x1/monthly/ERA5.en00.TAUX.197901-201812.nc`:
  - Its time axis was rewritten on 2026-11-05. By `time_bnds` it holds **1979-02 to 2019-01**,
    despite its name.
  - Its units string is the NCL form `N m~S~-2~N~` (= N m⁻²).
- **Coverage**:
  - Missing from the monthly file: 2019-02 to 2020-10 (21 months).
  - All 21 months are complete in the 6-hourly archive `ERA5/1x1/6hourly/` (4 records per day),
    so nothing needs downloading and nothing is extrapolated.
  - Any month that is still missing stays missing; it never blocks SST or precipitation
    verification.
- **Consistency**: the 2018 monthly means of the 6-hourly file and the monthly file agree:
  - same calendar month, same grid and orientation;
  - equatorial Pacific box means within 3e-5 (TAUX) and 5e-5 (TAUY) N/m²;
  - pointwise RMS 0.001 N/m² in 10°S–10°N, 160°E–100°W.
  - Global pointwise RMS is 0.023 (TAUX) and 0.020 (TAUY) N/m². This is concentrated over steep
    orography (Tibet 0.07 N/m², North Atlantic 0.012) and fits a difference in regridding or
    source resolution. The cause is not established. For oceanic ENSO diagnostics the two
    sources are treated as interchangeable. Land stress should not be mixed across them.
- **Model**: EAM `TAUX/TAUY` is the stress on the atmosphere (+0.045 N/m² over the equatorial
  Pacific), so it is multiplied by **−1** to compare with ERA5. The values are already in N/m².

## Skill (implemented 2026-12-08, `scripts/enso_study/cv_skill.py`)

- Reads the saved membership tables, never rebuilds folds, and records their sha256 in every
  output file. It runs for both schemes, primary and LOYO.
- **CV anomalies** as in §3 (`enso_cv.cv_anomalies`). Because the folds are identical across
  strategies, the observed anomalies are the same for both strategies.
- **Tercile probabilities** (`enso_cv.cv_tercile_probabilities`):
  - Model: per fold, strategy, start month and region, the thresholds come from all members of
    the training starts pooled. The probability is the fraction of the 10 members in each
    category.
  - Observations: the thresholds come from the observed DJF totals of the training starts.
- **Scores**:
  - Niño-3.4, per lead: ACC of the ensemble-mean CV anomaly against the observed CV anomaly; RMSE;
    ensemble spread (RMS over years of the member standard deviation, ddof = 1). The CV anomalies
    are not re-centred.
  - DJF regional precipitation: ACC of the ensemble mean; RPSS = 1 − ΣRPS / ΣRPS_clim, where the
    reference forecast is (1/3, 1/3, 1/3), summed over years.
- **Uncertainty**: 2000 resamples of the evaluated years, with the same draws for both strategies.
  It gives 5–95% intervals for each score and for FOSIR − Reanalysis. Adjacent years are
  correlated, so the intervals are optimistic. There are many region × month comparisons, so
  about 10% of the intervals should exclude zero by chance alone.
- **Check**: an independent recomputation from the raw files and the membership CSV (Reanalysis,
  Nov 1997, lead 6) matches the driver to 1e-15.
- **Outputs**: `/global/cfs/cdirs/e3sm/www/zhan391/E3SMv3_S2D/enso_study/data/cv_skill`. The folds and the
  observation audit are archived beside them in `cv/` and `obs_audit/`.

## Initial ocean state and Niño-3.4 drift (2026-12-08, `scripts/enso_study/ic_preconditioning.py`)

- **What differs between the strategies**: only the ocean and sea-ice restarts.
  - The atmosphere `eam.i` files (all 130 variables), land, river and coupler restarts are
    bit-identical in their data. Checked for the 1985-05, 1997-11 and 2015-05 starts; only the NCO
    history attributes differ.
  - So every FOSIR − Reanalysis difference is caused by the ocean/sea-ice initial state.
- **Reference**: EN4.2.2 OHC700 of the month before the start, converted to a 0–700 m mean
  temperature with the model ρ₀c_p (1026 × 3996). The constants add an uncertainty of about 0.1 °C.
- **Measures**:
  - The initial bias against EN4.
  - The fidelity of interannual IC anomalies (descriptive anomalies, 1981–2010 baseline).
  - The raw drift: ensemble-mean Niño-3.4 minus observed, by lead.
  - The across-start correlation of the FOSIR − Reanalysis drift with the IC difference, and of
    each strategy's drift with its own IC bias.
  - Preconditioning: the correlation of the IC anomaly with the observed and model Niño-3.4 CV
    anomalies.
  - Intervals come from 1000 resamples of the start years.
- These are diagnostics and are not used to correct forecasts.
- **Outputs**: `/global/cfs/cdirs/e3sm/www/zhan391/E3SMv3_S2D/enso_study/data/ic_preconditioning`. The notebook
  is `jupyter/enso_study/03_ic_preconditioning.ipynb`.

## Hindcast wind stress vs ERA5 (2026-12-08, `extract_stress.py`, `stress_analysis.py`)

- **Extraction**:
  - TAUX/TAUY for all 156 starts × 10 members (3,120 files, 0 failed checks), converted to the
    stress on the ocean (sign −1).
  - Box means: Niño-4 [160–210°E] (new in `regions.yaml`), Niño-3.4, EqPac_W/E/h.
  - The 5°S–5°N TAUX profile over 120–280°E.
  - Ocean cells only: model LANDFRAC < 0.5 from one hindcast file (fixed in time). The same mask is
    applied to ERA5.
- **ERA5**:
  - Months come from the monthly file's time bounds up to 2019-01. The 21 later months are monthly
    means of complete 6-hourly months.
  - All 486 required months are present; the series is continuous across the join.
- **Sign checks**: the mean EqPac_W stress is negative (easterly) for both strategies and for ERA5:
  FOSIR −0.037, Reanalysis −0.026, ERA5 −0.023 N m⁻².
- **Analysis**, with CV anomalies from the same primary folds:
  - drift by lead and longitude;
  - the across-start correlation of the FOSIR − Reanalysis Niño-4 TAUX drift with the Niño-3.4 SST
    drift;
  - Bjerknes coupling: the slope of the Niño-4 TAUX CV anomaly on the Niño-3.4 CV anomaly. Model
    members are pooled; the observed slope is ERA5 against HadISST;
  - ACC of Niño-4 TAUX.
- **Outputs**: `/global/cfs/cdirs/e3sm/www/zhan391/E3SMv3_S2D/enso_study/data/{stress,stress_analysis}`. The
  notebook is `jupyter/enso_study/04_wind_stress.ipynb`.

## Free-running large ensemble comparison (2026-12-08, `extract_le.py`, `le_comparison.py`)

- **Data**: 25 members, CMOR `cmip_ts` monthly, 1980–2019. Members are identified by folder, since
  the file names and attributes carry wrong defaults.
  - `ts` K → °C, Niño-3.4 over ocean cells.
  - `tauu` in Pa: CMOR "surface downward eastward stress", the ERA5 convention, so no sign flip.
    Niño-4 and EqPac_W box means.
  - `pr` kg m⁻² s⁻¹ × 86400 → mm/day, then DJF regional totals with the noleap calendar and the
    archive's fractional region weights.
  - The ocean mask is the same as in the stress analysis. 50 checks, 0 failed.
- **Method** (decision 4):
  - Statistics are computed member by member, and the observed value is placed in the member
    distribution. Members are never paired with years.
  - Anomalies are taken from each series' own 1981–2010 monthly climatology. Monthly statistics
    cover 1981–2018, DJF winters 1981/82–2017/18. No detrending.
  - El Niño / La Niña winter: DJF Niño-3.4 anomaly ≥ +0.5 / ≤ −0.5 °C.
  - Coupling: the regression of the Niño-4 stress anomaly on the Niño-3.4 anomaly over all months.
  - Teleconnection: the regression and correlation of DJF regional precipitation on DJF Niño-3.4.
    The hindcast teleconnection uses the CV anomalies of each member (first winter), pooled over
    starts and members, per strategy and start month.
- **Caveat (resolved)**: the near-zero observed Northwest signal is confirmed by GPCP v3.3, CMAP
  and ERA5 (`obs_teleconnection_check.py`).
- **Outputs**: `/global/cfs/cdirs/e3sm/www/zhan391/E3SMv3_S2D/enso_study/data/{le,le_comparison}`. The notebook
  is `jupyter/enso_study/05_large_ensemble.ipynb`.

## Observed teleconnection across products (2026-12-08, `obs_teleconnection_check.py`)

- **Products**: GPCP v2.3, GPCP v3.3 (from 1983), CMAP (2.5°) and ERA5 precipitation. Each is
  regionally averaged on its own grid with fractional-overlap weights.
- **Method**: DJF totals use the days of each month. The regression on HadISST DJF Niño-3.4 is
  computed over each product's own winters and over the common winters 1983/84–2017/18. CMAP and
  GPCP share gauge data over land; ERA5 precipitation is a reanalysis forecast field.
- **Result**: all four agree. The DJF series correlate 0.69–1.00 with GPCP v2.3. The Northwest
  response is weak in every product (r −0.13 to +0.16), at the 96th–100th percentile of the LE
  members. This replaces the earlier GPCP-only caveat.
- **Outputs**: `/global/cfs/cdirs/e3sm/www/zhan391/E3SMv3_S2D/enso_study/data/obs_teleconnection`.

## First-winter precipitation skill: ENSO forecast vs teleconnection (2026-12-08, `precip_error_decomposition.py`)

- **Fitted responses**: for every fold, strategy, start month and region, two DJF responses to DJF
  Niño-3.4 are fitted on the training starts only:
  - β_m: model members pooled.
  - β_o: GPCP v2.3 against HadISST.
- **Forecasts scored** for the evaluated start, from CV anomalies, by ACC and MSSS:
  - F1 = β_m N_o
  - F2 = β_o N_f
  - F3 = β_o N_o
  - F4 = β_m N_f
  - the actual ensemble-mean forecast
  - Here N_f is the ensemble-mean forecast DJF Niño-3.4 anomaly and N_o the observed one.
- **Which are forecasts**: F1 and F3 use the observed Niño-3.4 and are diagnostic only. F2 and F4
  are legitimate cross-validated forecasts ("Niño-3.4 bridge").
- **Why both scores**: the ACC of a one-predictor forecast depends only on the sign of β. The MSSS
  also penalises a response of the wrong size.
- **Outputs**: `/global/cfs/cdirs/e3sm/www/zhan391/E3SMv3_S2D/enso_study/data/precip_decomposition`.

## Large-ensemble feedbacks: thermal damping and thermocline (2026-12-08, `le_feedbacks.py`)

Why is the free-running ENSO too strong (Niño-3.4 sd 1.34 vs 0.89 °C) when its wind coupling is only half the
observed one?

- **Method**: as `le_comparison.py`: member by member, 1981–2018 monthly anomalies from each series' own
  1981–2010 climatology, no detrending; the observed value is placed in the member distribution.
- **Thermal damping α**: the Niño-3 surface heat-flux anomaly (positive into the ocean) regressed on the Niño-3
  SST anomaly. Niño-3 box [210, 270, −5, 5] was added to `regions.yaml`; ocean cells only.
  - LE: CMOR rsds−rsus, rlds−rlus, −hfls, −hfss.
  - Obs: ERA5 en00 FSNS, −FLNS, −LHFLX, −SHFLX on HadISST SST, with ERA5 en01–en10 as the
    observational spread. No second flux product (OAFlux, CERES) has been checked.
- **Thermocline links**: from T700 = OHC700 / (ρ0 cp 700 m), with ρ0 = 1026 kg m⁻³ and
  cp = 3996 J kg⁻¹ K⁻¹. EN4 is the obs.
  - LE OHC700 is in J per native cell. It is divided by the native cell area (`rtenso_case.mpas_cell_area`)
    using the remap file named in the files' `map_file` attribute. That attribute holds an LCRC path, so the
    same file name is read from `--map-dir` (/global/cfs/cdirs/e3sm/diagnostics/maps).
  - The LE level sits about 273 K above EN4. Minus 273.15 it gives EqPac_E 11.7 vs 11.9 °C, which suggests
    MPAS heat content is referenced to 0 K. This is inferred from the numbers, not from the MPAS source.
    Only anomalies are used, and a constant offset does not change them.
  - All 25 members (rerun 2026-12-10). The first run, on 2026-12-08, used 22 because 0171, 0181 and
    0271 then had no OHC700 files for 1980–2019. They have since been regenerated; the results changed
    by at most 0.02.
- **Results**:
  - Net α: LE −9.5 W m⁻² °C⁻¹ (5–95%: −10.9 to −8.2) vs ERA5 −16.4 (EDA −16.5 to −15.7). Every member damps
    less than observed.
  - Most of the gap is shortwave: obs −6.3 (cloud shading of warm anomalies) vs LE +0.8, the wrong sign.
  - LW partly offsets it: obs +1.3 vs LE −0.7. LH and SH are slightly weaker in the LE (−9.4 vs −10.4 and
    −0.2 vs −1.0).
  - Wind → thermocline tilt (E−W T700 per Niño-4 stress): LE 0.237 vs obs 0.242 °C per 10⁻² N m⁻², as
    observed.
  - Thermocline → SST (Niño-3 SST per EqPac_E T700): LE 3.28 vs obs 2.12 °C/°C. All 25 members are above
    the obs.
  - Recharge (EqPac_h T700 leading Niño-3.4): peak correlation 0.79 vs 0.68 at 3 months, decaying faster
    beyond 9 months.
  - Reading: the too-strong ENSO goes with too-weak thermal damping (shortwave) and a too-strong
    SST-thermocline link. Together they outweigh the weak wind coupling.
  - Across members, stronger damping goes with *larger* amplitude (r = −0.50). Spread between members is
    therefore not evidence of cause; only the gap between the LE and the obs is.
- **Outputs**: `/global/cfs/cdirs/e3sm/www/zhan391/E3SMv3_S2D/enso_study/data/le_feedbacks`; notebook
  `jupyter/enso_study/06_le_feedbacks.ipynb`.

## XRO trained on the large ensemble (2026-12-11, `extract_xro_le.py`, `xro_le.py`)

Approved by the investigator on 2026-12-11. Two XRO operators with the control setup of `util/xro_case.py`
(`XRO_SETUP`):
- **L_obs:** `xro_case.fit_xro` on the cached observed state (HadISST 1.1, EN4.2.2), trained on 1981–2025.
  This is the operator of the `enso/06`–`09` notebooks.
- **L_hist:** the same setup fitted to the 25 LE members pooled, trained on 1981–2025.

Method:
- **State:** the `xro_case` boxes and combinations from the LE box means (`extract_xro_le.py`, 1850–2049).
  - SST: `ts` over ocean cells (model LANDFRAC < 0.5, the rule used for observed SST).
  - h: OHC700 over 5°S–5°N, 120°E–80°W, divided by the native cell area, in GJ m⁻², as for EN4.
  - A check confirms that the box means equal `xro_case.state_vector`.
- **Forced response (primary):** each member minus the 25-member mean of the month, × √(25/24).
  - Sensitivity: each member's own 1981–2010 climatology, then the `XRO_SETUP` trend removed per member.
- **Pooling:** the members' training blocks (whole calendar years from January) are joined with 12 missing
  months between them.
  - XRO derives the calendar phase from the sample position and drops tendencies that touch a missing value.
  - On the observations, 1–3 joined copies reproduce the operator and nonlinear coefficients to 1e-13.
  - The noise statistics differ by up to 0.03, from residuals at the block edges, so they are approximate.
- **Other fits:** pooled windows 1900–1949, 1950–1999, 2000–2049 and 1900–2049; and 25 single-member
  1981–2025 fits, which give the spread of a 45-year record such as the observed one.

Results (annual-mean recharge-oscillator parameters, per year):

| | growth | period (yr) | R | ε | F1 (h→T) | F2 (T→h) |
|---|---|---|---|---|---|---|
| L_obs | −1.12 | 5.1 | −1.12 | 1.11 | 2.66 | 0.57 |
| L_hist | −0.70 | 3.7 | −1.11 | 0.30 | 4.12 | 0.73 |
| single members, median (5–95%) | −0.78 (−1.03, −0.61) | 3.7 (3.2, 4.6) | −1.26 (−1.73, −0.74) | 0.30 (0.06, 0.57) | 4.25 (3.45, 5.40) | 0.75 (0.54, 0.94) |

- **Obs outside the model spread:** the observed growth, period, ε and F1 lie outside all 25 single-member
  fits. The differences are not sampling noise of a 45-year record.
  - Over the pooled windows, L_hist changes little (period 3.4–3.8 yr).
- **Interpretation:** E3SM's ENSO is less damped and faster.
  - The recharge damping ε is about a quarter of the observed one.
  - h drives Niño3.4 about 1.5 times as strongly (F1), consistent with the SST–thermocline link in
    "Large-ensemble feedbacks" (3.28 vs 2.12 °C/°C).
  - R, the net damping of T, matches the observed value. In the model, the weaker wind coupling (positive
    feedback) and the weaker heat-flux damping found earlier offset each other.
- **Seasonal timing:** L_obs is least damped in May–June and most damped in January–February. L_hist is
  least damped in July and December–January and most damped in March–April.
- **Simulations:** 100 copies × 45 years each.
  - L_hist reproduces the LE Niño3.4 sd (1.46 vs 1.35 °C) and the lag-12 autocorrelation (−0.29 vs −0.32).
  - It does not reproduce the sign of the LE skewness (+0.45 vs −0.08); XRO's T² and T·h terms do not
    capture E3SM's strong La Niñas.
  - L_obs underestimates the observed sd (0.74 vs 0.88 °C), as `enso/06` found.
- **Skill (Niño3.4 ACC at leads 6 / 12):**
  - L_hist on held-out LE members (refitted without the verified member): 0.81 / 0.55.
  - L_obs on LE members: 0.75 / 0.48.
  - L_hist on observations (1995–2025 starts): 0.80 / 0.50, compared with L_obs in-sample at 0.80 / 0.55
    and L_obs rolling out-of-sample at 0.72 / 0.45.
  - L_hist is out-of-sample for the observations, since no observation enters its fit. Its targets are
    anomalies with the 1981–2025 trend removed, while the rolling forecasts carry their training trend and
    are verified on raw anomalies, so the two comparisons differ slightly in target.
- **Outputs:** `/global/cfs/cdirs/e3sm/www/zhan391/E3SMv3_S2D/enso_study/data/xro_le_raw`, `/global/cfs/cdirs/e3sm/www/zhan391/E3SMv3_S2D/enso_study/data/xro_le`; notebook `jupyter/enso_study/07_xro_le.ipynb`.
- **Next (planned):** L_hc, XRO trained on the hindcasts (Dec 2 design).

## Observations (coverage audit, `scripts/enso_study/audit_observations.py`)

All products cover the 486 required months, except ERA5 monthly as described above.

| Field | Product | Months on disk | Units | Calendar |
|---|---|---|---|---|
| SST | HadISST 1.1 | 1870-01 – 2026-09 | K | gregorian |
| PRECT | GPCP v2.3 | 1979-01 – 2026-10 | mm/day | standard |
| OHC700 | EN4.2.2 | 1979-01 – 2026-09 | J m-2 | proleptic_gregorian |
| TAUX/TAUY | ERA5 monthly (+6-hourly) | 1979-02 – 2019-01 (+ 6-hourly to 2026-06) | N m-2 | gregorian |

## Open items before production

1. ~~Confirm the NOAA region state lists~~: confirmed 2026-12-08.
2. Hindcast forcing of undocumented starts; the 2014 SSP245 inconsistency (§5).
3. The absolute value of model lead-0 OHC700 is offset from the restart-derived IC by an amount
   equivalent to about 5 K; the strategy difference is consistent. Likely a °C/K reference in the
   OHC700 post-processing. To be checked before OHC700 is used in absolute terms.
4. ~~LE OHC700 gaps~~: 0171, 0181 and 0271 were regenerated by `data_process/mpas_ts_nersc`
   (0181 finished 2026-12-10), and the feedback analysis now uses all 25 members. Still open: the LE
   OHC700 level is about 273 K above EN4, an inferred 0 K reference, possibly related to item 3.
5. The ERA5 monthly vs 6-hourly difference over land (§6). It does not affect the
   equatorial-ocean stress used here.
6. ~~Superseded raw archive~~: regenerated on 2026-12-08 with the fractional weights. All 156 starts,
   4,877 files, 169 checks, 0 failed, no missing values; Niño-3.4 identical to the ESP-Lab caches.
