# ENSO preconditioning study: decision log

Scope: the E3SMv3 S2D hindcasts with two initialization strategies, **FOSIR** (case tag
`JRA55_FOSIRL`) and **Reanalysis** (case tag `BruteForce`): May and November starts, 1980–2018,
10 members (EN00–EN09), 24 monthly leads. The study also uses the free-running E3SMv3 LR large
ensemble (LE). 4DEnVar is out of scope. Lead 0 is the start month.

The configuration lives in `configs/`, the library code in `util/enso_study.py` and
`util/enso_cv.py`, and the drivers in `scripts/`. Data roots are always command-line
arguments.

Output root (investigator, 2026-12-08): `/global/cfs/cdirs/e3sm/www/zhan391/E3SMv3_S2D/enso_study`, web-readable.
- `data/`: diagnostic data, one folder per driver (`--output-dir /global/cfs/cdirs/e3sm/www/zhan391/E3SMv3_S2D/enso_study/data/<folder>`).
- `figure/<step>/`: figures.
- Executed notebook copies are not kept here: the notebooks are `jupyter/enso_study/`, and executed
  copies go to `/pscratch/sd/z/zhan391/temp_run/run_logs/enso_study_notebooks/<step>/`.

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
- **Checks** (`scripts/build_region_masks.py` → `us_region_checks.csv`, all PASS):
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
    `scripts/make_cv_folds.py`.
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

## Skill (implemented 2026-12-08, `scripts/cv_skill.py`)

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
  about 10% of the intervals should exclude zero by chance alone. A moving-block bootstrap was added on 2026-12-11 (next section).
- **Check**: an independent recomputation from the raw files and the membership CSV (Reanalysis,
  Nov 1997, lead 6) matches the driver to 1e-15.
- **Outputs**: `/global/cfs/cdirs/e3sm/www/zhan391/E3SMv3_S2D/enso_study/data/cv_skill`. The folds and the
  observation audit are archived beside them in `cv/` and `obs_audit/`.

## Benchmarks, probabilistic scores and sensitivity (2026-12-11, `scripts/cv_skill.py`)

Added to close the gaps of the methods text (approved by the investigator on 2026-12-11). The earlier
outputs are reproduced exactly; new results are written beside them.

- **Targets:** Niño-3.4 at lead months 0–23, and the first-season means of lead months 1–3 and 7–9
  (May starts: JJA, DJF; Nov starts: DJF, JJA). A seasonal CV anomaly equals the mean of the monthly ones.
- **Observed predictors**, the month before the start (`obs_reference.nc`, no missing values):
  S₀ = HadISST Niño-3.4; H₀ = EN4.2.2 OHC700 / (1026 × 3996 × 700 m) over EqPac_h (5°S–5°N, 120°E–80°W).
- **Forecasters**, all on the same folds and verified against the same observed CV anomalies (checked):
  - FOSIR, Reanalysis: the hindcast CV anomalies.
  - climatology: the training starts' observed target anomalies, as an ensemble (35–37 values).
  - persistence: the S₀ anomaly, unscaled; Gaussian, σ = RMS of its training errors.
  - M_S (damped persistence) and M_SH: least squares of the target anomaly on the S₀ (and H₀) anomalies
    of the training starts (`enso_cv.cv_regression`); Gaussian with the predictive standard deviation
    s·√(1 + 1/n + x₀ᵀ(XᵀX)⁻¹x₀), dof n − p − 1. The anomalies have zero training mean, so this is the fit
    with intercept.
- **Scores:** acc (uncentred); rmse; msss = 1 − MSE / mean(o²), o the CV anomaly, i.e. against each
  target's own training climatology; bias (mean CV error, near 0 by construction) and bias_raw (raw
  ensemble mean − raw observation, the drift); spread (RMS of the member sd or Gaussian sd);
  spread_ratio = √((M+1)/M) · spread / rmse (M = 10; 1 for Gaussian forecasts); crps (fair CRPS, Ferro
  2014, for ensembles; closed form for Gaussians); crpss = 1 − CRPS / CRPS(climatology).
  ΔCRPS = CRPS(M_S) − CRPS(M_SH), > 0 when H₀ adds information.
- **Uncertainty:** the 2000 iid draws as before (seed 0), and a moving-block bootstrap of 3 consecutive
  start years (Künsch 1989; not wrapped; `_block` columns). The same draws are used for every forecaster,
  so all differences are paired. A start year carries both its start months.
- **Detrended sensitivity** (`--detrend-sensitivity`, `*_detrended` files): every climatology (model,
  observed, predictors, the training values behind the tercile thresholds) is the least-squares line in
  start year through the training starts, evaluated at the held-out year (`enso_cv.fold_level`).
- **Tests:** `tests/test_enso_cv.py` (fair CRPS known values, unbiasedness and Gaussian limit; block
  indices; trend removal exact and training-only; regression recovery and no leakage; the iid draws are
  the old ones). 52 pass.

Results (primary folds; seasonal targets; 5–95% iid, block in brackets):

| | May→JJA (1–3) | May→DJF (7–9) | Nov→DJF (1–3) | Nov→JJA (7–9) |
|---|---|---|---|---|
| CRPSS FOSIR / Reanalysis | −0.05 / 0.28 | 0.37 / 0.15 | 0.54 / 0.61 | −0.11 / −0.18 |
| CRPSS persistence / M_S / M_SH | −0.06 / 0.07 / 0.26 | −0.04 / 0.01 / 0.16 | 0.67 / 0.66 / 0.65 | −0.86 / −0.02 / 0.07 |
| MSSS FOSIR / Reanalysis | −0.01 / 0.57 | 0.56 / 0.34 | 0.80 / 0.88 | −0.27 / −0.37 |
| spread ratio FOSIR / Reanalysis | 0.61 / 0.61 | 0.94 / 0.59 | 0.65 / 0.49 | 1.20 / 0.79 |
| raw drift FOSIR / Reanalysis (°C) | −1.51 / −0.66 | −2.97 / −0.24 | −0.96 / −0.39 | −2.49 / −0.40 |
| ΔCRPS M_S − M_SH | +0.066 (0.006, 0.125) [0.020, 0.132] | +0.091 (−0.000, 0.183) [0.008, 0.194] | −0.009 | +0.032 (−0.011, 0.078) |
| CRPS FOSIR − Reanalysis | +0.113 (0.041, 0.191) | −0.136 (−0.239, −0.034) | +0.043 | −0.025 |
| same, detrended | +0.123 (0.046, 0.204) | −0.021 (−0.130, 0.089) | +0.096 | −0.011 |

- **H₀ adds information for May starts** (ΔCRPS > 0 at both windows, block intervals excluding 0), not
  clearly for Nov starts. Nov→DJF at lead 1–3 is dominated by S₀: persistence is as good as the hindcasts.
- **FOSIR's May→DJF advantage over Reanalysis depends on the trend.** With the training-fold trend
  removed, Reanalysis MSSS rises from 0.34 to 0.61 and the CRPS difference falls from −0.14 to −0.02.
  This suggests a trend in Reanalysis' long-lead May errors that a training-mean climatology keeps
  (cause not tested).
- **FOSIR May→JJA:** ACC 0.85 but MSSS ≈ 0 and CRPSS < 0: an amplitude and calibration error
  (spread ratio 0.61, the ensembles are overconfident), not a phase error.
- Nov→JJA at lead 7–9: every forecaster except M_SH (CRPSS 0.07) scores below climatology.
- Block intervals are about as wide as the iid ones here; they are reported, not assumed wider.
- **Outputs** (`data/cv_skill`): `skill_nino34_full_<scheme>[_detrended].csv`,
  `skill_nino34_diff_<scheme>[_detrended].csv`, `cv_benchmarks_<scheme>[_detrended].nc`,
  `cv_nino34|cv_precip|skill_precip_<scheme>_detrended.*`; the `_block` columns in the existing skill CSVs.

### First-winter precipitation against the S₀ and S₀ + H₀ regressions (2026-12-14)

- Same forecasters without persistence: M_S and M_SH regress the observed regional DJF precipitation
  total on S₀ (and H₀) over the training starts (`cv_regression`). Their Gaussian predictive distribution
  gives tercile probabilities against the fold's observed tercile bounds (as anomalies), so their RPSS uses
  the same categories and reference as the hindcasts. The hindcast RPSS reproduces `skill_precip_*` to 1e-16.
- Outputs: `skill_precip_full_<scheme>[_detrended].csv` (+ rps, rpss), `skill_precip_diff_*`,
  `cv_benchmarks_precip_*.nc`; notebook `jupyter/enso_precip/01_us_precipitation.ipynb` §4 (formerly 02 §7), figure `27_precip_benchmarks`.
- Results (primary; block intervals):
  - **H₀ does not improve the precipitation regressions.** ΔCRPS = CRPS(M_S) − CRPS(M_SH) is < 0 (H₀
    hurts) with the interval excluding 0 in 4 of 10 regions for May starts and 8 of 10 for Nov starts;
    > 0 only for the Southeast, May starts (+4.5 mm, 0.06–9.3). The extra coefficient costs more than H₀
    adds. The detrended run agrees.
  - M_SH is worse than climatology (CRPS interval > 0) in 9 of 20 region × start-month cases.
  - Against M_SH (CRPS, interval excluding 0): FOSIR is better in 6 of 20 cases and never worse;
    Reanalysis is better in 2 and worse in 1.
  - Statistical and dynamical forecasts both have skill mainly in the Southeast and over CONUS
    (RPSS 0.12–0.28).

## Why the FOSIR vs Reanalysis comparison depends on the trend (2026-12-14, `scripts/error_shift.py`)

Raw ensemble-mean Niño-3.4 error by start year, with the observed target anomaly as covariate; linear trend
vs a step at 1999 vs the best step year (1985–2013). Correlated years and the searched break make the t
values and AIC indicative only. Outputs: `data/error_shift` (`error_shift.csv`, `ic_shift.csv`, report).

- **The time dependence is a shift near 1999–2000, mainly in Reanalysis.** For Reanalysis, a step fits better
  than a linear trend at every target with a time signal, and the best break year is 1999 or 2000 each time
  (May→DJF: +1.09 K, t = 5.6; Nov→DJF: +0.49 K, t = 5.7). FOSIR's time dependence is weaker, with no
  consistent break year.
- **Two components:**
  - Reanalysis-only: +0.15 K at lead 0, growing to +0.6 K by lead 3 (Nov) or 5 (May) and +0.9 to +1.2 K at
    May leads 7–9. FOSIR shows no shift before lead 7 for May starts.
  - Common to both: about +0.75 to +0.9 K at leads 12–23 for both strategies. It does not come from the
    ocean initialization (forcing, model or the observed record; not separated here).
- At May→DJF (leads 7–9) the shift is 1.09 K for Reanalysis against 0.46 K for FOSIR. A climatology over all
  training years leaves Reanalysis errors of opposite sign before and after 1999, which the training-fold
  trend partly absorbs: this is why the FOSIR advantage disappears in the detrended run.
- **Initial state:** the 0–700 m mean temperature shifts against EN4 by at most 0.22 °C. Both strategies
  are about 0.14 °C colder than EN4 in the west after 1999, possibly a change in EN4 itself (Argo era); the
  Reanalysis-only part is in the east for Nov starts (Reanalysis − EN4 +0.22 °C; Reanalysis − FOSIR +0.3 °C
  at 0–300 m), and is small or absent for May starts. The cause is therefore not total heat content; it is consistent with the 1998–99 CFSR ocean discontinuity reported for
  CFSR/CFSv2 (literature not checked here). Confirming it needs the vertical temperature profile (e.g.,
  thermocline depth) of the restarts, which the raw archive does not hold.
  *Update 2026-12-17:* tested with the restart D20 and the literature checked; see "The 1999 regime:
  initial-condition part vs model part" below.
- **Workflow consequence:** skill comparisons over 1980–2018 that involve Reanalysis are also shown with a
  split climatology (next subsection).

### Split-climatology sensitivity (2026-12-14, `cv_skill.py --split-sensitivity 1999`)

- Every climatology (model, observed, predictors, the tercile training values) is the mean of the fold's
  training starts on the same side of 1999 as the held-out year (`enso_cv.fold_level(split=1999)`); each
  training start's anomaly is taken from its own regime's mean. About 16–18 training starts per regime.
  Both strategies get the same treatment. Outputs: `*_split1999` in `data/cv_skill`; figure 25 (orange).
- Caveat: the break year was chosen after seeing these errors (`error_shift.py`), with the reported
  CFSR 1998–99 change as prior motivation; and a regime climatology from half the training starts is noisier.
- Results (primary folds, seasonal Niño-3.4; CRPS FOSIR − Reanalysis, block 5–95%):

| | base | detrended | split 1999 |
|---|---|---|---|
| May→JJA (1–3) | +0.113 [+0.024, +0.177] | +0.123 [+0.041, +0.197] | +0.141 [+0.063, +0.209] |
| May→DJF (7–9) | −0.136 [−0.262, −0.052] | −0.021 [−0.102, +0.064] | +0.024 [−0.048, +0.098] |
| Nov→DJF (1–3) | +0.043 [−0.027, +0.147] | +0.096 [+0.034, +0.210] | +0.121 [+0.071, +0.218] |
| Nov→JJA (7–9) | −0.025 [−0.136, +0.047] | −0.011 [−0.103, +0.070] | −0.007 [−0.093, +0.068] |

  - With the Reanalysis shift accounted for, Reanalysis is as good as or better than FOSIR for every
    first-season Niño-3.4 target; FOSIR's May→DJF advantage in the base run comes from the shift.
    Reanalysis May→DJF CRPSS 0.15 → 0.44, MSSS 0.34 → 0.66.
  - ΔCRPS (M_S − M_SH) is robust: +0.056 and +0.098 for May starts (block intervals exclude 0), near 0 for
    Nov starts, in all three variants.
  - DJF precipitation RPSS (FOSIR − Reanalysis): 1 of 20 cases favours FOSIR and 2 favour Reanalysis
    (block intervals); no consistent change.

## Initial ocean state and Niño-3.4 drift (2026-12-08, `scripts/ic_preconditioning.py`)

- **What differs between the strategies**: only the ocean (MPAS-O) restart. The MPAS-SI restarts are identical in
  every numeric variable (1985-05, 1997-11, 2015-05; headers differ), confirmed by the investigator on
  2026-12-16 (framework.md §13). Earlier text here said "ocean and sea-ice".
  - The atmosphere `eam.i` files (all 130 variables), land, river and coupler restarts are
    bit-identical in their data. Checked for the 1985-05, 1997-11 and 2015-05 starts; only the NCO
    history attributes differ.
  - So every FOSIR − Reanalysis difference is caused by the ocean initial state.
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
  is `jupyter/enso_study/40_memory_evolution.ipynb` §1–2 and `30_subsurface_information.ipynb` §2 (formerly 03).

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
  notebook is `jupyter/enso_study/40_memory_evolution.ipynb` §3–5 (formerly 04).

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
  is `jupyter/enso_study/10_enso_dynamics.ipynb` §1–3 (formerly 05; the teleconnection section is in `jupyter/enso_precip/`).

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
  `jupyter/enso_study/10_enso_dynamics.ipynb` §4 (formerly 06).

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
- **Outputs:** `/global/cfs/cdirs/e3sm/www/zhan391/E3SMv3_S2D/enso_study/data/xro_le_raw`, `/global/cfs/cdirs/e3sm/www/zhan391/E3SMv3_S2D/enso_study/data/xro_le`; notebook `jupyter/enso_xro/01_xro_le.ipynb` (formerly enso_study/07).
- **Next:** L_hc, XRO trained on the hindcasts (next section).

## XRO trained on the hindcasts (2026-12-11, `extract_xro_hc.py`, `xro_hc.py`)

L_hc is the second operator of the Dec 2 design, approved by the investigator on 2026-12-11. It uses
the same XRO setup as L_obs and L_hist, fitted to the hindcast members.

Method:
- **Starts:** FOSIR and Reanalysis May and Nov 1980–2018. Also the Reanalysis (BruteForce) Feb and Aug
  starts on disk (16 years each, 1980–2015), used for XRO only.
- **State:** the `xro_case` boxes from TS over ocean cells and OHC700 (GJ m⁻²). 1,880 member runs, no
  missing values.
- **Anomalies:** for each strategy, start month, lead and variable, the `XRO_SETUP` polynomial in target
  time (linear for SST, quadratic for h) is removed across start years and members. This removes the drift
  and the forced trend together, in-sample.
  - FOSIR's raw Niño3.4 reaches 19 °C at May-start leads 3–9, its cold drift; the anomalies remove this.
- **Fitting:** each member's 24 leads sit on a 36-month grid starting in January of the start year, and
  the blocks are fitted with `xro_le.pooled_fit`.
  - Lead windows: all (0–23), early (0–5), late (6–23).
  - Calendar coverage is checked before each fit. The early window cannot be fitted from May+Nov starts
    (no tendencies in April or October) or from any single start month; it needs all four Reanalysis
    start months.

Results (annual mean; L_obs growth −1.12, period 5.1; L_hist −0.70, 3.7):

| L_hc | growth | period (yr) | R | ε |
|---|---|---|---|---|
| Reanalysis May+Nov, all leads | −0.66 | 3.6 | −1.13 | 0.19 |
| Reanalysis 4 start months, early 0–5 | −0.68 | 3.2 | −1.43 | −0.07 |
| Reanalysis 4 start months, late 6–23 | −0.71 | 3.7 | −1.05 | 0.38 |
| FOSIR May+Nov, all leads | −1.03 | 4.3 | −2.06 | 0.00 |
| FOSIR May+Nov, late 6–23 | −1.21 | 5.4 | −2.29 | 0.14 |

- **Reanalysis:** the hindcast anomalies follow E3SM's free-running dynamics (L_hist) from the first
  months. There is no stage of observation-like dynamics. Leads 0–5 differ only modestly: shorter period,
  ε near 0, stronger R.
- **FOSIR:** its anomalies have twice the damping of SST (R −2.1 to −2.4) and a longer period, closer to
  the observed growth and period, but for a different reason: ε ≈ 0 and F1 is large. One possibility is
  that FOSIR's large drift depends on the start state, so the per-lead drift removal leaves a decaying
  signal that the fit reads as damping. This is not tested.
- **Emulation:** XRO is started from each member's lead-0 state and verified against the same member.
  - Niño3.4 ACC at lead 6: 0.7–0.8 for May starts and 0.3–0.5 for Nov starts, with all operators.
  - L_hc refitted without the verified start year does not emulate the hindcasts better than L_hist or
    L_obs.
  - The May+Nov fit is worst for Nov starts at leads 9–12 (ACC about 0). A fit on the same start month
    only recovers part of this (lead 12: 0.27, against L_hist 0.27; lead 9: 0.09, against 0.35).
  - Members of a start share their start state, so the effective sample is about 39 years (uncertainty
    about ±0.15). The emulation test is inconclusive; the parameter comparison is the robust result.
- **Outputs:** `/global/cfs/cdirs/e3sm/www/zhan391/E3SMv3_S2D/enso_study/data/xro_hc_raw`, `/global/cfs/cdirs/e3sm/www/zhan391/E3SMv3_S2D/enso_study/data/xro_hc`; notebook `jupyter/enso_xro/02_xro_hc.ipynb` (formerly enso_study/08).

## Inventory and comparability (2026-12-16, `audit_inventory.py`; notebook `00_inventory_comparability`)

Framework steps 1–2 (`framework.md` §12). Outputs: `data/inventory/` (`hindcast_files.csv`, `realtime_files.csv`,
`ocean_history.csv`, `case_provenance.csv`, `namelist_varying.csv`, `start_summary.csv`, `inventory_report.md`).

- **Hindcasts complete.** 188 starts (FOSIR May/Nov 1980–2018; Reanalysis May/Nov 1980–2018 and Feb/Aug in the 16
  selected years) × 10 members × 7 fields (TS, TAUX, TAUY, OHC700, MPAS top-level SST, MLD, SSH): 13,160 files, all
  24 records, months from file metadata running from the start month, noleap. Native monthly MPAS-O history
  (3-D temperature, currents, regional layer budgets) complete for all 1,880 member runs (24 files each, ~0.84 GiB
  per file, ~37 TiB in all). The remapped `activeTracers_temperature` file is the top level only.
- **Real time complete.** CLIM, OBS, NSIDC × 2015 and 2026 × Feb/May/Aug/Nov × 10 members: 24 months, 36 for
  Nov 2026.
- **Initial states.** Non-ocean restarts identical at the compared dates (1985-05, 1997-11, 2015-05), sea ice
  included; shared by construction (investigator). Members EN01–EN09 differ from EN00 only in T (1997-11 EN03: RMS
  0.10 K, max 0.51 K). The full 156-date comparison (`audit_restarts.py`, `run_audit_restarts.sbatch`) was started
  and cancelled as unnecessary (investigator, 2026-12-16); no output.
- **Configuration (investigator, 2026-12-16).** The two systems differ only in the ocean initial conditions; model
  and configuration are exactly the same; history-output setups differ somewhat; forcing after 2014 is SSP2-4.5 as in
  the LE. Case directories survive for 750/1,100 Reanalysis and 10/780 FOSIR member runs; their resolved namelists
  differ only in history output, PE layout, restart bookkeeping, post-2014 forcing files and the first-month ocean
  time step. That time step varied in the test phase and is ignored. Code: maint-3.0 builds differing in build/link
  and diagnostic changes only (`configs/forcing.yaml`).
- **Real-time ensemble construction differs from the hindcasts**: DART 20-member subset applied to the ERA5 state
  (`ensemble_init/RTENSO2026/README.md`), CFSR ocean shared by the three configurations, SSP2-4.5 forcing.

## Event catalogue (2026-12-17, `scripts/enso_catalogue.py`, `configs/catalogue.yaml`; notebook `01_event_catalogue`)

Framework step 3 (§6). Definitions fixed before any forecast is scored. Outputs: `data/catalogue/`
(`index_monthly.csv`, `episodes_*.csv`, `events_*.csv`, `starts_*.csv`, `qc_checks.csv`, `catalogue_report.md`).

- **Index.** HadISST 1.1 Niño-3.4 box mean, 1950-01 to 2026-09. Primary: anomaly from the fixed 1981–2010
  climatology. Sensitivity: relative index (minus the 20°S–20°N mean, rescaled to the 1981–2010 sd). QC: box
  complete, no missing months, matches `extract_raw` obs_reference to 6e-6 °C (float32).
- **Phase and episodes.** Centred 3-month means; El Niño ≥ +0.5, La Niña ≤ −0.5; an episode needs ≥ 5 consecutive
  seasons; same-sign episodes separated by ≤ 2 seasons merge into one multi-year event (≥ 2 winters).
- **Phase at issuance.** The season centred two months before the start (latest season observed at issue).
  **Established** = that season plus the one before it in the same phase (N = 1; investigator 2026-12-17, chosen over
  N = 3, which kept only 8 of 22 Nov starts in phase).
- **Sustained termination.** First forecast season (leads 1–22) that starts 3 consecutive seasons with
  sign × value < 0.5; censored if none fits in the window.
- **DJF categories.** ±0.5 on observed anomalies in the catalogue (descriptive). In the skill notebooks the
  categories use cross-validated anomalies and the transition climatology is fitted within the folds.
- **Result (fixed index).** 21 El Niño and 19 La Niña episodes, 37 events (8 multi-year); 23 episodes in 20 events
  overlap the verification window. Established starts: Feb 11, May 19, Aug 7, Nov 14. The relative index adds La Niña
  2016/17, 2024/25, 2025/26 and El Niño 1953, 1979/80, 1993, and drops El Niño 2004/05, 2006/07, 2018/19 and
  La Niña 1964/65. In the 16-year sample, phase at issuance is roughly balanced (May 5 El Niño / 3 La Niña, Nov 6/6).

## Sampling: 16 selected years vs 39 (2026-12-17, `scripts/sampling.py`; notebook `02_sampling`)

Framework step 4 (Experiment D). Each statistic of the 16 Feb/Aug years is ranked among 5,000 random 16-year subsets
of 1980–2018 (`util/enso_sampling.py`). Outputs: `data/sampling/`. The catalogue gained set `observed` (Feb/May/Aug/Nov
of every year 1980–2018) as the reference.

- **Selection rationale (investigator, 2026-12-17).** A 5-year grid (1980, …, 2015) plus eight ENSO event years
  (1982, 1987, 1988, 1991, 1997, 1998, 2007, 2009). 10 years before 2000, 6 from 2000.
- **State.** Strong ENSO over-sampled at Aug/Nov issuance (Nov S₀ sd 1.19 vs 0.85 °C, rank 1.00; Aug 0.76 vs 0.58;
  Nov established 10/16 vs 36 %); Feb favours decaying El Niño (9/16 vs 33 %). May and H₀ representative (May H₀ sd
  rank 0.96). Observed outcomes (DJF categories, reversals, termination lead) inside the random range. 17 of 20
  events in the window sampled (misses: El Niño 2004/05, 2018/19, La Niña 2020/21), all five multi-year events.
- **Skill.** Leads 1–12: 16-year ACC/CRPS of both systems inside the random range; Reanalysis − FOSIR matches the
  39 years (May ΔACC −0.07 vs −0.05, Nov −0.08 vs −0.08; also with split-1999 anomalies). Nov leads 20–22: ΔACC
  −0.54 to −0.66 on the 16 years vs −0.06 to −0.17, at or beyond the random 5 % bound (El Niño → La Niña years
  1982, 1987, 1997, 2009).
- **Consequence.** Experiment C results are conditional on an event-rich sample; the first-year system contrast
  transfers, the second-year Nov contrast does not.

## Frozen definitions and four-season folds (2026-12-17, `configs/definitions.yaml`, `make_cv_folds.py`; notebook `03_definitions_folds`)

Framework step 5, approved by the investigator before the new skill analyses (notebooks 20, 21, 30).

- **Folds.** `cv_fourseason_membership.csv`: Reanalysis Feb/May/Aug/Nov in the 16 selected years (64 cases), the
  `primary` rules (radius 1, target-overlap purge over leads 0–23), 13–15 training starts per fold and start month;
  sha256 `d67d9b9f…`. Training pools hold only these 64 cases, so all four start months share training years; May/Nov
  with the 39-year climatology is a sensitivity. The 39-year `primary`/`loyo` tables are unchanged.
- **Targets.** Monthly Niño-3.4 leads 0–23; equal-lead 3-month means (1–3 … 19–21); common targets DJF1 (Feb 10–12,
  May 7–9, Aug 4–6, Nov 1–3) and DJF2 (May 19–21, Aug 16–18, Nov 13–15; none for Feb). Categories ±0.5 °C on CV
  anomalies, member fractions (quantile-matched thresholds: sensitivity). Termination: catalogue rule per member,
  primary lead 12, observed recomputed on CV anomalies. Phase at issuance for stratification: observed CV anomaly.
- **Predictors.** S₀ (HadISST Niño-3.4, month before); H₀ (EN4 OHC700 EqPac_h / ρc_p700, month before, training
  anomaly), identical to the predictor in `cv_skill.py` (checked: max difference 0); H0_system from the restart; D20
  (EqPac_W, EN4 3-D and native model history) as sensitivity. M_S, M_SH Gaussian.
- **Benchmarks and scores.** Climatology, persistence, M_S (damped persistence), M_SH, transition climatology (add-one
  smoothing). ACC, RMSE, bias, amplitude ratio, spread ratio, fair CRPS, fair RPS, Brier; reliability exploratory.
  Paired 3-year block bootstrap (2,000); removal of 1982, 1997, 2015 starts; independent-event counts.
- **Primary comparisons.** P1 Reanalysis − FOSIR fair CRPS (1–3, 4–6, 7–9, 10–12, DJF1); P2 category RPSS against
  the transition climatology (DJF1, DJF2); P3 termination Brier by lead 12 (established starts); P4 four-season
  Reanalysis CRPS/RPSS (DJF1, 1–3, 4–6, 7–9); P5 ΔCRPS(M_S − M_SH) with observed H₀ and each system's H0_system.
  Everything else is exploratory.
- **Readiness.** P1–P3 and P5 from data on disk; P4 needs Feb/Aug Niño-3.4 extraction (notebook 21); D20 needs
  extraction (notebook 30).

## Benchmark-relative skill, frozen comparisons P1–P4 (2026-12-17, `skill_tasks.py`, `extract_fourseason.py`; notebooks `20_skill_method`, `21_skill_season`)

Framework step 6 with `configs/definitions.yaml`. Outputs `data/skill_tasks/{may_nov,four_season}/`,
`data/raw_fourseason/` (Feb/Aug extraction; May/Nov re-read identical to `raw/`). Observation-based benchmarks are
refitted in each fold, including the anomalies of their training starts, so they never see the evaluated year. Code:
`util/enso_skill.py` (categories, transition climatology, fair RPS/Brier, termination lead), tests in
`tests/test_enso_skill.py`. Values: Reanalysis − FOSIR, 5–95 % block bootstrap.

- **P1 (CRPS).** Reanalysis better only at May leads 1–3 (−0.11 °C [−0.18, −0.02]); FOSIR better at May 7–9/DJF1
  (+0.14 [+0.05, +0.26]), May 10–12 (+0.11) and Nov 10–12 (+0.14 [+0.06, +0.25]). Signs unchanged without 1982, 1997
  or 2015.
- **P2 (RPS).** FOSIR better for DJF1 (May +0.09, Nov +0.06; lower bounds 0.00) and Nov DJF2 (+0.18 [+0.09, +0.26]).
  Reanalysis is worse than the transition climatology for Nov DJF2.
- **P3 (termination by lead 12).** May: equal (Brier 0.026, 18/21 end). Nov: FOSIR 0.09, Reanalysis 0.21 (+0.12
  [+0.02, +0.25]; 12/15 end).
- **P4 (four-season, Reanalysis).** DJF1 best from Nov; May no worse than Aug (−0.03 [−0.16, +0.02]). DJF1 beats the
  transition climatology from every start month and the S₀ regression from Feb and May only. Aug starts carry an
  initialization shock: mean Niño-3.4 drift −1.42 °C at lead 1 (Feb −0.05, May −0.34, Nov −0.55), year-to-year sd
  0.69 °C; worse than the S₀ regression at leads 1–3 (ΔCRPS −0.21 [−0.31, −0.15]).
- **P5** values are in `may_nov/comparisons.csv` (May ΔCRPS reproduces 0.066/0.091; Nov ≈ 0); read in notebook 30.
- **Split-1999 sensitivity (`--split 1999`, `may_nov_split1999/`).** With climatologies fitted separately before
  and after 1999, most of the FOSIR advantage goes: May DJF1 CRPS −0.02 [−0.10, +0.05], May 10–12 −0.01, DJF1 category
  differences vanish, Nov termination +0.09 [−0.01, +0.21]. Reanalysis becomes better at Nov 1–3 (−0.12 [−0.22,
  −0.07]), Nov 4–6 (−0.05 [−0.11, −0.01]) and May termination (Brier −0.04 [−0.08, 0.00]). Robust under both: Reanalysis
  better in the first season; FOSIR better in the second year of Nov starts (10–12 +0.10 [+0.00, +0.21]; DJF2
  categories +0.15 [+0.05, +0.25]). P5 unchanged. Conclusion: the apparent overall FOSIR advantage is largely the
  Reanalysis mean-state change around 1999; report P1–P3 under both climatologies.

## Subsurface information, P5 and the D20 sensitivity (2026-12-17, `extract_d20.py`, `skill_tasks.py`; notebook `30_subsurface_information`)

Framework step 7. D20 from EN4.2.2 analyses (every month 1979-01 to 2026-09) and from the MPAS-O restart of every
start (188), `data/d20/`: box means and the 2°S–2°N longitude profile. Column D20 by linear interpolation at the
first downward crossing of 20 °C; **a surfaced isotherm counts as 0 m** (definition detail added 2026-12-17: leaving
those columns out made the eastern boxes too deep when the cold tongue reaches the surface; up to 120 EN4 columns a
month in 5°S–5°N, 120°E–80°W; EqPac_W, the predictor box, is not affected). Shallow coastal restart columns that
never cool below 20 °C (113–160 per start) are left out. The restart is read directly, so the native history is not
needed for the initial-state predictor. `skill_tasks.py` adds M_SD (S₀ + EN4 D20) and M_SDsys_<system> (S₀ + restart
D20) and comparison `P5-D20`.

- **P5 (H₀).** May: ΔCRPS +0.06 to +0.10 °C at every target (DJF1 +0.09 [+0.01, +0.19]); unchanged with the split-1999
  climatology and without 1982, 1997 or 2015. Nov: nil through leads 1–9, ≤ +0.05 at 10–12 (range includes 0).
- **System-specific H₀** is as informative as EN4's (May DJF1: Reanalysis +0.10, FOSIR +0.14 [+0.04, +0.27]).
- **D20** gives the same result (May +0.06 to +0.11; Nov nil).
- **Initial D20 vs EN4.** Correlation 0.89–0.97 for both. FOSIR western D20 20–27 m too shallow, sd 9.0 vs 12.7 m (May);
  Reanalysis within 2–7 m, observed variability; Reanalysis bias 4–7 m larger before 1999.
- **Dynamical vs S₀ + H₀ regression (split climatology).** Both hindcasts better for May DJF1 (+0.15, +0.18) and DJF2;
  from Nov, Reanalysis better in the first season (+0.05 [+0.03, +0.09]) and FOSIR in the second year (10–12 +0.09,
  DJF2 +0.13); neither at Nov 7–9.

## Ocean evolution during the forecasts (2026-12-17, `extract_ocean_evolution.py`, `evolution_tasks.py`; notebook `40_memory_evolution` §8–14)

Framework step 8. Native MPAS-O monthly history (`timeSeriesStatsMonthly`) of all 1,880 member runs (May/Nov × 39
years × 2 systems, Feb/Aug Reanalysis × 16 years; 10 members, 24 months): cells within 5° of the equator,
120°E–80°W, in 1° bins; temperature on the 35 levels above 500 m, D20 (same definition as step 7), zonal stress on the
ocean, 0–300/0–700 m mean temperature, top-level Niño-3.4. Slurm array (8 nodes, about 1 h 10 min), work files in
`run_logs`; `data/ocean_evolution/`. QC: 1,880/1,880 runs, 24 consecutive months each, top-level Niño-3.4 vs the
post-processed series r = 1.000; native stress vs EAM stress r = 0.99; lead-0 D20 vs the restart D20 r = 0.99.
Drift is ensemble mean − observed (EN4 D20, ERA5 stress, HadISST) averaged over all years: descriptive, not
cross-validated (`data/evolution/`). No monthly observed equatorial temperature section is used: temperature is
compared between the systems.

- **FOSIR's initial error is retained.** D20 −25/−23 m (W), −18/−20 m (h) at the start; 100–300 m temperature 3.7 °C
  below Reanalysis at lead 0, 2.6 °C at lead 11, 2.0 °C at lead 23.
- **Coupled amplification in FOSIR.** The eastern thermocline shoals 10–11 m more in two months (to −40 m); Niño-3.4
  −1.5 °C (May) / −0.8 °C (Nov) at lead 2, −3.5 °C at the worst lead; Niño-4 stress 0.02–0.03 N m⁻² too easterly.
  Reanalysis drift: within ±5 m, ±0.01 N m⁻², −1.2 °C at worst.
- **Initial D20 error → later SST error** once the before/after-1999 means are removed: r = 0.3–0.7 (FOSIR, h/E, leads
  7–12), 0.33–0.41 (FOSIR − Reanalysis, May, leads 4–12), 0.33–0.38 (Reanalysis Nov, W/h, leads 1–9). Without the
  regime adjustment the Reanalysis correlations are negative (an artifact of the shift).
- **August shock.** First-month central-Pacific stress too easterly, then the eastern thermocline shoals 30–40 m at
  leads 1–2 (EqPac_E lead-2 error: Aug −11, Nov −5, Feb −1, May +2 m) and Niño-3.4 reaches −1.3 °C at lead 2;
  consistent with an upwelling Kelvin wave; gone by lead 5.
- **Success vs failure (DJF1, terciles of |error|, 13 starts each).** No initial-state difference in the box errors.
  FOSIR May failures: westerly error over 160–220°E at lead 1, eastern D20 +4.0 m [0.3, 8.0] and Niño-3.4 +0.86 °C
  [0.48, 1.29] at lead 2. Reanalysis Nov failures: easterly error in the west-central Pacific from lead 4.
- **1999 shift.** Observed after 1999: western D20 8–10 m deeper, Niño-4 easterlies stronger. Both systems' later-lead
  errors shift alike (D20 W −4 to −15 m, τx +0.01 N m⁻², SST +0.35 to +1.1 °C at 10–12): the model does not follow
  the observed mean-state change. Reanalysis has an additional initial-state part (lead-0 D20 W −5.3/−7.2 m vs FOSIR
  −3.6/−1.2 m; Nov SST leads 1–3 +0.51 vs +0.19 °C).

## Real-time 2026 forecasts (2026-12-17, `extract_realtime.py`, `realtime_tasks.py`; notebook `50_realtime_2026`)

Framework step 9 (Results 5, §11). Built on the study's frozen definitions instead of `util/rtenso_case.py` (ESP-Lab
caches; its Feb/Aug drift used six years, not cross-validated: §13). Raw Niño-3.4 of all 240 real-time members
(CLIM, OBS, NSIDC × Feb/May/Aug/Nov × 2015/2026), the restart ocean state of each date, HadISST (to Sep 2026),
ERSSTv5 (to Oct 2026; added to `experiments.yaml` as a supplementary SST for months HadISST does not cover) and EN4
(to Sep 2026). `data/realtime_raw/`, `data/realtime/`.

- **Steps kept separate.**
  - Drift correction: Reanalysis model climatology of the start month and lead.
    - Variants: `all` (primary), `post1999`, `1981-2010`, `esplab6`.
    - Leads ≥ 24 reuse lead − 12 (exploratory).
    - 2015 uses reference years without 2014–2016.
  - Trend adjustment: the observed linear trend of the target window.
  - Calibration: a Gaussian regression on the Reanalysis ensemble mean. Uncalibrated probabilities are member
    fractions.
- **Pooling.** Equal weight per distinct member. Feb 2026 CLIM = OBS (bit-identical) is counted once (20 members).
- **Ocean ICs.** The 2015 real-time ocean IC is not bit-identical to the BruteForce 2015 restart. It is a constant
  +0.5 m D20 and +0.015 °C T700, negligible.
- **DJF 2026/27.** Strong El Niño from every start: corrected pooled +2.5/+3.4/+3.9/+3.7 °C (Feb/May/Aug/Nov),
  P(EN) = 1.0. Calibrated +2.2/+2.4/+3.4/+3.5 °C.
- **August early drift.** The 2026 August runs have almost no early drift (raw +0.1 °C at leads 0–2). The August
  hindcasts average −0.5, −1.4 and −1.3 °C, so the corrected forecast is 1.4 °C too warm in Sep–Oct 2026.
  - Investigator, 2026-12-17: perturbations are made the same way in all runs; the real-time land initialization
    differs.
  - Tests (`realtime_tasks.py`, notebook 50 §3):
    - The 2015 hindcast and 2015 real-time runs have the same early error in every start month, so the land
      initialization does not change the early drift, at least in 2015.
    - The shock is state dependent: −0.5 to −2.2 °C by year, weaker for warmer starts (r = 0.56, lead 1). It follows a
      first-month Niño-4 stress too easterly for the SST (coupled-balance test against the adjusted hindcast
      τx–SST relation), and that imbalance is absent in the 2026 August runs.
    - 16-year sampling error ≈ ±0.27 °C; for May/Nov the 16 selected years give the 39-year drift within 0.07 °C.
    - About 0.8 °C of the early gap stays unexplained; 2026 lies beyond the hindcast range.
  - At DJF1 (leads 4–6, hindcast drift −0.45 °C) the effect is small: Aug DJF1 +3.5 (no drift) / +3.9 (corrected) /
    +4.1 °C (`state` variant: per-lead drift regressed on S₀).
  - Correction: none changed. The `state` variant and the no-drift bound are reported as sensitivities.
- **Configurations.** No detectable effect: between/within variance ≤ 0.3.
- **DJF 2027/28.** Near neutral, little skill. With post-1999 climatology, La Niña is favoured (Nov P(LN) 0.70). In
  2015 all ensembles kept El Niño into the second winter (+0.9 to +2.4 vs −0.3 °C observed).

## Recharge–discharge evolution (2026-12-17, `recharge_tasks.py`; notebook `40_memory_evolution` §15–18)

- h = 0–700 m mean temperature anomaly in EqPac_h (EN4; LE feedback series; native MPAS-O for the hindcasts);
  T = Niño-3.4 (HadISST). Observations and the LE use the 1981–2010 monthly climatology; hindcasts use the
  lead-dependent ensemble mean over all starts, compared with observations at the same verification months and years.
- Recharge memory is not what limits skill: corr(h₀, T_k) in FOSIR, Reanalysis and the LE is at or above observed
  (May k=6: 0.80/0.73/0.73 vs 0.66; Nov k=3: 0.89/0.85/0.86 vs 0.73).
- Discharge is too strong (Nov corr(T₀, h₆) −0.56 to −0.69 vs −0.39; Aug corr(T₀, h₁₂) −0.87 vs −0.55).
- Recharge oscillator fit (Jin 1997, centred differences): a₁₂ (SST response to h) is 1.3–1.7× observed in every
  system and the LE; a₂₁ within 15 % (FOSIR May 30 % weaker); LE period 36 months (29–39) vs observed 45 (41–51).
  Same bias as LE finding B2.
- Event composites: the models leave events too fast and swing to the opposite phase (Nov El Niño reaches La Niña
  by lead 9; after Nov La Niña Reanalysis and the LE turn warm, the observations do not).
- ESP-Lab `ic_4DEnVarOcn_analysis_check` (different experiment) and `6a/6b` shock notebooks are covered by 40 §1,
  30 §4, 40 §8–11 and 50 §3; not ported.

## The 1999 regime: initial-condition part vs model part (2026-12-17, `regime_tasks.py`; notebook `40_memory_evolution` §19)

Outputs `data/regime/`. Study data only; the CFSR and JRA55-do stress that forced the two ocean states are not on disk.

- **The LE does not reproduce the observed change** (1999–2018 minus 1980–1998; 25 members, same forcing as the
  hindcasts). Niño-3.4 obs −0.20 °C vs LE +0.35 (members −0.01 to +0.78); western T0–700 +0.26 vs +0.02 (−0.17 to
  +0.15); W − E +0.33 vs −0.05 (−0.23 to +0.06); Niño-4 τx −0.99 vs +0.05 × 10⁻² N m⁻² (−0.28 to +0.45). Observed
  rank 0 or 1 for all but EqPac_h; 1980–2018 trends the same. The common later-lead shift is therefore the model's.
  Consistent with the large-ensemble/CMIP mismatch of the recent Walker strengthening (Wills et al. 2022, GRL;
  England et al. 2014, Nat. Clim. Change).
- **Neither initial state follows the observed western deepening fully.** EN4 western D20 +10.8/+9.5 m (May/Nov,
  break 1999); restart − EN4: Reanalysis −6.0/−7.4 m (t ≈ −7), FOSIR −4.3/−2.5 m. Part may be EN4 (Argo era).
- **The Reanalysis-only part is a flatter equatorial thermocline after 1999.** EN4 shows the tilt steepening (west
  +7 to +21 m, east of 140°W −2 to −8 m); Reanalysis misses the eastern shoaling (+7 to +16 m against EN4);
  Reanalysis − FOSIR: far west −8/−18 m, centre-east +7 to +12 m. 5°S–5°N box differences are only 1–5 m and break
  years scatter: moderate evidence.
- **Attribution.** Matches the CFSR ocean discontinuity: trades too strong before 1999, close to observations after
  ATOVS assimilation in late 1998, with a sudden eastern equatorial warm bias (Xue et al. 2011, Clim. Dyn.,
  doi:10.1007/s00382-010-0954-4); CFSv2 SST forecast bias changed around 1999 (Kumar et al. 2012, Mon. Wea. Rev.,
  doi:10.1175/MWR-D-11-00335.1). The Reanalysis-only error shift, which produced the apparent FOSIR advantage under
  a single climatology, is an initial-condition effect of the CFSR ocean analysis.
- **Consequences.** Keep reporting system comparisons under the single and the split-1999 climatology. The 2026
  real-time ocean is the present CFSR (post-1999 side): the post-1999 drift variant (notebook 50) is the consistent
  one.
- **Provenance (investigator, 2026-12-17).** Reanalysis ocean ICs are interpolated from the CFSR ocean analysis;
  FOSIRL is the ocean model forced by JRA55-do, without ocean data assimilation. Reanalysis therefore inherits both
  CFSR's wind change and any change in the assimilated subsurface data streams; FOSIR can only respond to its
  forcing winds and its own physics. Reanalysis − FOSIR isolates what the CFSR analysis adds. A direct check of the
  CFSR and JRA55-do stress is not possible here and is dropped.
- **Below the thermocline (§19b, `regime_tasks.py --obs-root`; first forecast month, 2°S–2°N, against EN4 3-D).**
  EN4 shows the regime in the upper ocean (west 50–250 m +0.8 to +1.5 °C, east 50–150 m −0.44 °C), ≤ 0.24 °C below
  250 m. At 250–480 m Reanalysis − FOSIR rises by +0.16 to +0.34 °C (t 2.7–6.4; Reanalysis warms against EN4, FOSIR
  cools), but gradually through the 1990s–2000s (best breaks 1990–2003), not as a 1998–99 step; near the surface the
  rise is closer to 1999. So the system difference has a trend-type part (including a FOSIRL deep cooling drift) as
  well as the upper-ocean CFSR change: keep both the split-1999 and the trend-adjusted sensitivities.

## ACC with a 1981–2010 vs split-1999 lead-time climatology (2026-12-17, `acc_climatology.py`; notebook `20_skill_method` §11)

Investigator request. Ensemble-mean Niño-3.4 ACC by lead and 3-month window; model and observed anomalies from the
same training start years at the same lead, scored year left out; 3-year block bootstrap (2,000). Outputs
`data/acc_climatology/`.

- A fixed period (1981–2010 or all years) gives the same ACC (centred correlation); only the split changes it.
- The split raises ACC most at leads 7–18: May 10–12 FOSIR 0.59 → 0.73, Reanalysis 0.54 → 0.75; Nov 16–18 0.50/0.48
  → 0.63; four-season Reanalysis Aug 7–9 0.73 → 0.91, Feb 13–15 0.64 → 0.87. Splitting the model climatology alone
  gives nearly the same (≤ 0.03): the gain is removal of the model's regime-dependent drift.
- Reanalysis − FOSIR: with 1981–2010, FOSIR leads at May 7–9 (−0.07) and Nov 4–6 (−0.12 [−0.21, −0.02]); with the
  split, +0.02 and −0.04 (ranges include 0). The FOSIR edge in the second year of Nov starts remains (10–15: −0.10 to
  −0.13; upper bounds ≈ 0), as in CRPS.
- Caveats: break chosen after seeing errors; post-1999 climatology uses later years (not available in real time);
  about 19 starts per regime (10/6 in the 16-year sample); the split removes any decadal signal from the score.

## Observations (coverage audit, `scripts/audit_observations.py`)

All products cover the 486 required months, except ERA5 monthly as described above.

| Field | Product | Months on disk | Units | Calendar |
|---|---|---|---|---|
| SST | HadISST 1.1 | 1870-01 – 2026-09 | K | gregorian |
| PRECT | GPCP v2.3 | 1979-01 – 2026-10 | mm/day | standard |
| OHC700 | EN4.2.2 | 1979-01 – 2026-09 | J m-2 | proleptic_gregorian |
| TAUX/TAUY | ERA5 monthly (+6-hourly) | 1979-02 – 2019-01 (+ 6-hourly to 2026-06) | N m-2 | gregorian |

## Open items before production

1. ~~Confirm the NOAA region state lists~~: confirmed 2026-12-08.
2. ~~Hindcast forcing of undocumented starts~~: resolved by the investigator's statement (2026-12-16, "Inventory and
   comparability"). The 2014 starts' SSP245 files remain as recorded in §5.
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
