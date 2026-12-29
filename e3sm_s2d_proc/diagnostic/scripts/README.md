# ENSO study: ocean memory, initialization and ENSO prediction skill

Design: `../docs/framework.md`. The sections below predate the 2026-12-16 redesign.

Study layer on top of the existing diagnostics. Scope: the FOSIR (`JRA55_FOSIRL`) and Reanalysis
(`BruteForce`) hindcasts, May and November starts 1980-2018, 10 members, 24 months; the v3 large
ensemble for free-running ENSO. No 4DEnVar sets.

| Piece | Path |
| --- | --- |
| Decision log (definitions, provenance, open items) | `../../docs/decisions.md` |
| Configuration (experiments, variables, regions, cv, forcing, raw, pilot, catalogue, definitions) | `../../configs/` |
| Library (readers, lead/valid-month bookkeeping, area means, U.S. region weights, IC heat content) | `../../util/enso_study.py` |
| Cross-validation folds, climatologies, terciles | `../../util/enso_cv.py` |
| Region weights and checks | `build_region_masks.py` |
| CV membership tables (39-year May/Nov; four-season 16-year sample) | `make_cv_folds.py` |
| Observation coverage/metadata audit | `audit_observations.py` |
| Forecast inventory, timestamps, case provenance, namelists (framework step 1-2) | `audit_inventory.py` |
| Observed event catalogue: Niño-3.4 phases, episodes, multi-year events, phase at issuance, sustained termination (framework step 3) | `enso_catalogue.py` |
| Sampling sensitivity: 16 selected years vs random 16-year subsets of 1980-2018, observed state/outcome and May/Nov skill (framework step 4) | `sampling.py` |
| Raw Nino3.4, restart state and observed predictors for the four-season sample (Reanalysis Feb/May/Aug/Nov, 16 years) | `extract_fourseason.py` |
| Benchmark-relative skill for the frozen targets and primary comparisons P1-P5 (framework step 6; `--sample may_nov` or `four_season`) | `skill_tasks.py` |
| 20 degC isotherm depth: EN4 by month and every start's restart (box means, equatorial profile) | `extract_d20.py` |
| Equatorial ocean evolution during the forecasts from native MPAS-O monthly history (T and D20 sections, zonal stress, heat content, Nino3.4 SST; per member, 24 months); batch array + `--combine` | `extract_ocean_evolution.py`, `run_extract_ocean_evolution.sbatch` |
| Ocean evolution diagnostics for notebook 40 §8–13: drift sections and boxes, early adjustment, initial-error link, success/failure composites, 1999 shift (framework step 8) | `evolution_tasks.py` |
| Recharge–discharge for notebook 40 §15–18: lag correlations h₀→T and T₀→h, recharge oscillator fit (obs bootstrap, LE members, hindcasts), event (h, T) trajectories | `recharge_tasks.py` |
| The 1999 regime for notebook 40 §19: LE members vs observed change across 1999, restart D20 shift against EN4 and between systems; with `--obs-root`, the equatorial temperature section below the thermocline | `regime_tasks.py` |
| Niño-3.4 ACC by lead with a 1981–2010 vs split-1999 lead-time climatology, model-only split, Reanalysis − FOSIR (notebook 20 §11) | `acc_climatology.py` |
| Raw Niño-3.4 of the real-time (RTENSO2026) members, restart ocean state per date, HadISST/ERSSTv5/EN4 to the latest month, Niño-4 stress of real-time and four-season hindcast members (framework step 9) | `extract_realtime.py` |
| 2026 forecasts: drift correction variants (incl. state-dependent drift), early-drift diagnostics, trend adjustment, calibration, pooled probabilities, hindcast evidence, analysed state, analogs (notebook 50) | `realtime_tasks.py` |
| Restart comparison of the two IC sets (not run; sampled dates suffice) | `audit_restarts.py`, `run_audit_restarts.sbatch` |
| Raw extraction (Nino3.4, first-winter precip, IC ocean state, observations) | `extract_raw.py` |
| Cross-validated anomalies, tercile probabilities, skill; benchmarks (persistence, S0 and S0+H0 regressions, climatology) for Niño-3.4 and DJF precipitation, fair CRPS, block bootstrap, detrended and split-climatology sensitivity | `cv_skill.py` |
| Hindcast Niño-3.4 error: trend or 1999 shift; initial-state shifts | `error_shift.py` |
| Initial ocean state vs drift/skill (EN4 reference) | `ic_preconditioning.py` |
| Hindcast TAUX/TAUY and ERA5 extraction | `extract_stress.py` |
| Wind stress drift, Bjerknes coupling, skill | `stress_analysis.py` |
| Free-running LE indices (Nino3.4, stress, DJF regional precip) | `extract_le.py` |
| LE vs observations vs hindcasts (ENSO statistics, coupling, teleconnections) | `le_comparison.py` |
| Observed teleconnection across precipitation products | `precip/obs_teleconnection_check.py` (outside the framework) |
| Precipitation skill split: ENSO forecast vs teleconnection | `precip/precip_error_decomposition.py` (outside the framework) |
| LE heat-flux damping and thermocline feedbacks vs observations | `le_feedbacks.py` |
| LE XRO box means (1850–2049) | `xro/extract_xro_le.py` (kept for later, outside the framework) |
| XRO trained on the LE (L_hist) vs observations (L_obs) | `xro/xro_le.py` (kept for later, outside the framework) |
| Hindcast XRO box means (all strategies, starts, members, leads) | `xro/extract_xro_hc.py` (kept for later, outside the framework) |
| XRO trained on the hindcasts (L_hc) vs L_obs and L_hist | `xro/xro_hc.py` (kept for later, outside the framework) |
| Single-year pilot driver | `run_pilot.py` |
| Diagnostics and figures notebooks | `../jupyter/enso_study/` (being reorganized per `../docs/framework.md` §14); XRO in `../jupyter/enso_xro/` |
| Unit tests (synthetic data) | `../tests/` |

Data roots are arguments, never stored in code or configuration:

```bash
conda activate e3sm_analysis   # /global/common/software/e3sm/zhan391/e3sm_analysis
cd diagnostic
python -m pytest tests -q -p no:cacheprovider
python scripts/run_pilot.py \
    --hindcast-root /global/cfs/cdirs/e3sm/S2S2D/post_process \
    --ic-root /global/cfs/cdirs/e3sm/zhan391/v3.LR.S2D.ENSINT \
    --obs-root /global/cfs/cdirs/e3sm/zhan391/data \
    --index-cache-root /global/cfs/cdirs/e3sm/S2S2D/s2d_diag \
    --output-dir /pscratch/sd/z/zhan391/temp_run/run_logs/enso_study_pilot
```

## Conventions

- `lead` 0 is the start month; ESP-Lab caches count leads from 1. Arrays carry `valid_year` and
  `valid_month`, and model (noleap) and observations are matched by (year, month).
- Record months come from `time_bnds` (EAM/ELM) or `xtime_startMonthly` (MPAS-O, whose time stamps
  are irregular), and the month sequence is checked against the start date.
- File units are checked against `variables.yaml`. EAM `TAUX`/`TAUY` are the stress on the
  atmosphere; `sign: -1` converts them to the ERA5/CMOR convention.
- Products are raw values. Anomalies and drift correction come later and will be cross-validated;
  the existing `s2d_diag` anomaly and drift products are fitted on the years they verify.
- The ocean initial state is one restart per start, shared by its members, so IC predictors are per
  start. Lead 0 (the first forecast-month mean) is not the initial state.
- U.S. regions are provisional: the NOAA/NCEI nine climate regions built from state polygons
  (Natural Earth 10m), CONUS = their union.

## Pilot (1997, May and Nov, both strategies, EN00-EN01)

Outputs: `nino34_raw.nc`, `first_winter_precip.nc`, `initial_ocean_state.nc`, `qc_sources.csv`,
`qc_checks.csv`, `qc_summary.md`. The Nino3.4 series are cross-checked against ESP-Lab's raw caches by
valid month.
