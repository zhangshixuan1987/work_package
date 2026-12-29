"""Case settings of the hind_lead_eval case notebooks: 01, 02, 04, 05 (land-atmosphere initialization: initial
state, early adjustment, surface energy and water exchanges, coupling), 06 (initialization benefits), 07 (summer
2012 heat wave), 08 (January 2012 Pacific Northwest storm) and S3 (tracer initialization).

Every notebook of a series builds its settings from these defaults plus its parameter cell (paths, run
options and ``CASE_OVERRIDES``), so a definition changed here changes it in every notebook of the series.
Cached products record the settings they depend on (``stamp``) and are rebuilt when those change; paths
are not part of the stamps (moving an archive does not change the data).
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from datetime import date, timedelta
from pathlib import Path


@dataclass(frozen=True)
class RunPaths:
    """Machine-specific locations (notebook parameters, see ``jupyter/README.md``)."""
    input_data_root: Path
    work_dir: Path
    diagnostic_output_root: Path
    observation_root: Path
    land_support_dir: Path
    amip_root: Path
    workflow_name: str = "hind_lead_eval"


class _Settings:
    def stamp(self, *names: str) -> str:
        """JSON of the named settings: the identity of a product that depends on them."""
        return json.dumps({n: getattr(self, n) for n in names}, sort_keys=True, default=str)


# Notebook series 06: the 2 x 2 designs (roles: first digit atmosphere, second land; 1 = DART), one per
# question of CONFIG_GROUPS (configs/fcst_init_experiment_config.py). "reference": the E00 initial states the
# DART benefits are measured against.
INIT_BENEFIT_DESIGNS = {
    "dart_vs_capt": dict(   # (c) DART vs a CAPT-like initialization
        roles={"E00": "ERA5CLIMFILL", "E10": "DA_ATM", "E01": "DA_LND_CLIMFILL", "E11": "DA_COUPLED"},
        reference="CAPT-like (ERA5 atmosphere + DATM-forced land)"),
    "lnd_vs_atm": dict(     # (b) land vs atmosphere initialization against the free-running climate states
        roles={"E00": "CLIM_BASE", "E10": "CLIMO_LND", "E01": "CLIMO_ATM", "E11": "DA_COUPLED"},
        reference="free-running climate (CLIM_BASE atmosphere + land)"),
}


@dataclass(frozen=True)
class InitBenefitSettings(_Settings):
    """Notebook series 06: DART initialization benefits for subseasonal 2-m temperature.

    A 2 x 2 of the atmosphere and land initial states (first digit atmosphere, second land; 1 = DART), one of
    ``INIT_BENEFIT_DESIGNS`` (``design``; build with ``for_design``):

    * ``dart_vs_capt`` (default, question c): E00 ERA5CLIMFILL (CAPT-like reference: ERA5 atmosphere +
      DATM-forced land), E11 DA_COUPLED (coupled DART analyses), and the two mixed
      experiments E10 DA_ATM (DART atmosphere + DATM-forced land) and E01 DA_LND_CLIMFILL (ERA5 atmosphere +
      DART land). CLIM_BASE (no assimilation) is outside it.
    * ``lnd_vs_atm`` (question b): E00 CLIM_BASE (free-running climate states), E10 CLIMO_LND (DART atmosphere
      + CLIM_BASE land), E01 CLIMO_ATM (CLIM_BASE atmosphere + DART perturbations, DART land), E11 DA_COUPLED.

    The scores, maps and figures of a design go to its own subdirectory (``<design>/``); the daily member
    caches are per configuration and shared.
    """
    paths: RunPaths
    design: str = "dart_vs_capt"            # name of the product set (subdirectory); roles set the experiments
    roles: dict = field(default_factory=lambda: dict(INIT_BENEFIT_DESIGNS["dart_vs_capt"]["roles"]))
    # name: (roles added, roles subtracted). The factorial decomposition of METHODS.md section 1 on the skill S,
    # from the baseline E00: atmosphere A = S10 - S00, land L = S01 - S00, interaction (non-additivity)
    # I = S11 - S10 - S01 + S00, total S11 - S00 = A + L + I. The effects conditional on the other component being
    # DART-initialized are A + I = S11 - S01 and L + I = S11 - S10 (the definitions used before 2026-12-14).
    contrasts: dict = field(default_factory=lambda: {"atmosphere": (("E10",), ("E00",)),
                                                     "land": (("E01",), ("E00",)),
                                                     "interaction": (("E11", "E00"), ("E10", "E01")),
                                                     "total": (("E11",), ("E00",))})
    max_members: int | None = None          # e.g. 3 for a quick test
    require_all_members: bool = True        # use a season only when every role's members are post-processed
    variable: str = "TREFHT"
    region: dict = field(default_factory=lambda: dict(name="NH_MIDLAT_LAND", lat=(30.0, 60.0), lon=(0.0, 360.0),
                                                      mask="land"))
    seasons: tuple = ("DJF", "JJA")
    max_lead: int = 56                      # lead days (8 weeks)
    clim_years: tuple = (2001, 2014)        # as notebook S1
    amip_cases: tuple = ("v3.LR.amip_0101", "v3.LR.amip_0151")
    biases: tuple = ("amip", "none")        # forecast anomaly vs the AMIP or the observed climatology
    model_truth_role: str = "E11"           # panel (c): held-out members of this role are the truth
    n_boot: int = 1000
    seed: int = 42
    smooth_days: int = 7                    # running mean over lead days for the daily curves
    window_weeks: tuple = (2, 4)            # shaded subseasonal window
    map_weeks: tuple = (3, 4)               # weeks averaged in the gridpoint-contrast maps

    @classmethod
    def for_design(cls, design: str, paths: RunPaths, **overrides) -> "InitBenefitSettings":
        """Settings of a design of ``INIT_BENEFIT_DESIGNS`` (its roles), with ``overrides`` applied on top."""
        if design not in INIT_BENEFIT_DESIGNS:
            raise ValueError(f"No 05-series design {design!r}; choose from {list(INIT_BENEFIT_DESIGNS)} "
                             f"(CONFIG_GROUP of notebooks 06a-06c)")
        return cls(paths=paths, **{"design": design, "roles": dict(INIT_BENEFIT_DESIGNS[design]["roles"]),
                                   **overrides})

    @property
    def reference(self) -> str:
        """The E00 initial states the benefits are measured against (``INIT_BENEFIT_DESIGNS``)."""
        d = INIT_BENEFIT_DESIGNS.get(self.design)
        return d["reference"] if d and d["roles"] == self.roles else f"E00 {self.roles.get('E00')}"


# heat wave definitions (Perkins and Alexander 2013): the daily temperature behind events, thresholds and T metrics
HEATWAVE_TEMPERATURE = {"CTX90": "TREFHTMX", "CTM90": "TREFHT", "CTN90": "TREFHTMN"}
MAIN_HEATWAVE_DEFINITION = "CTX90"   # daily maximum (CTX90pct); the others are sensitivity tests in <definition>/

# Shared by hind_heatwave_2012 (HeatwaveSettings) and s2s_heatwave_history (HeatwaveHistorySettings): the region,
# boxes, event rules, overlap years and AMIP reference of the two studies are defined once here, so they cannot
# drift apart (a notebook still overrides them through its setup inputs / CASE_OVERRIDES).
HEATWAVE_REGION = dict(name="CENTRAL_US", lat=(35.0, 45.0), lon=(255.0, 275.0), mask="land")   # 35-45N, 105-85W land
HEATWAVE_RIDGE_BOX = dict(lat=(35.0, 50.0), lon=(250.0, 280.0))   # 35-50N, 110-80W, all points (Z500 ridge)
HEATWAVE_MAP_BOX = dict(lat=(24.5, 50.5), lon=(234.5, 294.5))     # CONUS
HEATWAVE_PERCENTILE = 0.9
HEATWAVE_HALF_WINDOW = 7          # days on either side for the calendar-day climatology and percentile
HEATWAVE_MIN_EVENT_DAYS = 3
HEATWAVE_TARGET_YEAR = 2012
# start dates of hind_heatwave_2012 (HeatwaveSettings.start_set). "may": the four May starts (main; the JJA list of
# fcst_init_experiment_config.SEASONS, which hind_lead_eval uses); "may_june": plus 4 and 9 June 2012, written to the
# subdirectory may_june/ of the data and figure directories. The June starts sample shorter leads of the event
# (9 June is 8 days before the study period), so report them separately as well as pooled.
HEATWAVE_START_SETS = {
    "may": ("2012-05-16", "2012-05-21", "2012-05-26", "2012-05-31"),
    "may_june": ("2012-05-16", "2012-05-21", "2012-05-26", "2012-05-31", "2012-06-04", "2012-06-09"),
}
HEATWAVE_OVERLAP_YEARS = (2001, 2014)   # years both studies share (target year left out): 2012 climatology, AMIP check
# free-running E3SMv3 DECK AMIP members (observed SST/sea ice, same grid): the model mean-bias reference of the 2012
# study and the AMIP curves of the s2s compatibility check; all three members of the archive
HEATWAVE_AMIP_CASES = ("v3.LR.amip_0101", "v3.LR.amip_0151", "v3.LR.amip_0201")
# circulation before the heat (util.heatwave_precursor; s2s_heatwave_history 33, hind_heatwave_2012 18): eddy Z500
# (anomaly minus its cos-lat mean over precursor_box, each day) on the North Pacific-North America-western Atlantic
# sector, coarsened to precursor_coarsen degrees; windows in days from the onset (s2s: each dataset's own onsets);
# the upstream pattern is scored over upstream_box (west of the ridge box) in precursor_score_window
HEATWAVE_PRECURSOR_BOX = dict(lat=(20.0, 76.0), lon=(140.0, 330.0))    # 20-76N, 140E-30W
HEATWAVE_UPSTREAM_BOX = dict(lat=(30.0, 66.0), lon=(180.0, 250.0))     # 30-66N, 180-110W: North Pacific to the Rockies
HEATWAVE_PRECURSOR_WINDOWS = (("d-14 to d-8", -14, -8), ("d-7 to d-3", -7, -3), ("d-2 to d0", -2, 0),
                              ("d+1 to d+5", 1, 5))
HEATWAVE_PRECURSOR_SCORE_WINDOW = "d-7 to d-3"
HEATWAVE_PRECURSOR_PATTERN_R = 0.5      # an event "has" a pattern when its upstream pattern correlation reaches this
HEATWAVE_RIDGE_PERSIST_SD = 0.5         # ridge persistence: days with eddy ridge >= this many SD of June-July days
HEATWAVE_RIDGE_DAY_M = 18.0             # a "ridge day": ridge-box sector-eddy Z500 >= 0.5 SD of ERA5 Jun-Jul 1980-2018 (35 m)


@dataclass(frozen=True)
class HeatwaveSettings(_Settings):
    """jupyter/hind_heatwave_2012 (01-09): the 2012 central U.S. heat wave onset (May 2012 starts)."""
    paths: RunPaths
    configs: tuple = ("CLIM_BASE", "ERA5CLIMFILL", "DA_COUPLED", "CLIMO_LND",
                      "CLIMO_ATM")              # CONFIG_GROUPS["heatwave_2012"]: METHODS.md of hind_heatwave_2012
    primary: tuple = ("CLIM_BASE", "ERA5CLIMFILL", "DA_COUPLED")                               # Q1 and Q2
    ic_defect: tuple = ()                       # configs started without radiative tracers: QC only (none now)
    season: str = "JJA"
    start_set: str = "may"                      # HEATWAVE_START_SETS: "may" (four starts) or "may_june" (six)
    n_days: int = 61                            # simulated days used (lead 1 = start date)
    max_members: int | None = None              # e.g. 4 for a quick test
    require_all_members: bool = True
    map_box: dict = field(default_factory=lambda: dict(HEATWAVE_MAP_BOX))                   # CONUS
    region: dict = field(default_factory=lambda: dict(HEATWAVE_REGION))                     # 35-45N, 105-85W land
    obs_period: tuple = ("2012-05-16", "2012-07-31")   # extended to the last start's last day (may_june: 8 August)
    # circulation on the observed dates (hind_heatwave_2012 18; util.heatwave_precursor), as s2s 33
    precursor_box: dict = field(default_factory=lambda: dict(HEATWAVE_PRECURSOR_BOX))
    upstream_box: dict = field(default_factory=lambda: dict(HEATWAVE_UPSTREAM_BOX))
    precursor_coarsen: int = 2
    precursor_pattern_r: float = HEATWAVE_PRECURSOR_PATTERN_R
    precursor_days: tuple = ("2012-06-01", "2012-07-10")   # calendar days kept (the period and the weeks before it)
    ridge_day_m: float = HEATWAVE_RIDGE_DAY_M
    clim_years: tuple = HEATWAVE_OVERLAP_YEARS  # climatologies and threshold
    exclude_years: tuple = (HEATWAVE_TARGET_YEAR,)   # left out of clim_years: the event year
    amip_cases: tuple = HEATWAVE_AMIP_CASES
    percentile: float = HEATWAVE_PERCENTILE
    half_window: int = HEATWAVE_HALF_WINDOW     # days on either side for the calendar-day percentile
    min_event_days: int = HEATWAVE_MIN_EVENT_DAYS
    event_window: tuple | None = None           # e.g. ("2012-06-27", "2012-07-07"); None: largest event from June on
    peak_tolerance_days: int = 7
    # heat wave definition: CTX90 daily maximum T2m (main), CTM90 daily mean (sensitivity, outputs in CTM90/)
    heatwave_definition: str = MAIN_HEATWAVE_DEFINITION
    onset_tolerance_days: int = 7               # heatwave 04: a member event matches when it overlaps the window +- this
    pre_onset_days: int = 7                     # heatwave 04: days before the observed onset (warming across the onset)
    # the study period: from the onset of the first episode before the event (the last observed event ending at most
    # spell_max_gap_days before the onset; 2012: 17-20 June [18-20 June]) to the end of the event (wk 3-8 over the
    # starts), split into its observed phases: first episode, below-threshold break (21-22 June [21-26 June], with
    # rain), onset phase (onset to peak) and sustained heat (after the peak to the end); continuous targets (mean
    # anomalies), with the pre_onset_days before the period for the land state
    spell_max_gap_days: int = 10
    # model temperature anomaly references, the primary first: "amip" (the AMIP climatology: the model's mean bias
    # removed; main, since the four 2012 starts give no lead-dependent model climatology) and "none" (the observed
    # climatology: absolute heat, did the forecasts reach the observed heat levels; sensitivity)
    biases: tuple = ("amip", "none")
    spread: tuple = (0.1, 0.9)                  # member quantiles shaded in the series
    lead_windows: dict = field(default_factory=lambda: {"week 1": (1, 7), "week 2": (8, 14), "weeks 3-4": (15, 28),
                                                        "weeks 5-6": (29, 42), "weeks 7-8": (43, 56)})
    # a minus b, single-factor effects against the Y00 of each design (METHODS.md section 2): the strategy design
    # (Y00 ERA5/DATM) total, A and L; the information design (Y00 CLIM/CLIM) total, A (CLIMO_LND) and L (CLIMO_ATM);
    # and ERA5/DATM against climate states (what the CAPT-like reference already gains)
    # (pairs whose configurations are not analysed are skipped: the strategy ones need "heatwave_2012_strategy")
    contrasts: tuple = (("DA_COUPLED", "ERA5CLIMFILL"), ("DA_COUPLED", "CLIM_BASE"), ("ERA5CLIMFILL", "CLIM_BASE"),
                        ("CLIMO_LND", "CLIM_BASE"), ("CLIMO_ATM", "CLIM_BASE"), ("DA_COUPLED", "CLIMO_LND"),
                        ("DA_COUPLED", "CLIMO_ATM"), ("DA_ATM", "ERA5CLIMFILL"), ("DA_LND_CLIMFILL", "ERA5CLIMFILL"))
    n_boot: int = 2000
    # heatwave 10 (early verification): lead windows (lead 1 = start date) then the calendar phases of the event
    # (pre-onset and onset phase, from the observed onset and peak); variables and their references; contrasts at
    # matched initial land (atmosphere: DART - ERA5 with DATM land, then with DART land) and matched atmosphere
    verify_windows: dict = field(default_factory=lambda: {"days 1-5": (1, 5), "days 6-10": (6, 10),
                                                          "days 11-20": (11, 20)})
    verify_variables: tuple = ("TREFHT", "TMQ", "T850", "Q850", "U850", "V850", "Z500", "U200",
                               "PRECT", "PRECT_IMERG", "FLUT")
    verify_contrasts: tuple = (("DA_COUPLED", "ERA5CLIMFILL"), ("ERA5CLIMFILL", "CLIM_BASE"),
                               ("CLIMO_LND", "CLIM_BASE"), ("DA_COUPLED", "CLIMO_ATM"),
                               ("CLIMO_ATM", "CLIM_BASE"), ("DA_COUPLED", "CLIMO_LND"),
                               ("DA_ATM", "ERA5CLIMFILL"), ("DA_COUPLED", "DA_LND_CLIMFILL"),
                               ("DA_LND_CLIMFILL", "ERA5CLIMFILL"), ("DA_COUPLED", "DA_ATM"))
    # heatwave 12 (onset fidelity): the upper-level ridge as the Z500 mean over this box (all points, 00Z states)
    ridge_box: dict = field(default_factory=lambda: dict(HEATWAVE_RIDGE_BOX))   # 35-50N, 110-80W
    # heatwave 11: land contrasts (DART land minus another land state at the same atmosphere), by window; the
    # interaction compares the first two (and the last two) pairs: does the land effect depend on the atmosphere
    land_contrasts: dict = field(default_factory=lambda: {
        "DART - CLIM land | CLIM atm": ("CLIMO_ATM", "CLIM_BASE"),
        "DART - CLIM land | DART atm": ("DA_COUPLED", "CLIMO_LND"),
        "DART - DATM land | ERA5 atm": ("DA_LND_CLIMFILL", "ERA5CLIMFILL"),
        "DART - DATM land | DART atm": ("DA_COUPLED", "DA_ATM")})
    verify_boot: int = 500                      # member resamples of the ensemble-mean RMSE
    # heatwave 11 (land pathway): regional means over the region's land points; the antecedent period runs from
    # the start to the day before the pre-onset week
    pathway_variables: tuple = ("PRECT", "FSDS", "SM_1M", "SOILM_5CM", "LHFLX", "SHFLX", "EFLX_LH_TOT", "FSH")
    sens_threshold_years: tuple = ((2001, 2014), (1991, 2020))   # threshold periods tested (exclude_years left out)
    sens_percentiles: tuple = (0.85, 0.9, 0.95)
    workers: int = 4                            # processes reading model output (cache builds only)
    # heatwave 14 (circulation on fixed dates): fields on the map box (00Z states for Z500/T850/U850/V850, daily
    # means for FSDS); the ridge criterion of the exploratory conditioning, fixed beforehand from the observations: a
    # member "builds the ridge" when its onset-phase ridge-box Z500 anomaly reaches this fraction of ERA5's
    circulation_variables: tuple = ("Z500", "T850", "U850", "V850", "FSDS", "OMEGA500")
    ridge_fraction: float = 0.5

    def __post_init__(self):
        if self.start_set not in HEATWAVE_START_SETS:
            raise ValueError(f"Unknown start_set {self.start_set!r}; choose from {list(HEATWAVE_START_SETS)}")
        last = date.fromisoformat(self.starts[-1]) + timedelta(days=self.n_days - 1)
        if last.isoformat() > self.obs_period[1]:
            object.__setattr__(self, "obs_period", (self.obs_period[0], last.isoformat()))

    @property
    def starts(self) -> tuple[str, ...]:
        """Start dates of ``start_set``."""
        return HEATWAVE_START_SETS[self.start_set]

    @property
    def primary_bias(self) -> str:
        """The main model anomaly reference (first of ``biases``): onset, member, pathway and bridge diagnostics."""
        return self.biases[0]

    @property
    def temperature_variable(self) -> str:
        """Model and ERA5 daily variable of ``heatwave_definition`` (the event temperature)."""
        return HEATWAVE_TEMPERATURE[self.heatwave_definition]


@dataclass(frozen=True)
class HeatwaveHistorySettings(_Settings):
    """jupyter/s2s_heatwave_history: heat wave onset in the E3SMv3 S2S May-1 hindcasts 1980-2018
    (coupled WCYCL20TR, 10 members, daily output 1 May-31 July), background for the 2012 study.

    The region, boxes, event rules, overlap years and AMIP members are the shared ``HEATWAVE_*`` defaults, as in
    ``HeatwaveSettings``; the climatologies and thresholds
    are rebuilt from the 39 hindcast years, leaving the scored year out (``s2s_heatwave_history/METHODS.md``).
    """
    paths: RunPaths
    hindcast_root: Path                         # S2S hindcast archive: <root>/<case>/<ENxx>/post/... (notebook input)
    era5land_root: Path                         # ERA5-Land soil water on ELM layers (joint_v1, r05; notebook input)
    sources: tuple = ("BruteForce", "JRA55_FOSIRL")
    source_labels: dict = field(default_factory=lambda: {"BruteForce": "E3SM-Reanalysis", "JRA55_FOSIRL": "E3SM-FOSIRL"})
    case_template: str = "WCYCL20TR_ne30pg2_r05_IcoswISC30E3r5_{source}_{year}{month:02d}0100"
    years: tuple = (1980, 2018)                 # start years (inclusive)
    init_month: int = 5
    members: int = 10                           # EN00..EN09
    n_days: int = 92                            # 1 May-31 July (lead 1 = 1 May)
    target_year: int = HEATWAVE_TARGET_YEAR
    region: dict = field(default_factory=lambda: dict(HEATWAVE_REGION))
    ridge_box: dict = field(default_factory=lambda: dict(HEATWAVE_RIDGE_BOX))
    variables: tuple = ("TREFHT", "PRECT", "LHFLX", "SHFLX", "Z500", "SOILWATER_10CM")
    soil_depth_cm: float = 10.0                 # ERA5-Land soil water summed over 0 to this depth (model SOILWATER_10CM)
    # heat wave definition (Perkins and Alexander 2013): the daily temperature the events, thresholds and T metrics
    # use; CTM90 daily mean (TREFHT), CTX90 daily maximum (TREFHTMX), CTN90 daily minimum (TREFHTMN). Everything
    # else (percentile, +-half_window days, >= min_event_days) is shared. Main definition CTX90 (the paper's
    # CTX90pct); the others are sensitivity tests in data|figure/s2s_heatwave_history/<definition>/.
    heatwave_definition: str = MAIN_HEATWAVE_DEFINITION
    percentile: float = HEATWAVE_PERCENTILE
    half_window: int = HEATWAVE_HALF_WINDOW     # days on either side: calendar-day climatology and percentile
    min_event_days: int = HEATWAVE_MIN_EVENT_DAYS
    search_window: tuple = ("06-01", "07-31")   # events whose onset falls in these calendar days (MM-DD)
    pre_onset_days: int = 7
    antecedent_days: int = 30                   # rain and soil water before the onset
    onset_tolerance_days: int = 7               # an event matches an observed one when it overlaps it +- this
    skill_windows: dict = field(default_factory=lambda: {"1-15 Jun": ("06-01", "06-15"), "16-30 Jun": ("06-16", "06-30"),
                                                         "1-15 Jul": ("07-01", "07-15"), "16-31 Jul": ("07-16", "07-31")})
    composite_lags: tuple = (-20, 10)           # days around the onset in the onset-aligned composites
    # method and verification target (s2s_heatwave_history 01): ERA5 years whose detection is drawn, and the
    # one-at-a-time changes of the event rules under which the seasonal HWN / HWF and their skill are recomputed
    method_years: tuple = (2012, 1980, 1988, 1995, 2006, 2011)
    method_percentiles: tuple = (0.85, 0.95)
    method_min_days: tuple = (2, 5)
    method_definitions: tuple = ("CTM90", "CTN90")
    compat_years: tuple = HEATWAVE_OVERLAP_YEARS    # reference compatibility check against the AMIP climatology
    amip_cases: tuple = HEATWAVE_AMIP_CASES
    n_boot: int = 1000                          # resamples of start years (all members of a year kept together)
    workers: int = 16                           # processes reading model output (cache builds only)
    # bridge to the 2012 F20TR hindcasts (s2s_heatwave_history 25; hind_heatwave_2012 15)
    map_box: dict = field(default_factory=lambda: dict(HEATWAVE_MAP_BOX))   # CONUS, as HeatwaveSettings
    bridge_onsets: tuple = ("06-01", "07-21", 5)  # fixed onset days: first, last, step (no event selection)
    bridge_target: str = "06-27"                # the 2012 calendar onset (observed event)
    # the detected 2012 onset of each heat wave definition (frozen, METHODS 0): an extra fitted window, the one
    # hind_heatwave_2012 15 uses, because its windows follow the observed event of its definition
    bridge_event_onset: dict = field(default_factory=lambda: {"CTX90": "06-23", "CTM90": "06-27"})
    bridge_onset_days: int = 8                  # onset phase: the onset day and the 7 after (27 Jun-4 Jul in 2012)
    # member-by-member diagnosis of the target-year onset (s2s_heatwave_history 31)
    diag_event: str = "06-27"                   # the observed event diagnosed: the ERA5 event covering this day (CTM90 onset)
    diag_tolerance: int = 5                     # primary onset tolerance (days), fixed before the analysis
    diag_tolerances: tuple = (3, 5, 7)          # sensitivity of the timing classification
    diag_lags: tuple = (-15, 15)                # days around the onset in the alignment composites

    @property
    def temperature_variable(self) -> str:
        """Model and ERA5 daily variable of ``heatwave_definition`` (read into the ``TREFHT`` series)."""
        return HEATWAVE_TEMPERATURE[self.heatwave_definition]
    diag_ridge_fraction: float = 0.75           # a "ridge member": onset-phase eddy ridge >= this fraction of ERA5's
    # circulation fields and land/energy state of the target year (s2s_heatwave_history 32); rules fixed before use
    field_box: dict = field(default_factory=lambda: dict(lat=(20.0, 60.0), lon=(190.0, 310.0)))  # anomaly maps
    rootzone_depth_cm: float = 100.0            # root-zone soil water: 0 to this depth (ELM layers, model and ERA5-Land)
    circ_pattern_r: float = 0.5                 # eddy Z500 pattern correlation with ERA5 (map_box) for the right pattern
    circ_amplitude: float = 0.75                # amplitude along ERA5's pattern (or ridge maximum) for ERA5-like strength
    circ_lag_search: int = 10                   # days searched for a better-matching (mistimed) pattern
    circ_min_lag: int = 3                       # |lag| from which a better match counts as mistimed
    circ_misplaced_km: float = 1000.0           # ridge maximum this far from ERA5's counts as misplaced
    circ_smooth_points: int = 5                 # 1-degree points of the running mean before locating the ridge maximum
    # local (grid-point) CTX90pct heat waves on map_box (s2s_heatwave_history 12, 14, 20, 32; util.heatwave_local):
    # the regional event rules applied to each cell's own daily series and LOYO threshold; no regional events built
    local_lag_window: int = 15                  # local onset searched within +- this many days of a regional onset
    # onset sample of the onset analyses (s2s_heatwave_history 20-23, 25, 26, 31, 32): an onset is ``isolated`` when no
    # regional heat-wave day falls in the ``onset_isolation_days`` before it (the pre-onset window is not the tail of
    # an earlier event); ``onset_sample`` "isolated" (main) or "all". ``onset_gap_merge``: cool days bridged inside
    # an event (0 = CTX90 as published; 1 = the robustness variant)
    onset_isolation_days: int = 7
    onset_sample: str = "isolated"
    onset_gap_merge: int = 0
    # observed-onset forecast (s2s_heatwave_history 24): onset-match tolerances (days), primary onset_tolerance_days
    onset_windows: tuple = (3, 7, 14)
    # circulation before the onsets (s2s_heatwave_history 33; util.heatwave_precursor), shared with hind 18
    precursor_box: dict = field(default_factory=lambda: dict(HEATWAVE_PRECURSOR_BOX))
    upstream_box: dict = field(default_factory=lambda: dict(HEATWAVE_UPSTREAM_BOX))
    precursor_windows: tuple = HEATWAVE_PRECURSOR_WINDOWS
    precursor_score_window: str = HEATWAVE_PRECURSOR_SCORE_WINDOW
    precursor_pattern_r: float = HEATWAVE_PRECURSOR_PATTERN_R
    ridge_persist_sd: float = HEATWAVE_RIDGE_PERSIST_SD
    precursor_coarsen: int = 2                  # 1-degree cells averaged per side
    precursor_bin_days: int = 10                # onset-calendar bins of the reweighting (as calendar_matched_summary)
    precursor_strong_share: float = 0.2         # strongest share of events (event-mean anomaly) left out in the check
    ridge_day_m: float = HEATWAVE_RIDGE_DAY_M   # ridge episodes (34)


@dataclass(frozen=True)
class WinterStormSettings(_Settings):
    """Notebook series 08: the January 2012 Pacific Northwest storm (Dec 2011 starts)."""
    paths: RunPaths
    configs: tuple = ("CLIM_BASE", "ERA5CLIMFILL", "DA_COUPLED", "DA_ATM", "DA_LND_CLIMFILL")
    primary: tuple = ("CLIM_BASE", "ERA5CLIMFILL", "DA_COUPLED")
    ic_defect: tuple = ()                       # configs started without radiative tracers (none now)
    season: str = "DJF"                         # the Dec 2011 starts
    n_days: int = 61
    max_members: int | None = None
    require_all_members: bool = True
    event_window: tuple = ("2012-01-16", "2012-01-20")
    series_xlim: tuple = ("2012-01-06", "2012-01-27")
    obs_period: tuple = ("2011-12-16", "2012-02-29")    # covers every start's simulated days
    map_box: dict = field(default_factory=lambda: dict(lat=(39.5, 52.5), lon=(227.5, 250.5)))   # Pacific Northwest
    env_box: dict = field(default_factory=lambda: dict(lat=(20.5, 65.5), lon=(180.5, 255.5)))   # N Pacific to Rockies
    map_extent: tuple = (-130.0, -110.0, 40.0, 52.0)
    env_extent: tuple = (-178.0, -106.0, 22.0, 64.0)
    regions: tuple = (dict(name="WEST_WA_OR", lat=(42.0, 49.0), lon=(235.5, 238.5), mask="land"),
                      dict(name="INLAND_PNW", lat=(42.0, 49.0), lon=(238.5, 249.0), mask="land"))
    peak_region: str = "WEST_WA_OR"             # region whose observed peak sets the timing reference
    env_days: tuple = ("2012-01-14", "2012-01-16", "2012-01-18", "2012-01-20")
    clim_years: tuple = (2001, 2014)
    amip_cases: tuple = ("v3.LR.amip_0101", "v3.LR.amip_0151")
    peak_tolerance_days: int = 3
    biases: tuple = ("none", "amip")
    spread: tuple = (0.1, 0.9)
    workers: int = 4


# Notebook S3: the variables of each step of the chain from the missing tracers to the forecast (variable, region
# shown in the summary figures). Every variable is read whole; the regions only select what the figures show.
TRACER_CHAIN = {
    "tracers": ("TOZ", "SCO", "TCO"),                               # total, stratospheric, tropospheric ozone (DU)
    "radiation": ("FLDSC", "FSDSC", "FLUTC", "FSNTOAC"),            # clear-sky fluxes
    "stratosphere": ("T010", "T050", "T100"),
    "troposphere": ("T850", "Z500", "TMQ", "PRECT"),
    "surface": ("TREFHT", "TS"),
}


@dataclass(frozen=True)
class TracerInitSettings(_Settings):
    """Notebook S3: the radiative/chemical tracer initialization (question a, ``CONFIG_GROUPS["tracer_init"]``).

    ``test`` (HYB_BASE: the ERA5 eam.i without ozone, linoz gases, aerosols and chemistry) against ``control``
    (ERA5CLIMFILL: the same ERA5 state, DART perturbations and DATM-forced land, the missing fields taken from
    CLIM_BASE). ``contrasts`` (name: (a, b), a minus b) put the tracer defect next to the initialization signals it
    would contaminate. Members are exchangeable and not paired across configurations (``METHODS.md``).
    """
    paths: RunPaths
    configs: tuple = ("CLIM_BASE", "HYB_BASE", "ERA5CLIMFILL", "DA_ATM")
    test: str = "HYB_BASE"
    control: str = "ERA5CLIMFILL"
    contrasts: dict = field(default_factory=lambda: {
        "tracer_defect": ("HYB_BASE", "ERA5CLIMFILL"),     # incomplete - completed ERA5 state: the defect
        "dart_atm": ("DA_ATM", "ERA5CLIMFILL"),            # DART - ERA5 atmosphere (question c, same land)
        "era5_vs_clim": ("ERA5CLIMFILL", "CLIM_BASE"),     # ERA5 atmosphere + DATM land - free-running states
    })
    variables: tuple = tuple(v for vs in TRACER_CHAIN.values() for v in vs)
    seasons: tuple = ("DJF", "JJA")
    max_lead: int = 56
    max_members: int | None = None              # e.g. 3 for a quick test
    require_all_members: bool = True
    regions: tuple = ("GLOBAL", "LAND", "TROPICS", "NH_EXTRATROPICS", "SH_EXTRATROPICS", "NH_MIDLAT_LAND")
    custom_regions: dict = field(default_factory=lambda: {
        "TROPICS": dict(lat=(-30.0, 30.0), lon=(0.0, 360.0)),
        "NH_EXTRATROPICS": dict(lat=(30.0, 90.0), lon=(0.0, 360.0)),
        "SH_EXTRATROPICS": dict(lat=(-90.0, -30.0), lon=(0.0, 360.0)),
        "NH_MIDLAT_LAND": dict(lat=(30.0, 60.0), lon=(0.0, 360.0), mask="land"),   # as notebooks 06a-06c
    })
    lead_windows: dict = field(default_factory=lambda: {"days 1-3": (1, 3), "days 4-10": (4, 10),
                                                        "days 11-28": (11, 28), "days 29-56": (29, 56)})
    recovery_k: float = 1.0                     # recovered once |difference| stays within k x the member spread
    z_crit: float = 2.0                         # |difference| / standard error counted as significant
    # (variable, region) of the summary (normalized recovery) figure: one per step of TRACER_CHAIN
    chain: tuple = (("TOZ", "GLOBAL"), ("FLDSC", "GLOBAL"), ("T050", "GLOBAL"), ("TREFHT", "LAND"),
                    ("T850", "NH_EXTRATROPICS"), ("Z500", "NH_EXTRATROPICS"))
    workers: int = 4                            # processes reading model output (summary builds only)


# Notebooks 01, 02, 04, 05 (sections A, B, D, E): land-atmosphere initialization. Regions where soil moisture
# controls evaporation in the warm season of either start set (Koster et al. 2004; Dirmeyer 2011): JJA (May starts)
# in the northern, DJF (December starts) in the southern hemisphere. Longitudes 0-360 (lon0 > lon1 wraps).
LAND_ATM_REGIONS = {
    "NH_MIDLAT_LAND": dict(lat=(30.0, 60.0), lon=(0.0, 360.0), mask="land"),
    "SH_LAND": dict(lat=(-60.0, -10.0), lon=(0.0, 360.0), mask="land"),
    "TROPICAL_LAND": dict(lat=(-10.0, 10.0), lon=(0.0, 360.0), mask="land"),
    "GREAT_PLAINS": dict(lat=(30.0, 50.0), lon=(255.0, 270.0), mask="land"),
    "CENTRAL_US": dict(lat=(35.0, 45.0), lon=(255.0, 275.0), mask="land"),       # the 2012 heat wave box (jupyter/hind_heatwave_2012)
    "SAHEL": dict(lat=(10.0, 18.0), lon=(345.0, 35.0), mask="land"),
    "INDIA": dict(lat=(15.0, 30.0), lon=(70.0, 88.0), mask="land"),
    "EUROPE": dict(lat=(40.0, 55.0), lon=(0.0, 40.0), mask="land"),
    "LA_PLATA": dict(lat=(-35.0, -15.0), lon=(295.0, 315.0), mask="land"),
    "SOUTHERN_AFRICA": dict(lat=(-30.0, -10.0), lon=(15.0, 35.0), mask="land"),
    "AUSTRALIA": dict(lat=(-35.0, -15.0), lon=(115.0, 150.0), mask="land"),
}
# warm-season hotspots shown per start set (both are always computed)
LAND_ATM_SEASON_REGIONS = {"JJA": ("NH_MIDLAT_LAND", "GREAT_PLAINS", "CENTRAL_US", "SAHEL", "INDIA", "EUROPE"),
                           "DJF": ("SH_LAND", "LA_PLATA", "SOUTHERN_AFRICA", "AUSTRALIA", "TROPICAL_LAND")}

# variables of each section (util/land_atm.py: catalog, derived and soil-layer variables)
LAND_ATM_VARIABLES = {
    # A: initial state; soil profiles of the top 10 layers
    "initial_state": ("SOILM_5CM", "SOILWATER_10CM", "SM_1M", "TWS", "H2OSNO", "TSOI_10CM", "TG", "TSA", "TREFHT", "QREFHT",
                      "SKIN_AIR", "LHFLX", "SHFLX", "EF_ATM"),
    "soil_profile": tuple(f"H2OSOI_L{k}" for k in range(1, 11)) + tuple(f"TSOI_L{k}" for k in range(1, 11)),
    # B: early adjustment, 6-hourly (derived ones from util.land_atm.SIXHOURLY_DERIVED)
    "early_6hourly": ("TREFHT", "QREFHT", "TS", "LHFLX", "SHFLX", "RNET_ATM", "EF_ATM", "LCL", "PRECT", "CLDLOW",
                      "TMQ"),
    # B: early adjustment, daily land state
    "early_daily": ("SOILWATER_10CM", "TSOI_10CM", "TG", "SKIN_AIR"),
    # D: surface energy and water exchanges (land model) and the atmosphere-side fluxes verified against ERA5
    "budget": ("RNET_LND", "FSH", "EFLX_LH_TOT", "GFLX", "EF", "ET", "QVEGT", "QSOIL", "QVEGE", "TFRAC",
               "PRECIP_LND", "QRUNOFF", "DTWS", "WB_RESID", "LHFLX", "SHFLX", "RNET_ATM", "EF_ATM"),
    # E: coupling inputs
    "coupling": ("SOILWATER_10CM", "SM_1M", "EFLX_LH_TOT", "EF", "LCL", "TSA", "PRECT"),
}


@dataclass(frozen=True)
class LandAtmSettings(_Settings):
    """Notebooks 01, 02, 04, 05: how the two initialization strategies differ in the coupled land-atmosphere
    state and how the difference evolves (``util/land_atm.py``, ``util/land_atm_workflow.py``).

    The strategies are ``reference`` (ERA5CLIMFILL: ERA5 interpolated to the model grid + DATM-forced land) and
    ``test`` (DA_COUPLED: EAM-DART atmosphere and land analyses). The 2 x 2 design ``roles`` (first digit
    atmosphere, second land; 1 = DART) splits their difference: ``contrasts`` are {name: {role or config: weight}}.
    CLIM_BASE (free-running states) is the no-information reference.
    """
    paths: RunPaths
    configs: tuple = ("CLIM_BASE", "ERA5CLIMFILL", "DA_ATM", "DA_LND_CLIMFILL", "DA_COUPLED")
    reference: str = "ERA5CLIMFILL"
    test: str = "DA_COUPLED"
    roles: dict = field(default_factory=lambda: dict(INIT_BENEFIT_DESIGNS["dart_vs_capt"]["roles"]))
    # The factorial decomposition of METHODS.md section 1 (Y00 = E00 the baseline): total = atmosphere + land +
    # interaction. The first contrast is drawn with its spread band and convergence day.
    contrasts: dict = field(default_factory=lambda: {
        "total": {"E11": 1, "E00": -1},                            # Y11 - Y00: DART/DART - ERA5/DATM
        "atmosphere": {"E10": 1, "E00": -1},                       # A = Y10 - Y00: DART - ERA5 atmosphere, DATM land
        "land": {"E01": 1, "E00": -1},                             # L = Y01 - Y00: DART - DATM land, ERA5 atmosphere
        "interaction": {"E11": 1, "E10": -1, "E01": -1, "E00": 1},  # I = Y11 - Y10 - Y01 + Y00: non-additivity
    })
    seasons: tuple = ("DJF", "JJA")
    max_lead: int = 56
    max_members: int | None = None              # e.g. 3 for a quick test
    require_all_members: bool = True
    regions: tuple = ("LAND",) + tuple(LAND_ATM_REGIONS)
    custom_regions: dict = field(default_factory=lambda: dict(LAND_ATM_REGIONS))
    lead_windows: dict = field(default_factory=lambda: {"day 1": (1, 1), "days 2-5": (2, 5), "days 6-14": (6, 14),
                                                        "weeks 3-4": (15, 28), "weeks 5-8": (29, 56)})
    early_days: int = 10                        # 02: 6-hourly series of the first days
    early_windows: dict = field(default_factory=lambda: {"0-6 h": (0.0, 0.25), "day 1": (0.0, 1.0),
                                                         "days 2-3": (1.0, 3.0), "days 4-10": (3.0, 10.0)})
    recovery_k: float = 1.0                     # converged once |difference| stays within k x the member spread
    z_crit: float = 2.0
    within_start: bool = True                   # 05: coupling anomalies from each start's ensemble mean
    coupling_pairs: dict = field(default_factory=lambda: {
        "terrestrial": ("SOILWATER_10CM", "EFLX_LH_TOT"),          # SM -> LH (W m-2)
        "terrestrial_root": ("SM_1M", "EFLX_LH_TOT"),
        "sm_ef": ("SOILWATER_10CM", "EF"),
        "atmospheric": ("EFLX_LH_TOT", "LCL"),                     # LH -> LCL (m)
        "two_legged": ("SOILWATER_10CM", "LCL"),                   # SM -> LCL (m)
        "sm_tsa": ("SOILWATER_10CM", "TSA"),
        "sm_precip": ("SOILWATER_10CM", "PRECT"),
    })
    memory_variable: str = "SOILWATER_10CM"
    workers: int = 4                            # processes reading model output

    def role_configs(self) -> dict:
        return dict(self.roles)

    def contrast_weights(self, name: str) -> dict:
        """{config: weight} of a contrast (roles resolved)."""
        return {self.roles.get(k, k): w for k, w in self.contrasts[name].items()}


__all__ = ["RunPaths", "INIT_BENEFIT_DESIGNS", "InitBenefitSettings", "HeatwaveSettings", "HeatwaveHistorySettings", "WinterStormSettings",
           "TRACER_CHAIN", "TracerInitSettings", "LAND_ATM_REGIONS",
           "LAND_ATM_SEASON_REGIONS", "LAND_ATM_VARIABLES", "LandAtmSettings"]
