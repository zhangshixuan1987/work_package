"""Attribution and synthesis of the 2012 central U.S. heat wave study (``jupyter/hind_heatwave_2012`` notebook 16).

``METHODS.md`` section 7. Three products, all from the per-member tables of the earlier notebooks (the circulation
member table of 14, which carries the land stages of 11, and the onset and event metrics of 04 and 05):

* **Attribution** (``attribution``): the factorial terms A = Y10 - Y00 (atmosphere), L = Y01 - Y00 (land),
  I = Y11 - Y10 - Y01 + Y00 (interaction: non-additivity of the response) and the total Y11 - Y00 of every metric,
  per start and as the mean of the starts, for each 2 x 2 design whose four configurations are present, plus the
  single contrasts asked for (E3SM-DART/DART - E3SM-ERA5/DATM). Standard errors: members unpaired, starts
  independent (``hind_lead_eval/METHODS.md`` section 10), 90 % intervals from the normal approximation.
* **Member relations** (``member_relations``): over the member departures from their configuration-and-start mean,
  the standardized multiple regression of the onset-phase temperature on the ridge, pre-onset EF, the onset-phase
  shortwave anomaly, subsidence and root-zone soil water, pooled and per configuration, with the variance each
  added predictor explains (associations: the predictors share the same weather).
* **Bridge 3** (``residual_decomposition``): the bridge-2 residual of notebook 15 split into the part a shortwave
  error beyond the ridge and EF explains and what is left. Within the model, the onset-phase shortwave anomaly is
  regressed on the ridge and EF (member departures, pooled); its part orthogonal to them, F_perp, enters the
  temperature fit with coefficient c. For each configuration the ERA5 departure of F_perp (model minus ERA5, both
  against their own climatologies: AMIP for the model, ERA5 for ERA5) times c is the shortwave part; the ridge and
  EF parts stay those of bridge 2 (coupled coefficients), so bridge 2 is unchanged and only its residual is split.
"""
from __future__ import annotations

import zlib

import numpy as np
import pandas as pd

from configs.fcst_init_experiment_config import config_label
from util.heatwave_history import _line, _lw, _marker, _panel_grid, _patch, _shared_legend, _style_panel

TERMS = {"A": {"E10": 1, "E00": -1}, "L": {"E01": 1, "E00": -1},
         "I": {"E11": 1, "E10": -1, "E01": -1, "E00": 1}, "total": {"E11": 1, "E00": -1}}
TERM_LABELS = {"A": "A (atmosphere)", "L": "L (land)", "I": "I (interaction)", "total": "total"}

# (column, label, units) of the attribution, in the order of the pathway: land -> fluxes -> circulation -> onset
SYNTHESIS_METRICS = [
    ("SM_1M_pre", "root-zone soil water, pre-onset", "kg m-2"),
    ("EF_ATM_pre", "evaporative fraction, pre-onset", ""),
    ("SHFLX_pre", "sensible heat, pre-onset", "W m-2"),
    ("ridge_eddy_onset", "eddy ridge, onset phase", "m"),
    ("OMEGA500_onset", "subsidence at 500 hPa, onset phase", "hPa day-1"),
    ("FSDS_anom_onset", "shortwave down anomaly, onset phase", "W m-2"),
    ("pre_onset_anomaly", "T anomaly, pre-onset week", "K"),
    ("onset_phase_anomaly", "T anomaly, onset phase", "K"),
    ("onset_warming", "onset warming", "K"),
    ("event_mean_anomaly", "T anomaly, observed event", "K"),
    ("matched", "onset matched (fraction)", ""),
]

# the study period (case.obs.period_windows): the land state before it, then per window (the whole period and its
# observed phases) the temperature, circulation, shortwave and land; continuous targets (mean anomalies)
PERIOD_PRE_METRICS = [("SM_1M_preperiod", "root-zone soil water, before the period", "kg m-2"),
                      ("EF_ATM_preperiod", "evaporative fraction, before the period", ""),
                      ("preperiod_anomaly", "T anomaly, before the period", "K")]
PERIOD_VARIABLES = [("{w}_anomaly", "T anomaly", "K"), ("ridge_eddy_{w}", "eddy ridge", "m"),
                    ("FSDS_anom_{w}", "shortwave down anomaly", "W m-2"), ("OMEGA500_{w}", "subsidence at 500 hPa", "hPa day-1"),
                    ("EF_ATM_{w}", "evaporative fraction", ""), ("SM_1M_{w}", "root-zone soil water", "kg m-2"),
                    ("PRECT_{w}", "precipitation", "mm day-1")]
PHASE_LABELS = {"period": "whole period", "spell": "first episode", "break": "below-threshold break", "onset": "onset phase",
                "late": "sustained heat"}


def add_onset_jump(tab: pd.DataFrame) -> pd.DataFrame:
    """``onset_jump`` = onset-phase anomaly minus below-threshold-break anomaly (the warming from the break into the onset; NaN
    without a break), on a member table or the ERA5 row."""
    tab = tab.copy()
    if {"onset_anomaly", "break_anomaly"} <= set(tab.columns):
        tab["onset_jump"] = tab["onset_anomaly"] - tab["break_anomaly"]
    return tab


def period_metrics(windows: dict) -> list:
    """(column, label, units) of the study period: the land state before it, the onset jump (onset phase minus the
    below-threshold break), then every ``PERIOD_VARIABLES`` entry for the whole period and each phase of ``windows``
    (case.obs.period_windows)."""
    out = list(PERIOD_PRE_METRICS)
    if "break" in windows and "onset" in windows:
        out.append(("onset_jump", "onset jump (onset phase minus below-threshold break)", "K"))
    for w, (a, b) in windows.items():
        if w == "preperiod":
            continue
        span = f"{pd.Timestamp(a):%-d %b}-{pd.Timestamp(b):%-d %b}"
        out += [(c.format(w=w), f"{lab}, {PHASE_LABELS.get(w, w)} ({span})", u) for c, lab, u in PERIOD_VARIABLES]
    return out


RELATION_PREDICTORS = ("ridge_eddy_onset", "EF_ATM_pre", "FSDS_anom_onset", "OMEGA500_onset", "SM_1M_pre")
PERIOD_PREDICTORS = ("ridge_eddy_period", "EF_ATM_preperiod", "FSDS_anom_period", "OMEGA500_period", "SM_1M_preperiod")
# the onset phase with the land state right before it (the below-threshold break) instead of the 16-22 June pre-onset week
ONSET_BREAK_PREDICTORS = ("ridge_eddy_onset", "EF_ATM_break", "FSDS_anom_onset", "OMEGA500_onset", "SM_1M_break")
PREDICTOR_LABELS = {"ridge_eddy_onset": "eddy ridge", "EF_ATM_pre": "pre-onset EF", "FSDS_anom_onset": "shortwave anomaly",
                    "OMEGA500_onset": "subsidence (500 hPa)", "SM_1M_pre": "root-zone soil water",
                    "ridge_eddy_period": "eddy ridge", "EF_ATM_preperiod": "EF before the period",
                    "FSDS_anom_period": "shortwave anomaly", "OMEGA500_period": "subsidence (500 hPa)",
                    "SM_1M_preperiod": "root-zone soil water", "EF_ATM_break": "EF in the below-threshold break",
                    "SM_1M_break": "root-zone soil water"}
# carry-over within the period: (x, y) pairs of member departures (does a warm phase carry into the next ones?)
PERIOD_LINKS = [("spell_anomaly", "break_anomaly"), ("spell_anomaly", "onset_anomaly"), ("break_anomaly", "onset_anomaly"),
                ("onset_anomaly", "late_anomaly"), ("SM_1M_preperiod", "period_anomaly"),
                ("PRECT_break", "SM_1M_onset"), ("SM_1M_break", "onset_anomaly")]


def _seed(*keys) -> int:
    return zlib.crc32("|".join(map(str, keys)).encode())


def member_frame(tab: pd.DataFrame, onset: pd.DataFrame, heat: pd.DataFrame, *, bias: str = "amip") -> pd.DataFrame:
    """One row per configuration, start and member: the circulation-and-land member table of 14 (``tab``, ERA5
    row dropped) with the onset match (``onset``, notebook 04) and the event metrics (``heat``, 05) of ``bias``."""
    key = ["config", "init", "member"]
    m = tab[tab.config != "ERA5"].copy()
    o = onset[onset.bias == bias][key + ["matched"]]
    h = heat[heat.bias == bias][key + ["event_mean_anomaly", "exceedance_days"]]
    for d in (o, h):
        d["init"] = d["init"].astype(str).str[:10]
    m["init"] = m["init"].astype(str).str[:10]
    return m.merge(o, on=key, how="left", validate="one_to_one").merge(h, on=key, how="left", validate="one_to_one")


def _combo(members: pd.DataFrame, weights: dict, metric: str, init: str):
    """sum_c w_c x ensemble mean_c of ``metric`` at ``init``, its standard error (members unpaired) and the
    number of members."""
    d, v = 0.0, 0.0
    for c, w in weights.items():
        x = members.loc[(members.config == c) & (members.init == init), metric].dropna().to_numpy(float)
        d += w * x.mean()
        v += w * w * x.var(ddof=1) / len(x)
    return d, np.sqrt(v)


def attribution(members: pd.DataFrame, designs: dict, metrics, *, contrasts=()) -> pd.DataFrame:
    """Factorial terms of ``designs`` ({name: roles E00, E10, E01, E11}) whose four configurations are present, and
    the two-configuration ``contrasts`` ((a, b): a - b), for every metric: per start and the mean of the starts
    (starts independent), with the standard error, 90 % interval, z and the number of starts sharing the sign of the
    mean."""
    present = set(members.config)
    inits = sorted(members.init.unique())
    jobs = []
    for name, roles in designs.items():
        if not set(roles.values()) <= present:
            continue
        for term, w in TERMS.items():
            jobs.append((name, term, {roles[k]: v for k, v in w.items()}))
    for a, b in contrasts:
        if {a, b} <= present:
            jobs.append(("contrast", f"{config_label(a)} - {config_label(b)}", {a: 1, b: -1}))
    rows = []
    for design, term, w in jobs:
        for metric in metrics:
            if metric not in members:
                continue
            per = [(_combo(members, w, metric, i)) for i in inits]
            for i, (d, se) in zip(inits, per):
                rows.append(dict(design=design, term=term, metric=metric, init=i, diff=d, se=se))
            d = float(np.mean([p[0] for p in per]))
            se = float(np.sqrt(np.sum([p[1] ** 2 for p in per])) / len(per))
            rows.append(dict(design=design, term=term, metric=metric, init="mean of starts", diff=d, se=se,
                             same_sign_starts=int(sum(np.sign(p[0]) == np.sign(d) for p in per))))
    out = pd.DataFrame(rows)
    out["lo"], out["hi"] = out["diff"] - 1.645 * out.se, out["diff"] + 1.645 * out.se
    out["z"] = out["diff"] / out.se
    return out


def _departures(members: pd.DataFrame, cols) -> pd.DataFrame:
    g = members.groupby(["config", "init"])[list(cols)]
    return members[list(cols)] - g.transform("mean")


def member_relations(members: pd.DataFrame, configs, *, y: str = "onset_phase_anomaly", predictors=RELATION_PREDICTORS,
                     n_boot: int = 1000) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Standardized coefficients (per pooled within-SD of each predictor, K) of the multiple regression of ``y`` on
    ``predictors`` over member departures from their configuration-and-start mean, pooled and per configuration,
    with 5-95 % from resampling the members within each configuration and start; and the variance of ``y``
    explained as the predictors are added in order (pooled)."""
    cols = [y, *predictors]
    m = members[members.config.isin(configs)].dropna(subset=cols)
    dep = _departures(m, cols).assign(config=m.config.to_numpy(), init=m.init.to_numpy())
    sd = dep[list(predictors)].std(ddof=1)
    rng = np.random.default_rng(_seed("relations", y, *predictors))

    def fit(d):
        X = (d[list(predictors)] / sd).to_numpy(float)
        return np.linalg.lstsq(X, d[y].to_numpy(float), rcond=None)[0]

    def boot(d):
        groups = list(d.groupby(["config", "init"]).indices.values())   # positions within d
        out = []
        for _ in range(n_boot):
            idx = np.concatenate([rng.choice(g, len(g)) for g in groups])
            out.append(fit(d.iloc[idx]))
        return np.array(out)

    rows = []
    for grp in ["pooled", *configs]:
        d = dep if grp == "pooled" else dep[dep.config == grp]
        if len(d) < len(predictors) + 5:
            continue
        b, bb = fit(d), boot(d)
        for k, p in enumerate(predictors):
            rows.append(dict(group=grp, predictor=p, n=len(d), coef=b[k], lo=np.quantile(bb[:, k], 0.05),
                             hi=np.quantile(bb[:, k], 0.95), sd=sd[p]))
    r2 = []
    tot = float((dep[y] ** 2).sum())
    for k in range(1, len(predictors) + 1):
        X = dep[list(predictors[:k])].to_numpy(float)
        res = dep[y].to_numpy(float) - X @ np.linalg.lstsq(X, dep[y].to_numpy(float), rcond=None)[0]
        r2.append(dict(predictors=" + ".join(PREDICTOR_LABELS.get(p, p) for p in predictors[:k]), added=predictors[k - 1],
                       r2=1 - float((res ** 2).sum()) / tot))
    r2 = pd.DataFrame(r2)
    r2["r2_added"] = r2.r2.diff().fillna(r2.r2)
    return pd.DataFrame(rows), r2


def member_links(members: pd.DataFrame, configs, pairs=PERIOD_LINKS, *, n_boot: int = 1000) -> pd.DataFrame:
    """Correlation of member departures (from their configuration-and-start mean) for each (x, y) of ``pairs``,
    pooled and per configuration, with 5-95 % from resampling the members within each configuration and start:
    whether a warm phase carries into the next within the ensembles (associations, not causation)."""
    rows = []
    for x, y in pairs:
        if x not in members or y not in members:
            continue
        m = members[members.config.isin(configs)].dropna(subset=[x, y])
        dep = _departures(m, [x, y]).assign(config=m.config.to_numpy(), init=m.init.to_numpy())
        rng = np.random.default_rng(_seed("member_links", x, y))
        for grp in ["pooled", *configs]:
            d = dep if grp == "pooled" else dep[dep.config == grp]
            if len(d) < 10:
                continue
            groups = list(d.groupby(["config", "init"]).indices.values())
            xv, yv = d[x].to_numpy(float), d[y].to_numpy(float)
            bb = []
            for _ in range(n_boot):
                idx = np.concatenate([rng.choice(g, len(g)) for g in groups])
                bb.append(np.corrcoef(xv[idx], yv[idx])[0, 1])
            rows.append(dict(x=x, y=y, group=grp, n=len(d), r=float(np.corrcoef(xv, yv)[0, 1]),
                             lo=float(np.quantile(bb, 0.05)), hi=float(np.quantile(bb, 0.95))))
    return pd.DataFrame(rows)


def residual_decomposition(members: pd.DataFrame, era5: pd.Series, dec: pd.DataFrame, configs, *,
                           ridge: str = "ridge_eddy", shortwave: str = "FSDS_anom_onset", bracket=None,
                           n_boot: int = 1000) -> tuple[pd.DataFrame, dict]:
    """Bridge 3: the bridge-2 residual (``dec``, notebook 15) split into a shortwave part beyond the ridge and EF and
    what is left. Within fits (member departures, configurations pooled): F = g ridge/10 + h EF/0.1 + F_perp and
    T = a' ridge/10 + b' EF/0.1 + c F_perp/10 (F in W m-2, c in K per 10 W m-2). Per configuration and start (and
    the mean of the starts): F_perp error = dF - g d ridge/10 - h d EF/0.1 (ensemble mean minus ERA5), shortwave part
    = c x F_perp error, residual left = bridge-2 residual - shortwave part; with ``bracket``
    (``bridge_reference_bracket.csv``) also under the `control-based` reference (notebook 15, section 5c). 5-95 % of the shortwave part from
    resampling the members within configuration and start (refitting g, h, c). Returns the table and the fit."""
    rc = f"{ridge}_onset"
    cols = ["onset_phase_anomaly", rc, "EF_ATM_pre", shortwave]
    m = members[members.config.isin(configs)].dropna(subset=cols)
    dep = _departures(m, cols).assign(config=m.config.to_numpy(), init=m.init.to_numpy())

    def fit(d):
        Z = np.column_stack([d[rc] / 10, d.EF_ATM_pre / 0.1])
        gh = np.linalg.lstsq(Z, d[shortwave].to_numpy(float), rcond=None)[0]
        fperp = d[shortwave].to_numpy(float) - Z @ gh
        X = np.column_stack([Z, fperp / 10])
        abc = np.linalg.lstsq(X, d.onset_phase_anomaly.to_numpy(float), rcond=None)[0]
        return dict(g=gh[0], h=gh[1], a=abc[0], b=abc[1], c=abc[2],
                    fperp_sd=float(np.std(fperp, ddof=1)), n=len(d))

    f0 = fit(dep)
    rng = np.random.default_rng(_seed("bridge3", ridge, shortwave))
    groups = [g for g in dep.groupby(["config", "init"]).indices.values()]
    fb = [fit(dep.iloc[np.concatenate([rng.choice(g, len(g)) for g in groups])]) for _ in range(n_boot)]
    ens = m.groupby(["config", "init"])[cols].mean()
    rows = []
    for c in configs:
        if c not in ens.index.get_level_values(0):
            continue
        per = []
        for init, r in ens.loc[c].iterrows():
            d_r, d_e, d_f = r[rc] - era5[rc], r.EF_ATM_pre - era5.EF_ATM_pre, r[shortwave] - era5[shortwave]

            def part(f):
                return f["c"] * (d_f - f["g"] * d_r / 10 - f["h"] * d_e / 0.1) / 10

            per.append((init, d_f, d_f - f0["g"] * d_r / 10 - f0["h"] * d_e / 0.1, part(f0), np.array([part(f) for f in fb])))
        for init, d_f, fperp, sw, swb in per + [("mean of starts", np.mean([p[1] for p in per]), np.mean([p[2] for p in per]),
                                                np.mean([p[3] for p in per]), np.mean([p[4] for p in per], 0))]:
            dd = dec[(dec.config == c) & (dec.init == init)]
            if dd.empty:
                continue
            dd = dd.iloc[0]
            row = dict(config=c, init=init, shortwave_error=d_f, fperp_error=fperp, shortwave_part=sw,
                       shortwave_lo=np.quantile(swb, 0.05), shortwave_hi=np.quantile(swb, 0.95),
                       error_amip=dd.error, ridge_part=dd.ridge_part, EF_part=dd.EF_part, residual_amip=dd.residual,
                       left_amip=dd.residual - sw)
            if bracket is not None:
                b = bracket[(bracket.config == c) & (bracket.init == init) & (bracket.reference == "control-based")]
                if not b.empty:
                    row.update(error_control=b.error.iloc[0], residual_control=b.residual.iloc[0],
                               left_control=b.residual.iloc[0] - sw)
            rows.append(row)
    fitinfo = dict(f0, c_lo=float(np.quantile([f["c"] for f in fb], 0.05)), c_hi=float(np.quantile([f["c"] for f in fb], 0.95)),
                   g_lo=float(np.quantile([f["g"] for f in fb], 0.05)), g_hi=float(np.quantile([f["g"] for f in fb], 0.95)),
                   era5_shortwave=float(era5[shortwave]))
    return pd.DataFrame(rows), fitinfo


# ---------------------------------------------------------------------------
# Figures (house style: lettered closed panels, one boxed legend at the bottom, no overall title)
# ---------------------------------------------------------------------------
_TERM_COLORS = {"A": "#d95f02", "L": "#1b9e77", "I": "#7570b3", "total": "k"}
_CONTRAST_COLOR = "#a6761d"


def plot_attribution(cfg, att: pd.DataFrame, metrics=SYNTHESIS_METRICS, *, design: str = "lnd_vs_atm",
                     contrasts: bool = True, title=None, figsize=None):
    """One panel per metric: A, L, I and the total of ``design`` and (``contrasts``) the single contrasts, each start
    (small grey) and the mean of the starts (large, 90 %). Leave the contrasts out when one of them is the design's
    total (the strategy design: E3SM-DART/DART - E3SM-ERA5/DATM)."""
    metrics = [m for m in metrics if m[0] in set(att.metric)]
    ncol = 4
    nrow = -(-len(metrics) // ncol)
    fig, axes = _panel_grid(nrow, ncol, figsize=figsize, sharex=True, dates=False, aspect=0.62)
    terms = list(TERMS) + ([t for t in att[att.design == "contrast"].term.unique()] if contrasts else [])
    for k, (col, label, units) in enumerate(metrics):
        ax = axes.flat[k]
        for i, term in enumerate(terms):
            d = att[(att.metric == col) & (att.term == term) & ((att.design == design) | (att.design == "contrast"))]
            if d.empty:
                continue
            s = d[d.init != "mean of starts"]
            ax.plot(i - 0.18 + 0.12 * np.arange(len(s)) / max(len(s) - 1, 1), s["diff"], ".", color="0.55",
                    ms=8 * _lw(1.0), zorder=2)
            p = d[d.init == "mean of starts"].iloc[0]
            col_t = _TERM_COLORS.get(term, _CONTRAST_COLOR)
            ax.errorbar(i + 0.1, p["diff"], yerr=[[p["diff"] - p.lo], [p.hi - p["diff"]]], fmt="o", color=col_t,
                        ms=11 * _lw(1.0), mec="k", mew=_lw(0.8), capsize=4 * _lw(1.0), lw=_lw(1.8), zorder=3)
        _style_panel(ax, cfg, f"({chr(97 + k)}) {label}", units, zero=True, dates=False)
        ax.set_xticks(range(len(terms)))
        ax.set_xticklabels([{"total": "total"}.get(t, t) if t in TERMS else "DART-ERA5" for t in terms])
        ax.set_xlim(-0.6, len(terms) - 0.4)
    for ax in axes.flat[len(metrics):]:
        ax.set_visible(False)
    for k in range(max(0, len(metrics) - ncol), len(metrics)):     # panels with no panel below: their own x labels
        if k + ncol >= len(metrics):
            axes.flat[k].tick_params(labelbottom=True)
    handles = [_marker("o", _TERM_COLORS[t], TERM_LABELS[t], ms=11) for t in TERMS]
    if contrasts:
        handles.append(_marker("o", _CONTRAST_COLOR, "E3SM-DART/DART - E3SM-ERA5/DATM", ms=11))
    handles += [_marker(".", "0.55", "one start", ms=9), _line("k", "mean of starts, 90 %", lw=1.8)]
    _shared_legend(fig, handles, title)
    return fig


def plot_relations(cfg, coefs: pd.DataFrame, r2: pd.DataFrame, configs, styles: dict, *, target: str = "onset-phase",
                   title=None, figsize=None):
    """(a) Standardized coefficients of the ``target`` temperature (K per within-SD), pooled and per configuration;
    (b) variance explained as the predictors are added."""
    from util.heatwave_history import temperature_name
    fig, axes = _panel_grid(1, 2, figsize=figsize, dates=False, aspect=0.62, sharex=False, width_ratios=[1.6, 1])
    ax = axes[0, 0]
    preds = list(dict.fromkeys(coefs.predictor))
    groups = ["pooled", *[c for c in configs if c in set(coefs.group)]]
    for j, g in enumerate(groups):
        d = coefs[coefs.group == g].set_index("predictor").reindex(preds)
        off = (j - (len(groups) - 1) / 2) * 0.12
        col = "k" if g == "pooled" else styles.get(g, {}).get("color", "0.4")
        ax.errorbar(np.arange(len(preds)) + off, d.coef, yerr=[d.coef - d.lo, d.hi - d.coef], fmt="o" if g == "pooled" else "s",
                    color=col, ms=(11 if g == "pooled" else 7) * _lw(1.0), mec="k", mew=_lw(0.6), capsize=3 * _lw(1.0),
                    lw=_lw(1.6))
    ax.set_xticks(range(len(preds)))
    ax.set_xticklabels([PREDICTOR_LABELS.get(p, p).replace(" (", "\n(") for p in preds])
    _style_panel(ax, cfg, f"(a) {target} {temperature_name(cfg)} per within-SD of each predictor", "K", zero=True, dates=False)
    ax = axes[0, 1]
    ax.bar(range(len(r2)), r2.r2_added, color="0.55", edgecolor="k", lw=_lw(0.8))
    ax.plot(range(len(r2)), r2.r2, "o-", color="k", lw=_lw(1.8), ms=9 * _lw(1.0))
    ax.set_xticks(range(len(r2)))
    ax.set_xticklabels(["+" + PREDICTOR_LABELS.get(p, p).split(" (")[0] for p in r2.added], rotation=30, ha="right")
    ax.set_ylim(0, 1)
    _style_panel(ax, cfg, "(b) variance explained (pooled)", "fraction", dates=False)
    handles = [_marker("o", "k", "pooled", ms=11)] + [_marker("s", styles.get(c, {}).get("color", "0.4"), config_label(c), ms=8)
                                                      for c in groups[1:]]
    handles += [_patch("0.55", "added by the predictor"), _line("k", "cumulative", lw=1.8)]
    _shared_legend(fig, handles, title)
    return fig


def plot_synthesis(cfg, res: pd.DataFrame, brk: pd.DataFrame, configs, *, control: str = "CLIM_BASE", title=None,
                   figsize=None):
    """Onset-phase temperature error against ERA5 per configuration (mean of the starts): the error under the three
    references (none, amip, control-based), and the `amip` error split into the ridge, EF, shortwave (beyond ridge
    and EF) parts and what is left; the drift-free control (for which `amip` is exact) first."""
    order = [control] + [c for c in configs if c != control]
    order = [c for c in order if c in set(res.config)]
    from util.heatwave_history import PANEL_WIDTH, temperature_name
    fig, axes = _panel_grid(1, 1, figsize=figsize, dates=False, aspect=0.42, panel_width=2.0 * PANEL_WIDTH)
    ax = axes[0, 0]
    r = res[res.init == "mean of starts"].set_index("config")
    b = brk[brk.init == "mean of starts"]
    parts = [("ridge_part", "#7b3294", "ridge"), ("EF_part", "#4d9221", "pre-onset EF"),
             ("shortwave_part", "#f2c14e", "shortwave beyond ridge and EF"), ("left_control", "0.7", "left")]
    for i, c in enumerate(order):
        bottom = 0.0
        for col, color, _ in parts[:-1]:                     # stacked: ridge, EF, shortwave
            v = r.loc[c, col]
            ax.bar(i + 0.05, v, bottom=bottom, width=0.3, color=color, edgecolor="k", lw=_lw(0.6), zorder=2)
            bottom += v
        ax.bar(i + 0.33, r.loc[c, parts[-1][0]], width=0.16, color=parts[-1][1], edgecolor="k", lw=_lw(0.6), zorder=2)
        for ref, mk, mfc in (("none", "^", "w"), ("amip", "s", "k"), ("control-based", "o", "w")):
            e = b[(b.config == c) & (b.reference == ref)]
            if not e.empty:
                ax.plot(i - 0.22, e.error.iloc[0], mk, color="k", mfc=mfc, ms=11 * _lw(1.0), mew=_lw(1.4), zorder=3)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([config_label(c).replace("E3SM-", "E3SM-\n") + ("\n(drift-free)" if c == control else "")
                        for c in order])
    lo = min(b.error.min(), (r[[p[0] for p in parts]].clip(upper=0).sum(1)).min())
    ax.set_ylim(lo - 0.4, 0.3)
    _style_panel(ax, cfg, "", f"onset-phase {temperature_name(cfg)}, model - ERA5 (K)", zero=True, dates=False,
                 grid="y")
    handles = [_marker("^", "k", "error, none (no bias carried)", mfc="w", ms=10),
               _marker("s", "k", "error, amip (AMIP bias carried)", ms=10),
               _marker("o", "k", "error, control-based (all excess = drift)", mfc="w", ms=10)]
    handles += [_patch(color, label) for _, color, label in parts]
    _shared_legend(fig, handles, title, ncol=4)
    return fig


# --------------------------------------------------------------------------
# Satellite check of the observed shortwave anomaly (step 4)
# --------------------------------------------------------------------------
CERES_FILE = "CERES_EBAF/raw_data/monthly/CERES_EBAF_Ed4.1_Subset_200003-202112.nc"   # relative to the observation root
CERES_VARIABLES = {"all": "sfc_sw_down_all_mon", "clear": "sfc_sw_down_clr_t_mon"}
ERA5_DAILY = "ERA5/1x1/daily/ERA5.daily.en00.{var}.{year}01-{year}12.nc"
ERA5_VARIABLES = {"all": "FSDS", "clear": "FSDSC"}
CERES_DAILY = "CERES_EBAF/1x1/daily/CERES_SYN1deg.daily.{year}*.nc"   # SYN1deg-Day Ed4B, 1 May-31 Aug
CERES_DAILY_VARIABLES = {"all": "FSDS", "clear": "FSDSC"}
SKY_LABELS = {"all": "all-sky", "clear": "clear-sky", "cloud": "cloud effect (all minus clear)"}


def _sky(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    df["cloud"] = df["all"] - df["clear"]
    return df


def shortwave_check(observation_root, land_support_dir, region: dict, *, years=(2001, 2018), clim_years=(2001, 2014),
                    exclude_years=(2012,), target: int = 2012, months=(5, 6, 7, 8), windows: dict | None = None):
    """Surface downward shortwave over ``region`` (land) from CERES EBAF Ed4.1 (monthly) and ERA5 (daily, averaged to
    months): all-sky, clear-sky and their difference (the cloud effect). Anomalies of each product against its own
    calendar-month climatology over ``clim_years`` without ``exclude_years`` (the anomaly the study uses for ERA5).

    Returns ``monthly`` (year, month, product, sky: value, anomaly) for ``years`` and ``months``; ``summary`` for
    ``target`` (each month and product: anomaly, rank among ``years``, interannual SD, and the ERA5 - CERES
    correlation of the anomalies over ``years``); ``daily`` the daily anomalies of ``target`` (columns product, sky;
    ERA5 and, when the archive holds it, CERES SYN1deg-Day) against the calendar-day mean over the climatology years
    (15-day running); ``windows``: the mean anomaly over each of ``windows`` ({name: (start, end)}) per product
    against that daily climatology and against the study's (monthly means interpolated between mid-month values);
    ``skill``: ERA5 against CERES daily anomalies in ``months`` (correlation, RMSE, mean difference), all years and
    the target year."""
    import xarray as xr
    from pathlib import Path
    from util.fcst_init_data import region_masks
    from util.heatwave_case import region_mean, region_weights

    root = Path(observation_root)
    base = [y for y in range(clim_years[0], clim_years[1] + 1) if y not in exclude_years]
    with xr.open_dataset(root / CERES_FILE) as ds:
        w = region_weights(region_masks([region], ds.lat.values, ds.lon.values,
                                        land_support_dir=land_support_dir).isel(region=0, drop=True))
        cer = pd.DataFrame({k: region_mean(ds[v], w).load().to_series() for k, v in CERES_VARIABLES.items()})
    cer.index = pd.MultiIndex.from_arrays([cer.index.year, cer.index.month], names=["year", "month"])
    days = {}
    for k, v in ERA5_VARIABLES.items():
        parts = []
        for y in range(years[0], years[1] + 1):
            with xr.open_dataset(root / ERA5_DAILY.format(var=v, year=y)) as ds:
                parts.append(region_mean(ds[v], w).load().to_series())
        days[k] = pd.concat(parts)
    days = _sky(pd.DataFrame(days))
    era = days.groupby([days.index.year, days.index.month]).mean()
    era.index.names = ["year", "month"]
    rows = []
    for name, df in (("CERES", _sky(cer)), ("ERA5", era)):
        df = df[df.index.get_level_values("year").isin(range(years[0], years[1] + 1))
                & df.index.get_level_values("month").isin(months)]
        clim = df[df.index.get_level_values("year").isin(base)].groupby(level="month").mean()
        an = df - clim.reindex(df.index.get_level_values("month")).set_axis(df.index)
        for sky in ("all", "clear", "cloud"):
            rows.append(pd.DataFrame({"product": name, "sky": sky, "value": df[sky], "anomaly": an[sky]}).reset_index())
    monthly = pd.concat(rows, ignore_index=True)
    out = []
    for (mon, sky), g in monthly.groupby(["month", "sky"]):
        wide = g.pivot(index="year", columns="product", values="anomaly")
        r = wide.drop(index=target).corr().loc["ERA5", "CERES"]
        for prod in ("CERES", "ERA5"):
            s = wide[prod]
            out.append(dict(month=mon, sky=sky, product=prod, anomaly=s[target], rank=int((s >= s[target]).sum()),
                            n_years=int(s.notna().sum()), sd=s.drop(index=target).std(), corr_era5_ceres=r,
                            mean_difference_era5_ceres=float((g[g["product"] == "ERA5"].set_index("year").value
                                                              - g[g["product"] == "CERES"].set_index("year").value).mean())))
    summary = pd.DataFrame(out)
    prods = {"ERA5": days}
    ceres_days = _ceres_daily(root, w, years)
    if ceres_days is not None:
        prods["CERES"] = ceres_days
    anom, interp_anom = {}, {}
    for name, d in prods.items():
        anom[name], interp_anom[name] = _daily_anomalies(d, base)
    daily = pd.concat({n: a[a.index.year == target] for n, a in anom.items()}, axis=1, names=["product", "sky"])
    win = []
    for n, (a, b) in (windows or {}).items():
        a, b = pd.Timestamp(a), pd.Timestamp(b)
        for name in prods:
            for s in ("all", "clear", "cloud"):
                win.append(dict(window=n, start=a.date(), end=b.date(), product=name, sky=s,
                                anomaly_daily_clim=anom[name].loc[a:b, s].mean(),
                                anomaly_monthly_clim=interp_anom[name].loc[a:b, s].mean()))
    skill = []
    if "CERES" in anom:
        for s in ("all", "clear", "cloud"):
            x = pd.concat([anom["ERA5"][s], anom["CERES"][s]], axis=1, keys=["ERA5", "CERES"]).dropna()
            x = x[x.index.month.isin(months)]
            for label, sel in (("all years", x), (str(target), x[x.index.year == target])):
                skill.append(dict(years=label, sky=s, n_days=len(sel), corr=sel.ERA5.corr(sel.CERES),
                                  rmse=float(np.sqrt(((sel.ERA5 - sel.CERES) ** 2).mean())),
                                  mean_difference=float((sel.ERA5 - sel.CERES).mean())))
    return monthly, summary, daily, pd.DataFrame(win), pd.DataFrame(skill)


def _ceres_daily(root, w, years):
    """Regional daily CERES SYN1deg (all, clear, cloud) from the archive's 1x1 daily files, or None if absent."""
    import xarray as xr
    from util.heatwave_case import region_mean
    files = [f for y in range(years[0], years[1] + 1) for f in sorted(root.glob(CERES_DAILY.format(year=y)))]
    if not files:
        return None
    parts = []
    for f in files:
        with xr.open_dataset(f) as ds:
            parts.append(pd.DataFrame({k: region_mean(ds[v], w).load().to_series()
                                       for k, v in CERES_DAILY_VARIABLES.items()}))
    return _sky(pd.concat(parts).sort_index())


def _daily_anomalies(days: pd.DataFrame, base):
    """Anomalies of a daily regional series against (1) the calendar-day mean over ``base`` years, 15-day running
    mean, and (2) the study's climatology (``fcst_init_data.reference_climatology``, source "monthly"): calendar-month
    means interpolated linearly between mid-month values, which near the solstice runs below the daily one."""
    inb = days.index.year.isin(base)
    clim = days[inb].groupby(days.index.dayofyear[inb]).mean()
    clim = clim.reindex(range(1, 367)).rolling(15, center=True, min_periods=8).mean()
    daily = days - clim.reindex(days.index.dayofyear).set_axis(days.index)
    mon = days[inb].groupby(days.index.month[inb]).mean()
    out = []
    for y in sorted(set(days.index.year)):
        idx = days.index[days.index.year == y]
        mid = pd.DatetimeIndex([pd.Timestamp(y, m, 1) + (pd.Timestamp(y, m, 1) + pd.offsets.MonthEnd(0)
                                                         - pd.Timestamp(y, m, 1)) / 2 for m in mon.index])
        out.append(mon.set_axis(mid).reindex(mid.union(idx)).interpolate("time").reindex(idx))
    return daily, days - pd.concat(out)


_PRODUCT_STYLE = {"ERA5": dict(color="k", marker="o"), "CERES": dict(color="#e66101", marker="s")}


def plot_shortwave_check(cfg, monthly: pd.DataFrame, summary: pd.DataFrame, daily: pd.DataFrame, *, target: int = 2012,
                         month: int = 6, windows: dict | None = None, title=None, figsize=None):
    """(a, b) ERA5 against CERES regional shortwave anomaly in ``month`` of every year (all-sky, clear-sky; the target
    year a star); (c) the target year's monthly anomalies by product and sky; (d) the ERA5 daily anomaly of the target
    year and of CERES SYN1deg-Day when present (else the CERES monthly anomaly as steps), onset windows shaded.
    Panels (a)-(c) use CERES EBAF (monthly)."""
    import calendar as cal
    fig, axes = _panel_grid(2, 2, figsize=figsize, dates=False, sharex=False, aspect=0.8)
    for ax, sky, letter in ((axes[0, 0], "all", "a"), (axes[0, 1], "clear", "b")):
        g = monthly[(monthly.month == month) & (monthly.sky == sky)].pivot(index="year", columns="product",
                                                                            values="anomaly")
        o = g.drop(index=target)
        ax.plot(o.CERES, o.ERA5, "o", color="0.35", ms=8 * _lw(1.0), zorder=3)
        ax.plot(g.CERES[target], g.ERA5[target], "*", color="#d7191c", mec="k", ms=20 * _lw(1.0), zorder=4)
        lim = np.nanmax(np.abs(g.values)) * 1.15
        ax.plot([-lim, lim], [-lim, lim], color="0.55", lw=_lw(1.0), ls="--", zorder=1)
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        r = summary[(summary.month == month) & (summary.sky == sky)].corr_era5_ceres.iloc[0]
        ax.text(0.04, 0.95, f"r = {r:.2f} (without {target})", transform=ax.transAxes, va="top")
        _style_panel(ax, cfg, f"({letter}) {SKY_LABELS[sky]}, {cal.month_name[month]}", "ERA5 anomaly (W/m2)",
                     dates=False, xlabel="CERES anomaly (W/m2)")
        ax.axhline(0, color="0.8", lw=_lw(0.8), zorder=1)
        ax.axvline(0, color="0.8", lw=_lw(0.8), zorder=1)
    ax = axes[1, 0]
    s = summary.set_index(["month", "sky", "product"])
    mons = sorted(summary.month.unique())
    skies = ("all", "clear", "cloud")
    hatches = {"all": None, "clear": "//", "cloud": ".."}
    width = 0.13
    for i, mon in enumerate(mons):
        for j, sky in enumerate(skies):
            for k, prod in enumerate(("ERA5", "CERES")):
                x = i + (j * 2 + k - 2.5) * width
                ax.bar(x, s.loc[(mon, sky, prod), "anomaly"], width=width, color=_PRODUCT_STYLE[prod]["color"],
                       hatch=hatches[sky], edgecolor="w" if prod == "ERA5" else "k", lw=_lw(0.5), zorder=2,
                       alpha=0.85)
    ax.set_xticks(range(len(mons)))
    ax.set_xticklabels([cal.month_abbr[m] for m in mons])
    _style_panel(ax, cfg, f"(c) {target} monthly anomaly", "W/m2", zero=True, dates=False, grid="y")
    ax = axes[1, 1]
    a0, a1 = (pd.Timestamp(x) for x in getattr(cfg, "obs_period", (daily.index[0], daily.index[-1])))
    sel = daily.loc[a0:a1]
    for n, (a, b) in (windows or {}).items():
        ax.axvspan(pd.Timestamp(a), pd.Timestamp(b) + pd.Timedelta(days=1), color="#f2c14e" if n == "onset" else "0.88",
                   zorder=0)
    have = [p for p in ("ERA5", "CERES") if p in sel.columns.get_level_values("product")]
    for prod in have:
        col = _PRODUCT_STYLE[prod]["color"]
        ax.plot(sel.index, sel[(prod, "all")], color=col, lw=_lw(1.8), zorder=3)
        ax.plot(sel.index, sel[(prod, "clear")], color=col, lw=_lw(1.2), ls="--", zorder=3)
    if "CERES" not in have:                                  # no daily CERES: its monthly anomalies as steps
        c = monthly[(monthly["product"] == "CERES") & (monthly.year == target)]
        for sky, ls in (("all", "-"), ("clear", "--")):
            for _, row in c[c.sky == sky].iterrows():
                a = pd.Timestamp(target, int(row.month), 1)
                ax.plot([a, a + pd.offsets.MonthBegin(1)], [row.anomaly] * 2, color=_PRODUCT_STYLE["CERES"]["color"],
                        lw=_lw(3.0), ls=ls, zorder=4)
    import matplotlib.dates as mdates
    ax.set_xlim(a0, a1 + pd.Timedelta(days=1))
    ax.xaxis.set_major_locator(mdates.DayLocator(bymonthday=[1, 15]))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%-d %b"))
    _style_panel(ax, cfg, f"(d) {target} daily anomaly" + (" (CERES SYN1deg)" if "CERES" in have else ""),
                 "W/m2", zero=True, dates=False)
    handles = [_marker("*", "#d7191c", str(target), ms=14), _marker("o", "0.35", "other years", ms=8),
               _patch(_PRODUCT_STYLE["ERA5"]["color"], "ERA5"), _patch(_PRODUCT_STYLE["CERES"]["color"], "CERES"),
               _patch("w", "all-sky", edgecolor="k"), _patch("w", "clear-sky", hatch="//", edgecolor="k"),
               _patch("w", "cloud effect", hatch="..", edgecolor="k"),
               _line("0.3", "daily all-sky"), _line("0.3", "daily clear-sky", ls="--", lw=1.4)]
    if "CERES" not in have:
        handles.append(_line(_PRODUCT_STYLE["CERES"]["color"], "CERES monthly", lw=3.0))
    if windows:
        handles += [_patch("0.88", "week before the sustained episode"), _patch("#f2c14e", "onset phase")]
    _shared_legend(fig, handles, title, ncol=4)
    return fig


# --------------------------------------------------------------------------
# What dims the CERES clear sky late in the onset: aerosol or water vapour (step 4b)
# --------------------------------------------------------------------------
CLEAR_SKY_VARIABLES = {"clear": "FSDSC", "pristine": "FSDSP", "AOD": "AOD550", "PW": "PW"}
CLEAR_SKY_LABELS = {"clear": "clear-sky", "pristine": "pristine (no cloud, no aerosol)",
                    "aerosol": "aerosol effect (clear minus pristine)", "AOD": "aerosol optical depth, 0.55 um",
                    "PW": "precipitable water (cm)"}


def clear_sky_check(observation_root, land_support_dir, region: dict, *, years=(2001, 2018), clim_years=(2001, 2014),
                    exclude_years=(2012,), target: int = 2012, windows: dict | None = None):
    """Split the CERES SYN1deg-Day clear-sky surface shortwave over ``region`` (land) into the pristine flux (no cloud,
    no aerosol; moved by water vapour and insolation) and the aerosol effect (clear minus pristine), with the MATCH
    aerosol optical depth and the precipitable water that enter the flux calculation. ERA5 uses a fixed aerosol
    climatology, so a clear-sky dimming that sits in the aerosol effect is one ERA5 cannot have.

    Returns ``daily`` (the target year: value, climatology and anomaly of each quantity; climatology = calendar-day
    mean over ``clim_years`` without ``exclude_years``, 15-day running; and the 10th and 90th percentiles of the
    climatology years' daily values) and ``table``: for each of ``windows`` ({name: (start, end)}, dates of the target
    year) the target-year anomaly of each quantity, its rank among ``years`` (the same calendar window in each year)
    and the interannual SD of the window mean."""
    import xarray as xr
    from pathlib import Path
    from util.fcst_init_data import region_masks
    from util.heatwave_case import region_mean, region_weights

    root = Path(observation_root)
    files = [f for y in range(years[0], years[1] + 1) for f in sorted(root.glob(CERES_DAILY.format(year=y)))]
    if not files:
        raise FileNotFoundError(f"no CERES SYN1deg daily files under {root}")
    parts, w = [], None
    for f in files:
        with xr.open_dataset(f) as ds:
            missing = [v for v in CLEAR_SKY_VARIABLES.values() if v not in ds]
            if missing:
                raise KeyError(f"{f.name} lacks {missing}: rebuild with CERES_EBAF/scripts/process_syn1deg_daily.py --force")
            if w is None:
                w = region_weights(region_masks([region], ds.lat.values, ds.lon.values,
                                                land_support_dir=land_support_dir).isel(region=0, drop=True))
            parts.append(pd.DataFrame({k: region_mean(ds[v], w).load().to_series()
                                       for k, v in CLEAR_SKY_VARIABLES.items()}))
    days = pd.concat(parts).sort_index()
    days["aerosol"] = days["clear"] - days["pristine"]
    days = days[["clear", "pristine", "aerosol", "AOD", "PW"]]
    base = [y for y in range(clim_years[0], clim_years[1] + 1) if y not in exclude_years]
    anom, _ = _daily_anomalies(days, base)
    clim = days - anom
    inb = days.index.year.isin(base)
    q = days[inb].groupby(days.index.dayofyear[inb]).quantile([0.1, 0.9]).unstack()
    t = days.index.year == target
    doy = days.index[t].dayofyear
    daily = pd.concat({"value": days[t], "climatology": clim[t], "anomaly": anom[t],
                       "p10": q.xs(0.1, axis=1, level=1).reindex(doy).set_axis(days.index[t]),
                       "p90": q.xs(0.9, axis=1, level=1).reindex(doy).set_axis(days.index[t])}, axis=1,
                      names=["statistic", "quantity"])
    rows = []
    for n, (a, b) in (windows or {}).items():
        a, b = pd.Timestamp(a), pd.Timestamp(b)
        per_year = {}
        for y in range(years[0], years[1] + 1):
            ya, yb = a.replace(year=y), b.replace(year=y)
            per_year[y] = anom.loc[ya:yb].mean()
        per_year = pd.DataFrame(per_year).T
        for qn in days.columns:
            s = per_year[qn].dropna()
            rows.append(dict(window=n, start=a.date(), end=b.date(), quantity=qn, anomaly=s[target],
                             climatology=clim.loc[a:b, qn].mean(), rank=int((s >= s[target]).sum()), n_years=len(s),
                             sd=s.drop(index=target).std()))
    return daily, pd.DataFrame(rows)


def plot_clear_sky_check(cfg, daily: pd.DataFrame, *, era5_clear: pd.Series | None = None, windows: dict | None = None,
                         title=None, figsize=None):
    """(a) Target-year daily anomalies of the CERES clear-sky surface shortwave, its pristine part and the aerosol
    effect (clear minus pristine), and ERA5 clear-sky when given; (b) aerosol optical depth and (c) precipitable
    water of the target year against the climatology (line) and its 10-90 % daily range (band). Windows shaded."""
    import matplotlib.dates as mdates
    fig, axes = _panel_grid(1, 3, figsize=figsize, dates=False, sharex=True, aspect=0.75)
    a0, a1 = (pd.Timestamp(x) for x in getattr(cfg, "obs_period", (daily.index[0], daily.index[-1])))
    d = daily.loc[a0:a1]
    cer = _PRODUCT_STYLE["CERES"]["color"]
    for ax in axes[0]:
        for n, (a, b) in (windows or {}).items():
            ax.axvspan(pd.Timestamp(a), pd.Timestamp(b) + pd.Timedelta(days=1),
                       color="#f2c14e" if n == "onset" else "0.88", zorder=0, lw=0)
    ax = axes[0, 0]
    ax.plot(d.index, d[("anomaly", "clear")], color=cer, lw=_lw(2.0), zorder=3)
    ax.plot(d.index, d[("anomaly", "pristine")], color="#5e3c99", lw=_lw(1.6), ls="--", zorder=3)
    ax.plot(d.index, d[("anomaly", "aerosol")], color="#1a9641", lw=_lw(1.8), zorder=3)
    if era5_clear is not None:
        e = era5_clear.loc[a0:a1]
        ax.plot(e.index, e, color="k", lw=_lw(1.4), ls=":", zorder=3)
    _style_panel(ax, cfg, "(a) clear-sky surface shortwave anomaly", "W/m2", zero=True, dates=False)
    for ax, qn, letter in ((axes[0, 1], "AOD", "b"), (axes[0, 2], "PW", "c")):
        ax.fill_between(d.index, d[("p10", qn)], d[("p90", qn)], color="0.85", lw=0, zorder=1)
        ax.plot(d.index, d[("climatology", qn)], color="0.4", lw=_lw(1.4), zorder=2)
        ax.plot(d.index, d[("value", qn)], color=cer, lw=_lw(2.0), zorder=3)
        _style_panel(ax, cfg, f"({letter}) {CLEAR_SKY_LABELS[qn]}", "", dates=False)
    for ax in axes[0]:
        ax.set_xlim(a0, a1 + pd.Timedelta(days=1))
        ax.xaxis.set_major_locator(mdates.DayLocator(bymonthday=[1, 15]))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%-d %b"))
    handles = [_line(cer, "CERES clear-sky / 2012 value", lw=2.0), _line("#5e3c99", "CERES pristine", ls="--"),
               _line("#1a9641", "CERES aerosol effect"), _line("0.4", "climatology", lw=1.4),
               _patch("0.85", "10-90 % of daily values")]
    if era5_clear is not None:
        handles.insert(3, _line("k", "ERA5 clear-sky", ls=":", lw=1.4))
    if windows:
        handles += [_patch("0.88", "week before the sustained episode"), _patch("#f2c14e", "onset phase")]
    _shared_legend(fig, handles, title, ncol=4)
    return fig



def plot_period_attribution(cfg, att: pd.DataFrame, windows: dict, *, design: str = "lnd_vs_atm",
                            variables=("{w}_anomaly", "ridge_eddy_{w}", "FSDS_anom_{w}", "EF_ATM_{w}", "SM_1M_{w}", "PRECT_{w}"),
                            title=None, figsize=None):
    """One panel per variable: A, L, I and the total of ``design`` (mean of the starts, 90 %; each start small grey)
    for every phase of the study period and the whole period (x), the window dates on the axis."""
    names = [w for w in windows if w not in ("preperiod", "period")] + ["period"]
    labels = {c: (lab, u) for c, lab, u in PERIOD_VARIABLES}
    variables = [v for v in variables if any(v.format(w=w) in set(att.metric) for w in names)]
    ncol = 3
    nrow = -(-len(variables) // ncol)
    fig, axes = _panel_grid(nrow, ncol, figsize=figsize, sharex=True, dates=False, aspect=0.62)
    terms = list(TERMS)
    for k, var in enumerate(variables):
        ax = axes.flat[k]
        for i, w in enumerate(names):
            d0 = att[(att.metric == var.format(w=w)) & (att.design == design)]
            for j, term in enumerate(terms):
                d = d0[d0.term == term]
                if d.empty:
                    continue
                x = i + (j - (len(terms) - 1) / 2) * 0.18
                s = d[d.init != "mean of starts"]
                ax.plot(np.full(len(s), x - 0.05), s["diff"], ".", color="0.6", ms=6 * _lw(1.0), zorder=2)
                p = d[d.init == "mean of starts"].iloc[0]
                ax.errorbar(x, p["diff"], yerr=[[p["diff"] - p.lo], [p.hi - p["diff"]]], fmt="o", color=_TERM_COLORS[term],
                            ms=9 * _lw(1.0), mec="k", mew=_lw(0.7), capsize=3 * _lw(1.0), lw=_lw(1.6), zorder=3)
        if len(names) > 1:
            ax.axvline(len(names) - 1.5, color="0.5", lw=_lw(0.8), ls=":")
        lab, u = labels[var]
        _style_panel(ax, cfg, f"({chr(97 + k)}) {lab}", u, zero=True, dates=False)
        ax.set_xticks(range(len(names)))
        ax.set_xticklabels([f"{PHASE_LABELS.get(w, w)}\n{pd.Timestamp(windows[w][0]):%-d %b}-"
                            f"{pd.Timestamp(windows[w][1]):%-d %b}" for w in names], rotation=30, ha="right")
        ax.set_xlim(-0.6, len(names) - 0.4)
    for ax in axes.flat[len(variables):]:
        ax.set_visible(False)
    for k in range(len(variables)):
        if k + ncol >= len(variables):
            axes.flat[k].tick_params(labelbottom=True)
    handles = [_marker("o", _TERM_COLORS[t], TERM_LABELS[t], ms=10) for t in terms]
    handles += [_marker(".", "0.6", "one start", ms=8), _line("k", "mean of starts, 90 %", lw=1.6)]
    _shared_legend(fig, handles, title)
    return fig


def plot_lead_decay(cfg, att: pd.DataFrame, windows: dict, *, design: str = "lnd_vs_atm", terms=("A", "L", "total"),
                    variable: str = "{w}_anomaly", title=None, figsize=None):
    """``variable`` per start against the lead week of each phase's middle day (wk 1 = days 1-7): one panel per
    term of ``design``, the phases as markers, each start's 90 % bar: how far each initialization reaches."""
    from util.heatwave_history import temperature_name
    names = [w for w in windows if w not in ("preperiod", "period")]
    marks = dict(zip(names, "o^sDv"))
    fig, axes = _panel_grid(1, len(terms), figsize=figsize, sharey=True, dates=False, aspect=0.75)
    for k, term in enumerate(terms):
        ax = axes.flat[k]
        for w in names:
            d = att[(att.metric == variable.format(w=w)) & (att.design == design) & (att.term == term)
                    & (att.init != "mean of starts")]
            mid = pd.Timestamp(windows[w][0]) + (pd.Timestamp(windows[w][1]) - pd.Timestamp(windows[w][0])) / 2
            # lead day L = (mid - start) + 1 lies in wk ceil(L / 7); x = (L - 1) / 7 + 1 puts wk n on [n, n + 1)
            lead = np.array([(mid - pd.Timestamp(i)) / pd.Timedelta(days=7) + 1 for i in d.init])
            ax.errorbar(lead, d["diff"], yerr=[d["diff"] - d.lo, d.hi - d["diff"]], fmt=marks[w], color=_TERM_COLORS[term],
                        ms=10 * _lw(1.0), mec="k", mew=_lw(0.7), capsize=3 * _lw(1.0), lw=_lw(1.4), alpha=0.9)
        ax.set_xticks(np.arange(1, 10) + 0.5)
        ax.set_xticklabels([f"wk {n}" for n in range(1, 10)])
        ax.set_xlim(2.8, 9.2)
        for n in range(3, 10):
            ax.axvline(n, color="0.85", lw=_lw(0.6), zorder=0)
        _style_panel(ax, cfg, f"({chr(97 + k)}) {TERM_LABELS[term]}", "K", zero=True, dates=False)
    for ax in axes.flat:
        ax.tick_params(labelbottom=True)
    handles = [_marker(marks[w], "0.5", f"{PHASE_LABELS.get(w, w)} ({pd.Timestamp(windows[w][0]):%-d}-"
                       f"{pd.Timestamp(windows[w][1]):%-d %b})", ms=10) for w in names]
    handles.append(_line("k", f"one start, 90 % ({temperature_name(cfg)} anomaly)", lw=1.4))
    _shared_legend(fig, handles, title)
    return fig


__all__ = ["TERMS", "SYNTHESIS_METRICS", "PERIOD_PRE_METRICS", "PERIOD_VARIABLES", "PHASE_LABELS", "add_onset_jump", "period_metrics",
           "RELATION_PREDICTORS", "PERIOD_PREDICTORS", "ONSET_BREAK_PREDICTORS", "PERIOD_LINKS", "member_frame", "attribution", "member_relations",
           "member_links", "residual_decomposition", "plot_period_attribution", "plot_lead_decay", "plot_attribution", "plot_relations", "plot_synthesis",
           "shortwave_check", "plot_shortwave_check", "clear_sky_check", "plot_clear_sky_check"]
