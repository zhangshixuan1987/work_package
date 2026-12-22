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

import matplotlib.pyplot as plt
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

RELATION_PREDICTORS = ("ridge_eddy_onset", "EF_ATM_pre", "FSDS_anom_onset", "OMEGA500_onset", "SM_1M_pre")
PREDICTOR_LABELS = {"ridge_eddy_onset": "eddy ridge", "EF_ATM_pre": "pre-onset EF", "FSDS_anom_onset": "shortwave anomaly",
                    "OMEGA500_onset": "subsidence (500 hPa)", "SM_1M_pre": "root-zone soil water"}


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


def plot_attribution(att: pd.DataFrame, cfg, metrics=SYNTHESIS_METRICS, *, design: str = "lnd_vs_atm", title=None):
    """One panel per metric: A, L, I and the total of ``design`` and the single contrasts, each start (small grey)
    and the mean of the starts (large, 90 %)."""
    metrics = [m for m in metrics if m[0] in set(att.metric)]
    ncol = 4
    nrow = -(-len(metrics) // ncol)
    fig, axes = _panel_grid(nrow, ncol, sharex=True, dates=False, aspect=0.62)
    terms = list(TERMS) + [t for t in att[att.design == "contrast"].term.unique()]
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
    handles += [_marker("o", _CONTRAST_COLOR, "E3SM-DART/DART - E3SM-ERA5/DATM", ms=11),
                _marker(".", "0.55", "one start", ms=9), _line("k", "mean of starts, 90 %", lw=1.8)]
    _shared_legend(fig, handles, title)
    return fig


def plot_relations(coefs: pd.DataFrame, r2: pd.DataFrame, configs, styles: dict, cfg, *, title=None):
    """(a) Standardized coefficients of the onset-phase temperature (K per within-SD), pooled and per configuration;
    (b) variance explained as the predictors are added."""
    fig, axes = _panel_grid(1, 2, dates=False, aspect=0.62, sharex=False, width_ratios=[1.6, 1])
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
    _style_panel(ax, cfg, "(a) Onset-phase T per within-SD of each predictor", "K", zero=True, dates=False)
    ax = axes[0, 1]
    ax.bar(range(len(r2)), r2.r2_added, color="0.55", edgecolor="k", lw=_lw(0.8))
    ax.plot(range(len(r2)), r2.r2, "o-", color="k", lw=_lw(1.8), ms=9 * _lw(1.0))
    ax.set_xticks(range(len(r2)))
    ax.set_xticklabels(["+" + PREDICTOR_LABELS.get(p, p).split(" (")[0] for p in r2.added], rotation=30, ha="right")
    ax.set_ylim(0, 1)
    _style_panel(ax, cfg, "(b) Variance explained (pooled)", "fraction", dates=False)
    handles = [_marker("o", "k", "pooled", ms=11)] + [_marker("s", styles.get(c, {}).get("color", "0.4"), config_label(c), ms=8)
                                                      for c in groups[1:]]
    handles += [_patch("0.55", "added by the predictor"), _line("k", "cumulative", lw=1.8)]
    _shared_legend(fig, handles, title)
    return fig


def plot_synthesis(res: pd.DataFrame, brk: pd.DataFrame, configs, cfg, *, control: str = "CLIM_BASE", title=None):
    """Onset-phase temperature error against ERA5 per configuration (mean of the starts): the error under the three
    references (none, amip, control-based), and the `amip` error split into the ridge, EF, shortwave (beyond ridge
    and EF) parts and what is left; the drift-free control (for which `amip` is exact) first."""
    order = [control] + [c for c in configs if c != control]
    order = [c for c in order if c in set(res.config)]
    from util.heatwave_history import PANEL_WIDTH
    fig, axes = _panel_grid(1, 1, dates=False, aspect=0.42, panel_width=2.0 * PANEL_WIDTH)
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
    _style_panel(ax, cfg, "Onset-phase T error against ERA5 and its parts (mean of the starts)", "K", zero=True,
                 dates=False)
    handles = [_marker("^", "k", "error, none (no bias carried)", mfc="w", ms=10),
               _marker("s", "k", "error, amip (AMIP bias carried)", ms=10),
               _marker("o", "k", "error, control-based (all excess = drift)", mfc="w", ms=10)]
    handles += [_patch(color, label) for _, color, label in parts]
    _shared_legend(fig, handles, title, ncol=4)
    return fig


__all__ = ["TERMS", "SYNTHESIS_METRICS", "RELATION_PREDICTORS", "member_frame", "attribution", "member_relations",
           "residual_decomposition", "plot_attribution", "plot_relations", "plot_synthesis"]
