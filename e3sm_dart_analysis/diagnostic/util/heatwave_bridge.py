"""The coupled S2S onset sensitivity applied to the 2012 F20TR hindcasts (``jupyter/hind_heatwave_2012`` notebook 15).

The 1980-2018 May-1 coupled hindcasts (``jupyter/s2s_heatwave_history`` notebook 25) share the EAM v3 / ELM physics
with the 2012 F20TR hindcasts. From many member-years on fixed calendar windows they give the model's onset
sensitivity

    T2m(onset phase) = a * ridge / 10 m + b * EF(pre-onset) / 0.1     (anomalies, member departures)

which is used here as an external, independently estimated sensitivity:

* **Bridge 1, expected land effect.** For each initialization contrast and start, the simulated ensemble-mean
  difference of the onset-phase T2m against a * (ridge difference) + b * (EF difference): is the small, undetected
  land effect of notebook 11 the size the model's physics implies for the EF change that DART land produces?
* **Bridge 2, wet-bias and ridge-deficit cost.** For each configuration and start, the onset-phase T2m shortfall
  against ERA5 split into a * (ridge error) + b * (EF error) + residual: how much of the missing warming the model's
  own sensitivity attributes to the too-wet pre-onset surface and how much to the weak ridge.

Same definitions on both sides: regional land means of 35-45N, 105-85W; EF = LH / (LH + SH) of the regional means,
averaged over the pre-onset week; the ridge-box (35-50N, 110-80W) Z500 anomaly and the eddy ridge (box minus the
CONUS map-box mean) over the onset phase (onset day and 7 after). The coefficients are within-model associations
(member departures), not causal effects; applying b to a mean-state EF bias assumes the relation holds across that
range (checked with the EF terciles of the coupled set).
"""
from __future__ import annotations

import zlib

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from configs.fcst_init_experiment_config import config_label
from configs.output_paths import workflow_output_dirs
from util.fcst_init_plotting import fig_size
from util.heatwave_history import BRIDGE_TERMS, definition_subdirs, fit_onset_sensitivity

S2S_WORKFLOW = "s2s_heatwave_history"
RIDGE_LABELS = {"ridge": "box ridge", "ridge_eddy": "eddy ridge"}


def _seed(*keys) -> int:
    return zlib.crc32("|".join(map(str, keys)).encode())


def _s2s_data_dir(output_root, definition):
    return workflow_output_dirs(S2S_WORKFLOW, *definition_subdirs(definition), output_root=output_root,
                                create=False)[0]


def s2s_coefficients(output_root, definition: str) -> pd.DataFrame:
    """The coefficient table of ``s2s_heatwave_history`` notebook 25 (``history_bridge_coefficients.csv``) for
    the heat wave ``definition`` of the 2012 study (the same event temperature on both sides)."""
    data_dir = _s2s_data_dir(output_root, definition)
    f = data_dir / "history_bridge_coefficients.csv"
    if not f.is_file():
        raise FileNotFoundError(f"{f}: run jupyter/s2s_heatwave_history/25 first")
    return pd.read_csv(f)


def s2s_dependence(output_root, definition: str) -> pd.DataFrame | None:
    data_dir = _s2s_data_dir(output_root, definition)
    f = data_dir / "history_bridge_ef_dependence.csv"
    return pd.read_csv(f) if f.is_file() else None


S2S_WINDOW = "2012 onset window"   # the s2s window at the detected 2012 onset of the definition (as the windows here)


def pick(coefs: pd.DataFrame, *, group="pooled", spec="within", windows=S2S_WINDOW, ridge="ridge_eddy") -> pd.Series:
    r = coefs[(coefs.group == group) & (coefs.spec == spec) & (coefs.windows == windows) & (coefs.ridge_index == ridge)]
    if r.empty:
        raise KeyError((group, spec, windows, ridge))
    return r.iloc[0]


def f20tr_fits(tab: pd.DataFrame, configs, n_boot: int = 1000, window: str = "2012 observed event") -> pd.DataFrame:
    """The same fit on the 2012 members (notebook 14's ``circulation_members``): member departures from their
    configuration-and-start mean, per configuration and pooled, members resampled. ``window``: label of the
    windows used (they follow the observed event of the heat wave definition)."""
    m = tab[tab.config != "ERA5"].copy()
    m["uid"] = np.arange(len(m))
    rows = []
    for name, g in [(c, m[m.config == c]) for c in configs] + [("pooled", m[m.config.isin(configs)])]:
        for ridge in ("ridge", "ridge_eddy"):
            r = fit_onset_sensitivity(g, spec="within", ridge=ridge, by_group=["config", "init"], cluster="uid",
                                      y="onset_phase_anomaly", ef="EF_ATM_pre", n_boot=n_boot,
                                      seed=_seed("f20tr", name, ridge))
            rows.append(dict(group=name, spec="within", windows=window, ridge_index=ridge, **r))
    return pd.DataFrame(rows)


def expected_contrasts(tab: pd.DataFrame, contrasts, coef: pd.Series, *, ridge: str = "ridge_eddy",
                       n_boot: int = 2000) -> pd.DataFrame:
    """Bridge 1. Per contrast a - b and start: the simulated ensemble-mean difference of the onset-phase T2m, the
    differences of EF (pre-onset) and ridge (onset phase), and the parts expected from the coupled-model
    sensitivity: land = b * dEF / 0.1, circulation = a * dridge / 10. Intervals: members resampled within the start
    (simulated) and the coefficient's 5-95 % range (expected land part); ``pooled``: mean of the starts."""
    rc = f"{ridge}_onset"
    m = tab[tab.config != "ERA5"]
    rows = []
    for a, b in contrasts:
        sims, dEFs, dRs, boots, bootEF = [], [], [], [], []
        for init in sorted(m.init.unique()):
            xa, xb = m[(m.config == a) & (m.init == init)], m[(m.config == b) & (m.init == init)]
            if len(xa) < 3 or len(xb) < 3:
                continue
            sim = xa.onset_phase_anomaly.mean() - xb.onset_phase_anomaly.mean()
            dEF = xa.EF_ATM_pre.mean() - xb.EF_ATM_pre.mean()
            dR = xa[rc].mean() - xb[rc].mean()
            rng = np.random.default_rng(_seed(a, b, init, ridge))
            ia, ib = rng.integers(0, len(xa), (n_boot, len(xa))), rng.integers(0, len(xb), (n_boot, len(xb)))
            bt = xa.onset_phase_anomaly.values[ia].mean(1) - xb.onset_phase_anomaly.values[ib].mean(1)
            be = xa.EF_ATM_pre.values[ia].mean(1) - xb.EF_ATM_pre.values[ib].mean(1)
            sims.append(sim); dEFs.append(dEF); dRs.append(dR); boots.append(bt); bootEF.append(be)
            rows.append(_expected_row(a, b, init, sim, dEF, dR, bt, be, coef))
        if sims:
            rows.append(_expected_row(a, b, "pooled", np.mean(sims), np.mean(dEFs), np.mean(dRs),
                                      np.mean(boots, 0), np.mean(bootEF, 0), coef))
    out = pd.DataFrame(rows)
    out.attrs["ridge"] = ridge
    return out


def _expected_row(a, b, init, sim, dEF, dR, bt, be, coef) -> dict:
    land = coef.b * dEF / 0.1
    circ = coef.a * dR / 10.0
    land_range = sorted([coef.b_lo * dEF / 0.1, coef.b_hi * dEF / 0.1])
    return dict(contrast=f"{a} - {b}", a=a, b=b, init=init, simulated=sim, sim_lo=np.quantile(bt, 0.05),
                sim_hi=np.quantile(bt, 0.95), dEF=dEF, dEF_lo=np.quantile(be, 0.05), dEF_hi=np.quantile(be, 0.95),
                dridge=dR, expected_land=land, land_lo=land_range[0], land_hi=land_range[1], expected_circulation=circ,
                expected_total=land + circ, residual=sim - land - circ)


def error_decomposition(tab: pd.DataFrame, obs_ef: float, coef: pd.Series, *, ridge: str = "ridge_eddy",
                        b_wet: float | None = None) -> pd.DataFrame:
    """Bridge 2. Per configuration and start (and the mean of the starts): the ensemble-mean onset-phase T2m error
    against ERA5 split into the ridge part a * (ridge - ridge_ERA5) / 10, the EF part b * (EF - EF_ERA5) / 0.1 and
    the residual. ``b_wet``: an alternative EF coefficient (e.g. the slope of the wettest EF tercile)."""
    rc = f"{ridge}_onset"
    o = tab[tab.config == "ERA5"].iloc[0]
    m = tab[tab.config != "ERA5"]
    rows = []
    for (c, init), g in list(m.groupby(["config", "init"], sort=False)) + [((c, "mean of starts"), m[m.config == c])
                                                                          for c in m.config.unique()]:
        err = g.onset_phase_anomaly.mean() - o.onset_phase_anomaly
        dR, dEF = g[rc].mean() - o[rc], g.EF_ATM_pre.mean() - obs_ef
        ridge_part, ef_part = coef.a * dR / 10.0, coef.b * dEF / 0.1
        row = dict(config=c, init=init, error=err, ridge_error=dR, EF_error=dEF, ridge_part=ridge_part,
                   ridge_part_lo=coef.a_lo * dR / 10.0, ridge_part_hi=coef.a_hi * dR / 10.0,
                   EF_part=ef_part, residual=err - ridge_part - ef_part)
        row["EF_part_lo"], row["EF_part_hi"] = sorted([coef.b_lo * dEF / 0.1, coef.b_hi * dEF / 0.1])
        if b_wet is not None:
            row["EF_part_wet_tercile"] = b_wet * dEF / 0.1
        rows.append(row)
    return pd.DataFrame(rows)


def s2s_compatibility(output_root, definition: str) -> pd.DataFrame:
    """``history_compatibility.csv`` of ``s2s_heatwave_history`` (notebook 00) for ``definition``: the May-1 coupled
    drift D of each source by calendar day (row = lead day - 1 from 1 May) and the AMIP bias B removed here."""
    f = _s2s_data_dir(output_root, definition) / "history_compatibility.csv"
    if not f.is_file():
        raise FileNotFoundError(f"{f}: run jupyter/s2s_heatwave_history/00 first")
    return pd.read_csv(f)


def reference_bracket(dec: pd.DataFrame, compat: pd.DataFrame, onset_phase, *, variable: str = "TREFHT") -> pd.DataFrame:
    """The symmetric reference test (``s2s_heatwave_history`` 25, section 5c) applied to bridge 2. The 2012 anomalies
    are against the AMIP climatology (``amip``: the runs assumed to carry the whole AMIP bias B) or the ERA5 one
    (``none``: none of it). The coupled May-1 runs, at the same lead days, carry the excess X = D - B on top of B
    (drift beyond the AMIP bias: interactive ocean, initialization). Per configuration and start (and the mean of the
    starts): B on the onset-phase dates, X at that start's onset-phase lead days (mean of the coupled sources), and
    the bridge-2 error, ridge share and residual with D = 0 (``none``), D = B (``amip``) and D = B + X
    (``coupled-like``: if the runs drifted as the coupled ones do at these leads). Only the T2m anomaly changes; the
    ridge and EF parts are those of ``dec``."""
    B = compat[f"{variable}: AMIP - ERA5 (monthly clim)"].to_numpy(float)
    D = np.nanmean([compat[c].to_numpy(float) for c in compat.columns
                    if c.startswith(f"{variable}: ") and c.endswith(" - ERA5 (daily)")], 0)
    dates = pd.date_range(*onset_phase, freq="D")
    rows_cal = compat.date.isin(dates.strftime("%m-%d")).to_numpy()
    b_on = float(np.nanmean(B[rows_cal]))
    per_start = {}
    for init in dec.init.unique():
        if init == "mean of starts":
            continue
        lead = (dates - pd.Timestamp(init)).days.to_numpy()          # 0-based: row of the coupled lead day
        lead = lead[(lead >= 0) & (lead < len(D))]
        per_start[init] = (int(lead.min()) + 1, int(lead.max()) + 1, float(np.nanmean(D[lead] - B[lead])))
    rows = []
    for r in dec.itertuples():
        if r.init == "mean of starts":
            l0 = min(v[0] for v in per_start.values()); l1 = max(v[1] for v in per_start.values())
            x = float(np.mean([v[2] for v in per_start.values()]))
        else:
            l0, l1, x = per_start[r.init]
        parts = r.ridge_part + r.EF_part
        for ref, shift in (("none", b_on), ("amip", 0.0), ("coupled-like", -x)):
            err = r.error + shift
            rows.append(dict(config=r.config, init=r.init, onset_leads=f"{l0}-{l1}", B=b_on, X=x, reference=ref,
                             error=err, ridge_part=r.ridge_part, EF_part=r.EF_part, residual=err - parts,
                             ridge_share=r.ridge_part / err if err else np.nan))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def plot_coefficients(s2s: pd.DataFrame, f20: pd.DataFrame, configs, styles: dict, *, title: str,
                      ridge: str = "ridge_eddy"):
    """a (ridge) and b (EF): the coupled S2S estimates (within: all windows and the 2012 onset window; ERA5 total) and
    the 2012 F20TR estimates per configuration and pooled (within configuration and start)."""
    items = [("coupled S2S, all windows", pick(s2s, windows="all", ridge=ridge), "#1f6fbf", "o"),
             ("coupled S2S, 2012 onset window", pick(s2s, ridge=ridge), "#1f6fbf", "D"),
             ("ERA5 (total), all windows", pick(s2s, group="ERA5", spec="total", windows="all", ridge=ridge), "k", "o"),
             ("ERA5 (total), 2012 onset window", pick(s2s, group="ERA5", spec="total", ridge=ridge), "k", "D")]
    f = f20[f20.ridge_index == ridge].set_index("group")
    items += [(f"F20TR 2012, {config_label(c)}", f.loc[c], styles.get(c, {}).get("color", "0.4"), "s")
              for c in configs if c in f.index]
    items += [("F20TR 2012, pooled", f.loc["pooled"], "0.2", "s")]
    fig, axes = plt.subplots(1, 2, figsize=fig_size(15, 5.6))
    for ax, term in zip(axes, ("a", "b")):
        for i, (lab, r, col, mk) in enumerate(items):
            ax.errorbar(r[term], i, xerr=[[r[term] - r[f"{term}_lo"]], [r[f"{term}_hi"] - r[term]]], fmt=mk,
                        color=col, ms=7, capsize=3)
        ax.axvline(0, color="0.6", lw=0.8)
        ax.axvline(items[1][1][term], color="#1f6fbf", lw=0.8, ls=":")
        ax.set_yticks(range(len(items)), [x[0] for x in items], fontsize="small")
        ax.invert_yaxis()
        ax.set_title(BRIDGE_TERMS["ridge" if term == "a" else "EF"] + f" ({RIDGE_LABELS[ridge]})", fontsize="medium")
    for ax in axes[1:]:
        ax.set_yticklabels([])
    fig.suptitle(title)
    return fig


def plot_expected_contrasts(exp: pd.DataFrame, names, *, title: str):
    """Bridge 1: per contrast, the simulated onset-phase T2m difference of each start (dots, 5-95 %) and their
    mean (black), against the expected land part (b x dEF, with the coefficient range) and circulation part
    (a x dridge) of the mean of the starts."""
    names = [n for n in names if n in set(exp.contrast)]
    fig, ax = plt.subplots(figsize=fig_size(max(9, 2.1 * len(names)), 5.2))
    for i, n in enumerate(names):
        g = exp[exp.contrast == n]
        s = g[g.init != "pooled"]
        for j, (_, r) in enumerate(s.iterrows()):
            x = i - 0.3 + 0.06 * j
            ax.errorbar(x, r.simulated, yerr=[[r.simulated - r.sim_lo], [r.sim_hi - r.simulated]], fmt=".",
                        color="0.5", capsize=2)
        p = g[g.init == "pooled"].iloc[0]
        ax.errorbar(i - 0.08, p.simulated, yerr=[[p.simulated - p.sim_lo], [p.sim_hi - p.simulated]], fmt="o",
                    color="k", capsize=3, label="simulated" if i == 0 else None)
        ax.bar(i + 0.12, p.expected_land, width=0.14, color="#8c564b", label="expected land part (b x dEF)" if i == 0 else None)
        ax.plot([i + 0.12] * 2, [p.land_lo, p.land_hi], color="k", lw=1.2)
        ax.bar(i + 0.28, p.expected_circulation, width=0.14, color="#1f6fbf",
               label="expected circulation part (a x dridge)" if i == 0 else None)
    ax.axhline(0, color="0.6", lw=0.8)
    ax.set_xticks(range(len(names)), [relabel_contrast(n) for n in names], fontsize="small")
    ax.set_ylabel("onset-phase T2m difference (K)")
    ax.legend(frameon=False, fontsize="small", ncol=3, loc="upper left")
    fig.suptitle(title)
    return fig


def relabel_contrast(n: str) -> str:
    a, b = n.split(" - ")
    return f"{config_label(a)}\n- {config_label(b)}"


def plot_error_decomposition(dec: pd.DataFrame, configs, *, title: str):
    """Bridge 2: per configuration (mean of the starts) the onset-phase T2m error against ERA5 (black) and its
    ridge part, EF part (with the coefficient range) and residual; per-start errors as grey dots."""
    fig, ax = plt.subplots(figsize=fig_size(11, 5.2))
    for i, c in enumerate(configs):
        g = dec[dec.config == c]
        p = g[g.init == "mean of starts"]
        if p.empty:
            continue
        p = p.iloc[0]
        for j, (_, r) in enumerate(g[g.init != "mean of starts"].iterrows()):
            ax.plot(i - 0.32 + 0.05 * j, r.error, ".", color="0.5")
        ax.bar(i - 0.12, p.error, width=0.16, color="k", label="error vs ERA5" if i == 0 else None)
        ax.bar(i + 0.06, p.ridge_part, width=0.16, color="#1f6fbf", label="ridge part" if i == 0 else None)
        ax.bar(i + 0.22, p.EF_part, width=0.16, color="#8c564b", label="EF part" if i == 0 else None)
        ax.plot([i + 0.22] * 2, [p.EF_part_lo, p.EF_part_hi], color="k", lw=1.2)
        ax.bar(i + 0.38, p.residual, width=0.16, color="0.75", label="residual" if i == 0 else None)
        if "EF_part_wet_tercile" in p and np.isfinite(p.EF_part_wet_tercile):
            ax.plot(i + 0.22, p.EF_part_wet_tercile, "v", color="#8c564b", mec="k",
                    label="EF part, wettest-tercile slope" if i == 0 else None)
    ax.axhline(0, color="0.6", lw=0.8)
    ax.set_xticks(range(len(configs)), [config_label(c) for c in configs])
    ax.set_ylabel("onset-phase T2m (K), model - ERA5")
    ax.legend(frameon=False, fontsize="small", ncol=3, loc="lower left")
    fig.suptitle(title)
    return fig


__all__ = ["s2s_coefficients", "s2s_dependence", "pick", "f20tr_fits", "expected_contrasts", "error_decomposition",
           "plot_coefficients", "plot_expected_contrasts", "plot_error_decomposition", "RIDGE_LABELS"]
