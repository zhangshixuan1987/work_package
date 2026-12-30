"""May against June 2012 starts (``jupyter/hind_heatwave_2012`` notebook 22; ``METHODS.md`` section 7i).

The June starts (4 and 9 June) meet the sustained episode at lead day 15 to 20, the May starts at 24 to 39, so a
six-start mean mixes two lead ranges. This module reports the two groups side by side from the saved member tables of
the six-start run (``start_set="may_june"``): nothing is recomputed from the model output.

* A group value is the mean of its starts' ensemble means, every start with the same weight.
* Effects are differences of the mean of two sets of configurations (``EFFECTS``), same starts.
* Intervals (90 %) resample members within every configuration and start; the starts are fixed, so they hold for these
  starts of this one event.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

JUNE_COLOR = "#1b9e9e"
GROUPS = {"May": ("2012-05-16", "2012-05-21", "2012-05-26", "2012-05-31"), "4 June": ("2012-06-04",),
          "9 June": ("2012-06-09",), "June": ("2012-06-04", "2012-06-09")}
MEASURES = {"ridge_days": "ridge days, 23 Jun-7 Jul", "ridge_mean": "ridge, 23 Jun-7 Jul (m)",
            "up_mean": "upstream trough, 24 Jun-6 Jul (m)", "tmax_onset": "Tmax anomaly, 23-28 Jun (K)",
            "tmax_event": "Tmax anomaly, 23 Jun-7 Jul (K)"}
# (a, b): mean of the configurations a minus mean of b; the first pools every observed atmosphere, the others are
# balanced in the factor not tested
EFFECTS = {
    "observed - free atmosphere": (("ERA5CLIMFILL", "DA_LND_CLIMFILL", "DA_ATM", "DA_COUPLED", "CLIMO_LND"),
                                   ("CLIM_BASE", "CLIMO_ATM")),
    "DART - free atmosphere": (("CLIMO_LND", "DA_COUPLED"), ("CLIM_BASE", "CLIMO_ATM")),
    "DART - ERA5 atmosphere": (("DA_ATM", "DA_COUPLED"), ("ERA5CLIMFILL", "DA_LND_CLIMFILL")),
    "DART - free-run land": (("CLIMO_ATM", "DA_COUPLED"), ("CLIM_BASE", "CLIMO_LND")),
    "DART - DATM land": (("DA_LND_CLIMFILL", "DA_COUPLED"), ("ERA5CLIMFILL", "DA_ATM")),
}


def member_table(data_dir: Path, *, bias: str = "amip") -> pd.DataFrame:
    """One row per configuration, start and member with ``MEASURES`` (tables of notebooks 04, 05 and 18)."""
    data_dir, key = Path(data_dir), ["config", "init", "member"]

    def read(name, cols):
        t = pd.read_csv(data_dir / name)
        t = t[t.bias == bias] if "bias" in t else t
        return t.assign(init=t.init.astype(str).str[:10])[key + list(cols)].rename(columns=cols)
    heat = read("heat_metrics.csv", {"event_mean_anomaly": "tmax_event"})
    out = heat
    for t in (read("onset_metrics.csv", {"onset_phase_anomaly": "tmax_onset"}),
              read("precursor_members.csv", {"ridge_days": "ridge_days", "ridge_mean": "ridge_mean"}),
              read("precursor_trough_members.csv", {"up_mean": "up_mean"})):
        out = out.merge(t, on=key, how="left", validate="one_to_one")
    n = out.groupby(["config", "init"]).size()
    if out[list(MEASURES)].isna().any().any() or n.nunique() != 1:
        raise ValueError(f"incomplete member tables in {data_dir}: {out[list(MEASURES)].isna().sum().to_dict()}, {n.to_dict()}")
    return out


def _cube(members: pd.DataFrame, configs, inits, measure: str) -> np.ndarray:
    """(config, start, member) values."""
    g = members.set_index(["config", "init"])[measure]
    return np.array([[g.loc[(c, i)].to_numpy(float) for i in inits] for c in configs])


def group_means(members: pd.DataFrame, configs) -> pd.DataFrame:
    """Mean of ``MEASURES`` by configuration and start group."""
    return pd.DataFrame([dict(config=c, starts=g, members=len(i) * members[(members.config == c)
                                                                             & (members.init == i[0])].shape[0],
                              **{m: _cube(members, [c], i, m).mean() for m in MEASURES})
                         for c in configs for g, i in GROUPS.items()])


def reach_table(members: pd.DataFrame, observed: dict) -> pd.DataFrame:
    """Members at least as strong as ERA5 in each measure (``up_mean``: at least as deep), by start group."""
    rows = []
    for g in ("May", "June"):
        d = members[members.init.isin(GROUPS[g])]
        hit = {m: (d[m] <= observed[m]) if m == "up_mean" else (d[m] >= observed[m]) for m in MEASURES}
        rows.append(dict(starts=g, members=len(d), **{m: int(h.sum()) for m, h in hit.items()},
                         ridge_and_trough=int((hit["ridge_mean"] & hit["up_mean"]).sum())))
    return pd.DataFrame(rows)


def effect_table(members: pd.DataFrame, *, n_boot: int = 4000, seed: int = 0) -> pd.DataFrame:
    """``EFFECTS`` by start group, and June minus May, with 90 % member-resampling intervals."""
    rng, rows = np.random.default_rng(seed), []
    for name, (a, b) in EFFECTS.items():
        for m in MEASURES:
            est, boot = {}, {}
            for g in GROUPS:
                est[g], boot[g] = 0.0, np.zeros(n_boot)
                for confs, sign in ((a, 1), (b, -1)):
                    x = _cube(members, confs, GROUPS[g], m)
                    est[g] += sign * x.mean()
                    k = rng.integers(0, x.shape[2], (n_boot,) + x.shape)
                    boot[g] += sign * np.take_along_axis(x[None], k, axis=3).mean(axis=(1, 2, 3))
            est["June - May"], boot["June - May"] = est["June"] - est["May"], boot["June"] - boot["May"]
            for g in est:
                lo, hi = np.percentile(boot[g], (5, 95))
                rows.append(dict(effect=name, measure=m, starts=g, mean=est[g], lo=lo, hi=hi, detectable=bool(lo > 0 or hi < 0)))
    return pd.DataFrame(rows)


def plot_starts(cfg, means: pd.DataFrame, members: pd.DataFrame, effects: pd.DataFrame, observed: dict, labels: dict,
                styles: dict, *, measures=("ridge_mean", "tmax_event"), figsize=None):
    """Per measure: ensemble mean of every start and configuration (left); effects for May and June starts (right)."""
    from util.heatwave_history import _line, _lw, _marker, _panel_grid, _shared_legend, _style_panel
    configs = list(dict.fromkeys(means.config))
    inits = GROUPS["May"] + GROUPS["June"]
    fig, axes = _panel_grid(len(measures), 2, figsize=figsize, sharex=False, dates=False, aspect=0.6)
    for r, m in enumerate(measures):
        ax = axes[r, 0]
        for k, c in enumerate(configs):
            y = _cube(members, [c], inits, m)[0].mean(axis=1)
            ax.plot(np.arange(len(inits)) + (k - (len(configs) - 1) / 2) * 0.09, y, "o", ms=9 * _lw(1.0),
                    color=styles[c]["color"], mec="k", mew=_lw(0.5))
        ax.axhline(observed[m], color="k", lw=_lw(2.2))
        ax.axvline(3.5, color="0.5", ls=":", lw=_lw(1.4))
        ax.set_xticks(range(len(inits)), [f"{pd.Timestamp(i):%-d %b}" for i in inits])
        name, unit = MEASURES[m].rsplit(" (", 1)
        _style_panel(ax, cfg, f"({'aceg'[r]}) {name}", unit.rstrip(")"), zero=True, dates=False, grid="y")
        ax = axes[r, 1]
        for j, (g, col) in enumerate((("May", "0.35"), ("June", JUNE_COLOR))):
            e = effects[(effects.measure == m) & (effects.starts == g)].set_index("effect").loc[list(EFFECTS)]
            y = np.arange(len(e)) + (j - 0.5) * 0.28
            for yy, (_, q) in zip(y, e.iterrows()):
                ax.errorbar(q["mean"], yy, xerr=[[q["mean"] - q.lo], [q.hi - q["mean"]]], fmt="o", color=col,
                            mfc=col if q.detectable else "white", ms=9 * _lw(1.0), mew=_lw(1.6), lw=_lw(1.8), capsize=3 * _lw(1.0))
        ax.axvline(0, color="0.55", lw=_lw(1.0))
        ax.set_yticks(range(len(EFFECTS)), list(EFFECTS))
        ax.set_ylim(len(EFFECTS) - 0.5, -0.5)
        _style_panel(ax, cfg, f"({'bdfh'[r]}) effect on it, by start month", "", dates=False, xlabel=unit.rstrip(")"), grid="x")
    handles = [_marker("o", styles[c]["color"], labels[c]) for c in configs] + [_line("k", "ERA5")] + [
        _marker("o", "0.35", "May starts"), _marker("o", JUNE_COLOR, "June starts"),
        _marker("o", "0.35", "90 % interval includes 0", mfc="white")]
    _shared_legend(fig, handles, None)
    return fig


__all__ = ["GROUPS", "MEASURES", "EFFECTS", "member_table", "group_means", "reach_table", "effect_table", "plot_starts"]
