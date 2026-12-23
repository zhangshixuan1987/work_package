"""Storyline graphic of the heat-wave paper (figure 1): four panels from representation to initialization.

The text is the paper's: question, data, key analyses, findings and takeaway of each step, with the observed 2012
timeline in panel (c). Numbers are CTX90 and follow ``s2s_heatwave_history`` and ``hind_heatwave_2012`` METHODS.
"""
from __future__ import annotations

import textwrap
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

PANELS = [
    dict(title="Representation",
         question="Does E3SMv3 make realistic central U.S. heat waves?",
         data="1 May coupled hindcasts, 1980-2018; E3SM-Reanalysis and E3SM-FOSIRL, 10 members each",
         analyses=["own-climate detection (CTX90)", "event statistics", "onset composites",
                   "land-atmosphere coupling"],
         findings=["frequency and duration as in ERA5",
                   "event-mean, peak and onset-phase anomalies 22-25 % too large",
                   "abrupt onset; eddy ridge 7 m stronger",
                   "soil water to latent heat too strong; EF to T too weak in the East"],
         takeaway="Recognizable heat waves, too intense"),
    dict(title="Prediction",
         question="Does it predict the observed seasons and onsets from 1 May?",
         data="the same hindcasts against ERA5, 39 summers",
         analyses=["seasonal HWF and HWN skill", "weekly hot days", "onsets matched against chance",
                   "2012 left out"],
         findings=["HWF ACC 0.27 (E3SM-Reanalysis), 0.11 (E3SM-FOSIRL)",
                   "E3SM-Reanalysis 0.03 without 2012",
                   "weekly skill in June only",
                   "onsets matched at the chance rate"],
         takeaway="Weak seasonal information, no onset timing"),
    dict(title="The 2012 evolution",
         question="Where did the 2012 forecasts leave the observed path?",
         data="2012 members from 1 May (the period at weeks 7-10)",
         analyses=["ridge pattern, strength and position", "root-zone error budget",
                   "response with selection controlled"],
         findings=["no member forms the observed ridge",
                   "root zone near -1 SD against -3 SD observed",
                   "response to ridge and EF as observed (selection control, out-of-sample slopes)"],
         takeaway="The state was missing, not the response"),
    dict(title="Initialization",
         question="Do better atmosphere and land initial states supply it?",
         data="2012 prescribed-SST hindcasts, starts 16-31 May, DART and free-running states in 2\u00d72, 20 members",
         analyses=["A, L and I by phase", "each initialization under the other's two states",
                   "error against ERA5 and ERA5-Land", "ridge and shortwave accounting"],
         findings=["DART atmosphere +1.1 K over the period; 92 % of the first-episode ridge error removed",
                   "DART land +1.0 K the week before, only under the free-running atmosphere",
                   "together: a third of the root-zone error, 13 % of the onset T error, 8 % of its ridge error",
                   "no onset; ridge and clear skies take nearly all of the 4-5 K shortfall"],
         takeaway="It improves the early state, not the onset ridge"),
]

PHASES = [("first episode", "2012-06-17", "2012-06-20", "#e6862e"),
          ("break", "2012-06-21", "2012-06-22", "#4d8fcc"),
          ("sustained heat", "2012-06-23", "2012-07-07", "#8c8c8c")]
COLORS = ["#4a6fa5", "#6b8e4e", "#b5651d", "#8e4a8e"]


def _wrap(text: str, width: int) -> str:
    return "\n".join(textwrap.wrap(text, width))


def _timeline(ax) -> None:
    """Observed 2012 path: May rain deficit, first episode, break, onset, peak, end."""
    t0, t1 = pd.Timestamp("2012-05-01"), pd.Timestamp("2012-07-10")
    day = lambda s: (pd.Timestamp(s) - t0).days  # noqa: E731
    ax.set_xlim(0, (t1 - t0).days)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.add_patch(Rectangle((day("2012-05-01"), 0.55), day("2012-06-16") - day("2012-05-01") + 1, 0.22,
                           color="#a6761d", alpha=0.35, lw=0))
    ax.text(day("2012-05-24"), 0.66, "rain 54 % of normal", ha="center", va="center", fontsize=9)
    for name, a, b, c in PHASES:
        ax.add_patch(Rectangle((day(a), 0.55), day(b) - day(a) + 1, 0.22, color=c, lw=0))
    ax.plot([0, (t1 - t0).days], [0.55, 0.55], color="k", lw=0.8)
    for s, lab in [("2012-05-01", "1 May"), ("2012-06-01", "1 Jun"), ("2012-07-01", "1 Jul")]:
        ax.plot([day(s)] * 2, [0.5, 0.55], color="k", lw=0.8)
        ax.text(day(s), 0.44, lab, ha="center", va="top", fontsize=9)
    for s, lab, xt, ha in [("2012-06-17", "first episode 17 Jun", "2012-06-08", "right"),
                           ("2012-06-23", "onset 23 Jun", "2012-06-23", "center"),
                           ("2012-06-28", "peak 28 Jun", "2012-06-30", "left")]:
        ax.annotate(lab, (day(s) + 0.5, 0.77), (day(xt) + 0.5, 0.97), ha=ha, va="top", fontsize=8.5,
                    arrowprops=dict(arrowstyle="-", lw=0.6, shrinkA=1, shrinkB=0))
    ax.text(day("2012-06-21") + 1, 0.30, "break\n21-22 Jun", ha="center", va="top", fontsize=8.5,
            color="#4d8fcc")


def plot_storyline(path: str | Path, figure_format: str = "pdf") -> Path:
    fig = plt.figure(figsize=(20, 10.5))
    n, x0, gap, w = len(PANELS), 0.012, 0.018, 0.232
    top, bottom = 0.97, 0.13
    for i, (p, c) in enumerate(zip(PANELS, COLORS)):
        left = x0 + i * (w + gap)
        ax = fig.add_axes([left, bottom, w, top - bottom])
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.axis("off")
        ax.add_patch(FancyBboxPatch((0.005, 0.005), 0.99, 0.99, boxstyle="round,pad=0,rounding_size=0.02",
                                    fc="white", ec=c, lw=2.0))
        ax.add_patch(FancyBboxPatch((0.005, 0.905), 0.99, 0.09, boxstyle="round,pad=0,rounding_size=0.02",
                                    fc=c, ec=c, lw=2.0))
        ax.text(0.5, 0.95, f"({'abcd'[i]}) {p['title']}", ha="center", va="center", fontsize=15,
                color="white", weight="bold")
        y = 0.885
        ax.text(0.04, y, _wrap(p["question"], 38), ha="left", va="top", fontsize=12.5, style="italic")
        y -= 0.085
        ax.text(0.04, y, _wrap(p["data"], 46), ha="left", va="top", fontsize=10.5, color="0.3")
        y -= 0.075
        if i == 2:
            tl = fig.add_axes([left + 0.01, bottom + (y - 0.17) * (top - bottom), w - 0.02,
                               0.16 * (top - bottom)])
            _timeline(tl)
            y -= 0.19
        ax.text(0.04, y, "Key analyses", ha="left", va="top", fontsize=12, weight="bold", color=c)
        y -= 0.04
        for a in p["analyses"]:
            ax.text(0.06, y, "\u2022 " + a, ha="left", va="top", fontsize=11)
            y -= 0.034
        y -= 0.02
        ax.text(0.04, y, "Findings", ha="left", va="top", fontsize=12, weight="bold", color=c)
        y -= 0.04
        for f in p["findings"]:
            txt = _wrap(f, 40)
            ax.text(0.06, y, "\u2022 " + txt.replace("\n", "\n   "), ha="left", va="top", fontsize=11)
            y -= 0.021 * (txt.count("\n") + 1) + 0.016
        ax.add_patch(FancyBboxPatch((0.04, 0.03), 0.92, 0.09, boxstyle="round,pad=0,rounding_size=0.015",
                                    fc=c, alpha=0.15, ec=c, lw=1.2))
        ax.text(0.5, 0.075, _wrap(p["takeaway"], 34), ha="center", va="center", fontsize=12.5,
                weight="bold")
        if i < n - 1:
            fig.patches.append(FancyArrowPatch((left + w + 0.002, 0.55), (left + w + gap - 0.002, 0.55),
                                               transform=fig.transFigure, arrowstyle="-|>",
                                               mutation_scale=22, lw=2, color="0.35"))
    fig.text(0.5, 0.065, "What initialization improves is not what limits the 2012 forecast: the onset ridge and "
             "its clear skies were missing", ha="center", va="center", fontsize=15, weight="bold",
             bbox=dict(boxstyle="round,pad=0.5", fc="#f2f2f2", ec="0.4", lw=1.2))
    fig.text(0.5, 0.018, "Panels (a)-(c): 1 May coupled hindcasts (s2s_heatwave_history); panel (d): 2012 "
             "initialization hindcasts (hind_heatwave_2012); bridge: the model's own onset sensitivity",
             ha="center", va="center", fontsize=10.5, color="0.35")
    out = Path(path).with_suffix("." + figure_format)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    return out
