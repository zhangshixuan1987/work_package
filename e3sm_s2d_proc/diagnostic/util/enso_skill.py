"""Scores for the frozen prediction tasks (configs/definitions.yaml; docs/framework.md §6, §8, §9).

Categories: -1 La Nina (<= -threshold), 0 neutral, +1 El Nino (>= +threshold) on CV anomalies. Ensembles give
member fractions; Gaussian forecasts give normal-CDF probabilities; the transition climatology gives smoothed
training frequencies conditional on the phase at issuance. Ensemble scores use the fair (unbiased for ensemble
size) forms of Ferro (2014): fair Brier = (p - o)^2 - p(1 - p)/(M - 1); fair RPS = sum over the cumulative
categories of the same expression.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import norm

CATS = (-1, 0, 1)


def category(x, threshold=0.5):
    """-1 / 0 / +1 by the symmetric threshold (equality goes to the outer category); NaN stays NaN."""
    x = np.asarray(x, float)
    return np.where(np.isnan(x), np.nan, np.where(x >= threshold, 1.0, np.where(x <= -threshold, -1.0, 0.0)))


def ensemble_probs(members, threshold=0.5, axis=-1):
    """Member fractions in each category, stacked on a new last axis (-1, 0, +1). NaN members are left out;
    all-NaN gives NaN."""
    c = category(members, threshold)
    n = np.sum(~np.isnan(c), axis=axis)
    with np.errstate(invalid="ignore", divide="ignore"):
        p = np.stack([np.sum(c == k, axis=axis) / n for k in CATS], -1)
    return np.where(n[..., None] > 0, p, np.nan)


def gaussian_probs(mu, sd, threshold=0.5):
    """Category probabilities of N(mu, sd^2), last axis (-1, 0, +1)."""
    lo = norm.cdf((-threshold - np.asarray(mu, float)) / np.asarray(sd, float))
    hi = 1.0 - norm.cdf((threshold - np.asarray(mu, float)) / np.asarray(sd, float))
    return np.stack([lo, 1.0 - lo - hi, hi], -1)


def transition_probs(train_phase, train_outcome, phase, smoothing=1.0):
    """P(outcome category | phase at issuance) from training pairs with add-``smoothing`` counts.
    Training pairs with NaN are ignored. Returns probabilities (-1, 0, +1)."""
    tp, to = np.asarray(train_phase, float), np.asarray(train_outcome, float)
    ok = ~np.isnan(tp) & ~np.isnan(to)
    sel = ok & (tp == phase)
    counts = np.array([np.sum(to[sel] == k) for k in CATS], float) + smoothing
    return counts / counts.sum()


def rps(prob, obs_cat, members=None):
    """Ranked probability score over the last axis of ``prob`` (-1, 0, +1). With ``members`` (ensemble size M)
    the fair form. NaN where the observation is NaN."""
    prob = np.asarray(prob, float)
    o = np.asarray(obs_cat, float)
    cf = np.cumsum(prob, -1)[..., :-1]
    co = np.stack([(o <= k).astype(float) for k in CATS[:-1]], -1)
    s = (cf - co) ** 2
    if members is not None:
        s = s - cf * (1.0 - cf) / (np.asarray(members, float)[..., None] - 1.0)
    return np.where(np.isnan(o), np.nan, s.sum(-1))


def brier(p, event, members=None):
    """Brier score of probability ``p`` for the binary ``event`` (0/1, NaN = missing); fair with ``members``."""
    p, e = np.asarray(p, float), np.asarray(event, float)
    s = (p - e) ** 2
    if members is not None:
        s = s - p * (1.0 - p) / (np.asarray(members, float) - 1.0)
    return np.where(np.isnan(e), np.nan, s)


def amplitude_ratio(ens_mean, obs):
    """Standard deviation of the ensemble-mean anomalies / that of the observed anomalies (over years, pairs with
    both values present)."""
    f, o = np.asarray(ens_mean, float), np.asarray(obs, float)
    ok = ~np.isnan(f) & ~np.isnan(o)
    return float(np.std(f[ok], ddof=1) / np.std(o[ok], ddof=1)) if ok.sum() > 2 else np.nan


def window_mean(x, lead0, lead1, axis=-1):
    """Mean over leads lead0..lead1 (inclusive) along ``axis``; NaN if the window leaves the array or any month
    is missing."""
    x = np.asarray(x, float)
    if lead0 < 0 or lead1 >= x.shape[axis]:
        return np.full(np.delete(x.shape, axis), np.nan)
    return np.take(x, range(lead0, lead1 + 1), axis=axis).mean(axis)


def termination_lead(traj, sign, threshold=0.5, sustain=3, seasons=(1, 22)):
    """Lead of sustained termination of a monthly anomaly trajectory (lead 0 = start month): the first centred
    3-month season at leads seasons[0]..seasons[1] that starts ``sustain`` consecutive seasons with
    sign * value < threshold. Returns (lead or None, censored)."""
    x = np.asarray(traj, float)
    s = np.full_like(x, np.nan)
    s[1:-1] = (x[:-2] + x[1:-1] + x[2:]) / 3.0
    s[: seasons[0]] = np.nan
    s[seasons[1] + 1:] = np.nan
    below = (sign * s < threshold) & ~np.isnan(s)
    for t in range(seasons[0], seasons[1] - sustain + 2):
        if below[t:t + sustain].all():
            return t, False
    return None, True


def block_bootstrap_mean_diff(a, b, idx):
    """Paired differences mean(a - b) over resampled positions ``idx`` (n_boot, n): array (n_boot,).
    Positions where either is NaN are dropped inside each draw."""
    d = np.asarray(a, float) - np.asarray(b, float)
    dd = d[idx]
    return np.nanmean(dd, axis=1)
