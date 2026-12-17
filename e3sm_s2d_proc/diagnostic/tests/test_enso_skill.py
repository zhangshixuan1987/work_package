import numpy as np

from util import enso_skill as sk


def test_category_edges():
    assert list(sk.category([0.5, -0.5, 0.49, -0.49, np.nan])[:4]) == [1, -1, 0, 0]
    assert np.isnan(sk.category([np.nan])[0])


def test_ensemble_probs():
    p = sk.ensemble_probs(np.array([[-1.0, 0.0, 0.0, 1.0, np.nan]]))
    assert np.allclose(p, [[0.25, 0.5, 0.25]])


def test_gaussian_probs_symmetric():
    p = sk.gaussian_probs(0.0, 1.0)
    assert np.isclose(p.sum(), 1) and np.isclose(p[0], p[2]) and np.isclose(p[0], 1 - 0.6914624612740131)


def test_transition_probs_smoothing():
    p = sk.transition_probs([1, 1, 1, -1, np.nan], [-1, -1, 0, 1, 1], phase=1, smoothing=1)
    assert np.allclose(p, np.array([3, 2, 1]) / 6)
    assert np.allclose(sk.transition_probs([], [], 0), [1 / 3] * 3)


def test_rps_perfect_and_fair():
    assert sk.rps([0, 0, 1], 1) == 0
    assert np.isclose(sk.rps([1, 0, 0], 1), 2.0)
    # fair RPS of a 2-member ensemble split between -1 and +1, outcome 0: plain 0.5, fair 0.5 - 2*0.25/1 = 0
    assert np.isclose(sk.rps([0.5, 0, 0.5], 0), 0.5)
    assert np.isclose(sk.rps([0.5, 0, 0.5], 0, members=2), 0.0)
    assert np.isnan(sk.rps([1 / 3] * 3, np.nan))


def test_fair_brier_expectation():
    # members drawn iid with probability q: the expected fair Brier equals the Brier of q itself
    rng = np.random.default_rng(0)
    q, M, e = 0.3, 5, 1.0
    s = [sk.brier(rng.binomial(M, q) / M, e, members=M) for _ in range(40000)]
    assert abs(np.mean(s) - (q - e) ** 2) < 0.01


def test_amplitude_ratio():
    o = np.array([1.0, -1.0, 2.0, -2.0])
    assert np.isclose(sk.amplitude_ratio(0.5 * o, o), 0.5)


def test_window_mean():
    x = np.arange(24.0)
    assert sk.window_mean(x, 1, 3) == 2.0
    assert np.isnan(sk.window_mean(x, 22, 24))


def test_termination_lead():
    traj = np.r_[np.full(6, 1.5), np.full(18, 0.0)]          # El Nino until lead 5, then neutral
    t, c = sk.termination_lead(traj, 1)
    # centred seasons: lead 5 = 1.0, lead 6 = 0.5 (not below), lead 7 = 0.0 -> first of 3 below is lead 7
    assert not c and t == 7
    assert sk.termination_lead(np.full(24, 1.0), 1) == (None, True)
    t, c = sk.termination_lead(-traj, -1)
    assert t == 7
