import numpy as np

from util import enso_study as es


def test_isotherm_depth_interpolates_first_crossing():
    z = np.array([[5.0, 15.0, 25.0, 35.0]] * 4)
    t = np.array([[28.0, 24.0, 16.0, 12.0],     # crosses between 15 and 25 m: 15 + 4/8*10 = 20
                  [18.0, 17.0, 16.0, 15.0],     # outcrop
                  [28.0, 27.0, 26.0, 25.0],     # no crossing
                  [28.0, 21.0, 20.0, 30.0]])    # 20 counts as above; the valid limit stops before the 30
    d, nout, nnone = es.isotherm_depth(t, z, n_valid=[4, 4, 4, 3])
    assert np.isclose(d[0], 20.0)
    assert np.isnan(d[1]) and np.isnan(d[2]) and np.isnan(d[3])
    assert nout == 1 and nnone == 2


def test_isotherm_depth_exact_level():
    z = np.array([[10.0, 30.0, 50.0]])
    d, _, _ = es.isotherm_depth(np.array([[25.0, 20.0, 15.0]]), z, [3])
    assert np.isclose(d[0], 30.0)   # a level at exactly 20 degC counts as above, so the isotherm sits on it


def test_isotherm_depth_outcrop_value():
    z = np.array([[5.0, 15.0]])
    d, nout, _ = es.isotherm_depth(np.array([[18.0, 16.0]]), z, [2], outcrop_value=0.0)
    assert d[0] == 0.0 and nout == 1
