import numpy as np

from mc_sim import chandrasekhar_mass, classify, simulate


def test_chandrasekhar_mass():
    assert abs(chandrasekhar_mass(2.0) - 1.459) < 1e-3


def test_classify_edges():
    m = np.array([[1.0, 1.36, 1.45, 1.46]])
    assert classify(m, limit=1.46, band=0.1).tolist() == [[1, 2, 1]]


def test_simulate_fractions():
    f = simulate([1.0, 1.46, 2.0], [0.01, 0.05, 0.01], limit=1.46, band=0.1, n_trials=20000)
    assert np.allclose(f.sum(1), 1)
    assert f[0, 0] == 1 and f[2, 2] == 1          # far below / far above
    assert abs(f[1, 2] - 0.5) < 0.02               # mean on the limit -> half above
