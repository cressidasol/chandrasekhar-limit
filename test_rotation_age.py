import numpy as np

from rotation_age import cooling_age, load_grid, stratified_test


def test_cooling_age_monotonic_and_plausible():
    g = load_grid("CO")
    a = cooling_age([0.6, 0.6, 0.6], [30000, 10000, 5000], g)
    assert np.all(np.diff(a) > 0)                 # cooler = older
    assert 0.3 < a[1] < 1.0                       # 0.6 Msun at 10,000 K is ~0.6 Gyr


def test_stratified_test_finds_planted_young_candidates():
    rng = np.random.default_rng(1)
    la = rng.normal(9, 0.3, 400)
    cand = np.zeros(400, bool)
    cand[:50] = True
    la[:50] -= 0.5
    obs, p, _, _ = stratified_test(la, cand, np.repeat(["a", "b"], 200), rng, n_perm=500)
    assert obs < -0.3 and p < 0.01
