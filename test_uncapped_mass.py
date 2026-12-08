import numpy as np

from uncapped_mass import gf21_slope, mass_from_logg, mass_from_radius, mr_relation, radius_from_mass_logg


def test_radius_from_mass_logg():
    # 0.6 Msun at log g = 8.0 is about 0.0128 Rsun
    assert abs(radius_from_mass_logg(0.6, 8.0) - 0.01284) < 2e-4


def test_ideal_relation_is_uncapped():
    t, lim = mr_relation("ideal", n=40)
    assert lim == 5.836 / 4 and t.mass.iloc[-1] > 1.455 and (np.diff(t.radius_rsun) < 0).all()
    # radius of a 1.38 Msun cold ideal star is ~0.0034 Rsun; the inverse returns the mass
    assert abs(mass_from_radius(t, np.interp(1.38, t.mass, t.radius_rsun)) - 1.38) < 1e-3


def test_realistic_relation_ends_at_its_limit():
    t, lim = mr_relation("ONe_GR", n=40)
    assert abs(lim - 1.3574) < 2e-3
    r_min, g_max = t.radius_rsun.iloc[-1], t.logg.iloc[-1]
    assert np.isinf(mass_from_radius(t, 0.9 * r_min)) and np.isfinite(mass_from_radius(t, 1.1 * r_min))
    assert np.isinf(mass_from_logg(t, g_max + 0.01)) and mass_from_logg(t, g_max - 0.01) < lim


def test_gf21_slope_power_law():
    r = np.geomspace(0.003, 0.02, 5000)
    m = 0.01 * r ** -1.2
    assert np.allclose(gf21_slope(np.array([0.005, 0.01]), r, m, min_stars=10), -1.2, atol=0.02)
