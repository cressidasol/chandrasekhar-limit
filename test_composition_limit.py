from composition_limit import COMPOSITIONS, EOS, comp_params, coulomb_newtonian_limit, max_mass, stellar_mass
from mc_sim import chandrasekhar_mass


def test_comp_params():
    mu, z23, cap = comp_params(COMPOSITIONS["Fe"])
    assert abs(mu - 56 / 26) < 1e-9 and abs(z23 - 26 ** (2 / 3)) < 1e-9 and cap == 1.37e9
    mu, z23, cap = comp_params(COMPOSITIONS["CO"])
    assert mu == 2 and abs(z23 - (6 ** (2 / 3) + 8 ** (2 / 3)) / 2) < 1e-9


def test_newtonian_ideal_tends_to_chandrasekhar():
    assert abs(stellar_mass(EOS(2.0), 1e13, gr=False) - chandrasekhar_mass(2.0)) < 0.005


def test_coulomb_numeric_matches_analytic():
    mu, z23, _ = comp_params(COMPOSITIONS["C"])
    assert abs(stellar_mass(EOS(mu, z23), 1e14, gr=False) - coulomb_newtonian_limit(mu, z23)) < 0.005


def test_gr_turning_point():
    m, rc = max_mass(EOS(2.0), 1e8, 1e12)
    assert 1.40 < m < 1.43 and 1e10 < rc < 5e10
