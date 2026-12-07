import numpy as np
import pandas as pd

from method_sensitivity import best_per_star, crossmatch, sdss_name_to_deg


def test_sdss_name_to_deg():
    ra, dec = sdss_name_to_deg(pd.Series(["094107.47-001949.70", "000000.00+300000.0"]))
    assert abs(ra[0] - 145.28112) < 1e-4 and abs(dec[0] + 0.33047) < 1e-4
    assert ra[1] == 0 and dec[1] == 30


def test_crossmatch_uses_proper_motion():
    # star at (10, 20) in 2016 moving +3600 mas/yr in Dec: it was 16 arcsec south in 2000
    pos = pd.DataFrame(dict(WDJname=["A", "B"], RA_ICRS=[10.0, 50.0], DE_ICRS=[20.0, 20.0], pmRA=[0.0, 0.0], pmDE=[1000.0, 0.0]))
    spec = pd.DataFrame(dict(ra=[10.0, 10.0, 50.0], dec=[20 - 16 / 3600, 20.0, 20 + 4 / 3600], e_mass=[0.1, 0.1, 0.1]))
    m = crossmatch(pos, spec, radius=5)
    assert list(m.wd_name) == ["A", "B"] and np.allclose(m.sep_arcsec, [0, 4], atol=1e-3)


def test_best_per_star_takes_smallest_error():
    m = pd.DataFrame(dict(wd_name=["A", "A", "B"], e_mass=[0.05, 0.01, 0.2], sep_arcsec=[0.1, 0.2, 0.1], mass=[1, 2, 3]))
    assert list(best_per_star(m).sort_values("wd_name").mass) == [2, 3]
