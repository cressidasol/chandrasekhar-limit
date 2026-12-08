"""Component 2: composition-dependent mass limit for cold white dwarfs.

For each core composition the limit is computed in four steps:

  1. ideal     : Chandrasekhar's ideal degenerate electron gas, M = 5.836 / mu_e^2
  2. +Coulomb  : electrostatic (lattice) correction to the electron pressure,
                 Newtonian, rho_c -> infinity (analytic)
  3. +GR       : same EOS in hydrostatic equilibrium under general relativity
                 (TOV), limit = maximum of M(rho_c)
  4. +capture  : central density capped at the electron-capture (neutronization)
                 threshold of the most easily captured nucleus present;
                 limit = max of M(rho_c) for rho_c <= cap

Then the component 1 Monte Carlo (mc_sim.run) is rerun on the sample against
each limit. Physics and sources: see results/composition/summary.md.
"""
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

from mc_sim import BUCKETS, chandrasekhar_mass, run

# CGS constants (CODATA 2018)
G, C = 6.67430e-8, 2.99792458e10
HBAR, ME, MU = 1.054571817e-27, 9.1093837015e-28, 1.66053906660e-24
ALPHA, MSUN = 7.2973525693e-3, 1.98841e33
LAM = HBAR / (ME * C)                       # reduced electron Compton wavelength
EPS0 = ME * C**2 / LAM**3                   # energy-density unit of the electron gas
NE_X3 = 1 / (3 * np.pi**2 * LAM**3)         # n_e = NE_X3 * x^3, x = p_F / (m_e c)
# Lattice (ion-sphere) Coulomb pressure: P_C = -K_C <Z^2/3> e^2 n_e^4/3
# (Salpeter 1961; Shapiro & Teukolsky 1983, sec. 2.4). e^2 = alpha hbar c.
K_C = 0.3 * (4 * np.pi / 3) ** (1 / 3) * ALPHA * HBAR * C

# Electron-capture threshold densities rho_beta (g/cm^3), Coulomb-corrected, from
# Chamel et al. 2021 (arXiv:2110.11038), Table 1 (AME2020 masses). That table omits 4He;
# its value is from Shapiro & Teukolsky 1983, Table 2.2.
RHO_CAPTURE = {"He4": 1.37e11, "C12": 4.16e10, "O16": 2.06e10,
               "Ne20": 6.81e9, "Mg24": 3.51e9, "Fe56": 1.37e9}
NUCLEI = {"He4": (2, 4), "C12": (6, 12), "O16": (8, 16), "Ne20": (10, 20), "Mg24": (12, 24), "Fe56": (26, 56)}

# Core compositions, mass fractions. ONe follows typical super-AGB core models
# (O ~0.6, Ne ~0.3, Mg ~0.1; e.g. Siess 2007; Camisassa et al. 2019), illustrative.
COMPOSITIONS = {
    "He": {"He4": 1.0},
    "C": {"C12": 1.0},
    "CO": {"C12": 0.5, "O16": 0.5},
    "O": {"O16": 1.0},
    "ONe": {"O16": 0.6, "Ne20": 0.3, "Mg24": 0.1},
    "Fe": {"Fe56": 1.0},
}


def comp_params(comp):
    """mu_e, electron-weighted <Z^2/3>, and capture cap for a mass-fraction dict."""
    ye_i = {k: X * NUCLEI[k][0] / NUCLEI[k][1] for k, X in comp.items()}   # electrons per baryon from k
    ye = sum(ye_i.values())
    z23 = sum(y * NUCLEI[k][0] ** (2 / 3) for k, y in ye_i.items()) / ye
    return 1 / ye, z23, min(RHO_CAPTURE[k] for k in comp)


class EOS:
    """Cold electron gas + ion rest mass, with optional lattice Coulomb term."""

    def __init__(self, mu_e, z23=0.0):
        self.mu_e, self.kc = mu_e, K_C * z23 * NE_X3 ** (4 / 3)   # P_C = -kc x^4

    def rho(self, x):
        return self.mu_e * MU * NE_X3 * x**3

    def P(self, x):
        s = np.sqrt(1 + x * x)
        return EPS0 / (8 * np.pi**2) * (x * (2 * x * x / 3 - 1) * s + np.arcsinh(x)) - self.kc * x**4

    def dPdx(self, x):
        return EPS0 / (3 * np.pi**2) * x**4 / np.sqrt(1 + x * x) - 4 * self.kc * x**3

    def eps(self, x):
        """Total energy density: rest mass + electron kinetic + Coulomb (E_C = 3 P_C)."""
        s = np.sqrt(1 + x * x)
        kin = EPS0 / (8 * np.pi**2) * (x * (2 * x * x + 1) * s - np.arcsinh(x)) - ME * C**2 * NE_X3 * x**3
        return self.rho(x) * C**2 + kin - 3 * self.kc * x**4

    def x_of_rho(self, rho):
        return (rho / (self.mu_e * MU * NE_X3)) ** (1 / 3)

    def x_surface(self):
        """Smallest x where P = 0 (Coulomb makes P < 0 at low density)."""
        if self.kc == 0:
            return 0.0
        lo, hi = 1e-8, 1.0
        for _ in range(100):
            mid = np.sqrt(lo * hi)
            lo, hi = (mid, hi) if self.P(mid) <= 0 else (lo, mid)
        return hi * 1.0001


def stellar_mass(eos, rho_c, gr=True, with_radius=False):
    """Mass (Msun) of the cold star with central density rho_c; Newtonian if gr=False.
    with_radius=True returns (mass in Msun, radius in cm).

    Integrates in z = sqrt(1 + x^2) - 1 (electron Fermi kinetic energy / m_e c^2),
    which falls linearly to the surface, unlike x.
    """
    xs = eos.x_surface()
    zc, zs = np.hypot(1, eos.x_of_rho(rho_c)) - 1, np.hypot(1, xs) - 1

    def rhs(r, y):
        z, m = y
        z = max(z, zs, 1e-12)
        x = np.sqrt(z * (z + 2))
        P, e = eos.P(x), eos.eps(x)
        if gr:
            dP = -G * (e + P) * (m + 4 * np.pi * r**3 * P / C**2) / (C**2 * r**2 * (1 - 2 * G * m / (r * C**2)))
            dm = 4 * np.pi * r**2 * e / C**2
        else:
            dP = -G * eos.rho(x) * m / r**2
            dm = 4 * np.pi * r**2 * eos.rho(x)
        return [dP / eos.dPdx(x) * x / np.sqrt(1 + x * x), dm]

    surface = lambda r, y: y[0] - zs
    surface.terminal, surface.direction = True, -1
    xc, r0 = eos.x_of_rho(rho_c), 1.0
    m0 = 4 / 3 * np.pi * r0**3 * (eos.eps(xc) / C**2 if gr else eos.rho(xc))
    sol = solve_ivp(rhs, (r0, 1e11), [zc, m0], events=surface, rtol=1e-9, atol=[1e-14, 1e20], method="DOP853")
    m = sol.y_events[0][0][1] / MSUN
    return (m, sol.t_events[0][0]) if with_radius else m


def max_mass(eos, rho_lo, rho_hi, gr=True, n=40):
    """Maximum of M(rho_c) on [rho_lo, rho_hi] (log grid, then golden refine)."""
    grid = np.logspace(np.log10(rho_lo), np.log10(rho_hi), n)
    ms = np.array([stellar_mass(eos, r, gr) for r in grid])
    i = int(ms.argmax())
    if i == n - 1:                       # still rising at the cap: limit set by the cap
        return ms[i], grid[i]
    a, b = np.log10(grid[max(i - 1, 0)]), np.log10(grid[i + 1])
    g = (np.sqrt(5) - 1) / 2
    for _ in range(30):
        c, d = b - g * (b - a), a + g * (b - a)
        if stellar_mass(eos, 10**c, gr) > stellar_mass(eos, 10**d, gr):
            b = d
        else:
            a = c
    rc = 10 ** ((a + b) / 2)
    return stellar_mass(eos, rc, gr), rc


def coulomb_newtonian_limit(mu_e, z23):
    """rho_c -> inf Newtonian limit with Coulomb term: M_Ch * (1 - P_C/P_UR)^(3/2)."""
    ratio = K_C * z23 * NE_X3 ** (4 / 3) / (EPS0 / (12 * np.pi**2))
    return chandrasekhar_mass(mu_e) * (1 - ratio) ** 1.5


def limits_table():
    rows = []
    for name, comp in COMPOSITIONS.items():
        mu_e, z23, cap = comp_params(comp)
        eos = EOS(mu_e, z23)
        m_gr, rc_gr = max_mass(eos, 1e8, 1e12)
        m_fin, rc_fin = (m_gr, rc_gr) if rc_gr <= cap else max_mass(eos, 1e8, cap)
        rows.append(dict(composition=name, mu_e=mu_e, Z23_eff=z23,
                         M_ideal=chandrasekhar_mass(mu_e),
                         M_coulomb=coulomb_newtonian_limit(mu_e, z23),
                         M_coulomb_GR=m_gr, rho_c_GR=rc_gr,
                         rho_capture=cap, M_final=m_fin, rho_c_final=rc_fin,
                         set_by="GR instability" if rc_gr <= cap else "electron capture"))
    return pd.DataFrame(rows)


def mc_by_composition(sample, limits, band=0.1, n_trials=100, seed=0):
    """Rerun the component 1 simulator against each limit; one summary row per (composition, step, atm)."""
    rows, per_star = [], {}
    for _, L in limits.iterrows():
        for step in ("M_ideal", "M_final"):
            for atm in ("H", "He"):
                r = run(sample, f"mass_{atm}", f"e_mass_{atm}", L[step], band, n_trials, seed)
                m, e = r[f"mass_{atm}"], r[f"e_mass_{atm}"]
                rows.append(dict(composition=L.composition, limit_type=step.split("_")[1], atm=atm,
                                 limit=L[step], stars=len(r),
                                 best_fit_ge_limit=int((m >= L[step]).sum()),
                                 plus1sig_ge_limit=int((m + e >= L[step]).sum()),
                                 **{f"mean_frac_{b}": r[f"frac_{b}"].mean() for b in BUCKETS},
                                 n_frac_above_ge_0p16=int((r.frac_above >= 0.16).sum()),
                                 n_frac_above_ge_0p5=int((r.frac_above >= 0.5).sum())))
                per_star[(L.composition, step, atm)] = r
    return pd.DataFrame(rows), per_star


def main():
    import os
    out = "results/composition"
    os.makedirs(out, exist_ok=True)
    limits = limits_table()
    limits.to_csv(f"{out}/limits.csv", index=False, float_format="%.5g")
    print(limits.to_string(float_format=lambda v: f"{v:.4g}"))

    sample = pd.read_csv("data/massive_wd_sample.csv")
    summ, per_star = mc_by_composition(sample, limits)
    summ.round(4).to_csv(f"{out}/mc_by_composition.csv", index=False)
    # per-star fraction above each realistic limit, pure-H fit
    wide = sample[["wd_name", "mass_H", "e_mass_H"]].copy()
    for c in limits.composition:
        wide[f"frac_above_{c}"] = per_star[(c, "M_final", "H")].frac_above.values
    wide.round(4).to_csv(f"{out}/per_star_frac_above_H.csv", index=False)
    print(summ.to_string(float_format=lambda v: f"{v:.4g}"))


if __name__ == "__main__":
    main()
