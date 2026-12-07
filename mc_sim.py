"""Monte Carlo mass-uncertainty propagation for massive white dwarfs.

For each star, draw N masses from Normal(mass, sigma) and count how many
draws land in each outcome bucket relative to a mass limit:

    below : m <  limit - band
    near  : limit - band <= m < limit
    above : m >= limit

The limit defaults to the Chandrasekhar mass for mu_e = 2 and can be set
directly (--limit) or through mu_e (--mu-e), so component 2 can reuse it.
"""
import argparse

import numpy as np
import pandas as pd

M_CH_COEFF = 5.836  # M_Ch = 5.836 / mu_e^2 Msun (Chandrasekhar 1939; Shapiro & Teukolsky 1983)
BUCKETS = ("below", "near", "above")


def chandrasekhar_mass(mu_e=2.0):
    return M_CH_COEFF / mu_e**2


def classify(masses, limit, band):
    """Return bucket counts (below, near, above) along the last axis."""
    above = masses >= limit
    near = (masses >= limit - band) & ~above
    below = ~(above | near)
    return np.stack([below.sum(-1), near.sum(-1), above.sum(-1)], axis=-1)


def simulate(mass, sigma, limit, band=0.1, n_trials=100, seed=0):
    """Fraction of trials in each bucket, one row per star."""
    mass = np.asarray(mass, float)[:, None]
    sigma = np.asarray(sigma, float)[:, None]
    rng = np.random.default_rng(seed)
    draws = mass + sigma * rng.standard_normal((mass.shape[0], n_trials))
    return classify(draws, limit, band) / n_trials


def run(df, mass_col, err_col, limit, band, n_trials, seed):
    d = df.dropna(subset=[mass_col, err_col]).reset_index(drop=True)
    frac = simulate(d[mass_col], d[err_col], limit, band, n_trials, seed)
    out = d[["wd_name", mass_col, err_col]].copy()
    for i, b in enumerate(BUCKETS):
        out[f"frac_{b}"] = frac[:, i]
    out["z_to_limit"] = (limit - d[mass_col]) / d[err_col]
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data", default="data/massive_wd_sample.csv")
    p.add_argument("--atm", choices=["H", "He"], default="H", help="which atmosphere fit to use")
    p.add_argument("--mu-e", type=float, default=2.0)
    p.add_argument("--limit", type=float, help="override the limit (Msun)")
    p.add_argument("--band", type=float, default=0.1, help="width of the near-limit band (Msun)")
    p.add_argument("--n-trials", type=int, default=100)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--out", default=None)
    a = p.parse_args()

    limit = a.limit if a.limit is not None else chandrasekhar_mass(a.mu_e)
    res = run(pd.read_csv(a.data), f"mass_{a.atm}", f"e_mass_{a.atm}", limit, a.band, a.n_trials, a.seed)
    out = a.out or f"results/mc_results_{a.atm}.csv"
    res.round(4).to_csv(out, index=False)

    print(f"atm={a.atm} limit={limit:.4f} band={a.band} n_trials={a.n_trials} seed={a.seed} stars={len(res)}")
    print("mean fraction per bucket:", {b: round(res[f'frac_{b}'].mean(), 4) for b in BUCKETS})
    for thr in (0.05, 0.16, 0.5):
        print(f"stars with frac_above >= {thr}: {(res.frac_above >= thr).sum()}")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
