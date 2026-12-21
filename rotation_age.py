"""Component 4: rotation-decay timeline check.

If rotation holds some white dwarfs above the non-rotating limit, those stars should be young: spin
decays with time, and once it has, the star can no longer be supported. So near- or over-limit
candidates should have systematically shorter cooling ages than stars of the same mass that are
comfortably below the limit.

Test
  1. Cooling age for every star from its GF21 pure-H Teff and mass, interpolated on cooling tracks:
       CO  : Bedard et al. 2020 thick-H sequences, 0.20 to 1.30 Msun (the models GF21 used for masses)
       ONe : Camisassa et al. 2019 ultra-massive ONe DA tracks, 1.10 to 1.29 Msun
     Masses beyond a grid's mass range are clipped to its edge track and flagged.
  2. Candidates = stars whose Monte Carlo frac_above (components 1 to 3) reaches a threshold.
     Controls = the rest of the same sample.
  3. Candidates and controls are compared inside strata of mass (0.02 Msun bins), and of mass x
     parallax S/N quartile. Parallax S/N matters because candidates are partly selected by large mass
     errors, and large errors go with faint, distant stars.
     Statistic: mean log10(cooling age) of candidates minus the stratum-weighted control mean.
     p-value: labels shuffled within strata (N_PERM times), one-sided, candidates younger.

Inputs : data/massive_wd_sample.csv, results/composition/per_star_frac_above_H.csv,
         results/uncapped_mass/gaia_uncapped.csv.gz, data/cooling/.
Output : results/rotation_age/ (ages.csv.gz, tests.csv, summary.md).
"""
import glob
import os
import re

import numpy as np
import pandas as pd

OUT = "results/rotation_age"
COOL = "data/cooling"
N_PERM, SEED = 10000, 0
MASS_STEP = 0.02
YOUNG_GYR = 1.0


def read_bedard(path):
    """Bedard 2020 sequence: 3 lines per model; first line = #Mod Teff logg R Age(yr) L."""
    rows = []
    for line in open(path):
        p = line.split()
        if len(p) == 6 and p[0].isdigit():
            rows.append((float(p[1]), float(p[4])))
    t = np.array(rows)
    return t[:, 0], t[:, 1]


def read_camisassa(path):
    """Camisassa 2019 track: columns LOG(L) LOG(TEFF) ... Log(edad/Myr) (col 9) ...; cooling age from first model."""
    d = np.loadtxt(path, skiprows=1, usecols=(1, 8))
    teff, age = 10 ** d[:, 0], 10 ** d[:, 1] * 1e6
    k = int(teff.argmax())                    # cooling starts at the hottest point of the track
    return teff[k:], age[k:] - age[k]


def load_grid(kind):
    if kind == "CO":
        files = sorted(glob.glob(f"{COOL}/bedard2020_thick/seq_*_thick.txt"))
        mass = [int(re.search(r"seq_(\d+)_", f).group(1)) / 100 for f in files]
        tracks = [read_bedard(f) for f in files]
    else:
        files = sorted(glob.glob(f"{COOL}/camisassa2019_one/*_DA.trk"))
        mass = [int(re.search(r"(\d+)_DA", f).group(1)) / 100 for f in files]
        tracks = [read_camisassa(f) for f in files]
    return np.array(mass), tracks


def track_log_age(teff_track, age_track, teff):
    """log10 cooling age (yr) at teff on one track (Teff falls monotonically with age after the start)."""
    order = np.argsort(teff_track)
    la = np.log10(np.maximum(age_track[order], 1e3))
    return np.interp(np.log10(teff), np.log10(teff_track[order]), la)


def cooling_age(mass, teff, grid):
    """Cooling age (Gyr) by interpolating log age linearly in mass between bracketing tracks."""
    gm, tracks = grid
    m = np.clip(np.asarray(mass, float), gm[0], gm[-1])
    la = np.array([track_log_age(t, a, teff) for t, a in tracks])          # (n_tracks, n_stars)
    i = np.clip(np.searchsorted(gm, m) - 1, 0, len(gm) - 2)
    w = (m - gm[i]) / (gm[i + 1] - gm[i])
    cols = np.arange(len(m))
    return 10 ** ((1 - w) * la[i, cols] + w * la[i + 1, cols]) / 1e9


def strata(df, with_plx):
    s = np.floor(df.mass_H / MASS_STEP).astype(int).astype(str)
    if with_plx:
        s = s + "_" + pd.qcut(df.parallax_over_error, 4, labels=False, duplicates="drop").astype(str)
    return s.values


def stratified_test(log_age, is_cand, strat, rng, n_perm=N_PERM):
    """Mean log age of candidates minus stratum-matched control mean, and a one-sided permutation p-value."""
    keep = pd.Series(is_cand).groupby(strat).transform(lambda g: g.any() and not g.all()).values
    la, c, s = log_age[keep], is_cand[keep], strat[keep]
    codes = pd.factorize(s)[0]

    def stat(cc):
        tot = np.bincount(codes, la)
        n = np.bincount(codes)
        nc = np.bincount(codes, cc)
        sc = np.bincount(codes, la * cc)
        ctrl_mean = (tot - sc) / (n - nc)
        return la[cc].mean() - np.sum(nc * ctrl_mean) / nc.sum()

    obs = stat(c)
    perm = np.empty(n_perm)
    groups = [np.where(codes == k)[0] for k in range(codes.max() + 1)]
    for j in range(n_perm):
        cc = c.copy()
        for g in groups:
            cc[g] = rng.permutation(cc[g])
        perm[j] = stat(cc)
    p = (1 + np.sum(perm <= obs)) / (1 + n_perm)
    return obs, p, int(c.sum()), int((~c).sum())


def samples():
    """(name, frame with wd_name/mass_H/teff_H/parallax_over_error, candidate mask, description)."""
    ms = pd.read_csv("data/massive_wd_sample.csv")
    fa = pd.read_csv("results/composition/per_star_frac_above_H.csv")
    s957 = ms.merge(fa[["wd_name", "frac_above_CO", "frac_above_ONe"]], on="wd_name")
    g = pd.read_csv("results/uncapped_mass/gaia_uncapped.csv.gz")
    g = g[g.mass_H >= 1.0].reset_index(drop=True)
    clean = g[g.sigma_lnR <= 0.3].reset_index(drop=True)
    return [
        ("957, GF21 mass vs CO limit, frac_above >= 0.16", s957, s957.frac_above_CO >= 0.16),
        ("957, GF21 mass vs CO limit, frac_above >= 0.5", s957, s957.frac_above_CO >= 0.5),
        ("957, GF21 mass vs ONe limit, frac_above >= 0.16", s957, s957.frac_above_ONe >= 0.16),
        ("957, GF21 mass vs ONe limit, frac_above >= 0.5", s957, s957.frac_above_ONe >= 0.5),
        ("full (M >= 1.0), uncapped ONe_GR, frac_above >= 0.16", g, g.frac_above_ONe_GR__ONe >= 0.16),
        ("clean (M >= 1.0, sigma_lnR <= 0.3), uncapped ONe_GR, frac_above > 0", clean, clean.frac_above_ONe_GR__ONe > 0),
        ("clean (M >= 1.0, sigma_lnR <= 0.3), ideal vs ONe limit, frac_above >= 0.16", clean, clean.frac_above_ideal__ONe >= 0.16),
    ]


def main():
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(SEED)
    grids = {k: load_grid(k) for k in ("CO", "ONe")}
    rows, ages = [], {}
    for name, d, cand in samples():
        cand = cand.values
        for kind, (gm, _) in grids.items():
            key = (id(d), kind)
            if key not in ages:
                ages[key] = cooling_age(d.mass_H, d.teff_H, grids[kind])
            age = ages[key]
            la = np.log10(age)
            for with_plx in (False, True):
                obs, p, nc, nk = stratified_test(la, cand, strata(d, with_plx), rng)
                rows.append(dict(
                    sample=name, cooling_models=kind, strata="mass x plx S/N quartile" if with_plx else "mass",
                    candidates=int(cand.sum()), controls=int((~cand).sum()),
                    candidates_in_shared_strata=nc, controls_in_shared_strata=nk,
                    median_age_cand_gyr=np.median(age[cand]), median_age_ctrl_gyr=np.median(age[~cand]),
                    frac_young_cand=np.mean(age[cand] < YOUNG_GYR), frac_young_ctrl=np.mean(age[~cand] < YOUNG_GYR),
                    median_teff_cand=np.median(d.teff_H[cand]), median_teff_ctrl=np.median(d.teff_H[~cand]),
                    mass_clipped_cand=int(((d.mass_H[cand] < gm[0]) | (d.mass_H[cand] > gm[-1])).sum()),
                    dlog_age_matched=obs, p_cand_younger=p))
    tests = pd.DataFrame(rows)
    tests.round(4).to_csv(f"{OUT}/tests.csv", index=False)

    # per-star ages for the 957 sample and the M >= 1.0 uncapped set
    _, s957, _ = samples()[0]
    out957 = s957[["wd_name", "mass_H", "e_mass_H", "teff_H", "parallax_over_error", "frac_above_CO", "frac_above_ONe"]].copy()
    out957["age_cool_CO_gyr"] = cooling_age(out957.mass_H, out957.teff_H, grids["CO"])
    out957["age_cool_ONe_gyr"] = cooling_age(out957.mass_H, out957.teff_H, grids["ONe"])
    out957.round(4).to_csv(f"{OUT}/ages_957.csv", index=False)
    print(tests.round(3).to_string())


if __name__ == "__main__":
    main()
