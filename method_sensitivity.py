"""Component 3: method sensitivity, Gaia photometric masses vs spectroscopic masses.

Gaia masses : Gentile Fusillo et al. 2021 (GF21) pure-H fits, the same stars as components 1 and 2:
              the 957-star massive sample and the 134,437-star full quality-cut catalogue.
Spectroscopic masses (Balmer-line fits to optical spectra, DA white dwarfs only):
  kepler2016   Kepler et al. 2016, MNRAS 455, 3413 (SDSS DR12), VizieR J/MNRAS/455/3413/table6
  kepler2019   Kepler et al. 2019, MNRAS 486, 2169 (SDSS DR14), J/MNRAS/486/2169/table3, 3D-corrected mass
  kepler2021   Kepler et al. 2021, MNRAS 507, 4646 (SDSS DR16), J/MNRAS/507/4646/table3
  gianninas2011 Gianninas et al. 2011, ApJ 743, 138 (bright DA survey), J/ApJ/743/138/table5

Steps:
  1. grid edge : where the GF21 mass grid ends, and how many stars sit near it
  2. cross-match: GF21 position moved from epoch 2016.0 to 2000.0 with its proper motion,
                  nearest spectroscopic entry within MATCH_ARCSEC
  3. offsets   : spectroscopic minus Gaia mass, overall and by Gaia mass bin
  4. Monte Carlo: mc_sim.run on the spectroscopic masses (and on the Gaia masses of the same
                  stars) against the ideal mu_e = 2 limit and every component 2 realistic limit

Output: results/method_sensitivity/. Report: make_method_report.py.
"""
import io
import os

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from mc_sim import BUCKETS, run
from run_full_catalogue import load as load_gf21

SPEC = "data/spectroscopic"
OUT = "results/method_sensitivity"
MATCH_ARCSEC = 5.0
GF21_EPOCH, SPEC_EPOCH = 2016.0, 2000.0
GF21_MASS_RELIABLE_MAX = 1.30   # GF21 sec. 4: masses above this are extrapolated beyond the Bedard+2020 sequences
GF21_MASS_PUBLISH_MAX = 1.40    # GF21 eq. 42: parameters published only if 0.1 < M < 1.4
GF21_LOGG_GRID_MAX = 9.5        # GF21 sec. 4: Tremblay+2011 pure-H atmosphere grid, 6.5 < log g < 9.5
SPEC_LOGG_CEIL = 9.99           # spectroscopic fits pinned at the log g = 10 model edge
FIXED_LOGG = 8.0                # entries with log g exactly 8.000 had log g fixed, not fitted: dropped
MASS_BINS = [0, 0.6, 0.8, 1.0, 1.1, 1.2, 1.3, 1.4]
SOURCES = ("kepler2016", "kepler2019", "kepler2021", "gianninas2011")


def read_tsv(path):
    """VizieR asu-tsv: comment lines, header, units line, dashes line, data."""
    with (pd.io.common.get_handle(path, "r", compression="infer")) as h:
        lines = [l for l in h.handle if not l.startswith("#") and l.strip()]
    d = pd.read_csv(io.StringIO("".join([lines[0]] + lines[3:])), sep="\t", dtype=str)
    return d.apply(lambda c: c.str.strip())


def num(s):
    return pd.to_numeric(s, errors="coerce")


def load_spec():
    """All spectroscopic DA entries in one frame: source, name, ra, dec, type, teff, logg, e_logg, mass, e_mass.

    kepler2019 logg is the 3D-corrected value; its e_logg is the 1D fit error (no 3D error is published)."""
    frames = []
    k16 = read_tsv(f"{SPEC}/kepler2016_table6.tsv.gz")
    frames.append(pd.DataFrame(dict(source="kepler2016", name=k16.SDSS, ra=num(k16._RA), dec=num(k16._DE),
                                    type=k16.SpType, teff=num(k16.Teff), logg=num(k16.logg), e_logg=num(k16.e_logg),
                                    mass=num(k16.Mass), e_mass=num(k16.e_Mass))))
    k19 = read_tsv(f"{SPEC}/kepler2019_table3.tsv.gz")
    frames.append(pd.DataFrame(dict(source="kepler2019", name=k19.SDSSJ, ra=num(k19._RA), dec=num(k19._DE),
                                    type=k19.Type, teff=num(k19.Teff3D), logg=num(k19.logg3D), e_logg=num(k19.e_logg),
                                    mass=num(k19.Mass3D), e_mass=num(k19.e_Mass3D))))
    k21 = read_tsv(f"{SPEC}/kepler2021_table3.tsv.gz")
    ra, dec = sdss_name_to_deg(k21.Name)
    frames.append(pd.DataFrame(dict(source="kepler2021", name=k21.Name, ra=ra, dec=dec, type="DA",
                                    teff=num(k21.Teff), logg=num(k21.logg), e_logg=num(k21.e_logg), mass=num(k21.Mass),
                                    e_mass=num(k21.e_Mass))))
    g11 = read_tsv(f"{SPEC}/gianninas2011_table5.tsv.gz")
    frames.append(pd.DataFrame(dict(source="gianninas2011", name="WD " + g11.WD, ra=num(g11._RA), dec=num(g11._DE),
                                    type=g11.SpT, teff=num(g11.Teff), logg=num(g11.logg), e_logg=num(g11.e_logg), mass=num(g11.Mass),
                                    e_mass=num(g11.e_Mass))))
    s = pd.concat(frames, ignore_index=True)
    return s[s.type.str.startswith("DA") & (s.e_mass > 0) & s.mass.notna() & s.ra.notna()].reset_index(drop=True)


def sdss_name_to_deg(names):
    """'HHMMSS.ss+DDMMSS.s' -> (ra, dec) in degrees."""
    n = names.str.extract(r"(\d\d)(\d\d)(\d\d\.\d+)([+-])(\d\d)(\d\d)(\d\d\.?\d*)").astype({0: float, 1: float, 2: float, 4: float, 5: float, 6: float})
    ra = 15 * (n[0] + n[1] / 60 + n[2] / 3600)
    dec = np.where(n[3] == "-", -1, 1) * (n[4] + n[5] / 60 + n[6] / 3600)
    return ra, dec


def unit(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.column_stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def gf21_at_spec_epoch(pos):
    """GF21 RA/Dec moved from epoch 2016.0 back to 2000.0 with the Gaia proper motion."""
    dt = SPEC_EPOCH - GF21_EPOCH
    pmra, pmde = pos.pmRA.fillna(0), pos.pmDE.fillna(0)
    dec = pos.DE_ICRS + pmde * dt / 3.6e6
    ra = pos.RA_ICRS + pmra * dt / 3.6e6 / np.cos(np.radians(pos.DE_ICRS))
    return ra, dec


def crossmatch(pos, spec, radius=MATCH_ARCSEC):
    """For each spectroscopic entry, the nearest GF21 star within radius. Returns spec rows + wd_name + sep."""
    ra, dec = gf21_at_spec_epoch(pos)
    tree = cKDTree(unit(ra, dec))
    chord = 2 * np.sin(np.radians(radius / 3600) / 2)
    dist, idx = tree.query(unit(spec.ra, spec.dec), distance_upper_bound=chord)
    ok = np.isfinite(dist)
    m = spec[ok].copy()
    m["wd_name"] = pos.WDJname.values[idx[ok]]
    m["sep_arcsec"] = np.degrees(2 * np.arcsin(dist[ok] / 2)) * 3600
    return m.reset_index(drop=True)


def best_per_star(m):
    """One spectroscopic mass per star: the entry with the smallest mass uncertainty."""
    return m.sort_values(["e_mass", "sep_arcsec"]).drop_duplicates("wd_name").reset_index(drop=True)


def offsets(pairs, by=None):
    """Spectroscopic minus Gaia (pure-H) mass statistics."""
    def stats(g):
        d = g.mass - g.mass_H
        z = d / np.hypot(g.e_mass, g.e_mass_H)
        return pd.Series(dict(stars=len(g), median_dM=d.median(), mean_dM=d.mean(), std_dM=d.std(),
                              mad_dM=1.4826 * (d - d.median()).abs().median(), median_z=z.median(),
                              frac_spec_lower=(d < 0).mean(),
                              median_e_mass_spec=g.e_mass.median(), median_e_mass_H=g.e_mass_H.median()))
    if by is None:
        return stats(pairs).to_frame().T
    return pairs.groupby(by, observed=True).apply(stats, include_groups=False).reset_index()


def mc_table(pairs, limits, band=0.1, n_trials=100, seed=0):
    """Component 1 Monte Carlo on spectroscopic and on Gaia masses of the same stars, against each limit."""
    rows = []
    lim = [("ideal mu_e=2", 1.459)] + [(f"{r.composition} realistic", r.M_final) for r in limits.itertuples()]
    for label, L in lim:
        for method, mcol, ecol in (("spectroscopic", "mass", "e_mass"), ("gaia", "mass_H", "e_mass_H")):
            r = run(pairs, mcol, ecol, L, band, n_trials, seed)
            rows.append(dict(limit=label, limit_msun=round(L, 4), method=method, stars=len(r),
                             best_fit_ge_limit=int((r[mcol] >= L).sum()),
                             plus1sig_ge_limit=int((r[mcol] + r[ecol] >= L).sum()),
                             **{f"mean_frac_{b}": r[f"frac_{b}"].mean() for b in BUCKETS},
                             n_frac_above_ge_0p16=int((r.frac_above >= 0.16).sum()),
                             n_frac_above_ge_0p5=int((r.frac_above >= 0.5).sum())))
    return pd.DataFrame(rows)


def grid_edge(full, pos):
    """Counts that locate the GF21 mass ceiling."""
    no_mass = pos[~pos.WDJname.isin(full.wd_name)]
    rows = [
        ("quality-cut stars in GF21 (Pwd>=0.75, RPlx>=10, RUWE<1.4)", len(pos)),
        ("  with a published pure-H mass (the full sample)", len(full)),
        ("  without a published pure-H mass", len(no_mass)),
        ("max mass_H", round(full.mass_H.max(), 4)),
        ("max mass_He", round(full.mass_He.max(), 4)),
        ("max logg_H", round(full.logg_H.max(), 4)),
        ("stars with mass_H > 1.30 (extrapolated, GF21 sec. 4)", int((full.mass_H > GF21_MASS_RELIABLE_MAX).sum())),
        ("stars with mass_H >= 1.39", int((full.mass_H >= 1.39).sum())),
        ("stars with logg_H > 9.5 (beyond atmosphere grid)", int((full.logg_H > GF21_LOGG_GRID_MAX).sum())),
    ]
    for lo in np.arange(1.30, 1.40, 0.01):
        rows.append((f"stars with {lo:.2f} <= mass_H < {lo + 0.01:.2f}", int(full.mass_H.between(lo, lo + 0.01, "left").sum())))
    return pd.DataFrame(rows, columns=["quantity", "value"]), no_mass


def main():
    os.makedirs(OUT, exist_ok=True)
    full = load_gf21()
    full = full.dropna(subset=["mass_H", "e_mass_H"]).reset_index(drop=True)
    massive = set(pd.read_csv("data/massive_wd_sample.csv").wd_name)
    pos = read_tsv(f"{SPEC}/gf21_positions.tsv.gz")
    for c in ("RA_ICRS", "DE_ICRS", "pmRA", "pmDE"):
        pos[c] = num(pos[c])

    edge, no_mass = grid_edge(full, pos)
    edge.to_csv(f"{OUT}/grid_edge.csv", index=False)

    spec_all = load_spec()
    spec_all["logg_fixed"] = spec_all.logg == FIXED_LOGG
    spec = spec_all[~spec_all.logg_fixed].reset_index(drop=True)
    m = crossmatch(pos, spec)
    gcols = ["wd_name", "teff_H", "logg_H", "mass_H", "e_mass_H", "mass_He", "e_mass_He"]
    m = m.merge(full[gcols], on="wd_name", how="left")
    m["sample"] = np.where(m.wd_name.isin(massive), "957", np.where(m.mass_H.notna(), "full", "no_gaia_mass"))
    m["spec_logg_at_ceiling"] = m.logg >= SPEC_LOGG_CEIL
    m.round(4).to_csv(f"{OUT}/matches_all_entries.csv.gz", index=False)

    best = best_per_star(m)
    pairs_full = best[best.mass_H.notna()].reset_index(drop=True)
    pairs_957 = pairs_full[pairs_full.wd_name.isin(massive)].reset_index(drop=True)
    no_gaia = best[best.mass_H.isna()].reset_index(drop=True)
    pairs_full.round(4).to_csv(f"{OUT}/pairs_full.csv.gz", index=False)
    pairs_957.round(4).to_csv(f"{OUT}/pairs_957.csv", index=False)
    no_gaia.round(4).to_csv(f"{OUT}/spec_matches_without_gaia_mass.csv", index=False)

    # overlap counts per source and sample (unique stars)
    ov = []
    for src in SOURCES + ("any",):
        s = m if src == "any" else m[m.source == src]
        a = spec_all if src == "any" else spec_all[spec_all.source == src]
        ov.append(dict(source=src, catalogue_DA_entries=len(a), dropped_logg_fixed_8=int(a.logg_fixed.sum()),
                       matched_entries=len(s),
                       stars_full=s[s.mass_H.notna()].wd_name.nunique(),
                       stars_957=s[s["sample"] == "957"].wd_name.nunique(),
                       stars_without_gaia_mass=s[s["sample"] == "no_gaia_mass"].wd_name.nunique()))
    pd.DataFrame(ov).to_csv(f"{OUT}/overlap_counts.csv", index=False)

    off = []
    for name, p in (("957", pairs_957), ("full", pairs_full)):
        o = offsets(p).assign(sample=name, subset="all")
        o2 = offsets(p.assign(mass_bin=pd.cut(p.mass_H, MASS_BINS, right=False).astype(str)), "mass_bin")
        o2 = o2.rename(columns={"mass_bin": "subset"}).assign(sample=name)
        o3 = offsets(p, "source").rename(columns={"source": "subset"}).assign(sample=name)
        off += [o, o2, o3]
    pd.concat(off, ignore_index=True)[["sample", "subset", "stars", "median_dM", "mean_dM", "std_dM", "mad_dM",
                                       "median_z", "frac_spec_lower", "median_e_mass_spec", "median_e_mass_H"]] \
        .round(4).to_csv(f"{OUT}/offsets.csv", index=False)

    limits = pd.read_csv("results/composition/limits.csv")
    mc = pd.concat([mc_table(pairs_957, limits).assign(sample="957"),
                    mc_table(pairs_full, limits).assign(sample="full"),
                    mc_table(no_gaia.assign(mass_H=np.nan, e_mass_H=np.nan), limits)
                    .query("method == 'spectroscopic'").assign(sample="no_gaia_mass")], ignore_index=True)
    mc.round(4).to_csv(f"{OUT}/mc_by_limit.csv", index=False)
    print(pd.read_csv(f"{OUT}/overlap_counts.csv").to_string())
    print(pd.read_csv(f"{OUT}/offsets.csv").to_string())
    print(edge.to_string())
    print(mc.round(4).to_string())


if __name__ == "__main__":
    main()
