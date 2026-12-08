"""Uncapped white dwarf masses: Gaia radius and spectroscopic log g through mass-radius relations with no 1.4 cap.

Gentile Fusillo et al. 2021 (GF21) publish masses only for 0.1 < M < 1.4 Msun, which puts an artificial
ceiling at 1.396 (see method_sensitivity.py). Here masses are re-derived three ways:

  gaia   : radius R = sqrt(G M_GF21 / g_GF21), which undoes GF21's mass-radius relation and returns the
           radius their photometric + parallax fit measured; then M = M(R) on a cold mass-radius relation.
  spec   : spectroscopic log g (Kepler 2016/2019/2021, Gianninas 2011) through the same relations.
  direct : M = g_spec R_gaia^2 / G, for stars with both. Uses no mass-radius relation at all.

Mass-radius relations (cold, T = 0, from composition_limit.stellar_mass):
  ideal  : Chandrasekhar's ideal degenerate gas, Newtonian, mu_e = 2. M -> 1.459 as R -> 0.
  CO_GR  : CO core, Coulomb + general relativity, central density up to the CO electron-capture density.
  ONe_GR : ONe core, same physics, up to the Mg-24 capture density.
A realistic relation ends at its own limiting mass, at a minimum radius R_min (maximum log g). A star
measured more compact than R_min cannot be a stable white dwarf of that composition: that is what
"over the limit" means for that relation. Such draws are counted as above the limit (mass = inf).

Monte Carlo (component 1, mc_sim.classify): each star is drawn N_TRIALS = 100 times. Radius draws are
log-normal (R > 0); log g draws are normal; each draw goes through the relation, and the fraction of
draws below / near / above the limit is recorded.

Inputs: data/gf21_wd_quality.csv, data/spectroscopic/, results/composition/limits.csv.
Output: results/uncapped_mass/. Report: make_uncapped_report.py.
"""
import os

import numpy as np
import pandas as pd

from composition_limit import COMPOSITIONS, EOS, G, MSUN, comp_params, stellar_mass
from mc_sim import BUCKETS, classify
from method_sensitivity import FIXED_LOGG, best_per_star, crossmatch, load_spec, num, read_tsv
from run_full_catalogue import load as load_gf21

OUT = "results/uncapped_mass"
RSUN = 6.957e10                 # cm, IAU 2015 nominal
N_TRIALS, SEED, BAND = 100, 0, 0.1
MASS_BINS = [0, 0.6, 0.8, 1.0, 1.1, 1.2, 1.3, 1.35, 1.4]
SPEC_ELOGG_MAX = 0.1            # spectroscopic quality: log g error <= 0.1 dex and not magnetic (DAH, DAP)
SIGMA_LNR_MAX = 0.3             # Gaia radius "well measured": 1-sigma radius error <= ~30%


def mr_relation(name, n=160):
    """Cold mass-radius table (rho_c, M in Msun, R in Rsun), ordered by increasing rho_c, plus its limit."""
    if name == "ideal":
        eos, gr, rho_max = EOS(2.0), False, 1e15
    else:
        mu_e, z23, cap = comp_params(COMPOSITIONS[name.split("_")[0]])
        eos, gr, rho_max = EOS(mu_e, z23), True, cap
    rho = np.logspace(4, np.log10(rho_max), n)
    mr = np.array([stellar_mass(eos, r, gr, with_radius=True) for r in rho])
    t = pd.DataFrame(dict(relation=name, rho_c=rho, mass=mr[:, 0], radius_rsun=mr[:, 1] / RSUN))
    t["logg"] = np.log10(G * t.mass * MSUN / (t.radius_rsun * RSUN) ** 2)
    k = int(t.mass.values.argmax())            # GR relations turn over at the instability: keep the stable branch
    t = t.iloc[: k + 1].reset_index(drop=True)
    limit = 5.836 / 4 if name == "ideal" else t.mass.iloc[-1]
    return t, limit


def mass_from_radius(rel, r):
    """M(R) on a relation table; R below the relation's minimum radius -> inf (more compact than any stable star)."""
    r = np.asarray(r, float)
    m = np.interp(np.log(r), np.log(rel.radius_rsun.values[::-1]), rel.mass.values[::-1])
    return np.where(r < rel.radius_rsun.iloc[-1], np.inf, m)


def mass_from_logg(rel, logg):
    """M(log g) on a relation table; log g above the relation's maximum -> inf."""
    logg = np.asarray(logg, float)
    m = np.interp(logg, rel.logg.values, rel.mass.values)
    return np.where(logg > rel.logg.iloc[-1], np.inf, m)


def radius_from_mass_logg(mass, logg):
    """R (Rsun) = sqrt(G M / g)."""
    return np.sqrt(G * np.asarray(mass) * MSUN / 10 ** np.asarray(logg)) / RSUN


def dlnm_dlnr(rel, r):
    """Local slope d ln M / d ln R of a relation (negative)."""
    lr, lm = np.log(rel.radius_rsun.values[::-1]), np.log(rel.mass.values[::-1])
    return np.interp(np.log(r), (lr[1:] + lr[:-1]) / 2, np.diff(lm) / np.diff(lr))


def bucket_fracs(draws, limit, band=BAND):
    """(n_stars, 3) fractions below / near / above, and the per-star median mass of the draws."""
    return classify(draws, limit, band) / draws.shape[1], np.median(draws, axis=1)


def gf21_slope(r, gf_r, gf_m, min_stars=50, n_bins=40):
    """d ln M / d ln R of GF21's own mass-radius relation, measured from the catalogue (median ln M in ln R bins).

    Flat extrapolation beyond the populated bins. Near the top GF21's relation is about 3x steeper than the
    cold ideal one (-0.25 vs -0.07 at R = 0.0033 Rsun), so the ideal slope would inflate radius errors there.
    """
    lr, lm = np.log(gf_r), np.log(gf_m)
    b = pd.cut(lr, np.linspace(lr.min(), lr.max(), n_bins + 1), include_lowest=True)
    med = pd.DataFrame(dict(lr=lr, lm=lm, b=b)).groupby("b", observed=True).agg(lr=("lr", "median"), lm=("lm", "median"), n=("lm", "size"))
    med = med[med.n >= min_stars]
    slope = np.gradient(med.lm.values, med.lr.values)
    return np.interp(np.log(r), med.lr.values, slope)


def gaia_radii(gf):
    """GF21 radius and its log uncertainty.

    sigma_lnR comes from GF21's mass error mapped back through the local slope of GF21's own mass-radius
    relation (they derive mass from radius, so e_M / M = |dlnM/dlnR| sigma_lnR). The parallax alone sets a
    floor sigma_lnR >= 1 / (parallax S/N), because R scales with distance; the larger of the two is used.
    """
    r = radius_from_mass_logg(gf.mass_H, gf.logg_H)
    s_mass = (gf.e_mass_H / gf.mass_H) / np.abs(gf21_slope(r, r, gf.mass_H))
    s_plx = 1 / gf.parallax_over_error
    return r, np.maximum(s_mass, s_plx), s_plx > s_mass


def main():
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(SEED)
    limits_csv = pd.read_csv("results/composition/limits.csv").set_index("composition")

    rels = {name: mr_relation(name) for name in ("ideal", "CO_GR", "ONe_GR")}
    pd.concat([t for t, _ in rels.values()]).round(6).to_csv(f"{OUT}/mr_relations.csv", index=False)
    rel_limits = pd.DataFrame([dict(relation=k, limit_msun=L, R_min_rsun=t.radius_rsun.iloc[-1],
                                    logg_max=t.logg.iloc[-1], rho_c_max=t.rho_c.iloc[-1]) for k, (t, L) in rels.items()])
    # the GR tables are cut at the component 2 capture cap, so their end masses must match limits.csv M_final
    for comp in ("CO", "ONe"):
        assert abs(rels[f"{comp}_GR"][1] - limits_csv.loc[comp, "M_final"]) < 2e-3, comp
    rel_limits.to_csv(f"{OUT}/relation_limits.csv", index=False)
    ideal = rels["ideal"][0]

    # ---------- gaia: GF21 radius -> uncapped mass ----------
    gf = load_gf21().dropna(subset=["mass_H", "e_mass_H", "logg_H"]).reset_index(drop=True)
    gf["radius_rsun"], gf["sigma_lnR"], gf["plx_floor_used"] = gaia_radii(gf)
    r_draws = gf.radius_rsun.values[:, None] * np.exp(gf.sigma_lnR.values[:, None] * rng.standard_normal((len(gf), N_TRIALS)))
    g_out = gf[["wd_name", "parallax_over_error", "teff_H", "logg_H", "mass_H", "e_mass_H", "radius_rsun", "sigma_lnR", "plx_floor_used"]].copy()

    # ---------- spec: log g -> uncapped mass ----------
    pos = read_tsv("data/spectroscopic/gf21_positions.tsv.gz")
    for c in ("RA_ICRS", "DE_ICRS", "pmRA", "pmDE"):
        pos[c] = num(pos[c])
    spec = load_spec()
    spec = spec[(spec.logg != FIXED_LOGG) & (spec.e_logg > 0)].reset_index(drop=True)
    sp = best_per_star(crossmatch(pos, spec))
    sp = sp.merge(gf[["wd_name", "mass_H", "e_mass_H", "logg_H", "radius_rsun", "sigma_lnR"]], on="wd_name", how="left")
    sp["has_gaia_mass"] = sp.mass_H.notna()
    sp["spec_good"] = (sp.e_logg <= SPEC_ELOGG_MAX) & ~sp.type.str.contains("H|P")
    lg_draws = sp.logg.values[:, None] + sp.e_logg.values[:, None] * rng.standard_normal((len(sp), N_TRIALS))
    s_out = sp[["wd_name", "source", "name", "type", "teff", "logg", "e_logg", "mass", "e_mass", "has_gaia_mass", "spec_good",
                "mass_H", "e_mass_H", "radius_rsun", "sigma_lnR"]].rename(columns={"mass": "mass_spec_pub", "e_mass": "e_mass_spec_pub"})

    # ---------- direct: M = g_spec R_gaia^2 / G (no mass-radius relation) ----------
    dp = sp[sp.has_gaia_mass & sp.spec_good].index.values
    r_d = sp.radius_rsun.values[dp, None] * np.exp(sp.sigma_lnR.values[dp, None] * rng.standard_normal((len(dp), N_TRIALS)))
    m_direct = 10 ** lg_draws[dp] * (r_d * RSUN) ** 2 / G / MSUN
    d_out = sp.loc[dp, ["wd_name", "source", "logg", "e_logg", "mass_H", "e_mass_H", "radius_rsun", "sigma_lnR"]].copy()
    d_out["mass_direct"] = 10 ** d_out.logg * (d_out.radius_rsun * RSUN) ** 2 / G / MSUN
    d_out["mass_direct_p16"], d_out["mass_direct_p84"] = np.percentile(m_direct, [16, 84], axis=1)

    # ---------- Monte Carlo against each relation's own limit (and the ideal relation vs realistic limits) ----------
    tests = [("ideal", "ideal mu_e=2", 1.459), ("ideal", "ONe realistic", limits_csv.loc["ONe", "M_final"]),
             ("CO_GR", "CO realistic", rels["CO_GR"][1]), ("ONe_GR", "ONe realistic", rels["ONe_GR"][1])]
    rows = []
    for rel_name, lim_name, L in tests:
        rel = rels[rel_name][0]
        tag = f"{rel_name}__{lim_name.split()[0]}"
        for method, out, draws in (("gaia", g_out, mass_from_radius(rel, r_draws)),
                                   ("spec", s_out, mass_from_logg(rel, lg_draws))):
            frac, med = bucket_fracs(draws, L)
            out[f"m_{rel_name}"] = np.minimum(med, 9.99)   # median draw; inf (beyond R_min) shown as 9.99
            out[f"frac_above_{tag}"] = frac[:, 2]
            for sub, mask in ((("all", np.ones(len(out), bool)),
                               (f"sigma_lnR <= {SIGMA_LNR_MAX}", out.sigma_lnR.values <= SIGMA_LNR_MAX)) if method == "gaia" else
                              (("all", np.ones(len(out), bool)), ("good", out.spec_good.values),
                               ("good, no GF21 mass", out.spec_good.values & ~out.has_gaia_mass.values))):
                f = frac[mask]
                rows.append(dict(method=method, subset=sub, relation=rel_name, limit=lim_name, limit_msun=round(L, 4),
                                 stars=int(mask.sum()), median_ge_limit=int((med[mask] >= L).sum()),
                                 **{f"mean_frac_{b}": f[:, i].mean() for i, b in enumerate(BUCKETS)},
                                 n_frac_above_ge_0p16=int((f[:, 2] >= 0.16).sum()),
                                 n_frac_above_ge_0p5=int((f[:, 2] >= 0.5).sum())))
    for lim_name, L in (("ideal mu_e=2", 1.459), ("CO realistic", rels["CO_GR"][1]), ("ONe realistic", rels["ONe_GR"][1])):
        frac, med = bucket_fracs(m_direct, L)
        d_out[f"frac_above_direct__{lim_name.split()[0]}"] = frac[:, 2]
        rows.append(dict(method="direct", subset="good", relation="none (g R^2 / G)", limit=lim_name, limit_msun=round(L, 4),
                         stars=len(d_out), median_ge_limit=int((med >= L).sum()),
                         **{f"mean_frac_{b}": frac[:, i].mean() for i, b in enumerate(BUCKETS)},
                         n_frac_above_ge_0p16=int((frac[:, 2] >= 0.16).sum()), n_frac_above_ge_0p5=int((frac[:, 2] >= 0.5).sum())))
    mc = pd.DataFrame(rows)

    # ---------- comparisons ----------
    def cmp(new, old, bins_on):
        d = new - old
        return pd.DataFrame(dict(dm=d, b=pd.cut(bins_on, MASS_BINS, right=False).astype(str))).groupby("b").dm.agg(
            stars="size", median_dM="median", mean_dM="mean", std_dM="std").reset_index().rename(columns={"b": "mass_bin"})
    comp = pd.concat([
        cmp(g_out.m_ideal, g_out.mass_H, g_out.mass_H).assign(comparison="gaia ideal-relation minus GF21 mass_H"),
        cmp(g_out.m_ONe_GR.where(g_out.m_ONe_GR < 9), g_out.mass_H, g_out.mass_H).assign(comparison="gaia ONe_GR-relation minus GF21 mass_H"),
        cmp(s_out.m_ideal[s_out.spec_good], s_out.mass_spec_pub[s_out.spec_good], s_out.mass_spec_pub[s_out.spec_good]).assign(comparison="spec ideal-relation minus published spec mass"),
        cmp(s_out.m_ideal[s_out.spec_good], s_out.mass_H[s_out.spec_good], s_out.mass_H[s_out.spec_good]).assign(comparison="spec ideal-relation minus GF21 mass_H"),
        cmp(d_out.mass_direct, d_out.mass_H, d_out.mass_H).assign(comparison="direct g R^2/G minus GF21 mass_H"),
    ], ignore_index=True)

    # ---------- candidates: frac_above >= 0.16 on a realistic (Coulomb + GR) relation, against its own limit ----------
    fa = lambda df: df.filter(like="_GR__")          # self-consistent: relation and limit from the same physics
    cand = pd.concat([
        g_out[fa(g_out).max(axis=1) >= 0.16].assign(method="gaia"),
        s_out[(fa(s_out).max(axis=1) >= 0.16) & s_out.spec_good].assign(method="spec"),
    ], ignore_index=True)
    # direct masses above 1.459 cannot belong to any cold white dwarf: they flag radius / log g tension
    d_out["tension"] = d_out.mass_direct_p16 > 1.459

    rel_limits.round(6).to_csv(f"{OUT}/relation_limits.csv", index=False)
    g_out.round(5).to_csv(f"{OUT}/gaia_uncapped.csv.gz", index=False)
    s_out.round(5).to_csv(f"{OUT}/spec_uncapped.csv", index=False)
    d_out.round(5).to_csv(f"{OUT}/direct_mass.csv", index=False)
    mc.round(4).to_csv(f"{OUT}/mc_by_relation.csv", index=False)
    comp.round(4).to_csv(f"{OUT}/comparisons.csv", index=False)
    cand.round(4).to_csv(f"{OUT}/candidates.csv", index=False)
    print(rel_limits.to_string())
    print(f"gaia stars {len(g_out)}, parallax floor used for {int(g_out.plx_floor_used.sum())}")
    print(f"spec stars {len(s_out)} ({int((~s_out.has_gaia_mass).sum())} without GF21 mass), direct {len(d_out)}")
    print(mc.round(4).to_string())
    print(comp.round(4).to_string())
    print(f"candidates: {len(cand)} rows, {cand.wd_name.nunique()} stars")


if __name__ == "__main__":
    main()
