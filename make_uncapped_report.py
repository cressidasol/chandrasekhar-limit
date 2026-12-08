"""Build results/uncapped_mass/{summary.md, uncapped_report.pdf, *.png} from uncapped_mass.py outputs."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.lib.units import cm
from reportlab.platypus import Image, PageBreak, Paragraph, SimpleDocTemplate, Spacer

from run_full_catalogue import table
from uncapped_mass import OUT, SIGMA_LNR_MAX, SPEC_ELOGG_MAX

ss = getSampleStyleSheet()
P = lambda t, s="BodyText": Paragraph(t, ss[s])
fmt = lambda v, n=3: "-" if pd.isna(v) else (
    (f"{v:.3g}" if abs(v) >= 1e5 else f"{v:.{n}f}") if isinstance(v, (float, np.floating)) else str(v))

rel = pd.read_csv(f"{OUT}/mr_relations.csv")
lim = pd.read_csv(f"{OUT}/relation_limits.csv")
mc = pd.read_csv(f"{OUT}/mc_by_relation.csv")
cmp = pd.read_csv(f"{OUT}/comparisons.csv")
g = pd.read_csv(f"{OUT}/gaia_uncapped.csv.gz")
s = pd.read_csv(f"{OUT}/spec_uncapped.csv")
d = pd.read_csv(f"{OUT}/direct_mass.csv")
L_ONE = lim.set_index("relation").loc["ONe_GR", "limit_msun"]
COLORS = {"ideal": "#4a6fa5", "CO_GR": "#2a9d8f", "ONe_GR": "#c0392b"}

# Figure 1: relations in (R, M) with GF21 top end, and in (log g, M) with spectroscopic top end
fig, axs = plt.subplots(1, 2, figsize=(8.4, 3.4))
top = g[g.mass_H >= 1.2]
ok = top.sigma_lnR <= SIGMA_LNR_MAX
ax = axs[0]
ax.scatter(top.radius_rsun[~ok], top.mass_H[~ok], s=5, color="#bbb", label=f"GF21, sigma_lnR > {SIGMA_LNR_MAX}")
ax.scatter(top.radius_rsun[ok], top.mass_H[ok], s=5, color="#333", label=f"GF21, sigma_lnR <= {SIGMA_LNR_MAX}")
for name, t in rel.groupby("relation"):
    ax.plot(t.radius_rsun, t.mass, color=COLORS[name], lw=1.2, label=name)
ax.axhline(1.396, color="k", ls=":", lw=0.7)
ax.set_xscale("log"); ax.set_xlim(0.0012, 0.008); ax.set_ylim(1.15, 1.47)
ax.set_xlabel("radius (Rsun)"); ax.set_ylabel("mass (Msun)"); ax.legend(fontsize=6)
ax.set_title("GF21 radius vs mass_H; dotted: GF21 ceiling 1.396", fontsize=7)
ax = axs[1]
sg = s[s.spec_good & (s.logg >= 9.0)]
for name, t in rel.groupby("relation"):
    ax.plot(t.logg, t.mass, color=COLORS[name], lw=1.2, label=name)
ax.plot(sg.logg, np.full(len(sg), 1.18), "|", color="k", ms=8, label=f"spec log g >= 9 (good, {len(sg)})")
ax.set_xlim(8.9, 10.4); ax.set_ylim(1.15, 1.47)
ax.set_xlabel("log g"); ax.set_ylabel("mass (Msun)"); ax.legend(fontsize=6)
ax.set_title("mass-radius relations as M(log g); ticks: spectroscopic stars", fontsize=7)
fig.tight_layout(); fig.savefig(f"{OUT}/relations.png", dpi=200); plt.close(fig)

# Figure 2: over-limit Monte Carlo signal vs radius uncertainty
fig, ax = plt.subplots(figsize=(6.5, 3.0))
t = g[g.mass_H >= 1.2]
ax.scatter(t.sigma_lnR, t.frac_above_ONe_GR__ONe, s=6, c=t.mass_H, cmap="viridis")
ax.axvline(SIGMA_LNR_MAX, color="#c33", ls="--", lw=0.8)
ax.axhline(0.16, color="k", ls=":", lw=0.7)
ax.set_xscale("log"); ax.set_xlabel("sigma_lnR (GF21 radius, 1 sigma, log)"); ax.set_ylabel("frac_above, ONe_GR relation")
ax.set_title(f"{len(t)} GF21 stars with mass_H >= 1.2; colour = mass_H", fontsize=7)
fig.tight_layout(); fig.savefig(f"{OUT}/frac_above_vs_sigma.png", dpi=200); plt.close(fig)

MC_COLS = ["method", "subset", "relation", "limit", "limit_msun", "stars", "median_ge_limit", "mean_frac_below",
           "mean_frac_near", "mean_frac_above", "n_frac_above_ge_0p16", "n_frac_above_ge_0p5"]
MC_HEAD = ["Method", "Subset", "Relation", "Limit", "Msun", "Stars", "median>=lim", "below", "near", "above", "n(fa>=0.16)", "n(fa>=0.5)"]
gtop = g.sort_values("frac_above_ONe_GR__ONe", ascending=False).head(15)
GT_COLS = ["wd_name", "parallax_over_error", "mass_H", "e_mass_H", "radius_rsun", "sigma_lnR", "m_ideal", "m_ONe_GR",
           "frac_above_ideal__ONe", "frac_above_ONe_GR__ONe"]
GT_HEAD = ["Star", "plx S/N", "mass_H", "e_mass_H", "R (Rsun)", "sigma_lnR", "M ideal", "M ONe_GR", "fa ideal vs ONe", "fa ONe_GR"]
gwell = g[g.sigma_lnR <= SIGMA_LNR_MAX].sort_values("frac_above_ONe_GR__ONe", ascending=False).head(10)
stop = s[s.spec_good].sort_values("logg", ascending=False).head(12)
ST_COLS = ["wd_name", "source", "type", "teff", "logg", "e_logg", "mass_spec_pub", "mass_H", "m_ideal", "m_ONe_GR",
           "frac_above_ideal__ONe", "frac_above_ONe_GR__ONe"]
ST_HEAD = ["Star", "Source", "Type", "Teff", "log g", "e_logg", "M pub", "GF21 mass_H", "M ideal", "M ONe_GR", "fa ideal vs ONe", "fa ONe_GR"]
snog = s[s.spec_good & ~s.has_gaia_mass].sort_values("logg", ascending=False)
d["ratio"] = d.mass_direct / d.mass_H
n_ok = int((g.sigma_lnR <= SIGMA_LNR_MAX).sum())
n_top = len(top)
n_top_ok = int(ok.sum())


def rows(df, cols, head, n=3):
    return [head] + [[fmt(v, n) for v in r] for r in df[cols].itertuples(index=False)]


def md(df, cols, head, n=3):
    r = rows(df, cols, head, n)
    return "\n".join(["| " + " | ".join(x) + " |" for x in [r[0], ["---"] * len(head)] + r[1:]])


FINDINGS = [
    "Undoing GF21's mass-radius relation (R = sqrt(G M / g)) and pushing the radii through a cold ideal "
    "Chandrasekhar relation, which only stops at 1.459, gives masses within 0.025 Msun of GF21's for mass_H >= 1.0. "
    "For the 35 stars with GF21 mass_H in [1.35, 1.40) the uncapped mass is 0.008 lower on median. "
    "So the GF21 ceiling does not hide heavier masses among stars that already have a published mass: no star "
    "reaches 1.459 once its own radius is used.",
    "Against a self-consistent limit (Coulomb + GR relation and its own maximum mass), no star whose radius is "
    f"known to about 30% or better ({n_ok:,} stars) has frac_above >= 0.16. "
    f"All {int(mc.query('method==\"gaia\" & subset==\"all\" & relation==\"ONe_GR\"').n_frac_above_ge_0p16.iloc[0])} "
    "stars with frac_above >= 0.16 for the ONe limit have sigma_lnR > 0.3. GF21 published very large mass errors "
    "(up to 1.2 Msun) at the top of the catalogue, so their radius draws spread across the minimum radius. That "
    "is noise, not a detection (Figure 2).",
    "Mixing physics changes the count. With the ideal relation and the ONe realistic limit (1.357), 7 "
    "well-measured Gaia stars and 8 good spectroscopic stars have median mass above the limit. With the ONe "
    "Coulomb + GR relation for both, there are none: a log g of 9.6 is a stable 1.34 Msun ONe star in that relation. "
    "The paper should state that 'above the limit' only makes sense if the mass-radius relation and the limit come "
    "from the same physics.",
    f"Spectroscopic log g, mass-radius-independent of Gaia: {int(s.spec_good.sum()):,} good DA stars "
    f"(e_logg <= {SPEC_ELOGG_MAX}, not magnetic). The highest good log g is {stop.logg.iloc[0]:.3f} "
    f"({stop.wd_name.iloc[0]}). Higher values (up to 9.83) all have e_logg of 0.29 to 2 dex or are magnetic, "
    f"such as WD 1658+441 at 9.72. The highest good value is below the ONe maximum of {lim.set_index('relation').loc['ONe_GR', 'logg_max']:.2f}. "
    f"Of the 1,579 no-GF21-mass stars, {len(snog)} have a good spectroscopic log g, and none is over any self-consistent limit.",
    f"Direct mass M = g R^2 / G (no relation at all) for {len(d):,} stars with both measurements has a median "
    f"ratio to GF21 of {d.ratio.median():.2f} and a robust scatter of "
    f"{1.4826 * (d.ratio - d.ratio.median()).abs().median():.2f}. The ratio drifts with Teff (0.56 below 8,000 K, "
    "1.14 at 12,000 to 20,000 K). That drift is the known Gaia vs spectroscopic temperature and log g "
    f"systematics. {int(d.tension.sum())} stars have even their 16th-percentile direct mass above 1.459, which no "
    "cold white dwarf can have. That flags inconsistent radius and log g (binaries, wrong log g), not over-limit "
    "stars. The direct method cannot find over-limit stars with current data.",
    "Not done: the 1,579 quality-cut stars with no GF21 parameters, apart from the 25 with good spectra. A fresh "
    "photometric fit for them needs Gaia G/BP/RP photometry and synthetic DA colours. Both are fetched from VizieR "
    "and the Montreal model grid, and this session's network policy blocked vizier.cfa.harvard.edu.",
]


def summary_md():
    lt = lim.copy()
    out = ["# Uncapped masses: Gaia radius and spectroscopic log g without the 1.4 cap", "",
           "Generated by `uncapped_mass.py` and `make_uncapped_report.py`. Full report: `uncapped_report.pdf`.", "",
           "## Findings", ""] + [f"{i + 1}. {f}" for i, f in enumerate(FINDINGS)] + [
           "", "## Mass-radius relations (cold)", "",
           md(lt, ["relation", "limit_msun", "R_min_rsun", "logg_max", "rho_c_max"],
              ["Relation", "Limit (Msun)", "R_min (Rsun)", "log g max", "rho_c max (g/cm3)"], 5), "",
           "## Monte Carlo (100 draws per star)", "", md(mc, MC_COLS, MC_HEAD, 4), "",
           "## Uncapped minus reference mass, by mass bin", "",
           md(cmp, ["comparison", "mass_bin", "stars", "median_dM", "mean_dM", "std_dM"],
              ["Comparison", "Bin", "Stars", "median dM", "mean dM", "std dM"], 4), "",
           "## Gaia: highest frac_above (ONe_GR), all stars", "", md(gtop, GT_COLS, GT_HEAD), "",
           f"## Gaia: highest frac_above (ONe_GR), sigma_lnR <= {SIGMA_LNR_MAX}", "", md(gwell, GT_COLS, GT_HEAD), "",
           "## Spectroscopic: highest log g (good)", "", md(stop, ST_COLS, ST_HEAD), "",
           "## Spectroscopic: good stars with no GF21 mass", "", md(snog, ST_COLS, ST_HEAD), ""]
    open(f"{OUT}/summary.md", "w").write("\n".join(out))


def pdf():
    doc = SimpleDocTemplate(f"{OUT}/uncapped_report.pdf", pagesize=A4, leftMargin=1.5 * cm, rightMargin=1.5 * cm,
                            topMargin=1.5 * cm, bottomMargin=1.5 * cm)
    w = A4[0] - 3 * cm
    st = [P("Uncapped white dwarf masses", "Title"),
          P("Gentile Fusillo et al. 2021 (GF21) publish masses only below 1.4 Msun. Here each star's mass is re-derived "
            "with mass-radius relations that have no 1.4 cap, from (a) the Gaia radius that GF21 measured, "
            "R = sqrt(G M / g), (b) spectroscopic log g, and (c) both together, M = g R<super>2</super> / G, which "
            "needs no relation. Each star is drawn 100 times (component 1 Monte Carlo) and the fraction of draws "
            "above the limit is recorded."),
          P("Findings", "Heading2")] + [P(f"{i + 1}. {f}") for i, f in enumerate(FINDINGS)] + [
          P("Method", "Heading2"),
          P("<b>Relations.</b> Cold (T = 0) structure from composition_limit.stellar_mass. <i>ideal</i>: "
            "Chandrasekhar's ideal degenerate gas, Newtonian, mu<sub>e</sub> = 2; mass tends to 1.459 as R tends to 0. "
            "<i>CO_GR</i> and <i>ONe_GR</i>: lattice Coulomb correction plus general relativity, central density up to "
            "the electron-capture density of component 2. A realistic relation ends at its own limit mass, at a "
            "minimum radius R_min (maximum log g). A draw more compact than R_min is counted as above the limit. "
            "The relations are cold: at a given radius a hot star is less massive than the cold relation says, and at "
            "a given log g it is more massive. For mass_H >= 1.0 the ideal relation agrees with GF21 to 0.025 Msun."),
          P("<b>Gaia radius error.</b> GF21 give only a mass error. It is mapped back to a radius error through "
            "the slope of GF21's own mass-radius relation, measured from the catalogue: "
            "sigma_lnR = (e_M / M) / |dlnM/dlnR|. The parallax gives a floor, sigma_lnR >= 1 / (parallax S/N). "
            "Radius draws are log-normal."),
          P(f"<b>Spectroscopic sample.</b> Kepler 2016/2019/2021 and Gianninas 2011 DA fits matched to GF21 as in "
            f"component 3. Entries with fixed log g = 8 are dropped. 'Good' means e_logg <= {SPEC_ELOGG_MAX} and not "
            f"magnetic (DAH, DAP). Kepler 2019 uses the 3D-corrected log g with the 1D error. Log g draws are normal."),
          P("Mass-radius relations", "Heading2"),
          table(rows(lim, ["relation", "limit_msun", "R_min_rsun", "logg_max", "rho_c_max"],
                     ["Relation", "Limit (Msun)", "R_min (Rsun)", "log g max", "rho_c max"], 5)),
          Spacer(1, 6), Image(f"{OUT}/relations.png", width=w, height=w * 3.4 / 8.4),
          P(f"Left: {n_top} GF21 stars with mass_H >= 1.2 at their GF21 radius ({n_top_ok} with sigma_lnR <= "
            f"{SIGMA_LNR_MAX}). Right: the same relations as mass against log g."),
          PageBreak(), P("Monte Carlo", "Heading2"),
          P("fa = fraction of the 100 draws at or above the limit. 'median>=lim' counts stars whose median draw is "
            "at or above it."),
          table(rows(mc, MC_COLS, MC_HEAD, 4), font=6.5),
          Spacer(1, 6), Image(f"{OUT}/frac_above_vs_sigma.png", width=w * 0.8, height=w * 0.8 * 3.0 / 6.5),
          P(f"Figure 2. Every star with frac_above >= 0.16 sits to the right of sigma_lnR = {SIGMA_LNR_MAX}."),
          P("Uncapped minus reference mass", "Heading2"),
          table(rows(cmp, ["comparison", "mass_bin", "stars", "median_dM", "mean_dM", "std_dM"],
                     ["Comparison", "Bin", "Stars", "median dM", "mean dM", "std dM"], 4), font=6.5),
          PageBreak(), P("Gaia: highest frac_above on the ONe_GR relation", "Heading2"),
          table(rows(gtop, GT_COLS, GT_HEAD), font=6),
          P(f"Same, only sigma_lnR <= {SIGMA_LNR_MAX}", "Heading3"),
          table(rows(gwell, GT_COLS, GT_HEAD), font=6),
          P("Spectroscopic: highest log g (good)", "Heading2"),
          table(rows(stop, ST_COLS, ST_HEAD), font=5.5),
          P("Spectroscopic: good stars with no GF21 mass", "Heading2"),
          table(rows(snog, ST_COLS, ST_HEAD), font=5.5),
          P("Files: mr_relations.csv, relation_limits.csv, gaia_uncapped.csv.gz (134,437 stars), spec_uncapped.csv, "
            "direct_mass.csv, mc_by_relation.csv, comparisons.csv, candidates.csv (stars with frac_above >= 0.16 on a "
            "Coulomb + GR relation).")]
    doc.build(st)


if __name__ == "__main__":
    summary_md()
    pdf()
    print("wrote", f"{OUT}/summary.md", f"{OUT}/uncapped_report.pdf")
