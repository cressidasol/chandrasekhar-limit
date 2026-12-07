"""Build results/method_sensitivity/method_report.pdf from method_sensitivity.py outputs."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.lib.units import cm
from reportlab.platypus import Image, PageBreak, Paragraph, SimpleDocTemplate, Spacer

from method_sensitivity import MATCH_ARCSEC, OUT
from run_full_catalogue import load as load_gf21, table

ss = getSampleStyleSheet()
P = lambda t, s="BodyText": Paragraph(t, ss[s])
f3 = lambda v: "-" if pd.isna(v) else f"{v:.3f}"
f4 = lambda v: "-" if pd.isna(v) else f"{v:.4f}"

edge = pd.read_csv(f"{OUT}/grid_edge.csv")
ov = pd.read_csv(f"{OUT}/overlap_counts.csv")
off = pd.read_csv(f"{OUT}/offsets.csv")
mc = pd.read_csv(f"{OUT}/mc_by_limit.csv")
p957 = pd.read_csv(f"{OUT}/pairs_957.csv")
pfull = pd.read_csv(f"{OUT}/pairs_full.csv.gz")
nog = pd.read_csv(f"{OUT}/spec_matches_without_gaia_mass.csv")
allm = pd.read_csv(f"{OUT}/matches_all_entries.csv.gz")
full = load_gf21().dropna(subset=["mass_H"])

# Figure 1: top of the GF21 mass distribution
fig, axs = plt.subplots(1, 2, figsize=(8, 3))
for ax, col, edges in ((axs[0], "mass_H", (1.30, 1.40)), (axs[1], "logg_H", (9.5,))):
    lo = 1.1 if col == "mass_H" else 8.8
    hi = 1.42 if col == "mass_H" else 9.65
    ax.hist(full[col], bins=np.arange(lo, hi, 0.01 if col == "mass_H" else 0.025), color="#4a6fa5")
    for e in edges:
        ax.axvline(e, color="#b33", lw=0.9, ls="--")
    ax.set_yscale("log"); ax.set_xlabel(col); ax.set_ylabel("stars")
axs[0].set_title("dashed: 1.30 (extrapolated above), 1.40 (publication cut)", fontsize=7)
axs[1].set_title("dashed: log g 9.5 (pure-H atmosphere grid edge)", fontsize=7)
fig.tight_layout(); fig.savefig(f"{OUT}/gf21_top_end.png", dpi=200); plt.close(fig)

# Figure 2: spectroscopic vs Gaia mass, and offset vs Gaia mass
fig, axs = plt.subplots(1, 2, figsize=(8, 3.6))
ax = axs[0]
ax.scatter(pfull.mass_H, pfull.mass, s=2, alpha=0.3, color="#888", label=f"full overlap ({len(pfull):,})")
ax.scatter(p957.mass_H, p957.mass, s=10, color="#c33", label=f"957-sample overlap ({len(p957)})")
ax.plot([0.2, 1.5], [0.2, 1.5], "k-", lw=0.6)
for L in (1.459, 1.357):
    ax.axhline(L, lw=0.5, ls=":", color="k"); ax.axvline(L, lw=0.5, ls=":", color="k")
ax.set_xlim(0.2, 1.5); ax.set_ylim(0.2, 1.5)
ax.set_xlabel("Gaia mass_H (GF21)"); ax.set_ylabel("spectroscopic mass"); ax.legend(fontsize=6)
ax = axs[1]
d = pfull.mass - pfull.mass_H
ax.scatter(pfull.mass_H, d, s=2, alpha=0.3, color="#888")
ax.scatter(p957.mass_H, p957.mass - p957.mass_H, s=10, color="#c33")
b = off[(off["sample"] == "full") & off.subset.str.startswith("[")]
mid = b.subset.str.extract(r"\[([\d.]+), ([\d.]+)\)").astype(float).mean(axis=1)
ax.plot(mid, b.median_dM, "o-", color="k", ms=3, lw=1, label="median per bin")
ax.axhline(0, color="k", lw=0.5); ax.set_ylim(-1, 0.6)
ax.set_xlabel("Gaia mass_H (GF21)"); ax.set_ylabel("spectroscopic - Gaia mass"); ax.legend(fontsize=6)
fig.tight_layout(); fig.savefig(f"{OUT}/spec_vs_gaia.png", dpi=200); plt.close(fig)

SRC_TEXT = [
    ["Key", "Reference", "VizieR table", "Mass column used"],
    ["kepler2016", "Kepler et al. 2016, MNRAS 455, 3413 (SDSS DR12)", "J/MNRAS/455/3413/table6", "Mass"],
    ["kepler2019", "Kepler et al. 2019, MNRAS 486, 2169 (SDSS DR14)", "J/MNRAS/486/2169/table3", "Mass3D (3D-corrected)"],
    ["kepler2021", "Kepler et al. 2021, MNRAS 507, 4646 (SDSS DR16)", "J/MNRAS/507/4646/table3", "Mass"],
    ["gianninas2011", "Gianninas et al. 2011, ApJ 743, 138", "J/ApJ/743/138/table5", "Mass"],
]


def ov_rows():
    return [["Source", "DA entries", "dropped (log g fixed at 8)", "matched entries", "stars in full", "stars in 957",
             "stars with no Gaia mass"]] + [
        [r.source, f"{r.catalogue_DA_entries:,}", r.dropped_logg_fixed_8, f"{r.matched_entries:,}", f"{r.stars_full:,}",
         r.stars_957, r.stars_without_gaia_mass] for r in ov.itertuples()]


def off_rows(sample):
    d = off[off["sample"] == sample]
    return [["Subset", "Stars", "median dM", "mean dM", "std dM", "MAD dM", "median z", "frac spec < Gaia",
             "med e_spec", "med e_Gaia"]] + [
        [r.subset, int(r.stars), f4(r.median_dM), f4(r.mean_dM), f4(r.std_dM), f4(r.mad_dM), f3(r.median_z),
         f3(r.frac_spec_lower), f4(r.median_e_mass_spec), f4(r.median_e_mass_H)] for r in d.itertuples()]


def mc_rows(sample):
    d = mc[mc["sample"] == sample]
    return [["Limit", "Msun", "Method", "Stars", "M >= lim", "M+1sig >= lim", "below", "near", "above",
             "n(fa>=0.16)", "n(fa>=0.5)"]] + [
        [r.limit, f3(r.limit_msun), r.method, r.stars, r.best_fit_ge_limit, r.plus1sig_ge_limit, f4(r.mean_frac_below),
         f4(r.mean_frac_near), f4(r.mean_frac_above), r.n_frac_above_ge_0p16, r.n_frac_above_ge_0p5]
        for r in d.itertuples()]


def star_rows(d, gaia=True):
    hdr = ["wd_name", "source", "sep\"", "Teff spec", "logg spec", "M spec", "e"]
    if gaia:
        hdr += ["Teff H", "logg H", "M Gaia", "e", "dM"]
    rows = [hdr]
    for r in d.itertuples():
        row = [r.wd_name, r.source, f"{r.sep_arcsec:.2f}", f"{r.teff:.0f}", f3(r.logg), f3(r.mass), f3(r.e_mass)]
        if gaia:
            row += [f"{r.teff_H:.0f}", f3(r.logg_H), f3(r.mass_H), f3(r.e_mass_H), f3(r.mass - r.mass_H)]
        rows.append(row)
    return rows


def edge_rows():
    return [["Quantity", "Value"]] + [[r.quantity, f"{r.value:,.4f}".rstrip("0").rstrip(".")] for r in edge.itertuples()]


n_ceil = int(allm.spec_logg_at_ceiling.sum())
w_mc = [3 * cm, 1.2 * cm, 2.1 * cm, 1.1 * cm, 1.3 * cm, 1.8 * cm, 1.2 * cm, 1.2 * cm, 1.2 * cm, 1.6 * cm, 1.5 * cm]
w_off = [2.4 * cm, 1.2 * cm, 1.6 * cm, 1.6 * cm, 1.5 * cm, 1.5 * cm, 1.5 * cm, 1.9 * cm, 1.6 * cm, 1.6 * cm]
w_star = [4.1 * cm, 2.1 * cm, 0.9 * cm, 1.3 * cm, 1.2 * cm, 1.1 * cm, 1.0 * cm, 1.2 * cm, 1.1 * cm, 1.1 * cm, 1.0 * cm, 1.1 * cm]

story = [
    P("Component 3: method sensitivity, Gaia vs spectroscopic masses", "Title"),
    P("Gaia masses: Gentile Fusillo et al. 2021 (GF21) pure-H fits to Gaia EDR3 parallax and G, BP, RP photometry, for "
      "the 957-star massive sample (components 1 and 2) and the 134,437-star full quality-cut catalogue. "
      "Spectroscopic masses: Balmer-line fits to optical spectra of DA white dwarfs from the four catalogues below. "
      "Entries whose log g is exactly 8.000 (log g held fixed, not fitted) are dropped. "
      f"Cross-match: GF21 positions moved from epoch 2016.0 to 2000.0 with the Gaia proper motion; nearest spectroscopic "
      f"entry within {MATCH_ARCSEC:.0f} arcsec. Where a star has several spectroscopic entries, the one with the smallest "
      "mass uncertainty is used. dM = spectroscopic minus Gaia mass_H. Monte Carlo: mc_sim.run, 100 trials per star, "
      "seed 0, near band 0.1 Msun, against the mu_e = 2 ideal limit (1.459) and the component 2 realistic limits."),
    table(SRC_TEXT, [2.2 * cm, 7.2 * cm, 4.4 * cm, 4 * cm], 8),
    P("1. Upper edge of the GF21 mass grid", "Heading2"),
    P("From GF21 section 4 (arXiv:2106.07669 source): the pure-H atmosphere grid (Tremblay et al. 2011) spans "
      "6.5 &lt; log g &lt; 9.5 and 1500 &lt; Teff &lt; 140,000 K; the pure-He grid (Bergeron et al. 2011) spans "
      "7.0 &lt; log g &lt; 9.0. Mass and radius come from the Bedard et al. 2020 CO-core evolution sequences. GF21 state that "
      "masses above 1.30 Msun are extrapolated outside the validity range of the mass-radius relations, and the catalogue "
      "publishes parameters only for 0.1 &lt; M &lt; 1.4 Msun (their eq. 42)."),
    table(edge_rows(), [11 * cm, 3 * cm], 8),
    Image(f"{OUT}/gf21_top_end.png", width=17 * cm, height=6.4 * cm),
    P(f"Spectroscopic entries with log g at the 10.0 model edge (log g >= 9.99) among all matched entries: {n_ceil}."),
    P("2. Overlap counts", "Heading2"),
    table(ov_rows(), [2.3 * cm, 1.8 * cm, 2.9 * cm, 2.2 * cm, 1.9 * cm, 1.7 * cm, 2.7 * cm], 8),
    P("'any' counts unique stars across all four catalogues. 'No Gaia mass': quality-cut GF21 stars "
      "(Pwd >= 0.75, parallax S/N >= 10, RUWE &lt; 1.4) that have no published pure-H mass."),
    PageBreak(),
    P("3. Mass offsets", "Heading2"),
    Image(f"{OUT}/spec_vs_gaia.png", width=17 * cm, height=7.6 * cm),
    P("Dotted lines: 1.459 (ideal mu_e = 2) and 1.357 (ONe realistic). z = dM / sqrt(e_spec^2 + e_Gaia^2)."),
    P("957-sample overlap", "Heading3"), table(off_rows("957"), w_off, 7),
    Spacer(1, 6),
    P("Full-catalogue overlap", "Heading3"), table(off_rows("full"), w_off, 7),
    PageBreak(),
    P("4. Monte Carlo with spectroscopic masses", "Heading2"),
    P("Same stars run twice: once with the spectroscopic mass and error, once with the Gaia mass_H and error. "
      "below / near / above = mean fraction of trials; n(fa >= x) = stars with at least that fraction of trials above."),
    P("957-sample overlap", "Heading3"), table(mc_rows("957"), w_mc, 7),
    Spacer(1, 6),
    P("Full-catalogue overlap", "Heading3"), table(mc_rows("full"), w_mc, 7),
    Spacer(1, 6),
    P("Spectroscopic matches with no published Gaia mass", "Heading3"), table(mc_rows("no_gaia_mass"), w_mc, 7),
    PageBreak(),
    P("5. Per-star data", "Heading2"),
    P(f"957-sample overlap ({len(p957)} stars), sorted by dM", "Heading3"),
    table(star_rows(p957.assign(dM=p957.mass - p957.mass_H).sort_values("dM")), w_star, 6),
    Spacer(1, 6),
    P(f"Spectroscopic matches with no published Gaia mass ({len(nog)} stars), sorted by spectroscopic mass", "Heading3"),
    table(star_rows(nog.sort_values("mass", ascending=False), gaia=False), w_star[:7], 7),
    Spacer(1, 6),
    P(f"Full overlap per star: results/method_sensitivity/pairs_full.csv.gz ({len(pfull):,} rows). Every matched "
      "entry, before choosing one per star: matches_all_entries.csv.gz."),
]
SimpleDocTemplate(f"{OUT}/method_report.pdf", pagesize=A4, leftMargin=1.2 * cm, rightMargin=1.2 * cm,
                  topMargin=1.2 * cm, bottomMargin=1.2 * cm, title="Method sensitivity").build(story)
print(f"wrote {OUT}/method_report.pdf")

md = lambda rows: "\n".join("| " + " | ".join(map(str, r)) + " |" + ("\n|" + "---|" * len(r) if i == 0 else "")
                           for i, r in enumerate(rows))
with open(f"{OUT}/summary.md", "w") as f:
    f.write("# Component 3: method sensitivity (Gaia vs spectroscopic masses)\n\n"
            "Generated by `method_sensitivity.py` and `make_method_report.py`. Full report: `method_report.pdf`.\n\n"
            "## Sources\n\n" + md(SRC_TEXT) + "\n\n## GF21 mass grid edge\n\n" + md(edge_rows()) +
            f"\n\nSpectroscopic entries at the log g = 10 model edge among matched entries: {n_ceil}.\n\n"
            "## Overlap counts\n\n" + md(ov_rows()) + "\n\n## Mass offsets (spectroscopic minus Gaia mass_H)\n\n### 957\n\n" +
            md(off_rows("957")) + "\n\n### Full catalogue\n\n" + md(off_rows("full")) +
            "\n\n## Monte Carlo\n\n### 957\n\n" + md(mc_rows("957")) + "\n\n### Full catalogue\n\n" + md(mc_rows("full")) +
            "\n\n### Spectroscopic matches with no published Gaia mass\n\n" + md(mc_rows("no_gaia_mass")) + "\n")
print(f"wrote {OUT}/summary.md")
