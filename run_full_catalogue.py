"""Run components 1 and 2 on the full quality-cut Gaia EDR3 white dwarf catalogue.

Input : data/gf21_wd_quality.csv (Gentile Fusillo et al. 2021; Pwd >= 0.75,
        parallax S/N >= 10, RUWE < 1.4, no mass cut).
Limits: results/composition/limits.csv (written by composition_limit.py).
Output: results/full_catalogue/{per_star.csv.gz, mc_by_composition.csv,
        mass_bins.csv, summary.md, full_catalogue_report.pdf}
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.lib.units import cm
from reportlab.platypus import Image, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

from composition_limit import mc_by_composition
from mc_sim import BUCKETS

OUT = "results/full_catalogue"
MASS_BINS = [0, 0.4, 0.6, 0.8, 1.0, 1.2, 1.3, 1.35, 1.4, 2.0]


def load(path="data/gf21_wd_quality.csv"):
    d = pd.read_csv(path, dtype={"GaiaEDR3": str})
    return d.rename(columns={"WDJname": "wd_name", "GaiaEDR3": "gaia_edr3", "RPlx": "parallax_over_error",
                             "TeffH": "teff_H", "loggH": "logg_H", "MassH": "mass_H", "e_MassH": "e_mass_H",
                             "MassHe": "mass_He", "e_MassHe": "e_mass_He"})


def table(rows, widths=None, font=8):
    t = Table(rows, colWidths=widths, repeatRows=1)
    t.setStyle(TableStyle([
        ("FONTSIZE", (0, 0), (-1, -1), font),
        ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e4e8ee")),
        ("LINEBELOW", (0, 0), (-1, 0), 0.5, colors.black),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f6f7f9")]),
        ("ALIGN", (1, 0), (-1, -1), "RIGHT"),
        ("TOPPADDING", (0, 0), (-1, -1), 1), ("BOTTOMPADDING", (0, 0), (-1, -1), 1),
    ]))
    return t


def main():
    os.makedirs(OUT, exist_ok=True)
    d = load()
    d = d.dropna(subset=["mass_H", "e_mass_H"]).reset_index(drop=True)
    assert d.wd_name.is_unique and (d.e_mass_H > 0).all()
    limits = pd.read_csv("results/composition/limits.csv")
    summ, per_star = mc_by_composition(d, limits)
    summ.round(4).to_csv(f"{OUT}/mc_by_composition.csv", index=False)

    # per-star file: component 1 buckets (mu_e = 2 ideal limit) for H and He, plus frac_above per realistic limit (H)
    ps = d[["wd_name", "gaia_edr3", "parallax_over_error", "teff_H", "mass_H", "e_mass_H", "mass_He", "e_mass_He"]].copy()
    base = per_star[("He", "M_ideal", "H")]  # He row's ideal limit = 5.836/2^2 = 1.459
    for b in BUCKETS:
        ps[f"frac_{b}_H_1459"] = base[f"frac_{b}"].values
    he = per_star[("He", "M_ideal", "He")].set_index("wd_name")
    for b in BUCKETS:
        ps[f"frac_{b}_He_1459"] = ps.wd_name.map(he[f"frac_{b}"])
    for c in limits.composition:
        ps[f"frac_above_H_{c}"] = per_star[(c, "M_final", "H")].frac_above.values
    ps.round(4).to_csv(f"{OUT}/per_star.csv.gz", index=False)

    mb = (d.assign(mass_bin=pd.cut(d.mass_H, MASS_BINS, right=False).astype(str))
          .groupby("mass_bin", sort=False)
          .agg(stars=("mass_H", "size"), median_e_mass_H=("e_mass_H", "median"))
          .reindex([str(i) for i in pd.IntervalIndex.from_breaks(MASS_BINS, closed="left")]).fillna(0))
    mb["mean_frac_above_H_1459"] = ps.groupby(pd.cut(ps.mass_H, MASS_BINS, right=False).astype(str))["frac_above_H_1459"].mean()
    mb.round(4).to_csv(f"{OUT}/mass_bins.csv")

    fig, ax = plt.subplots(figsize=(7, 3.2))
    ax.hist(d.mass_H, bins=140, range=(0.1, 1.45), color="#4a6fa5")
    ax.set_yscale("log"); ax.set_xlabel("mass_H (Msun)"); ax.set_ylabel("stars")
    for _, L in limits.iterrows():
        ax.axvline(L.M_final, lw=0.6, color="#b33", alpha=0.7)
    ax.axvline(1.459, lw=0.8, ls="--", color="k")
    fig.tight_layout(); fig.savefig(f"{OUT}/mass_hist.png", dpi=200); plt.close(fig)

    write_summary(d, summ, mb)
    write_pdf(d, summ, mb)
    print(summ.to_string(float_format=lambda v: f"{v:.4g}"))


def summ_rows(summ):
    hdr = ["Comp.", "Limit", "Atm", "Limit (Msun)", "Stars", "M >= lim", "M+1sig >= lim", "below", "near", "above",
           "n(fa>=0.16)", "n(fa>=0.5)"]
    return [hdr] + [[r.composition, "ideal" if r.limit_type == "ideal" else "realistic", r.atm, f"{r.limit:.3f}",
                     f"{r.stars:,}", f"{r.best_fit_ge_limit:,}", f"{r.plus1sig_ge_limit:,}", f"{r.mean_frac_below:.4f}",
                     f"{r.mean_frac_near:.4f}", f"{r.mean_frac_above:.4f}", f"{r.n_frac_above_ge_0p16:,}",
                     f"{r.n_frac_above_ge_0p5:,}"]
                    for r in summ.itertuples() if not (r.limit_type == "ideal" and r.composition not in ("He", "Fe"))]


def bin_rows(mb):
    return [["mass_H bin (Msun)", "Stars", "Median e_mass_H", "Mean frac_above (1.459)"]] + [
        [i, f"{int(r.stars):,}", f"{r.median_e_mass_H:.3f}", "-" if pd.isna(r.mean_frac_above_H_1459) else f"{r.mean_frac_above_H_1459:.4f}"] for i, r in mb.iterrows()]


def intro(d):
    return (f"Sample: {len(d):,} stars from the Gaia EDR3 white dwarf catalogue (Gentile Fusillo et al. 2021, MNRAS 508, 3877; "
            "VizieR J/MNRAS/508/3877/maincat). Cuts: Pwd >= 0.75, parallax S/N >= 10, RUWE < 1.4, pure-H mass available. "
            f"No mass cut. {d.mass_He.notna().sum():,} stars also have a pure-He fit. Mass range {d.mass_H.min():.3f} to "
            f"{d.mass_H.max():.3f} Msun. Monte Carlo: 100 trials per star from Normal(mass, sigma), seed 0, near band 0.1 Msun. "
            "Limits from results/composition/limits.csv (component 2).")


def write_summary(d, summ, mb):
    md = lambda rows: "\n".join("| " + " | ".join(map(str, r)) + " |" + ("\n|" + "---|" * len(r) if i == 0 else "")
                               for i, r in enumerate(rows))
    with open(f"{OUT}/summary.md", "w") as f:
        f.write("# Full-catalogue Monte Carlo (components 1 and 2)\n\n" + intro(d) + "\n\n"
                "Generated by `run_full_catalogue.py`. Per-star results: `per_star.csv.gz`. "
                "The 957-star massive sample (mass_H >= 1.2) is a separate result in `results/summary.md` "
                "and `results/composition/`.\n\n## Monte Carlo against each limit\n\n" + md(summ_rows(summ)) +
                "\n\n## By mass bin (pure-H)\n\n" + md(bin_rows(mb)) + "\n")


def write_pdf(d, summ, mb):
    ss = getSampleStyleSheet()
    P = lambda t, s="BodyText": Paragraph(t, ss[s])
    cols = [("frac_below_H_1459", "below / near / above for the mu_e = 2 limit (1.459), H and He fits"),
            ("frac_above_H_<comp>", "fraction above each composition's realistic limit, H fit")]
    story = [
        P("Monte Carlo on the full Gaia white dwarf catalogue", "Title"),
        P(intro(d)),
        P("1. Mass distribution", "Heading2"),
        Image(f"{OUT}/mass_hist.png", width=17 * cm, height=7.8 * cm),
        P("Dashed line: 1.459 Msun (mu_e = 2, ideal). Red lines: realistic limits for He, C, CO, O, ONe, Fe."),
        table(bin_rows(mb), [4.5 * cm, 3 * cm, 3.5 * cm, 4.5 * cm], 9),
        P("2. Monte Carlo against each limit", "Heading2"),
        P("below / near / above = mean fraction of trials over all stars. n(fa >= x) = stars with at least that "
          "fraction of trials above the limit."),
        table(summ_rows(summ), [1.1 * cm, 1.4 * cm, 0.8 * cm, 1.6 * cm, 1.5 * cm, 1.4 * cm, 1.8 * cm, 1.2 * cm,
                                1.2 * cm, 1.2 * cm, 2 * cm, 1.8 * cm], 7),
        Spacer(1, 8),
        P("3. Per-star data", "Heading2"),
        P(f"All {len(d):,} stars are in results/full_catalogue/per_star.csv.gz (too many rows for a PDF). Columns: "
          "wd_name, gaia_edr3, parallax_over_error, teff_H, mass_H, e_mass_H, mass_He, e_mass_He; "
          + "; ".join(f"{c}: {t}" for c, t in cols) + "."),
    ]
    SimpleDocTemplate(f"{OUT}/full_catalogue_report.pdf", pagesize=A4, leftMargin=1.2 * cm, rightMargin=1.2 * cm,
                      topMargin=1.2 * cm, bottomMargin=1.2 * cm, title="Full-catalogue Monte Carlo").build(story)


if __name__ == "__main__":
    main()
