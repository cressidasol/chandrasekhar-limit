# Sample: massive white dwarfs from Gaia EDR3

`massive_wd_sample.csv`: 957 stars.

## Source

Gentile Fusillo, N. P., Tremblay, P.-E., Cukanovaite, E., et al. 2021,
"A catalogue of white dwarfs in Gaia EDR3", MNRAS 508, 3877.
doi:10.1093/mnras/stab2672. VizieR table `J/MNRAS/508/3877/maincat`
(doi:10.26093/cds/vizier.75083877). Retrieved 2026-12-07 from the VizieR
mirror at vizier.cfa.harvard.edu. `fetch_sample.py` repeats the query.

Method for every star: Gaia EDR3 parallax plus G, BP, RP photometry, fit with
pure-H and pure-He model atmospheres and the catalogue's mass-radius relation
(photometric/astrometric method, not spectroscopic).

## Selection criterion

| Cut | Value | Stars left |
|---|---|---|
| Catalogue rows with `Pwd >= 0.75` and `mass_H >= 1.2 Msun` | | 2382 |
| Parallax S/N `parallax_over_error >= 10` | | 960 |
| Astrometric quality `RUWE < 1.4` | | **957** |

Why 1.2 Msun: only 16 catalogue stars have a best-fit mass of 1.38 Msun or more,
and none reaches the mu_e = 2 Chandrasekhar mass (1.459 Msun). The project asked
for at least 300 stars, so the cut takes every massive candidate whose
uncertainty could reach the limit. The parallax and RUWE cuts drop stars whose
masses come from poor astrometry.

## Columns

| Column | Meaning |
|---|---|
| `wd_name` | Gaia WD name (WDJhhmmss.ss+ddmmss.ss) |
| `parallax_over_error` | Gaia EDR3 parallax S/N |
| `teff_H` | Effective temperature, pure-H fit (K) |
| `mass_H`, `e_mass_H` | Mass and 1-sigma uncertainty, pure-H fit (Msun) |
| `mass_He`, `e_mass_He` | Same for the pure-He fit; blank for 165 stars with no He solution |

Values are rounded to 3 decimals (masses) or integers (S/N, Teff).
Uncertainties are symmetric in the catalogue, so the simulator treats them as Gaussian.

# Full quality-cut catalogue: `gf21_wd_quality.csv`

134,437 stars from the same VizieR table, retrieved 2026-12-07 from vizier.cfa.harvard.edu.
Cuts: Pwd >= 0.75, parallax_over_error (RPlx) >= 10, RUWE < 1.4, MassH > 0. No mass cut.
Columns are VizieR names: WDJname, GaiaEDR3, Plx, RPlx, RUWE, Pwd, TeffH, loggH, MassH, e_MassH,
MassHe, e_MassHe (MassHe blank for 2,585 stars). Every star in `massive_wd_sample.csv` is in this
file, and their masses agree to within 0.0005 Msun after rounding.
