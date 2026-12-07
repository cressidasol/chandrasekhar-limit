# Spectroscopic white dwarf catalogues (component 3)

Downloaded 2026-12-07 from the VizieR mirror at vizier.cfa.harvard.edu (asu-tsv, all rows), gzipped unchanged.

| File | Source | Query |
|---|---|---|
| `kepler2016_table6.tsv.gz` | Kepler et al. 2016, MNRAS 455, 3413 (SDSS DR12) | `-source=J/MNRAS/455/3413/table6&-out.all` |
| `kepler2019_table3.tsv.gz` | Kepler et al. 2019, MNRAS 486, 2169 (SDSS DR14 DA) | `-source=J/MNRAS/486/2169/table3&-out=P-M-F,SDSSJ,Type,Teff,e_Teff,logg,e_logg,S/N,Mass,e_Mass,Teff3D,logg3D,Mass3D,e_Mass3D,_RA,_DE` |
| `kepler2021_table3.tsv.gz` | Kepler et al. 2021, MNRAS 507, 4646 (SDSS DR16 DA) | `-source=J/MNRAS/507/4646/table3&-out=P-M-F,Name,Teff,e_Teff,logg,e_logg,SN,Mass,e_Mass` |
| `gianninas2011_table5.tsv.gz` | Gianninas et al. 2011, ApJ 743, 138 (bright DA survey) | `-source=J/ApJ/743/138/table5&-out=WD,OName,SpT,Teff,e_Teff,logg,e_logg,Mass,e_Mass,_RA,_DE` |
| `gf21_positions.tsv.gz` | Gentile Fusillo et al. 2021, maincat | `-source=J/MNRAS/508/3877/maincat&-out=WDJname,GaiaEDR3,RA_ICRS,DE_ICRS,pmRA,pmDE&Pwd=>=0.75&RPlx=>=10&RUWE=<1.4` |

Every query adds `&-out.max=unlimited`. URL: `https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?<query>`.

Positions: Kepler `_RA/_DE` are derived from the SDSS J names; Gianninas `_RA/_DE` are SIMBAD J2000 positions;
Kepler 2021 positions are parsed from the SDSS name in `method_sensitivity.py`. GF21 positions are Gaia EDR3,
epoch 2016.0.

Not used, because their masses come from photometric (Gaia + optical photometry) fits rather than spectra:
Kilic et al. 2020 (J/ApJ/898/84), Kilic et al. 2021 (MNRAS 503, 5397, ultramassive 100 pc), Jewett et al. 2024
(ApJ 974, 12, massive 100 pc). Caron et al. 2023 is also photometric.
