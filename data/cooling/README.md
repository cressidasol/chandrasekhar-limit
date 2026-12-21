# Cooling tracks (component 4)

Copied unchanged from the WD_models package (Cheng, github.com/SihaoCheng/WD_models, commit 52aaa6f, data files only; no code from it is used).

- `bedard2020_thick/`: Bedard et al. 2020, ApJ 901, 93, thick-H CO-core sequences, 0.20 to 1.30 Msun
  (Montreal cooling models, https://www.astro.umontreal.ca/~bergeron/CoolingModels/). Columns per model:
  #Mod, Teff, log g, R (cm), cooling age (yr), L, then two continuation lines.
- `camisassa2019_one/`: Camisassa et al. 2019, A&A 625, A87, ultra-massive ONe-core DA tracks,
  1.10, 1.16, 1.22, 1.29 Msun (http://evolgroup.fcaglp.unlp.edu.ar/TRACKS/ultramassive.html).
  Column 2 is log Teff, column 9 is log(total age / Myr); cooling age is counted from the hottest model.
