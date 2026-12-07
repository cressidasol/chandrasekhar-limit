"""Rebuild data/massive_wd_sample.csv from VizieR (needs network access to a VizieR mirror).

Catalogue: Gentile Fusillo et al. 2021, MNRAS 508, 3877 (VizieR J/MNRAS/508/3877/maincat).
Cuts: Pwd >= 0.75, mass_H >= 1.2 Msun, parallax_over_error >= 10, RUWE < 1.4.
"""
import io
import sys
import urllib.parse
import urllib.request

import pandas as pd

MIRROR = sys.argv[1] if len(sys.argv) > 1 else "https://vizier.cfa.harvard.edu"
COLS = "WDJname,RPlx,RUWE,Pwd,TeffH,MassH,e_MassH,MassHe,e_MassHe"
params = {
    "-source": "J/MNRAS/508/3877/maincat",
    "-out.max": "unlimited",
    "-out": COLS,
    "MassH": ">=1.2",
    "Pwd": ">=0.75",
}
url = f"{MIRROR}/viz-bin/asu-tsv?" + urllib.parse.urlencode(params)
lines = [l for l in urllib.request.urlopen(url).read().decode().splitlines() if l and not l.startswith("#")]
del lines[1:3]  # units and dashes rows
d = pd.read_csv(io.StringIO("\n".join(lines)), sep="\t")
d.columns = d.columns.str.strip()
d = d[(d.RPlx >= 10) & (d.RUWE < 1.4)].sort_values("MassH", ascending=False)
out = pd.DataFrame({
    "wd_name": d.WDJname.str.strip(),
    "parallax_over_error": d.RPlx.round(0).astype(int),
    "teff_H": d.TeffH.round(0).astype(int),
    "mass_H": d.MassH.round(3), "e_mass_H": d.e_MassH.round(3),
    "mass_He": d.MassHe.round(3), "e_mass_He": d.e_MassHe.round(3),
})
out.to_csv("data/massive_wd_sample.csv", index=False, float_format="%.3f")
print(len(out), "stars written")
