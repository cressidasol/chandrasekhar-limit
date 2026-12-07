# chandrasekhar-limit

Analysis code for a paper on white dwarfs that appear to sit near or above the
Chandrasekhar mass limit.

## Component 1: Monte Carlo mass-uncertainty propagation

- `data/massive_wd_sample.csv`: 957 massive white dwarfs (>= 1.2 Msun) from the
  Gaia EDR3 white dwarf catalogue. Provenance and cuts: `data/README.md`.
- `mc_sim.py`: draws each star's mass N times (default 100) from its measured
  uncertainty and reports the fraction of draws below, near, and above the limit.
- `results/`: output tables, `summary.md`, and `mc_report.pdf` (readable report with every star).

```
pip install numpy pandas pytest reportlab
python mc_sim.py --atm H                 # limit = 5.836/mu_e^2 with mu_e = 2
python mc_sim.py --atm He --mu-e 2.15    # e.g. a different composition
python mc_sim.py --limit 1.38 --band 0.05 --n-trials 1000
pytest -q
python make_report.py                    # results/mc_report.pdf
python fetch_sample.py                   # rebuild the sample from VizieR
```
