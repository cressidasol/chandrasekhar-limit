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
pip install numpy pandas pytest reportlab scipy matplotlib
python mc_sim.py --atm H                 # limit = 5.836/mu_e^2 with mu_e = 2
python mc_sim.py --atm He --mu-e 2.15    # e.g. a different composition
python mc_sim.py --limit 1.38 --band 0.05 --n-trials 1000
pytest -q
python make_report.py                    # results/mc_report.pdf
python fetch_sample.py                   # rebuild the sample from VizieR
```

## Component 2: composition-dependent limit

- `composition_limit.py`: mass limit per core composition (He, C, CO, O, ONe, Fe) in four
  steps (ideal, +Coulomb, +GR, +electron capture), then reruns `mc_sim.run` on the sample
  against each limit.
- `results/composition/`: `limits.csv`, `mc_by_composition.csv`,
  `per_star_frac_above_H.csv`, `summary.md`, `composition_report.pdf`.

```
pip install scipy matplotlib
python composition_limit.py              # limits + Monte Carlo tables (~15 s)
python make_composition_report.py        # results/composition/composition_report.pdf
```

## Full catalogue run (components 1 and 2)

- `data/gf21_wd_quality.csv`: 134,437 white dwarfs from the same Gaia EDR3 catalogue with the
  mass cut dropped (Pwd >= 0.75, parallax S/N >= 10, RUWE < 1.4).
- `run_full_catalogue.py`: runs the Monte Carlo against the mu_e = 2 limit and every
  composition limit in `results/composition/limits.csv`.
- `results/full_catalogue/`: `per_star.csv.gz` (every star), `mc_by_composition.csv`,
  `mass_bins.csv`, `summary.md`, `full_catalogue_report.pdf`.

The 957-star massive sample (`data/massive_wd_sample.csv`) stays a separate result.

## Component 3: method sensitivity (Gaia vs spectroscopic masses)

- `data/spectroscopic/`: SDSS and bright-star spectroscopic DA catalogues and GF21 positions/proper
  motions, as downloaded from VizieR. Provenance: `data/spectroscopic/README.md`.
- `method_sensitivity.py`: checks the upper edge of the GF21 mass grid, cross-matches the 957-star and
  full samples with the spectroscopic catalogues, measures mass offsets, and reruns `mc_sim.run` on the
  spectroscopic masses against the ideal and component 2 limits.
- `results/method_sensitivity/`: `grid_edge.csv`, `overlap_counts.csv`, `offsets.csv`, `mc_by_limit.csv`,
  `pairs_957.csv`, `pairs_full.csv.gz`, `spec_matches_without_gaia_mass.csv`, `matches_all_entries.csv.gz`,
  `summary.md`, `method_report.pdf`.

```
python method_sensitivity.py             # ~10 s
python make_method_report.py             # results/method_sensitivity/method_report.pdf
```

## Uncapped masses (follow-up to component 3)

GF21 publish masses only below 1.4 Msun. `uncapped_mass.py` re-derives masses with cold mass-radius
relations that have no 1.4 cap (ideal Chandrasekhar, and Coulomb + GR for CO and ONe cores, built with
`composition_limit.stellar_mass`):

- `gaia`: the radius GF21 measured, R = sqrt(G M / g), through each relation;
- `spec`: spectroscopic log g through each relation;
- `direct`: M = g_spec R_gaia^2 / G, no relation.

Each star is drawn 100 times (component 1 Monte Carlo) against each relation's own limit.
Output and findings: `results/uncapped_mass/` (`summary.md`, `uncapped_report.pdf`).

```
python uncapped_mass.py                  # ~25 s
python make_uncapped_report.py           # results/uncapped_mass/uncapped_report.pdf
```

The 1,579 quality-cut stars with no GF21 parameters still need a fresh photometric fit (Gaia G/BP/RP
from VizieR plus synthetic DA colours); only the 25 of them with good spectra are covered here.

## Component 4: rotation-decay timeline check

`rotation_age.py` gives each star a cooling age from its GF21 Teff and mass (Bedard 2020 CO and Camisassa 2019
ONe tracks, `data/cooling/`) and tests whether Monte Carlo over-limit candidates are younger than mass-matched
controls. Output: `results/rotation_age/` (`tests.csv`, `ages_957.csv`).

```
python rotation_age.py                   # ~1 min
```

Full recheck of all components (2026-12-21): `results/recheck_summary.md`.
