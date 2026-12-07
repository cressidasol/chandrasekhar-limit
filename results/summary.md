# Monte Carlo results (component 1)

Settings: limit = 1.459 Msun (mu_e = 2), near-limit band = 0.1 Msun
(1.359 to 1.459), 100 trials per star, seed 0. Mass drawn from
Normal(mass, e_mass). Full per-star tables: `mc_results_H.csv` (957 stars),
`mc_results_He.csv` (792 stars with a He solution).

## Sample-wide

| | pure-H fit | pure-He fit |
|---|---|---|
| Stars | 957 | 792 |
| Best-fit mass >= 1.459 | 0 | 0 |
| Best-fit mass + 1 sigma >= 1.459 | 178 | 114 |
| Mean fraction of trials: below | 0.824 | 0.838 |
| Mean fraction of trials: near | 0.101 | 0.094 |
| Mean fraction of trials: above | 0.075 | 0.068 |

## Stars by fraction of trials above the limit (pure-H)

| frac_above | 100 trials | 10,000 trials (reference) |
|---|---|---|
| 0 | 403 | 302 |
| > 0 and < 0.05 | 195 | 304 |
| 0.05 to < 0.16 | 170 | 174 |
| 0.16 to < 0.5 | 187 | 177 |
| >= 0.5 | 2 | 0 |

With 100 trials the per-star fraction has binomial noise of up to about
0.05; the largest per-star difference from the 10,000-trial run is 0.13.

## Highest frac_above (pure-H, 100 trials)

| Star | mass_H | e_mass_H | below | near | above |
|---|---|---|---|---|---|
| WDJ001851.29+240228.61 | 1.378 | 0.487 | 0.41 | 0.07 | 0.52 |
| WDJ140552.40-232803.38 | 1.279 | 1.085 | 0.46 | 0.04 | 0.50 |
| WDJ075450.39+372757.75 | 1.387 | 0.877 | 0.48 | 0.03 | 0.49 |
| WDJ212541.18-090902.32 | 1.306 | 0.825 | 0.45 | 0.06 | 0.49 |
| WDJ032034.91+294830.44 | 1.311 | 1.112 | 0.49 | 0.03 | 0.48 |
| WDJ223931.21+743559.40 | 1.301 | 1.228 | 0.47 | 0.05 | 0.48 |
| WDJ181958.47+090233.13 | 1.373 | 0.368 | 0.43 | 0.10 | 0.47 |
| WDJ164504.89-393540.43 | 1.351 | 0.737 | 0.49 | 0.04 | 0.47 |
| WDJ013443.75+203845.70 | 1.348 | 0.281 | 0.43 | 0.11 | 0.46 |
| WDJ190804.47+403238.47 | 1.390 | 0.588 | 0.48 | 0.06 | 0.46 |

Median e_mass_H in the sample: 0.099 Msun; 15.8% of stars have e_mass_H > 0.2 Msun.
