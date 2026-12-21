# Full recheck and rerun, 2026-12-21

Every script was rerun from scratch on the committed data, in pipeline order:
`mc_sim.py --atm H`, `mc_sim.py --atm He`, `composition_limit.py`, `run_full_catalogue.py`,
`method_sensitivity.py`, `uncapped_mass.py`, then the new `rotation_age.py`. All 16 tests pass.

## 1. Reproducibility

Every output table of components 1 to 3 and the uncapped-mass follow-up came out identical to the committed one
(byte-identical CSVs; the gzipped files differ only in their gzip timestamps, the decompressed content is identical).
So the published numbers are what the code produces.

Not rerun here: the 1,579-star photometric recovery of 2026-12-13 (`mr.py`, `recover.py`, `xmatch.py`).
Those scripts ran on the local machine and are not in this repository, and VizieR and the Montreal grid are
blocked from this cloud environment.

## 2. Physics checks

- Composition limits (component 2) agree with published Coulomb + GR values: He 1.401, C 1.385, O 1.378,
  Fe 1.109 Msun here, against about 1.409, 1.386, 1.380 and 1.113 in Rotondo et al. 2011 (PRD 84, 084007),
  whose equation of state is slightly different. The CO and ONe values are set by electron capture, as expected.
- Cooling ages from the tracks below are sensible: a 0.6 Msun DA at 10,000 K comes out 0.63 Gyr.
- Known systematic, unchanged: the uncapped relations are cold (T = 0). A hot star's real radius is larger
  than the cold radius at the same mass, so a cold relation gives a mass that is slightly too low for hot stars.
  This bias works against finding over-limit stars, and it matters most for the hot near-limit stars
  (for example WDJ165410.35-504203.50). It needs finite-temperature ONe sequences to quantify.

## 3. Correction: counts at frac_above >= 0.5 are trial noise at 100 trials

With 100 trials, the per-star frac_above has binomial noise of about 0.05. A star whose best-fit mass sits
just under the limit has a true frac_above just under 0.5, so in 100 trials it lands above 0.5 about half
the time. The count of stars with frac_above >= 0.5 is therefore inflated, and it changes with the seed.
With 10,000 trials it converges to the number of stars whose best-fit mass is at or above the limit, as it
must for a Gaussian error model. 957-star sample, pure-H GF21 masses:

| Limit | Msun | best-fit >= limit | fa>=0.16 (100 trials, seeds 0-9) | fa>=0.16 (10,000) | fa>=0.5 (100 trials, seeds 0-9) | fa>=0.5 (10,000) |
|---|---|---|---|---|---|---|
| ideal mu_e=2 | 1.459 | 0 | 179-190 | 177 | 0-4 | 0 |
| He | 1.4013 | 0 | 278-302 | 281 | 7-15 | 0 |
| CO | 1.3815 | 9 | 350-371 | 354 | 17-25 | 9 |
| ONe | 1.3574 | 25 | 438-461 | 446 | 36-51 | 26 |


For the paper: quote frac_above >= 0.5 counts from 10,000 trials (ideal 0, He 0, CO 9, ONe 26), or quote
"best-fit mass at or above the limit" instead. The 0.16 counts are stable to about 5%. The project's 100-trial
design can stay for the per-star table, with this noise stated in Methods. The earlier headline
"2 stars over the ideal limit in at least half their trials" is noise: the converged number is 0.

## 4. Component 4: rotation-decay timeline check (first run)

`rotation_age.py`. Cooling age from each star's GF21 Teff and mass on Bedard et al. 2020 CO tracks
(the models GF21 used) and, separately, on Camisassa et al. 2019 ONe tracks. Candidates are the stars that
the earlier components flag (frac_above at or above a threshold); controls are the rest of the same sample.
Candidates are compared with controls of the same mass (0.02 Msun bins), and again within mass x parallax S/N
quartile, because candidates are partly selected by large errors. Statistic: candidates' mean log10 age minus
the matched control mean (negative = candidates younger). p: one-sided, 10,000 within-stratum label shuffles.

Result:
- Unmatched, candidates look younger (median about 0.85 Gyr against 0.95 Gyr in the 957 sample, and
  0.86 against 1.67 Gyr in the full M >= 1.0 set). That is a mass effect: candidates are the heaviest stars.
- Matched on mass, there is no consistent skew. 24 of the 28 tests have p > 0.05. The strongest candidates
  (frac_above >= 0.5) come out older, not younger (dlog age +0.13 to +0.26, p 0.83 to 0.94).
- The only tests with p < 0.05 are the 957 sample against the ONe limit at frac_above >= 0.16:
  about 0.09 to 0.11 dex (about 20%) younger, p 0.009 to 0.04. Among the 28 tests (not independent), this is one
  pattern, it does not hold for the stronger candidates, and it is the threshold most affected by error-driven selection.
- In the clean sets (radius known to 30%), candidates are not younger (p 0.70 to 0.87).
- Caveat: 146 to 186 of the 957-sample candidates are above the grids' top track (1.30 CO, 1.29 ONe) and
  get ages from the edge track. No Teff errors are propagated (GF21's table here has none).

So the data do not show the young-age skew that rotational support predicts. That agrees with the other
components: no star is over a self-consistent limit, so there is nothing that rotation must hold up.

| sample | cooling_models | strata | candidates | median_age_cand_gyr | median_age_ctrl_gyr | mass_clipped_cand | dlog_age_matched | p_cand_younger |
|---|---|---|---|---|---|---|---|---|
| 957, GF21 mass vs CO limit, frac_above >= 0.16 | CO | mass | 360 | 0.851 | 0.9485 | 146 | 0.0073 | 0.5852 |
| 957, GF21 mass vs CO limit, frac_above >= 0.16 | CO | mass x plx S/N quartile | 360 | 0.851 | 0.9485 | 146 | -0.0715 | 0.1165 |
| 957, GF21 mass vs CO limit, frac_above >= 0.16 | ONe | mass | 360 | 0.9696 | 1.0541 | 163 | -0.0078 | 0.5257 |
| 957, GF21 mass vs CO limit, frac_above >= 0.16 | ONe | mass x plx S/N quartile | 360 | 0.9696 | 1.0541 | 163 | -0.0803 | 0.0709 |
| 957, GF21 mass vs CO limit, frac_above >= 0.5 | CO | mass | 25 | 0.869 | 0.9137 | 22 | 0.1405 | 0.8455 |
| 957, GF21 mass vs CO limit, frac_above >= 0.5 | CO | mass x plx S/N quartile | 25 | 0.869 | 0.9137 | 22 | 0.1969 | 0.8351 |
| 957, GF21 mass vs CO limit, frac_above >= 0.5 | ONe | mass | 25 | 0.9694 | 1.0313 | 23 | 0.1556 | 0.8599 |
| 957, GF21 mass vs CO limit, frac_above >= 0.5 | ONe | mass x plx S/N quartile | 25 | 0.9694 | 1.0313 | 23 | 0.2564 | 0.8357 |
| 957, GF21 mass vs ONe limit, frac_above >= 0.16 | CO | mass | 457 | 0.869 | 0.9472 | 165 | -0.0816 | 0.0401 |
| 957, GF21 mass vs ONe limit, frac_above >= 0.16 | CO | mass x plx S/N quartile | 457 | 0.869 | 0.9472 | 165 | -0.098 | 0.034 |
| 957, GF21 mass vs ONe limit, frac_above >= 0.16 | ONe | mass | 457 | 0.9765 | 1.0531 | 186 | -0.0864 | 0.0102 |
| 957, GF21 mass vs ONe limit, frac_above >= 0.16 | ONe | mass x plx S/N quartile | 457 | 0.9765 | 1.0531 | 186 | -0.1068 | 0.0086 |
| 957, GF21 mass vs ONe limit, frac_above >= 0.5 | CO | mass | 45 | 0.7621 | 0.9262 | 40 | 0.2171 | 0.9269 |
| 957, GF21 mass vs ONe limit, frac_above >= 0.5 | CO | mass x plx S/N quartile | 45 | 0.7621 | 0.9262 | 40 | 0.1269 | 0.8285 |
| 957, GF21 mass vs ONe limit, frac_above >= 0.5 | ONe | mass | 45 | 0.8785 | 1.0359 | 41 | 0.2445 | 0.938 |
| 957, GF21 mass vs ONe limit, frac_above >= 0.5 | ONe | mass x plx S/N quartile | 45 | 0.8785 | 1.0359 | 41 | 0.1474 | 0.8379 |
| full (M >= 1.0), uncapped ONe_GR, frac_above >= 0.16 | CO | mass | 182 | 0.8607 | 1.6735 | 98 | 0.0563 | 0.8205 |
| full (M >= 1.0), uncapped ONe_GR, frac_above >= 0.16 | CO | mass x plx S/N quartile | 182 | 0.8607 | 1.6735 | 98 | -0.0626 | 0.193 |
| full (M >= 1.0), uncapped ONe_GR, frac_above >= 0.16 | ONe | mass | 182 | 0.966 | 1.692 | 114 | 0.0501 | 0.7978 |
| full (M >= 1.0), uncapped ONe_GR, frac_above >= 0.16 | ONe | mass x plx S/N quartile | 182 | 0.966 | 1.692 | 114 | -0.0724 | 0.1404 |
| clean (M >= 1.0, sigma_lnR <= 0.3), uncapped ONe_GR, frac_above > 0 | CO | mass | 76 | 1.2671 | 1.3729 | 28 | 0.0811 | 0.8645 |
| clean (M >= 1.0, sigma_lnR <= 0.3), uncapped ONe_GR, frac_above > 0 | CO | mass x plx S/N quartile | 76 | 1.2671 | 1.3729 | 28 | 0.051 | 0.7643 |
| clean (M >= 1.0, sigma_lnR <= 0.3), uncapped ONe_GR, frac_above > 0 | ONe | mass | 76 | 1.3067 | 1.4538 | 32 | 0.0612 | 0.8144 |
| clean (M >= 1.0, sigma_lnR <= 0.3), uncapped ONe_GR, frac_above > 0 | ONe | mass x plx S/N quartile | 76 | 1.3067 | 1.4538 | 32 | 0.0338 | 0.6986 |
| clean (M >= 1.0, sigma_lnR <= 0.3), ideal vs ONe limit, frac_above >= 0.16 | CO | mass | 87 | 0.869 | 1.3786 | 50 | 0.1253 | 0.7991 |
| clean (M >= 1.0, sigma_lnR <= 0.3), ideal vs ONe limit, frac_above >= 0.16 | CO | mass x plx S/N quartile | 87 | 0.869 | 1.3786 | 50 | 0.1149 | 0.769 |
| clean (M >= 1.0, sigma_lnR <= 0.3), ideal vs ONe limit, frac_above >= 0.16 | ONe | mass | 87 | 0.9694 | 1.4598 | 57 | 0.1113 | 0.7832 |
| clean (M >= 1.0, sigma_lnR <= 0.3), ideal vs ONe limit, frac_above >= 0.16 | ONe | mass x plx S/N quartile | 87 | 0.9694 | 1.4598 | 57 | 0.0989 | 0.7423 |
