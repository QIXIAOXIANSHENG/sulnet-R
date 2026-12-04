# Semi-synthetic designs: real correlation structures

Follow-up to the sign-Rashomon study (`..`). The question here is whether
more realistic settings make it easier to find what that study looked for:

- adalasso_uni estimates wrong signs;
- suni2D models within one SE of the better baseline correct them.

"More realistic" means real correlation structures and coefficients drawn
from distributions.

## Short answers

- **Different variances or magnitudes of the predictors change nothing.**
  adalasso_uni, uniLasso and suni2D (plain and with the true-sign prior) are
  exactly invariant to rescaling and shifting the columns of x. A check with
  column sds spanning a factor of 5,000 matched to 1e-14, with the same CV
  choices. Only the correlation matrix and the standardized coefficients
  beta_j sd(x_j) matter.
- **Sparse truths almost never make adalasso_uni reverse a sign.** This
  covers coefficients from a normal or uniform distribution on a random 20%
  of the predictors, and theory-signed coefficients on the sign-prior
  datasets. Their reversed signals average 0.02-0.18 per replicate. Their
  wrong signs are mostly false positives whose sign is opposite to the
  univariate slope: 2.5-2.8 per replicate for the random sparse truths, 0.6
  for the theory-signed ones.
- **Dense truths do give reversals: about 2 per replicate.** These are
  normal coefficients on every predictor, or ridge fits to the real
  response. They are more frequent when the correlation matrix has large VIFs
  (0.35 per replicate at max VIF < 5, 1.36 at max VIF >= 100). But most
  reversals are of coefficients the data cannot sign reliably: only 0.2-0.3
  per replicate have an OLS z-score of at least 1.
- **The pilot (16 designs, 20 fresh replicates) reproduces the main
  study.** suni2D's 1-SE model removes most of adalasso_uni's bad twists, at
  a cost in prediction error over adalasso_uni's CV minimum.
- **On the economics and finance correlation matrices, it beats shrinkage.**
  There suni2D's 1-SE model has fewer wrong signs and lower error than
  adalasso_uni's own 1-SE model, which removes wrong signs by shrinkage
  alone. The block designs of the main study could not separate these two
  in mixS and mixN.
- **Some wrong signs are beyond the sign penalty.** It cannot fix a reversal
  whose univariate sign is also wrong. In dense designs it also removes many
  correct twists.
- **The true-sign prior is best throughout.** It gave 0 wrong signs and a
  lower error than adalasso_uni in all 16 designs.

## Designs

`make_screen_configs.R` builds one correlation matrix per real dataset:

- the 22 regression and 29 classification datasets of the real-data rerun;
- the 22 sign-prior datasets of `inst/sign_prior_data`.

Constant columns are dropped. Datasets with p > 100 use a random 60
columns. Near-duplicate columns (|r| > 0.999) are dropped, and then columns
are dropped one at a time until the smallest eigenvalue is at least 1e-4.
That leaves 74 matrices with p = 4 to 85.

The predictors are Gaussian with that correlation matrix. The coefficients
are scaled to beta' Sigma beta = 1, and sigma^2 = 1 / SNR, as in the main
study. So the prediction error is exact.

Coefficient families:

| family | coefficients |
|---|---|
| dense_norm (2 draws) | N(0, 1) on every predictor |
| sparse_norm (2 draws) | N(0, 1) on a random 20% of the predictors (at least 3) |
| sparse_unif (2 draws) | random sign times U(0.25, 1) on a random 20% |
| ridge | ridge fit (CV lambda.min) to the real response, on standardized predictors |
| prior_unif (2 draws, sign-prior datasets) | prior sign times U(0.25, 1) on the signed predictors, 0 elsewhere |

Each coefficient vector is crossed with:

- n = 2p (at least 100) and n = 5p (at least 250);
- SNR 1, 5 and 20.

That gives 562 coefficient vectors and 3,372 designs. The SNR variants share
x, the noise draw and the folds.

## Screen

The screen used replicates 1-20 of every design, with two fits per
replicate:

- adalasso_uni, with honest CV;
- uniLasso without LOO.

It counted:

- reversed signals;
- bad twists among them: reversed signals whose sign is also opposite to
  the univariate slope, the only wrong signs the tau penalty acts on;
- reversals of signals with an OLS z-score of at least 1;
- null bad twists.

The full tables are in `results/screen_tables.md`. The means over designs:

| coefficients | ada better than uniLasso | reversed | ... bad twists | ... z >= 1 | null bad twists | designs with >= 0.5 reversed bad twists |
|---|---|---|---|---|---|---|
| dense_norm | 81% | 2.24 | 1.09 | 0.32 | 0.00 | 53% |
| ridge | 68% | 1.90 | 1.04 | 0.23 | 0.00 | 51% |
| prior_unif | 47% | 0.18 | 0.14 | 0.04 | 0.59 | 7% |
| sparse_norm | 49% | 0.08 | 0.03 | 0.01 | 2.48 | 1% |
| sparse_unif | 45% | 0.02 | 0.01 | 0.01 | 2.80 | 0% |

| largest VIF of the correlation matrix | < 5 | 5-20 | 20-100 | >= 100 |
|---|---|---|---|---|
| reversed signals per replicate | 0.35 | 0.79 | 1.26 | 1.36 |
| designs with >= 0.5 reversed bad twists | 8% | 22% | 27% | 34% |

The sign-prior datasets' own correlation matrices give fewer reversals than
the others (0.34 per replicate for the regression sets). Most have
moderate correlations; the exceptions are GrowthData, the equity data, smoke,
SwissLabor and Auto.

## Pilot

`summarize_screen.R` picked 16 designs, at most one per correlation matrix,
from designs where adalasso_uni is the better baseline on average:

- the 8 with the most reversed bad twists;
- the best 2 each of:
  - ridge coefficients;
  - prior coefficients;
  - sparse coefficients (most null bad twists);
  - sign-prior datasets.

The pilot reran each design with the main study's replicate (`run_rep`) on
replicates 101-120, which the screen did not use, so the selection does not
bias the results. Each replicate fits:

- the baselines;
- plain cv.suni2D on the negative-threshold grid with lambda.factor 1e-4;
- the true-sign prior fit.

Full tables are in `results/pilot_tables.md`. The rows below give means per
replicate:

- "1-SE" is the main study's anchored 1-SE rule;
- "ada 1-SE" is adalasso_uni's own lambda.1se;
- bad twists include nulls;
- in dense designs, reversed minus bad twists are the reversals whose
  univariate sign is also wrong.

| design | adalasso_uni RPE / reversed / bad tw. | ada 1-SE RPE / bad tw. | suni2D 1-SE RPE / reversed / bad tw. / good tw. lost | 1-SE minus ada 1-SE: RPE (SE) | prior 1-SE RPE |
|---|---|---|---|---|---|
| equity_premium_macro, prior signs, n 100, SNR 5 | 0.132 / 0.65 / 0.85 | 0.252 / 0.05 | 0.154 / 0.00 / 0.00 / 0.20 | -0.097 (0.023) | 0.117 |
| equity_premium_macro_tech, prior signs, n 100, SNR 20 | 0.401 / 2.30 / 2.65 | 0.615 / 0.90 | 0.576 / 0.45 / 0.50 / 1.75 | -0.039 (0.031) | 0.351 |
| BostonHousing2, dense, n 100, SNR 5 | 0.120 / 1.35 / 1.35 | 0.243 / 0.20 | 0.216 / 0.00 / 0.00 / 0.75 | -0.027 (0.023) | 0.096 |
| Computers, dense, n 250, SNR 1 | 0.046 / 1.05 / 0.95 | 0.120 / 0.05 | 0.063 / 0.10 / 0.00 / 0.95 | -0.057 (0.008) | 0.042 |
| Golub1999 (60 genes), ridge, n 300, SNR 5 | 0.198 / 6.90 / 4.60 | 0.272 / 1.85 | 0.255 / 3.75 / 0.45 / 6.40 | -0.018 (0.010) | 0.185 |
| whoari, ridge, n 330, SNR 5 | 0.250 / 9.15 / 4.80 | 0.357 / 1.90 | 0.329 / 3.90 / 0.75 / 13.15 | -0.028 (0.017) | 0.209 |
| arcene (60 features), ridge, n 300, SNR 5 | 0.259 / 7.35 / 4.60 | 0.349 / 1.90 | 0.371 / 2.10 / 0.65 / 6.40 | 0.021 (0.017) | 0.219 |
| mushroom, dense, n 425, SNR 5 | 0.244 / 15.20 / 9.65 | 0.319 / 4.85 | 0.315 / 7.65 / 2.80 / 7.60 | -0.003 (0.013) | 0.200 |
| superconductor, dense, n 385, SNR 20 | 0.213 / 10.25 / 4.95 | 0.314 / 3.10 | 0.319 / 5.90 / 2.70 / 9.30 | 0.005 (0.017) | 0.199 |
| GrowthData, dense, n 255, SNR 20 | 0.230 / 9.85 / 5.95 | 0.304 / 2.30 | 0.363 / 5.45 / 2.00 / 4.05 | 0.059 (0.024) | 0.223 |
| Singh2002 (60 genes), ridge, n 120, SNR 20 | 1.026 / 8.30 / 5.25 | 1.161 / 3.70 | 1.217 / 4.05 / 1.70 / 7.20 | 0.056 (0.071) | 0.800 |
| Koussounadis2014 (60 genes), dense, n 120, SNR 20 | 1.067 / 9.05 / 5.80 | 1.198 / 3.75 | 1.243 / 6.15 / 3.05 / 4.75 | 0.045 (0.049) | 0.874 |
| Scheetz2006 (60 genes), ridge, n 120, SNR 20 | 0.734 / 6.05 / 4.30 | 0.891 / 3.15 | 0.900 / 3.75 / 1.85 / 4.65 | 0.009 (0.052) | 0.648 |
| sonar, ridge, n 120, SNR 20 | 0.760 / 4.60 / 3.45 | 1.007 / 1.55 | 1.059 / 1.10 / 0.15 / 5.60 | 0.052 (0.037) | 0.683 |
| brca1 (60 genes), sparse, n 300, SNR 20 | 0.158 / 0 / 12.30 | 0.261 / 5.85 | 0.209 / 0 / 1.20 / 0.20 | -0.052 (0.039) | 0.111 |
| spectf_heart, sparse, n 250, SNR 20 | 0.175 / 0 / 12.60 | 0.192 / 9.20 | 0.270 / 0 / 6.75 / 0.00 | 0.079 (0.060) | 0.097 |

Main-study reference (mixD SNR 5):
- adalasso_uni: RPE 0.134, 1.74 reversed, 5.13 bad twists;
- adalasso_uni's own 1-SE: RPE 0.196, 0.27 bad twists;
- suni2D 1-SE: RPE 0.199, 0.09 bad twists.

What the pilot shows:

- **The Rashomon set still contains sign-corrected models near
  adalasso_uni's error.** The "best-signs member" of the 1-SE set (the
  member with the fewest bad twists, then the most good twists, then the
  lowest RPE) shows this:
  - equity_premium_macro: 0 wrong signs at RPE 0.107, below adalasso_uni's
    0.132;
  - BostonHousing2: 0 wrong signs at 0.123, against adalasso_uni's 0.120.

  The anchored 1-SE rule, which takes the most sign-constrained member,
  costs more: +0.02 to +0.30 RPE over adalasso_uni.
- **On the economics and finance correlation matrices, the suni2D 1-SE
  model beats adalasso_uni's own 1-SE model on both counts.**
  - equity_premium_macro: -0.097 RPE (SE 0.023);
  - Computers: -0.057 (SE 0.008);
  - equity_premium_macro_tech: -0.039 (SE 0.031);
  - BostonHousing2: -0.027 (SE 0.023).

  It also has as few or fewer wrong signs. These are small-n designs
  (n = 100-250, p = 9-26), where shrinking all of adalasso_uni costs more
  than penalizing only the twisted coefficients.
- **In the dense high-correlation designs (p = 51-85), the two 1-SE models
  have about the same error** (differences -0.03 to +0.06). suni2D's has
  0.3-2.1 fewer bad twists. Both leave the reversals whose univariate sign
  is also wrong (1-5 per replicate for suni2D's). suni2D also removes most correct twists:
  for example 13 of whoari's 15.6.
- **Sparse truths:** the bad twists are false positives with a twisted sign.
  - brca1: suni2D's 1-SE model cuts them from 12.3 to 1.2, against 5.85
    for adalasso_uni's 1-SE, at lower error (-0.052, SE 0.039).
  - spectf_heart: suni2D does worse on error.
- **The true-sign prior fit (anchored 1-SE) has no wrong signs and a lower
  error than adalasso_uni in all 16 designs** (-0.004 to -0.23).

Checks:

- The tau = 0 row reproduces adalasso_uni on average: the mean RPE
  difference is at most 0.023.
- Single replicates differ by up to 0.33. In 0-45% of replicates (most in
  the near-OLS designs), the tau = 0 row's CV minimum is at the last zeta of
  the 1e-4 grid. This is the grid truncation found in the earlier follow-up
  (`../followup`, Q1).
- The tau = Inf row reproduces uniLasso to within 0.033 on average.

## Files

- `semisynth_lib.R`: designs from a correlation matrix (extends the main
  library's `quad_form` and `design_data`), `real_sigma()` and the screen
  replicate.
- `make_screen_configs.R`: the correlation matrices, coefficient vectors and
  designs (`results/configs.rds`).
- `run_screen.R`, `argon/runjob_screen.txt`: the screen (claim-based).
- `summarize_screen.R`: writes `results/screen_designs.csv`,
  `results/screen_tables.md` and `results/pilot_designs.rds`.
- `run_pilot.R`, `argon/runjob_pilot.txt`: the pilot (main-study replicate).
- `summarize_pilot.R`: writes `results/pilot_replicates.csv`,
  `results/pilot_rset.csv` and `results/pilot_tables.md`, with mixS and mixD
  SNR 5 of the main study as reference.

The replicate files are on Argon in `~/sulnet/sign_rashomon/semisynth/results/`
(`screen/`, 12 MB; `pilot/`, 51 MB). sulnet is 3afdd73.
