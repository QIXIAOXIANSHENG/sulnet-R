# Check of suni2D's lasso and enet priors (2026-12-10)

Why do `suni2D_lasso` and `suni2D_enet` lose in models 1-5 of `../linear_tuned_tables.pdf`,
and does `sign.penalty = "prior"` help? Replicates 1-20 of models 1-10. The data, folds and
package (sulnet 0.5.1, `af09cf9`) are those of the main run. Only the variants below were fitted;
the other columns come from `../reps`. A refit of the default lasso prior on replicate 1 of every
model reproduces the main run to 6e-16.

*Follow-up:* sulnet 0.5.2 makes `prior.anchor = "max"` the default for the lasso and enet priors.
Its default lasso fit equals `lasso_max` below on all 200 fits (to 1e-15). The rows in
`../linear_tuned_tables.pdf` now come from 0.5.2; see `../README.md`.

| variant | arguments (plus `method = "zeta_tau"`, `standardize = FALSE`) |
|---|---|
| `lasso_sp`, `enet_sp` | `beta = "lasso"` / `"enet"`, `sign.penalty = "prior"` |
| `lasso_max` | `beta = "lasso"`, `prior.anchor = "max"` |
| `lasso_max_sp` | `beta = "lasso"`, `prior.anchor = "max"`, `sign.penalty = "prior"` |
| `lasso_excl` | `beta = "lasso"`, `prior.control = list(zero = "exclude")` |

Models 4 and 6-10 ran on Argon (2 jobs, 120 cores, 11 minutes). Models 1, 2, 3 and 5 ran locally
(Windows, R 4.5.0). All 1010 fits finished, and the only warnings are the weight floor of the main
run.

## rpe, mean over 20 replicates

| model | uni | lasso | enet | lasso_sp | enet_sp | lasso_max | lasso_max_sp | lasso_excl | adalasso_lasso |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.432 | 0.722 | 0.701 | 0.870 | 0.858 | 0.464 | 0.464 | 0.460 | 0.431 |
| 2 | 0.176 | 0.474 | 0.456 | 0.625 | 0.569 | 0.265 | 0.264 | 0.238 | 0.279 |
| 3 | 0.269 | 0.463 | 0.552 | 0.473 | 0.598 | 0.420 | 0.419 | 0.358 | 0.359 |
| 4 | 0.783 | 31.2 | 26.2 | 632 | 615 | 0.432 | 0.432 | 0.432 | 0.168 |
| 5 | 0.177 | 0.236 | 0.224 | 0.247 | 0.247 | 0.231 | 0.222 | 0.213 | 0.207 |
| 6 | 0.504 | 0.519 | 0.532 | 0.518 | 0.532 | 0.489 | 0.489 | 0.520 | 0.546 |
| 7 | 0.176 | 0.127 | 0.130 | 0.131 | 0.132 | 0.079 | 0.079 | 0.078 | 0.080 |
| 8 | 0.143 | 0.112 | 0.112 | 0.113 | 0.114 | 0.077 | 0.077 | 0.075 | 0.075 |
| 9 | 0.101 | 0.104 | 0.112 | 0.108 | 0.117 | 0.070 | 0.070 | 0.067 | 0.069 |
| 10 | 0.203 | 0.196 | 0.199 | 0.196 | 0.201 | 0.172 | 0.172 | 0.174 | 0.173 |

Standard errors, tpr, fpr, support, paired differences and the selected sign penalty:
`Rscript inst/simulation/linear_tuned/prior_check/prior_check_summary.R`.

## Findings

1. **Cause: the default prior puts two scales side by side.**
   - With `prior.anchor = "none"` and `zero = "univariate"`, a predictor the lasso keeps gets its
     lasso coefficient as its weight. That coefficient is partial and shrunken. A predictor the
     lasso drops gets its marginal correlation instead.
   - With `standardize = FALSE` the L1 weight is 1 / |w|, so the predictors the lasso drops
     become cheaper to select than the ones it keeps.
   - Standardized |w|, full data, replicate 1:

     | model | kept signals | dropped nulls | dropped signals | kept nulls |
     |---|---:|---:|---:|---:|
     | 1 | 0.13 (univariate: 0.49) | 0.067 | | 0.005 |
     | 3 | 0.17 | | 0.59 (the group members the lasso drops) | |
     | 4 | 0.055 | 0.68 | | |

   - Model 1: 39-55 nulls enter the zeta path before the 80th-percentile signal, against 4-5
     with the univariate prior. Model 4: all 883 dropped nulls enter before the median signal.
   - Models 7-10 escape. With n = 400 the null correlations are about 0.03, far below the
     signals' lasso weights of about 0.2.
2. **`sign.penalty = "prior"` makes it worse.** Worse in models 1-5, a tie in models 6-10.
   - With it, `tau.sat` = 0 in all 200 fits of `lasso_sp` and `enet_sp`. The lasso-kept
     predictors never conflict with their lasso signs, so tau does nothing.
   - The sign conflicts that the default saturated penalty resolves come from the
     lasso-dropped predictors. Holding them to their univariate signs was the one thing that
     restrained the too-cheap nulls.
   - Without that restraint, model 4 lets about 140 nulls take either sign and selects
     almost no signal (tpr 0.007, rpe 632).
3. **Fixing the weights fixes the failures.**
   - `prior.anchor = "max"` and `zero = "exclude"` bring the lasso prior to `adalasso_lasso` in
     every model: model 4 0.43 instead of 31; models 7-10 0.07-0.17, tied with `adalasso_lasso`.
   - The sign penalty then hardly ever acts: `tau.sat` = 0 in 85-100% of replicates, except
     `lasso_max` in models 2 and 5. So the lasso prior is in effect the adaptive lasso with
     lasso weights.
   - In models 1-3 it still trails the univariate prior. The lasso drops members of correlated
     signal groups (model 3: tpr 0.44-0.52 against 0.84).
   - In model 4 CV still picks the smallest zeta of the grid in all 20 replicates (rpe 0.43
     against 0.17 for `adalasso_lasso`): the default `lambda.factor` ends the grid too early
     for these weights.

## Files

`prior_check.R` (fits; same claims as the main run), `prior_check_summary.R` (tables and
`prior_check_results.rds`), `runjob.txt` (SGE job), `reps/m<k>_b<bbb>_<variant>.rds`.
