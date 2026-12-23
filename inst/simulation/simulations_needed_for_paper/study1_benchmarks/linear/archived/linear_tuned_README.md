# Linear models 1-10: suni2D priors vs uniLasso, adaptive lassos, asymLASSO and lasso (200 replicates)

This folder holds the rerun of 2026-12-10 of the linear simulations with sulnet 0.5.1 (commit
`af09cf9`). On 2026-12-11 its `suni2D_lasso` and `suni2D_enet` rows were refitted with sulnet
0.5.2. In 0.5.2 the default `prior.anchor` of these priors is `"max"` (it was `"none"`). The refit
tried 16 `prior.control` settings, and each model shows its best setting (see
[The lasso and enet rows](#the-lasso-and-enet-rows)).

This rerun replaces the run of 2026-11-13, which compared suni2D's three parameterizations with
`standardize = FALSE` and `TRUE`. That run's README, scripts, `res_model*.rds` and PDF are in the git
history (for example `git show af09cf9:inst/simulation/linear_tuned/README.md`). Its per-replicate
files in `reps/` were untracked and have been overwritten.

The models, data, replicate responses, CV folds and criteria are unchanged. The methods are new:

- suni2D is fitted only with `method = "zeta_tau"` and `standardize = FALSE`. Every other argument
  is at its default, apart from the `prior.control` of the lasso and enet rows. It is fitted with
  four priors: the default `beta = NULL` (univariate slopes) and the data priors `"lasso"`,
  `"ridge"` and `"enet"`.
- They are compared with uniLasso with and without LOO, the two honest-CV adaptive lassos, the
  asymmetric lasso of Kawaguchi et al. (2021), and the lasso.

## Contents

| file | what it is |
|---|---|
| `linear_tuned_simulation.R` | Runs models 1-10 (data, fitting, criteria). Claims each replicate through a lock, so several jobs can share the work and an interrupted run resumes. |
| `fit_methods_tuned.R` | The 10 methods (`fit_methods_tuned()`) and asymLASSO (`asym_cv()`). Built on the helpers of `../compare_linear.R`. |
| `linear_tuned_priors.R` | Refits the lasso and enet rows under 16 `prior.control` settings (sulnet >= 0.5.2), with the data, folds and claims of the main run. |
| `linear_tuned_tables.R` | Builds `res_model<k>.rds` from `reps/` and `reps_prior/` and picks the lasso and enet settings, then writes the PDF. |
| `argon/` | SGE job and install scripts: `runjob.txt` and `install.sh` for the main run (0.5.1), `runjob_priors.txt` and `install_priors.sh` for the prior-settings run (0.5.2). |
| `res_model1.rds` ... `res_model10.rds` | 200-replicate results. The fields are listed at the top of `linear_tuned_tables.R`. They include the selected tuning parameters, warnings and seconds per method, the settings of the lasso and enet rows (`prior_settings`) and the results of all 16 settings (`prior_variants`). |
| `linear_tuned_tables.pdf` | The summary tables of models 1-10: mean (standard error) of the six criteria. Below each table are the `prior.control` settings of the lasso and enet rows. |
| `reps/m<k>_b<bbb>.rds` | Main run: one file per model and replicate. |
| `reps_prior/m<k>_b<bbb>_<setting>.rds` | Prior-settings run: one file per model, replicate and setting. |
| `prior_check/` | The 20-replicate diagnostic of the 0.5.1 lasso and enet rows: `sign.penalty = "prior"`, `prior.anchor = "max"` and `zero = "exclude"`. |

To rerun, from the package root:

```sh
Rscript inst/simulation/linear_tuned/linear_tuned_simulation.R 1:10 1:200 <ncores>
Rscript inst/simulation/linear_tuned/linear_tuned_priors.R 1:10 1:200 <ncores>
Rscript inst/simulation/linear_tuned/linear_tuned_tables.R
```

`linear_tuned_priors.R` needs sulnet 0.5.2 or later. The main run used 0.5.1. Under 0.5.2 its lasso
and enet fits would use anchor `"max"`, but the tables replace those rows anyway. The other rows do
not depend on the version: 0.5.2 changes only the default anchor of the lasso and enet priors.

Models 1-5 draw x with `MASS::mvrnorm`, whose eigendecomposition can differ between platforms.
Their data are therefore cached in `data/m<k>.rds` on the first run. The cache used on Argon was
made on Windows (R 4.5.0), the platform of the earlier runs. It is not kept here, since a Windows
run regenerates it identically. Models 6-10 draw only `rnorm()`.

## Methods (rows of the tables)

All methods share the 10 CV folds of a replicate and are evaluated at the CV minimum. glmnet's
early path stops are off (`glmnet.control(fdev = 0, devmax = 1)`) during the fits, as in
`compare_linear.R`.

| row | fit |
|---|---|
| `suni2D_uni` | `cv.suni2D(method = "zeta_tau", standardize = FALSE)`, all else default: `beta = NULL` (univariate slopes), `lambda.factor = 1e-4`, 100 zeta x 20 tau rectangular grid (tau = Inf, ..., 0), `eps = 1e-8` |
| `suni2D_lasso`, `suni2D_enet` | the same with `beta = "lasso"` and `"enet"`, sulnet 0.5.2 (default `prior.anchor = "max"`). Each model uses the `prior.control` with the smallest mean rpe: 4 settings for the lasso, 12 for the enet (below). `cv.suni2D` refits the prior in every training fold, tuned by CV on the remaining folds. |
| `suni2D_ridge` | the same with `beta = "ridge"` and default `prior.control`: standardized ridge, anchor `"max"` (sulnet 0.5.1) |
| `uniLasso_loo`, `uniLasso` | `cv.uniLasso(loo = TRUE / FALSE, lambda.min.ratio = 1e-4)` |
| `adalasso_uni` | adaptive lasso with weights 1 / abs(univariate slopes), honest CV (`compare_linear.R`) |
| `adalasso_lasso` | adaptive lasso with weights 1 / abs(CV lasso coefficients), honest CV (`compare_linear.R`) |
| `asymLASSO` | asymmetric lasso (see below), tau on 0.05, 0.10, ..., 0.95 |
| `lasso` | `cv.glmnet(lambda.min.ratio = 1e-4)` |

The criteria are those of `compare_linear.R`: `sse`, `rpe` (relative prediction error), `support`,
`sign`, `tpr` and `fpr`.

### The lasso and enet rows

`linear_tuned_priors.R` fits both priors with sulnet 0.5.2 and the default `prior.anchor = "max"`.
The anchor rescales the prior: the median standardized coefficient of the lasso-selected
predictors gets the largest absolute univariate correlation.

Under 0.5.1's default `"none"`, the kept predictors got their partial, shrunken lasso
coefficients, which are small. The predictors the lasso dropped fell back to their larger
univariate slopes. So the dropped predictors were the cheaper ones to select (`prior_check/`). The
settings are every combination of:

- `zero`: `"univariate"` (default: the prior's zeros fall back to their univariate slopes) or
  `"exclude"` (they are left out of the second stage);
- `s`: `"lambda.min"` (default) or `"lambda.1se"`, the CV choice of the prior's lambda in every
  training fold;
- for the enet, `lambda2` = 0.01 (default), 0.1 or 1.

That gives 4 lasso and 12 enet settings, named `<prior>[lambda2]_<zero>_<s>`. For example,
`enet1_exc_1se` is `lambda2 = 1`, `zero = "exclude"`, `s = "lambda.1se"`. Everything else is as in
the other suni2D rows.

For each model, `linear_tuned_tables.R` puts the setting with the smallest mean rpe into each row.
Exact ties go to the default: in model 4 the lasso's two `zero` options give identical fits. The
PDF prints both settings below each table.

**The selection is optimistic.** It is made on the same 200 replicates that the tables report:
each row is the best of 4 or 12 candidates, and the best setting changes with the model. How
close is the nearest other setting?

- Models 4 and 7-10: within 0.002 rpe.
- The enet in models 1 and 5: within one paired standard error.
- Elsewhere: 2-9 paired standard errors behind (0.01-0.12 rpe).

### asymLASSO

Kawaguchi, Darst, Wang and Conti (2021), "Sign-based shrinkage based on an asymmetric LASSO
penalty", *J. Data Sci.* 19(3), 429-449. The authors released no package: there is none on CRAN,
none on GitHub (searched by name and in the first author's repositories), and the paper names
none. `asym_cv()` fits their eq. (4),

  (1/2n) ||y - b0 - X b||^2 + lambda sum_j (|b_j| + (2 tau - 1) b_j)
  = ... + lambda sum_j (2 tau (b_j)_+ + 2 (1 - tau) (b_j)_-),

as a glmnet lasso on [X, -X] with lower limits 0 and penalty factors tau and 1 - tau. glmnet
rescales these to 2 tau and 2 (1 - tau), which is the penalty above. The two problems have the same
solutions, since at the optimum at most one of the positive and negative parts is nonzero.

- **Tuning.** tau < 0.5 shrinks negative coefficients more; tau = 0.5 is the lasso. The tau grid is
  their interval [0.05, 0.95] in steps of 0.05. For each tau, glmnet's own lambda path (100 values
  to 1e-4 lambda_max) is tuned on the shared folds, and the (tau, lambda) pair with the smallest CV
  error is chosen.
- **Standardization.** The columns are standardized, as for the lasso row; the paper's data were
  standardized too.
- **Checks** (not part of the run). On a test problem the KKT conditions of eq. (4) hold to 1e-8,
  and the fit equals an independent coordinate-descent fit of their eq. (6) to 1e-7. With tau = 0.5
  the lambda path equals the lasso's, and the coefficients at the CV minimum agree to 8e-5, which is
  glmnet's convergence tolerance.

## Models

| model | design | n, p | coefficients | noise |
|---|---|---|---|---|
| 1 | Huang et al., AR(1) rho = 0.5 within the signals | 100, 200 | 5 x 2.5, 5 x 1.5, 5 x 0.5 | sigma = 1.5 |
| 2 | the same with rho = 0.95 | 100, 200 | as model 1 | sigma = 1.5 |
| 3 | Huang et al., 3 groups of 5 near-collinear signals | 100, 200 | 15 x 1.5 | sigma = 1.5 |
| 4 | uniLasso, equicorrelated rho = 0.5 | 300, 1000 | 30 x U(0, 1) | sigma = 0.1 |
| 5 | uniLasso home court, AR(1) rho = 0.8 | 100, 30 | 20% nonzero | SNR = 1 |
| 6 | sign conflict: 3 blocks of 4 (rho = 0.5), other covariates independent | 200, 500 | (1, 1, 1, -1) in each block | sigma = 2 (SNR 3) |
| 7 | sign conflict: blocks of 10, rho = 0.5 | 400, 1000 | (1, 1, 1, -1) in blocks 1-3 | SNR 3 |
| 8 | sign conflict: blocks of 10, rho = 0.7 | 400, 1000 | (1, 1, 1, -1.5) in blocks 1-3 | SNR 3 |
| 9 | sign conflict: blocks of 10, rho = 0.8 | 400, 1000 | (2, 2, -2) in blocks 1-3 | SNR 3 |
| 10 | sign conflict: AR(1) rho = 0.8 | 400, 1000 | (1, 1, 1, -1.5) at x1-x4, x101-x104, x201-x204 | SNR 3 |

- **Sign conflict:** in an equicorrelated block, cov(x_j, x'gamma) = gamma_j + rho * (sum of the
  other coefficients in the block). So the negative coefficient has a positive univariate slope
  (+0.5, +0.6, +1.2; +0.45 for the AR(1) model 10).
- **Models 7-10** are the binomial models 7-10 of `inst/simulation/binomial_sign_conflict` with a
  Gaussian response: `simulate_binomial(seed = b)` gives x, test x and coefficients, then
  y = x'gamma + sigma eps with sigma = sd(x'gamma) / sqrt(3).
- **Seeds:** models 1-4 draw their replicates in sequence after `set.seed(k)`. Models 5-10 draw
  replicate b from seed b, with the folds drawn right after the data.

## The runs

### Main run (all rows; sulnet 0.5.1)

- **Where.** On Argon on 2026-12-10, with 8 jobs sharing the replicates through claims: 5 on UI
  and 2 on all.q with 40 slots each, and 1 on UI-HM with 80 slots. Software: R 4.2.2, sulnet
  0.5.1 built from `af09cf9` (private library), glmnet 5.2, uniLasso 2.11, MASS 7.3.58.1.
- **Time.** Wall time was 55 minutes. Median time per replicate, all 10 methods, in seconds: 28,
  29, 111, 291, 27, 264, 1330, 667, 1388 and 1343 for models 1-10. The four suni2D fits take
  80-95% of it. The 0.5.1 lasso and enet priors cost 1.4-2.1 times the univariate prior, and
  3.6-3.7 times in model 4.
- **Failures.** All 2000 replicates finished, and no fit failed (every row has n = 200).
  - Six replicates were fitted twice, by two jobs that both claimed them: on NFS, a just-saved
    file was not yet visible to the other job. The fits draw no random numbers, so both copies are
    the same. `claim_file()` now checks again after taking the lock.
- **Warnings.** The only warnings are the package's first-stage weight floor ("prior weight(s)
  smaller than 1e-5 times the largest standardized weight were raised"). They are raised in some
  training folds of the data priors, in 3-200 replicates per model. Model 4 has them in all 200,
  about 7 per replicate for the 0.5.1 lasso and enet priors.
- **Reproduces the earlier run.** In every model, replicate and criterion, lasso, uniLasso,
  uniLasso_loo, adalasso_uni and adalasso_lasso equal the 2026-11-13 run to within 5e-14 (same
  data, folds and fits). `suni2D_uni` is within 0.004 rpe (paired) of that run's
  `suni2D_zeta_tau` row (`standardize = FALSE`), the same estimator under the earlier package
  version.
- **Platform check.** Replicate 1 of every model was also run locally (Windows, R 4.5.0, glmnet
  4.1.10). All criteria agree with Argon to 1e-14, with one exception: `suni2D_ridge` in models 3,
  6 and 7 differs by up to 5e-4 relative rpe. That is probably rounding in the closed-form ridge
  prior moving the selected grid cell.

### Prior-settings run (lasso and enet rows; sulnet 0.5.2)

- **Where.** On Argon on 2026-12-11, with 7 jobs sharing the 32,000 fits (10 models x 200
  replicates x 16 settings) through claims: 4 on UI and 2 on all.q with 40 slots each, and 1 on
  UI-HM with 80 slots. The software was as in the main run, except sulnet 0.5.2, built from this
  working tree into a second private library.
- **Time.** Wall time was 104 minutes, for 546 hours of fits.
  - Median seconds per fit of the selected settings: 3-8 in models 1, 2 and 5, 8-19 in model 3,
    52-76 in models 4 and 6, and 76-169 in models 7-10.
  - `zero = "exclude"` takes 0.3-1.0 times as long as `"univariate"` (median per setting), and
    usually 0.4-0.8 times. Model 4 is the exception, where the two take about the same time.
  - The `method_seconds` of these two rows come from this run, on other nodes than the rest of
    each replicate.
- **Failures.** All 32,000 fits finished, and none failed. The two all.q jobs were evicted once
  and rescheduled. Their claims were taken over by the other jobs after an hour.
- **Warnings.** Again only the weight floor. In the selected rows it appears in 166-172 replicates
  of model 4, 26-50 of models 7-10 and at most 7 of the others.
- **Check.** The default lasso setting (`lasso_uni_min`) equals the `lasso_max` fits of
  `prior_check/` (sulnet 0.5.1 with `prior.anchor = "max"`, replicates 1-20 of every model) to
  1e-15 in all 200 pairs.

## Results

**rpe** (mean over 200 replicates; the best method of each model is in bold). Standard errors
are 0.002-0.025, except model 4's ridge prior (0.24); see the PDF. In model 10, `lasso_p` (0.1585)
and `ada_lasso` (0.1586) are both in bold.

Column key:
- `uni`, `lasso_p`, `ridge_p`, `enet_p`: suni2D with the univariate, lasso, ridge and enet priors
  (lasso and enet at their selected settings);
- `uL_loo`, `uL`: uniLasso with and without LOO;
- `ada_uni`, `ada_lasso`: the two adaptive lassos;
- `asym`: asymLASSO.

| model | uni | lasso_p | ridge_p | enet_p | uL_loo | uL | ada_uni | ada_lasso | asym | lasso |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.438 | 0.384 | 0.389 | **0.371** | 0.426 | 0.449 | 0.435 | 0.406 | 0.487 | 0.525 |
| 2 | 0.196 | 0.228 | 0.268 | **0.178** | 0.188 | 0.204 | 0.194 | 0.317 | 0.252 | 0.262 |
| 3 | 0.194 | 0.288 | 0.202 | **0.161** | 0.208 | 0.217 | 0.195 | 0.355 | 0.355 | 0.365 |
| 4 | 0.812 | 0.429 | 3.140 | 0.551 | 1.219 | 0.814 | 0.853 | **0.157** | 0.821 | 0.833 |
| 5 | 0.143 | 0.159 | 0.166 | 0.153 | 0.142 | **0.131** | 0.140 | 0.184 | 0.139 | 0.145 |
| 6 | 0.464 | 0.459 | 0.676 | **0.413** | 0.651 | 0.903 | 0.464 | 0.489 | 0.675 | 0.660 |
| 7 | 0.161 | 0.085 | 0.296 | 0.086 | 0.537 | 0.620 | 0.162 | **0.083** | 0.287 | 0.282 |
| 8 | 0.142 | 0.081 | 0.285 | 0.082 | 0.907 | 0.986 | 0.142 | **0.079** | 0.343 | 0.336 |
| 9 | 0.100 | 0.067 | 0.418 | 0.071 | 0.678 | 0.738 | 0.100 | **0.066** | 0.340 | 0.335 |
| 10 | 0.215 | **0.159** | 0.361 | 0.160 | 0.700 | 0.780 | 0.216 | **0.159** | 0.369 | 0.363 |

**Selected `prior.control` settings** of the lasso and enet rows (names as in
[The lasso and enet rows](#the-lasso-and-enet-rows)).

| model | `suni2D_lasso` | `suni2D_enet` |
| --- | --- | --- |
| 1-3 | `lasso_exc_1se` | `enet1_exc_1se` |
| 4 | `lasso_uni_min` (default) | `enet0.01_uni_min` (default) |
| 5 | `lasso_uni_1se` | `enet1_exc_1se` |
| 6 | `lasso_uni_1se` | `enet1_uni_1se` |
| 7-9 | `lasso_uni_min` (default) | `enet0.01_exc_min` |
| 10 | `lasso_uni_min` (default) | `enet0.01_uni_min` (default) |

**rpe of every setting** (mean over 200 replicates; the selected setting of each prior in bold).

| setting | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `lasso_exc_1se` | **0.384** | **0.228** | **0.288** | 0.445 | 0.171 | 0.601 | 0.115 | 0.085 | 0.115 | 0.241 |
| `lasso_exc_min` | 0.432 | 0.287 | 0.410 | 0.429 | 0.181 | 0.496 | 0.085 | 0.081 | 0.067 | 0.159 |
| `lasso_uni_1se` | 0.435 | 0.307 | 0.401 | 0.445 | **0.159** | **0.459** | 0.110 | 0.085 | 0.115 | 0.212 |
| `lasso_uni_min` | 0.433 | 0.309 | 0.412 | **0.429** | 0.196 | 0.493 | **0.085** | **0.081** | **0.067** | **0.159** |
| `enet0.01_exc_1se` | 0.386 | 0.210 | 0.249 | 0.574 | 0.171 | 0.599 | 0.121 | 0.088 | 0.142 | 0.244 |
| `enet0.01_exc_min` | 0.428 | 0.257 | 0.347 | 0.553 | 0.180 | 0.503 | **0.086** | **0.082** | **0.071** | 0.160 |
| `enet0.01_uni_1se` | 0.424 | 0.285 | 0.340 | 0.569 | 0.155 | 0.459 | 0.114 | 0.088 | 0.134 | 0.214 |
| `enet0.01_uni_min` | 0.430 | 0.282 | 0.352 | **0.551** | 0.192 | 0.493 | 0.086 | 0.082 | 0.072 | **0.160** |
| `enet0.1_exc_1se` | 0.375 | 0.192 | 0.187 | 3.894 | 0.164 | 0.633 | 0.209 | 0.173 | 0.583 | 0.316 |
| `enet0.1_exc_min` | 0.377 | 0.223 | 0.247 | 3.240 | 0.173 | 0.571 | 0.112 | 0.096 | 0.258 | 0.177 |
| `enet0.1_uni_1se` | 0.405 | 0.252 | 0.234 | 1.236 | 0.162 | 0.449 | 0.152 | 0.144 | 0.137 | 0.228 |
| `enet0.1_uni_min` | 0.387 | 0.236 | 0.250 | 1.092 | 0.180 | 0.551 | 0.112 | 0.097 | 0.206 | 0.177 |
| `enet1_exc_1se` | **0.371** | **0.178** | **0.161** | 9.717 | **0.153** | 0.618 | 0.524 | 0.879 | 0.594 | 0.683 |
| `enet1_exc_min` | 0.385 | 0.195 | 0.190 | 7.159 | 0.167 | 0.660 | 0.469 | 0.762 | 0.683 | 0.586 |
| `enet1_uni_1se` | 0.432 | 0.210 | 0.183 | 2.621 | 0.154 | **0.413** | 0.145 | 0.124 | 0.081 | 0.229 |
| `enet1_uni_min` | 0.393 | 0.197 | 0.193 | 2.236 | 0.167 | 0.661 | 0.373 | 0.327 | 0.247 | 0.402 |

**The lasso and enet rows before and after**: rpe of the 0.5.1 default (anchor `"none"`, main run),
the 0.5.2 default (anchor `"max"`, default `prior.control`) and the selected setting.

| row | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| lasso, 0.5.1 default | 0.744 | 0.520 | 0.484 | 31.11 | 0.180 | 0.494 | 0.125 | 0.116 | 0.099 | 0.190 |
| lasso, 0.5.2 default | 0.433 | 0.309 | 0.412 | 0.429 | 0.196 | 0.493 | 0.085 | 0.081 | 0.067 | 0.159 |
| lasso, selected | 0.384 | 0.228 | 0.288 | 0.429 | 0.159 | 0.459 | 0.085 | 0.081 | 0.067 | 0.159 |
| enet, 0.5.1 default | 0.734 | 0.488 | 0.563 | 27.03 | 0.176 | 0.500 | 0.128 | 0.117 | 0.105 | 0.195 |
| enet, 0.5.2 default | 0.430 | 0.282 | 0.352 | 0.551 | 0.192 | 0.493 | 0.086 | 0.082 | 0.072 | 0.160 |
| enet, selected | 0.371 | 0.178 | 0.161 | 0.551 | 0.153 | 0.413 | 0.086 | 0.082 | 0.071 | 0.160 |

**Paired rpe difference from `suni2D_uni`**: mean (se), then the share of replicates in which the
method beats `suni2D_uni`.

| model | lasso_p | ridge_p | enet_p | ada_uni | ada_lasso | asym |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | -0.054 (0.011) 68% | -0.049 (0.009) 68% | -0.067 (0.009) 72% | -0.003 (0.003) 43% | -0.032 (0.013) 68% | +0.049 (0.012) 38% |
| 2 | +0.032 (0.007) 22% | +0.072 (0.009) 16% | -0.018 (0.005) 57% | -0.002 (0.003) 40% | +0.121 (0.012) 8% | +0.056 (0.009) 22% |
| 3 | +0.094 (0.010) 15% | +0.008 (0.008) 39% | -0.033 (0.007) 73% | +0.000 (0.005) 34% | +0.161 (0.013) 8% | +0.161 (0.011) 6% |
| 4 | -0.383 (0.023) 88% | +2.327 (0.238) 18% | -0.262 (0.029) 78% | +0.040 (0.005) 27% | -0.655 (0.013) 100% | +0.008 (0.005) 48% |
| 5 | +0.015 (0.003) 24% | +0.022 (0.003) 30% | +0.010 (0.005) 36% | -0.003 (0.003) 52% | +0.041 (0.005) 21% | -0.004 (0.002) 57% |
| 6 | -0.006 (0.011) 52% | +0.211 (0.012) 10% | -0.051 (0.006) 78% | -0.000 (0.000) 57% | +0.024 (0.017) 48% | +0.211 (0.013) 14% |
| 7 | -0.077 (0.004) 98% | +0.135 (0.009) 14% | -0.075 (0.004) 98% | +0.000 (0.000) 46% | -0.078 (0.004) 96% | +0.126 (0.005) 5% |
| 8 | -0.061 (0.003) 98% | +0.144 (0.013) 12% | -0.060 (0.003) 98% | -0.000 (0.000) 58% | -0.063 (0.003) 100% | +0.201 (0.005) 0% |
| 9 | -0.033 (0.002) 93% | +0.318 (0.016) 2% | -0.029 (0.002) 89% | -0.000 (0.000) 53% | -0.034 (0.001) 96% | +0.240 (0.005) 0% |
| 10 | -0.057 (0.006) 80% | +0.146 (0.013) 22% | -0.055 (0.006) 78% | +0.000 (0.000) 46% | -0.057 (0.006) 79% | +0.153 (0.006) 6% |

**Paired rpe difference of the lasso and enet rows from `adalasso_lasso`**: mean (se), then the
share of replicates in which the suni2D row is better.

| model | lasso_p | enet_p |
| --- | ---: | ---: |
| 1 | -0.022 (0.014) 56% | -0.035 (0.015) 53% |
| 2 | -0.090 (0.012) 83% | -0.139 (0.012) 92% |
| 3 | -0.067 (0.011) 76% | -0.194 (0.012) 98% |
| 4 | +0.272 (0.017) 2% | +0.393 (0.025) 2% |
| 5 | -0.026 (0.006) 68% | -0.031 (0.007) 69% |
| 6 | -0.030 (0.016) 57% | -0.075 (0.017) 62% |
| 7 | +0.001 (0.001) 46% | +0.002 (0.001) 33% |
| 8 | +0.001 (0.001) 47% | +0.003 (0.001) 39% |
| 9 | +0.001 (0.001) 47% | +0.005 (0.001) 26% |
| 10 | -0.000 (0.001) 52% | +0.002 (0.001) 45% |

**True positive rate in the sign-conflict models.** 3 of the 12 nonzero coefficients are
negative (3 of 9 in model 9).

| model | uni | lasso_p | ridge_p | enet_p | uL_loo | uL | ada_uni | ada_lasso | asym | lasso |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 0.940 | 0.939 | 0.764 | 0.945 | 0.746 | 0.749 | 0.942 | 0.850 | 0.877 | 0.907 |
| 7 | 0.995 | 0.999 | 0.940 | 0.999 | 0.750 | 0.750 | 0.995 | 0.999 | 1.000 | 1.000 |
| 8 | 1.000 | 1.000 | 0.979 | 1.000 | 0.744 | 0.747 | 1.000 | 1.000 | 1.000 | 1.000 |
| 9 | 1.000 | 1.000 | 0.880 | 1.000 | 0.667 | 0.667 | 1.000 | 1.000 | 1.000 | 1.000 |
| 10 | 0.979 | 0.909 | 0.865 | 0.909 | 0.514 | 0.530 | 0.978 | 0.907 | 0.948 | 0.951 |

**What CV chose for suni2D's sign penalty**, in % of replicates. The four categories are:
1. no conflict: `tau.sat` = 0, the unpenalized fit already has the prior's signs, so tau does not
   matter;
2. tau = 0: the penalty is off;
3. interior;
4. saturated: tau >= `tau.sat` > 0, the sign-constrained fit.

The number after the semicolon is the share with zeta at the smallest grid value.

| model | uni | lasso_p | ridge_p | enet_p |
| --- | ---: | ---: | ---: | ---: |
| 1 | 22 / 22 / 20 / 36; 0 | 100 / 0 / 0 / 0; 6 | 80 / 11 / 2 / 6; 0 | 82 / 6 / 4 / 8; 18 |
| 2 | 64 / 10 / 6 / 20; 0 | 100 / 0 / 0 / 0; 79 | 96 / 2 / 0 / 2; 1 | 72 / 4 / 2 / 22; 16 |
| 3 | 72 / 12 / 7 / 8; 0 | 100 / 0 / 0 / 0; 17 | 96 / 2 / 2 / 0; 0 | 89 / 3 / 0 / 8; 0 |
| 4 | 0 / 1 / 30 / 68; 59 | 100 / 0 / 0 / 0; 100 | 0 / 41 / 56 / 4; 38 | 100 / 0 / 0 / 0; 100 |
| 5 | 38 / 7 / 17 / 38; 6 | 27 / 8 / 20 / 46; 11 | 98 / 0 / 0 / 2; 0 | 48 / 8 / 16 / 28; 20 |
| 6 | 6 / 94 / 0 / 0; 0 | 11 / 89 / 0 / 0; 0 | 96 / 4 / 0 / 0; 0 | 4 / 96 / 0 / 0; 0 |
| 7 | 0 / 100 / 0 / 0; 0 | 100 / 0 / 0 / 0; 0 | 88 / 11 / 0 / 2; 0 | 100 / 0 / 0 / 0; 0 |
| 8 | 0 / 100 / 0 / 0; 0 | 100 / 0 / 0 / 0; 0 | 82 / 14 / 1 / 2; 0 | 100 / 0 / 0 / 0; 0 |
| 9 | 0 / 99 / 1 / 0; 0 | 100 / 0 / 0 / 0; 0 | 56 / 43 / 1 / 0; 0 | 100 / 0 / 0 / 0; 0 |
| 10 | 0 / 100 / 0 / 0; 0 | 100 / 0 / 0 / 0; 0 | 92 / 6 / 0 / 1; 0 | 100 / 0 / 0 / 0; 0 |

**asymLASSO's tau**, in % of replicates.

| model | tau = 0.5 (lasso) | tau < 0.5 | tau > 0.5 | median tau |
| --- | ---: | ---: | ---: | ---: |
| 1 | 8 | 88 | 4 | 0.25 |
| 2 | 4 | 89 | 7 | 0.25 |
| 3 | 8 | 87 | 6 | 0.275 |
| 4 | 10 | 68 | 23 | 0.4 |
| 5 | 4 | 82 | 14 | 0.15 |
| 6 | 25 | 67 | 8 | 0.45 |
| 7 | 44 | 42 | 14 | 0.5 |
| 8 | 33 | 42 | 26 | 0.5 |
| 9 | 42 | 34 | 23 | 0.5 |
| 10 | 40 | 38 | 22 | 0.5 |

## Findings

1. **suni2D with the univariate prior is the adaptive lasso with univariate weights, as before.**
   - `suni2D_uni` and `adalasso_uni` differ by at most 0.003 in paired mean rpe, except model 4,
     where suni2D is 0.040 better.
   - In the sign-conflict models CV turns the sign penalty off: tau = 0 in 94-100% of the
     replicates of models 6-10. The univariate signs of the negative coefficients are wrong
     there.
   - Among the methods at default settings, it is best (with `adalasso_uni`) in models 3 and 6.
     The retuned enet row beats it in both.
2. **The 0.5.2 default anchor removes the failures of the lasso and enet priors.** With the default
   `prior.control`, the mean rpe of the lasso / enet rows changes as follows:
   - model 4: from 31.1 / 27.0 to 0.43 / 0.55;
   - models 1-3: from 0.48-0.74 to 0.28-0.43;
   - models 7-10: down by 0.03-0.04;
   - model 6: unchanged (0.49);
   - model 5: 0.016 worse.

   Under the old anchor `"none"`, the predictors the lasso dropped were cheaper to select than the
   ones it kept (`prior_check/README.md`). In replicate 1 of model 4, every dropped null was cheaper
   than the median signal. With `"max"` that no longer happens.
3. **The best `prior.control` depends on the design, and no single setting is close to the best
   everywhere.**
   - **Models 1-3** (positive signals, n = 100, p = 200): `zero = "exclude"` with
     `s = "lambda.1se"` for both priors, and `lambda2 = 1` for the enet.
     - The enet row is then the best method in all three: 0.371, 0.178 and 0.161. It beats the
       ridge prior in model 1, uniLasso_loo in model 2, and the univariate prior in model 3 (by
       0.033, paired se 0.007, in 73% of the replicates).
     - A large `lambda2` keeps correlated signals together. In model 3 the enet row finds 82% of
       the signals and the lasso row 59%.
   - **Model 4:** `s = "lambda.min"` is best, with `"lambda.1se"` close behind (lasso 0.429 vs
     0.445). For the enet only `lambda2 = 0.01` works: the larger values give rpe 1.1-9.7. `zero`
     does not matter.
   - **Models 5 and 6:** `s = "lambda.1se"`. In model 6 the enet row (`lambda2 = 1`,
     `zero = "univariate"`) is the best method: 0.413, against 0.464 for the univariate prior (78%
     of the replicates).
   - **Models 7-10:** the defaults. `zero` hardly matters: the lasso's two options agree to 1e-3 in
     every criterion. `lambda2 = 1` with `zero = "exclude"` costs 0.4-0.8 rpe.
   - **No universal setting.** `lasso_exc_1se`, best in models 1-3, is 0.14 worse in model 6 and up
     to 0.08 worse in models 7-10. `enet1_exc_1se` fails in model 4 (9.7) and in models 7-10
     (0.52-0.88). The defaults equal the best in models 4 and 7-10, and they are 0.03-0.19 behind
     it in models 1-3, 5 and 6.
4. **With anchor `"max"` the sign penalty no longer matters for the lasso prior.**
   - In models 1-4 and 7-10 the unpenalized fit at the CV zeta already has the prior's signs
     (`tau.sat` = 0) in every replicate, so tau has no effect. The enet row is the same in models
     4 and 7-10.
   - Under 0.5.1 the penalty was saturated in 46-100% of these replicates: it was holding back the
     dropped predictors.
   - In models 7-10 the lasso and enet rows tie with `adalasso_lasso`: paired differences are at
     most 0.005, and `suni2D_lasso` is nominally best in model 10.
   - In models 1-3, 5 and 6 they beat `adalasso_lasso` by 0.02-0.19. In model 4 they are behind by
     0.27 (lasso) and 0.39 (enet).
5. **In model 4 the zeta grid is too short for the lasso and enet rows.** CV picks the grid's
   smallest zeta in all 200 replicates (79% for the lasso row in model 2). With sigma = 0.1 the
   best fit needs very little shrinkage. A longer grid (`lambda.factor = 1e-6`) lowered rpe a lot
   on 3 replicates of the 0.5.1 fits (anchor `"none"`). It may close part of the gap to
   `adalasso_lasso`, but it was not run here.
6. **The ridge prior is second in model 1** (0.389, behind the enet row's 0.371) and ties the
   univariate prior in model 3. Elsewhere it is worse:
   - 0.13-0.32 in the sign-conflict models, where it loses 2-24% of the signals (tpr 0.76-0.98);
   - 2.3 in model 4.

   In 56-98% of the replicates of every model except 4, its unpenalized fit already has the
   prior's signs (`tau.sat` = 0), so the sign penalty does nothing.
7. **asymLASSO behaves like the lasso.**
   - Its mean rpe is within 0.04 of the lasso's in every model.
   - In models 1-5, where every nonzero coefficient is positive, it chooses tau < 0.5 in 68-89% of
     the replicates, and it beats the lasso by 0.006-0.038.
   - In the sign-conflict models it picks tau = 0.5, the lasso, in 25-44% of the replicates, and
     it is 0.005-0.015 worse than the lasso.
   - Its single, global skew cannot penalize one variable's sign differently from another's. It is
     0.13-0.24 worse than `suni2D_uni` in models 6-10, and it keeps 1.6-3.7 times as many
     variables.
8. **Other baselines are as in the earlier run** (identical numbers).
   - `adalasso_lasso` is best in models 4 and 7-9, and ties `suni2D_lasso` in model 10.
   - uniLasso sets the negative coefficients to zero in models 6-9: its tpr is at most the share
     of positive coefficients (0.75; 0.667 in model 9).
   - uniLasso is best in model 5, and uniLasso_loo is second in model 2, behind the enet row.
