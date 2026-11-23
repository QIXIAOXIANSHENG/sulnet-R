# Sensitivity of the binomial results to the signal strength, n and p

This is the binomial counterpart of `inst/simulation/linear_sensitivity`. It studies how the
signal strength, the sample size n and the number of covariates p change the performance of the
binomial methods. Two models are studied: one without and one with a sign conflict. Each sweep
changes one of signal, n and p and keeps the other two at the model's baseline, which is its
setting in the binomial tables. Earlier results are untouched; everything of this study is in
this folder.

## Contents

| file | what it is |
|---|---|
| `binom_sensitivity_lib.R` | Designs, data generation, the methods (`fit_methods_bsens()`), the honest-CV adaptive lasso for the binomial model (`ada_cv_binom()`), and one replicate (`run_task()`) with task claims. |
| `binom_sensitivity_simulation.R` | Runs the replicates of every setting; resumable; parallel. It claims each task before running it, so any number of jobs (on any Argon queue, including evictable all.q jobs) can share the work. |
| `summarize_binom_sensitivity.R` | Builds `results/` and the summary table from the saved replicates. |
| `plot_binom_sensitivity.R` | The line plots (`binom_sensitivity_plots.pdf`, `figures/*.png`). |
| `argon/runjob_binom_sensitivity.txt` | The SGE job file used on Argon, with the submit commands. |
| `results/res_<id>.rds` | One file per setting: `setting`, `reps`, `raw` (B x 10 methods x 9 criteria), `method_seconds`, `seconds`, `prevalence`, `messages`, `mean`, `se`, `n`. |
| `binom_sensitivity_summary.rds`, `.csv` | One row per model, sweep, setting, method and criterion: `mean`, `se`, `n_reps`. |
| `binom_sensitivity_plots.pdf`, `figures/` | One page per criterion: rows = models, columns = sweeps. |

A setting id is `m<model>_n<n>_p<p>_k<k>`, with var(x'gamma) = 2^k times its baseline value.

## Models

The two models were picked from the binomial tables (`binomial_tuned`,
`binomial_sign_conflict`). In both, the intercept is 0, the covariates are Gaussian with unit
variances, and the prevalence is about 0.5.

- **Model 6, no sign conflict** (Breheny & Huang 2011; `binomial_tuned` model 6). The covariates
  are independent, with coefficients (1, 1, -1, -1) at x1-x4. Independent covariates cannot
  produce a sign conflict. Baseline: n = 400, p = 1000, sd(x'gamma) = 2.
  - Why this model: it is the clearest case among models 1-6. In the table, rpe_kl is 0.050 for
    suni2D, 0.107 for the lasso, 0.158 for adalasso_lasso and 0.218 for uniLasso.
  - Why not the others: model 1 has an unusual training-only mean shift, and its draws depend on
    the platform (`MASS::mvrnorm`). Models 3 and 5 have very weak signals (tpr 0.1-0.4), and in
    them suni2D ties the lasso. Model 4 is suni2D's only loss.
- **Model 7, sign conflict** (`binomial_sign_conflict` model 7). The covariates come in blocks of
  10, equicorrelated with rho = 0.5. The coefficients are (1, 1, 1, -1) at x1-x4, x11-x14 and
  x21-x24, so the -1s have univariate slope -1 + 3 x 0.5 = +0.5. Baseline: n = 400, p = 1000,
  sd(x'gamma) = 3.46.
  - It is the binomial twin of the linear sign-conflict designs; the linear model 7 has the
    same covariates and coefficients.
  - In the table, suni2D (0.294) beats every other method: adalasso_uni 0.333, lasso 0.386,
    adalasso_lasso 0.429, uniLasso 0.442.

## Sweeps

| model | signal sd(x'gamma) (coefficient scale c) | n | p |
|---|---|---|---|
| 6 | 0.5, 0.71, 1, 1.41, **2**, 2.83, 4, 5.66 (c = 2^(k/2), k = -4..3) | 100, 150, 200, 300, **400**, 600, 800 | 50, 100, 250, 500, **1000**, 2000 |
| 7 | 0.87, 1.22, 1.73, 2.45, **3.46**, 4.90, 6.93, 9.80 (c = 2^(k/2), k = -4..3) | 100, 150, 200, 300, **400**, 600, 800 | 50, 100, 250, 500, **1000**, 2000 |

Baselines are in bold. They are shared by the three sweeps of a model, so each model has 19
settings.

- **The signal** is changed through the size of the coefficients, gamma = c gamma0. So
  var(x'gamma) doubles from one grid point to the next.
- **The binomial model has no noise variance to hold fixed.** The signal sd sets how close the
  true probabilities are to 0 and 1. rpe_kl is relative to the entropy of the true
  probabilities, which shrinks as the signal grows.
- **rr_kl** is rpe_kl divided by the rpe_kl of the null predictor (the training prevalence) on
  the same test set. 1 means no better than the null predictor.

## Data and replicates

- **Generator.** Like the binomial tables, but with its own random-number stream (as in the
  linear study):
  - Replicate b draws, from seed b, one master data set at the largest n and p of the grids:
    x, a test x with 1000 rows, uniforms u for the responses and uniforms r for the fold order.
  - A setting (n, p, c) uses the first n rows and p columns, with
    y_i = 1{u_i < plogis(x_i'gamma)}.
  - The folds are stratified by class as in `run_simulation_binom()`: observations are sorted
    by y, in the order of r within a class, and dealt to the 10 folds in turn.
  - So within a replicate the settings share their random numbers: the signal sweep changes
    only c, the p sweep only adds noise columns, the n sweep only adds rows.
  - Only `rnorm` and `runif` are used, so the data are the same on any platform.
- **Not the table replicates.** The baseline replicates are therefore not those of the
  binomial tables (which used `simulate_binomial()` with 100 test rows). Their means agree up
  to sampling error.
- **p and the blocks.** Model 7's p values are multiples of its block size, so the first p
  columns are whole blocks.

## Methods and criteria

All methods use the shared folds and are evaluated at the CV minimum, with deviance as the CV
loss.

| row | fit |
|---|---|
| `suni2D_zeta_tau`, `suni2D_lambda_alpha`, `suni2D_sum_rate` | as in the binomial tables: `cv.suni2D(family = "binomial", standardize = FALSE)`; zeta_tau with tau = zmax x {1e3, 10^0, 10^-0.25, ..., 10^-3, 0} |
| `uniLasso` | as in the tables: `cv.uniLasso(family = "binomial", loo = FALSE)` |
| `uniLasso_loo` | **added**: the same with `loo = TRUE` (uniLasso's default) |
| `lasso` | as in the tables: `cv.glmnet(family = "binomial")` |
| `adalasso_uni`, `adalasso_lasso` | as in the tables: `cv.glmnet(penalty.factor = 1 / abs(b), standardize = FALSE)`, with the first stage b (univariate slopes from `uniFit(loo = FALSE)`, or the lasso) fitted once on all the data and reused in every CV fold |
| `adalasso_uni_hcv`, `adalasso_lasso_hcv` | **added**: the same weights with honest CV. The first stage is refitted on the training folds of every CV split. The path has 200 lambdas down to 1e-6 lambda_max; glmnet still ends a binomial path at saturation. This is `ada_cv` of `compare_linear.R` with the binomial deviance. |

- **What the table methods share.** The seven table methods are the pipeline of the binomial
  tables (`fit_methods_binom()` of `binomial_sign_conflict/sign_conflict_simulation.R`). On
  one data set they gave identical coefficients and predictions.
- **Why the three methods were added.** The `binomial_tuned` README shows why uniLasso (`loo =
  FALSE`) and the adaptive lassos of the tables look worse than they need to: they reuse the
  full-data first stage inside the CV, so the CV has already seen the held-out data. It notes
  that a like-for-like comparison would give them honest CV. The added rows do that, as the
  linear study's adaptive lassos do. In the plots, these rows are solid lines and the reused
  first-stage rows are dashed.
- **No `standardize = TRUE` rows for suni2D.** In the binomial grid-tuning study,
  `standardize = TRUE` made suni2D about equal to the lasso in every design.

The criteria are those of `eval_criteria_binom()` (sse, rpe_class, rpe_kl, support, sign,
tpr, fpr) plus:
- `conflict`, the share of the three sign-conflict coefficients estimated negative (model 7
  only);
- `rr_kl`;
- the seconds per method.

## The run

- **Where and with what.** The run was on Argon on 15 November 2026, with 200 replicates per
  setting: 7600 tasks and 0 failures. Software: R 4.2.2, glmnet 5.2 and uniLasso 2.11. sulnet
  0.4.0 (GitHub commit `3660e57`) came from the linear study's private library
  (`~/sulnet/linear_sensitivity/Rlib`), so the user's own Argon library was not touched.
- **Same results on both platforms.** On the Windows PC (R 4.5.0, glmnet 4.1.10), refits of
  naive `adalasso_lasso` for replicates 1-20 of two settings gave the Argon values to 4e-16.
- **Jobs.** See `argon/runjob_binom_sensitivity.txt` for the job commands.
  - A pilot UI job ran replicate 1 of all 38 settings in 8.4 min.
  - 16 jobs then ran the claiming driver on the remaining 7562 tasks, with 680 workers in
    all: 5 on UI (40 slots each), 1 on UI-HM (80 slots) and 10 on all.q (40 slots each,
    `-ckpt user -r y`).
  - All 16 jobs started within 2 minutes of each other and finished in 64-72 min. Each ran
    292-870 tasks, which add up to 7562, so every task ran exactly once. No job was evicted.
- **Compute.** The fits took 705 hours on one hardware thread each.
- **Warnings.** 54 of the 7600 replicates raised convergence warnings: glmnet reaching
  `maxit`, or sulnet's "Convergence not reached ... of a second-coordinate value".
  - They cluster at p = 100 and 250 (43 of the 54) and at n = 100 (4).
  - The warnings and the replicates that raised them are kept in `messages` of each
    `results/res_<id>.rds`. Those replicates are kept.

## Results

Plots: `binom_sensitivity_plots.pdf` (pages: rpe_kl, rr_kl, rpe_class, sse, tpr, fpr,
support, conflict, sign, seconds, and the three suni2D fits against adalasso_uni_hcv and the
lasso). The same pages are in `figures/`. All numbers: `binom_sensitivity_summary.csv`.

**rpe_kl**, mean over 200 replicates.
- The best method of each row is in bold; the baseline row is bolded in the first column.
- Standard errors are at most 0.025, except at n = 100-150 (up to 0.049).
- Column key:
  - `zt`: suni2D_zeta_tau;
  - `ada_uni_hcv`, `ada_lasso_hcv`: the adaptive lassos with honest CV;
  - `uni_loo`: uniLasso with LOO;
  - `lasso`;
  - `uni`, `ada_uni`, `ada_lasso`: the reused-first-stage fits of the binomial tables.
- `sd` is the signal sd(x'gamma).

Model 6, no sign conflict (baseline n = 400, p = 1000, sd = 2):

| sd | zt | ada_uni_hcv | ada_lasso_hcv | uni_loo | lasso | uni | ada_uni | ada_lasso |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.50 | 0.046 | 0.046 | **0.045** | 0.051 | **0.045** | 0.250 | 0.251 | 0.175 |
| 0.71 | 0.062 | 0.062 | 0.065 | **0.061** | 0.063 | 0.232 | 0.232 | 0.234 |
| 1.00 | 0.059 | 0.059 | **0.055** | 0.061 | 0.072 | 0.231 | 0.232 | 0.224 |
| 1.41 | 0.051 | 0.051 | **0.036** | 0.053 | 0.084 | 0.233 | 0.233 | 0.195 |
| **2.00** | 0.053 | 0.053 | **0.035** | 0.057 | 0.105 | 0.225 | 0.222 | 0.165 |
| 2.83 | 0.056 | 0.056 | **0.036** | 0.059 | 0.142 | 0.211 | 0.208 | 0.126 |
| 4.00 | 0.073 | 0.073 | **0.046** | 0.075 | 0.202 | 0.195 | 0.191 | 0.099 |
| 5.66 | 0.105 | 0.106 | **0.062** | 0.104 | 0.305 | 0.191 | 0.189 | 0.081 |

| n | zt | ada_uni_hcv | ada_lasso_hcv | uni_loo | lasso | uni | ada_uni | ada_lasso |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | **0.384** | 0.385 | 0.414 | 0.398 | 0.393 | 0.768 | 0.769 | 0.964 |
| 150 | 0.236 | 0.235 | **0.223** | 0.239 | 0.272 | 0.522 | 0.522 | 0.691 |
| 200 | 0.151 | 0.151 | **0.120** | 0.149 | 0.202 | 0.396 | 0.396 | 0.442 |
| 300 | 0.081 | 0.081 | **0.057** | 0.083 | 0.138 | 0.296 | 0.294 | 0.263 |
| **400** | 0.053 | 0.053 | **0.035** | 0.057 | 0.105 | 0.225 | 0.222 | 0.165 |
| 600 | 0.029 | 0.029 | **0.019** | 0.032 | 0.073 | 0.156 | 0.155 | 0.070 |
| 800 | 0.020 | 0.020 | **0.013** | 0.023 | 0.056 | 0.110 | 0.110 | 0.038 |

| p | zt | ada_uni_hcv | ada_lasso_hcv | uni_loo | lasso | uni | ada_uni | ada_lasso |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 50 | 0.028 | 0.028 | **0.025** | 0.026 | 0.051 | 0.037 | 0.036 | 0.071 |
| 100 | 0.031 | 0.031 | **0.026** | 0.029 | 0.062 | 0.052 | 0.051 | 0.141 |
| 250 | 0.039 | 0.039 | **0.029** | 0.036 | 0.079 | 0.087 | 0.086 | 0.288 |
| 500 | 0.045 | 0.045 | **0.031** | 0.044 | 0.090 | 0.136 | 0.134 | 0.120 |
| **1000** | 0.053 | 0.053 | **0.035** | 0.057 | 0.105 | 0.225 | 0.222 | 0.165 |
| 2000 | 0.060 | 0.060 | **0.036** | 0.070 | 0.119 | 0.312 | 0.311 | 0.193 |

Model 7, sign conflict (baseline n = 400, p = 1000, sd = 3.46):

| sd | zt | ada_uni_hcv | ada_lasso_hcv | uni_loo | lasso | uni | ada_uni | ada_lasso |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.87 | 0.083 | 0.083 | 0.095 | **0.081** | 0.085 | 0.168 | 0.165 | 0.221 |
| 1.22 | 0.109 | 0.109 | 0.124 | **0.108** | 0.121 | 0.198 | 0.192 | 0.278 |
| 1.73 | 0.151 | 0.151 | 0.168 | **0.149** | 0.176 | 0.243 | 0.238 | 0.335 |
| 2.45 | **0.223** | **0.223** | 0.238 | 0.225 | 0.265 | 0.313 | 0.279 | 0.401 |
| **3.46** | **0.297** | **0.297** | 0.310 | 0.362 | 0.387 | 0.453 | 0.338 | 0.440 |
| 4.90 | 0.371 | 0.371 | **0.343** | 0.591 | 0.556 | 0.716 | 0.415 | 0.425 |
| 6.93 | 0.514 | 0.516 | **0.388** | 0.980 | 0.816 | 1.125 | 0.534 | 0.403 |
| 9.80 | 0.733 | 0.739 | 0.472 | 1.593 | 1.213 | 1.804 | 0.732 | **0.445** |

| n | zt | ada_uni_hcv | ada_lasso_hcv | uni_loo | lasso | uni | ada_uni | ada_lasso |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | 0.799 | 0.799 | 0.893 | **0.793** | 0.830 | 1.127 | 1.128 | 1.749 |
| 150 | 0.619 | 0.618 | 0.697 | **0.613** | 0.678 | 0.827 | 0.821 | 1.258 |
| 200 | 0.523 | 0.523 | 0.579 | **0.517** | 0.594 | 0.707 | 0.704 | 1.034 |
| 300 | **0.393** | **0.393** | 0.428 | 0.407 | 0.478 | 0.537 | 0.472 | 0.672 |
| **400** | **0.297** | **0.297** | 0.310 | 0.362 | 0.387 | 0.453 | 0.338 | 0.440 |
| 600 | 0.166 | 0.166 | **0.136** | 0.319 | 0.267 | 0.392 | 0.199 | 0.183 |
| 800 | 0.106 | 0.106 | **0.070** | 0.299 | 0.202 | 0.354 | 0.127 | 0.095 |

| p | zt | ada_uni_hcv | ada_lasso_hcv | uni_loo | lasso | uni | ada_uni | ada_lasso |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 50 | 0.131 | 0.130 | **0.098** | 0.325 | 0.131 | 0.322 | 0.128 | 0.118 |
| 100 | 0.152 | 0.152 | **0.120** | 0.330 | 0.174 | 0.340 | 0.151 | 0.201 |
| 250 | 0.193 | 0.193 | **0.169** | 0.339 | 0.254 | 0.372 | 0.204 | 0.427 |
| 500 | 0.235 | 0.235 | **0.233** | 0.348 | 0.319 | 0.399 | 0.256 | 0.316 |
| **1000** | **0.297** | **0.297** | 0.310 | 0.362 | 0.387 | 0.453 | 0.338 | 0.440 |
| 2000 | 0.349 | **0.348** | 0.364 | 0.378 | 0.443 | 0.559 | 0.453 | 0.559 |

rpe_kl rises with the signal in model 7 (and at the high end in model 6) because its
denominator, the entropy of the true probabilities, shrinks. For the signal sweeps, `rr_kl`
(the `rr_kl` page) is the fairer scale. It falls with the signal for every method except the
lasso (both models) and uniLasso (model 7), which level off (findings 4-5).

**Findings.**

1. **The baselines agree with the binomial tables.** The table values are in parentheses.
   - Model 6: suni2D 0.053 (0.050), lasso 0.105 (0.107), adalasso_lasso 0.165 (0.158),
     uniLasso 0.225 (0.218).
   - Model 7: suni2D 0.297 (0.294), adalasso_uni 0.338 (0.333), lasso 0.387 (0.386),
     adalasso_lasso 0.440 (0.429), uniLasso 0.453 (0.442).
2. **suni2D equals the adaptive lasso with univariate weights and honest CV, at every signal,
   n and p**, as in the linear study.
   - Over the 38 settings, the mean rpe_kl of suni2D and adalasso_uni_hcv differ by at most
     0.006 (model 7, sd 9.8: 0.733 vs 0.739). Support, tpr and conflict agree as closely.
   - zeta_tau, lambda_alpha and sum_rate differ by at most 0.0004 (`suni2D_rpe_kl` page).
   - Within one replicate the fits often differ a little, because the lambda grids differ.
     suni2D and adalasso_uni_hcv give the same rpe_kl (to 3 decimals) in 25-92% of the
     replicates of a setting.
   - So CV keeps the sign penalty weak. The tables' adalasso_uni uses the same weights, so its
     gap to suni2D in the tables is the gap between the reused first stage and honest CV.
3. **Reusing the full-data first stage in the CV (the tables' pipeline) costs a lot.**
   - In model 6 at baseline, the three fits that do so are 3-5 times worse than their honest
     versions:
     - uniLasso 0.225 vs uniLasso_loo 0.057;
     - adalasso_uni 0.222 vs 0.053;
     - adalasso_lasso 0.165 vs 0.035.
   - With a weak signal or few observations, they are much worse than the null predictor,
     while the honest methods are about as good as it or better:
     - Model 6 at sd 0.5: rr_kl is 5.6 for uniLasso and adalasso_uni (95 variables
       selected) and 3.9 for adalasso_lasso.
     - Model 6 at n = 100: rr_kl 1.5 and 1.9.
     - Model 7 at sd 0.87: 1.35-1.80.
   - In model 6, uniLasso without LOO and adalasso_uni give the same rpe_kl (within 0.004)
     in every setting.
   - **The leak only stops hurting where the signal is strong.** In model 7 at sd 6.9-9.8,
     naive adalasso_uni ties adalasso_uni_hcv. Naive adalasso_lasso ties adalasso_lasso_hcv
     there and is best at sd 9.8 (0.445 vs 0.472).
   - **The jump of naive adalasso_lasso at p = 250 comes from glmnet's default path.** Its
     rpe_kl is 0.288 at p = 250 vs 0.120 at p = 500 in model 6, and 0.427 vs 0.316 in model 7.
     - The leaked CV error keeps falling far down the lambda path. glmnet's default path ends
       at 1e-4 lambda_max when n > p, and at 0.01 lambda_max otherwise.
     - A check on replicates 1-20 of model 6 (n = 400):
       - When the path ended at 0.01 lambda_max, CV picked its last lambda in 85-100% of the
         replicates.
       - When the path went on to 1e-4, CV picked a lambda around 0.001 lambda_max, about 10
         times smaller (median position 72-76 of 100).
       - Ending the p = 250 path at 0.01 lowered the mean rpe_kl from 0.285 to 0.105.
         Extending the p = 500 path to 1e-4 raised it from 0.145 to 0.436.
     - So naive adalasso_lasso's result depends on the default path length, not on the data.
       The honest-CV fits use one path (200 lambdas down to 1e-6) at every p.
4. **Model 6 (no sign conflict).**
   - **adalasso_lasso_hcv is best wherever there is some signal**: from sd 1 and n 150 on,
     and at every p.
     - From sd 1.41, n 200 and p 500 on, it is 20-40% below suni2D: 0.035 vs 0.053 at
       baseline, 0.013 vs 0.020 at n = 800, 0.062 vs 0.105 at sd 5.66.
     - At baseline it selects about 6 variables (4 are true), with fpr below 0.005. suni2D
       selects about 12 and the lasso 42.
   - **suni2D, adalasso_uni_hcv and uniLasso_loo are about equal everywhere.** With
     independent covariates the univariate slopes have the right signs.
     - uniLasso_loo falls behind only at the extremes: p = 2000 (0.070 vs 0.060) and sd 0.5
       (rr_kl 1.14 vs 1.02).
   - **At the weakest signals (sd 0.5-0.71) and at n = 100, all honest methods and the lasso
     tie.** At sd 0.5 they are no better than the null predictor (rr_kl about 1).
   - **The lasso falls behind as the signal grows.**
     - It equals suni2D up to sd 0.71. It is twice suni2D's rpe_kl at baseline (0.105 vs
       0.053) and three times at sd 5.66 (0.305 vs 0.105).
     - Its rr_kl levels off at 0.14, while suni2D's falls to 0.048. Meanwhile its support
       grows from 12 to 76.
   - **Every rpe_kl falls with n.** From n = 100 to 800 it falls about 20 times for suni2D
     (0.384 to 0.020) and 30 times for adalasso_lasso_hcv.
   - **In p (50 to 2000), adalasso_lasso_hcv is nearly flat** (0.025 to 0.036). suni2D
     roughly doubles (0.028 to 0.060), the lasso too (0.051 to 0.119). uniLasso without LOO
     grows 8 times (0.037 to 0.312), as its support grows from 10 to 100.
5. **Model 7 (sign conflict).**
   - **uniLasso cannot fit the sign conflict.**
     - Neither uniLasso fit estimates a sign-conflict coefficient negative: `conflict` is at
       most 0.02 in every setting. Their tpr stays at 0.75, 9 of the 12 true variables.
     - So their rr_kl levels off at 0.32-0.42 from sd 3.46 on, and at 0.26-0.31 at n = 800.
       suni2D's falls to 0.17 and 0.09.
     - In p, uniLasso_loo is almost flat (0.325 to 0.378). It is the worst honest method for
       p up to 500, but comes close to suni2D at p = 2000 (0.378 vs 0.349).
   - **With little information, suni2D, adalasso_uni_hcv and uniLasso_loo are best and tie.**
     This holds for sd up to 2.45 and n up to 300.
     - The lasso is 5-22% worse there than the best method, and adalasso_lasso_hcv 7-17%
       worse (0.893 vs 0.799 for suni2D at n = 100).
     - For sd up to 1.73 and n up to 200, `conflict` is at most 0.08 for every method except
       the tables' adalasso_uni (up to 0.41).
   - **At the baseline, suni2D (0.297) and adalasso_lasso_hcv (0.310) are best**, ahead of
     uniLasso_loo (0.362) and the lasso (0.387).
   - **With more information, adalasso_lasso_hcv takes over** (at sd 9.8, together with its
     naive version).
     - This covers sd 4.9 or more, n 600 or more, and p 250 or less.
     - It leads by 0.343 vs 0.371 at sd 4.9, 0.472 vs 0.733 at sd 9.8, 0.070 vs 0.106 at
       n = 800, and 0.098 vs 0.131 at p = 50.
     - suni2D's rr_kl falls ever more slowly with the signal (0.20, 0.18, 0.17 from sd 4.9
       on), while adalasso_lasso_hcv's keeps falling (0.19, 0.14, 0.11).
   - **suni2D finds the sign conflict sooner than the lasso-based fits.**
     - At baseline its `conflict` share is 0.68, vs 0.59 for the lasso and 0.44 for
       adalasso_lasso_hcv.
     - At p = 2000 it is 0.40, vs 0.30 and 0.19. There suni2D ties adalasso_uni_hcv as the
       best method (0.349, vs 0.364 for adalasso_lasso_hcv).
     - The tables' adalasso_uni has the highest share (0.88 at baseline). That is a side
       effect of its overfitting: it selects 62 variables, against 33 for suni2D.
   - **The lasso is worse than suni2D in every setting**, except two ties: p = 50 (0.131 vs
     0.131) and sd 0.87 (0.085 vs 0.083).
6. **Comparison with the linear study.** The same patterns hold:
   - suni2D (`standardize = FALSE`) is the adaptive lasso with univariate weights and honest
     CV.
   - The adaptive lasso with lasso weights and honest CV wins once the signal is strong.
   - uniLasso has a bias floor under a sign conflict.
   - In both sign-conflict models, suni2D is best at moderate information, by 4-10% over the
     adaptive lasso with lasso weights. Here that is 0.297 vs 0.310 at baseline, 0.393 vs
     0.428 at n = 300 and 0.349 vs 0.364 at p = 2000.
7. **Computing time.** Seconds per fit, including CV, with one hardware thread each
   (`seconds` page).
   - **At the baselines,** suni2D_zeta_tau takes 83-88 s per fit; lambda_alpha and sum_rate
     take 123-135 s.
     - adalasso_uni_hcv takes 3.4-3.8 s and gives the same predictions, about 23 times
       faster.
     - adalasso_lasso_hcv takes 16-17 s and the lasso 2 s.
   - **suni2D's time grows with n and p:** from 18-19 s at n = 100 to 138-167 s at n = 800,
     and from 6-7 s at p = 50 to 155-213 s at p = 2000.
   - **Two bumps:** suni2D at p = 250 (73-88 s, vs 32-35 s at p = 500) and adalasso_lasso_hcv
     at p = 100 (22-28 s).
     - Both are at p < n, where the paths can run close to the unpenalized fit. They are also
       the settings with most of the convergence warnings.
     - The times are wall-clock on shared nodes, so they also vary with the node.
