# Sensitivity of the linear results to SNR, n and p

This folder studies how the signal-to-noise ratio (SNR), the sample size n and the number of
covariates p change the performance of the 11 methods of `inst/simulation/linear_tuned`.
One model without and one model with a sign conflict are studied. Each sweep changes one of
SNR, n and p and keeps the other two at the model's baseline (its setting in `linear_tuned`).
Earlier results are untouched; everything of this study is in this folder.

## Contents

| file | what it is |
|---|---|
| `sensitivity_lib.R` | Designs, data generation, the timed fit (`fit_methods_timed()`) and one replicate (`run_task()`). |
| `sensitivity_simulation.R` | Runs the replicates of every setting; resumable; parallel. It claims each task before running it, so any number of jobs (on any Argon queue, including evictable all.q jobs) can share the work. |
| `summarize_sensitivity.R` | Builds `results/` and the summary table from the saved replicates. |
| `plot_sensitivity.R` | The line plots (`sensitivity_plots.pdf`, `figures/*.png`). |
| `argon/runjob_sensitivity.txt` | The SGE job file used on Argon, with the submit commands. |
| `results/res_<id>.rds` | One file per setting: `setting`, `reps`, `raw` (B x 11 methods x 7 criteria), `method_seconds` (B x 11), `seconds`, `mean`, `se`, `n`. |
| `sensitivity_summary.rds`, `.csv` | One row per model, sweep, setting, method and criterion: `mean`, `se`, `n_reps`. |
| `sensitivity_plots.pdf`, `figures/` | One page per criterion: rows = models, columns = sweeps. |

A setting id is `m<model>_n<n>_p<p>_k<k>`, with SNR = 2^k SNR0.

## Models

The two models were picked from the `linear_tuned` tables.

- **Model 1, no sign conflict** (Huang, Ma & Zhang 2008). There are 15 signals with coefficients
  5 x 2.5, 5 x 1.5 and 5 x 0.5. The signals are AR(1) with rho = 0.5 among themselves. The noise
  covariates are AR(1) with rho = 0.5 among themselves and independent of the signals. All
  coefficients and correlations are positive, so every marginal slope has the sign of its
  coefficient. sigma = 1.5. Baseline: n = 100, p = 200, SNR0 = gamma' Sigma gamma / sigma^2 = 50.8.
  - Why this model: it is cheap (about 20 s per replicate), sigma is fixed, and the methods
    differ (`linear_tuned` rpe: lasso 0.53, suni2D 0.44, adalasso_lasso 0.41).
  - Models 2-3 are near-collinear variants. Model 4 has sigma = 0.1 and is far from the other
    designs. In model 5 (p = 30) all methods are within 0.01 except adalasso_lasso.
- **Model 6, sign conflict.** There are 3 blocks of 4 equicorrelated (rho = 0.5) signals with
  coefficients (1, 1, 1, -1). The other covariates are independent. The -1 has marginal slope
  -1 + 3 x 0.5 = +0.5. sigma = 2. Baseline: n = 200, p = 500, SNR0 = 12 / 4 = 3.
  - Why this model: every method family behaves differently here (`linear_tuned` rpe: uniLasso
    0.90, lasso 0.66, suni2D 0.46), and sigma is fixed.
  - Models 7-10 behave alike (adalasso_lasso best, suni2D = adalasso_uni) but cost 5-7 times
    more, and their sigma is tied to sd(x'gamma).

## Sweeps

| model | SNR (coefficient scale c) | n | p |
|---|---|---|---|
| 1 | 0.79, 1.6, 3.2, 6.4, 12.7, 25.4, **50.8**, 101.7 (c = 2^(k/2), k = -6..1) | 50, 75, **100**, 150, 200, 300, 400 | 50, 100, **200**, 400, 800, 1600 |
| 6 | 0.19, 0.38, 0.75, 1.5, **3**, 6, 12, 24 (c = 2^(k/2), k = -4..3) | 100, 150, **200**, 300, 400, 600, 800 | 50, 100, 250, **500**, 1000, 2000 |

Baselines are in bold. They are shared by the three sweeps of a model, so each model has 19
settings.

- **SNR** is changed through the size of the coefficients, gamma = c gamma0, with sigma fixed.
  So SNR = c^2 SNR0, and the SNR doubles from one grid point to the next.
- Because sigma is fixed, rpe = E(yhat - x'gamma)^2 / sigma^2 grows with the SNR even for a good
  fit. The null predictor has rpe = SNR. The pages therefore also show rr = rpe / SNR, the
  error relative to the null predictor (Hastie, Tibshirani & Tibshirani 2020).

## Data and replicates

- Unlike `linear_tuned` (fixed x in model 1), x is redrawn in every replicate. Only `rnorm` and
  `sample` are used (no `MASS::mvrnorm`), so the data are the same on Windows and on Argon.
- Replicate b draws, from seed b, one master data set at the largest n and p of the model's
  grids: x, a test x with 1000 rows, the noise eps, and one 10-fold assignment for each n.
- A setting (n, p, c) takes the first n rows and first p columns, with y = x (c gamma0) +
  sigma eps[1:n]. So within a replicate the settings are nested and share their random
  numbers:
  - the SNR sweep changes only c;
  - the p sweep only adds noise columns;
  - the n sweep only adds rows.
- The baseline replicates are therefore not those of `linear_tuned`.
  - Model 6's baseline agrees with `linear_tuned` (suni2D rpe 0.463 vs 0.465).
  - Model 1's does not: every method has a higher rpe over random designs than on the one
    fixed design of `linear_tuned`, uniLasso_loo the most (0.70 vs 0.43). See finding 5.

## Methods and criteria

- The 11 methods are those of `linear_tuned/fit_methods_tuned.R`, with the same settings:
  - suni2D with `standardize = FALSE` and `TRUE`, `lambda.factor = 1e-4`;
  - uniLasso with and without LOO;
  - lasso;
  - the two honest-CV adaptive lassos.
- `fit_methods_timed()` is that function plus the time of each method. On replicate 1 of the
  model-1 baseline it returned identical coefficients and predictions.
- All fits use the CV minimum.
- The criteria are those of `compare_linear.R` (sse, rpe, support, sign, tpr, fpr) plus:
  - `neg`, the share of the negative coefficients that are estimated negative (model 6
    only);
  - `rr = rpe / SNR`;
  - the seconds per method.

## The run

- **Where and with what.** The run was on Argon (the University of Iowa HPC), 14-15 November
  2026, with 200 replicates per setting: 7600 tasks, 0 failures and no warnings in the worker
  logs. Software: R 4.2.2, glmnet 5.2 and uniLasso 2.11. sulnet was installed from GitHub
  commit `3660e57`, which contains the 2026-11-12 Gaussian solver fix, into a private library
  (`~/sulnet/linear_sensitivity/Rlib`). The user's own Argon library (sulnet `b11feb6`) was
  not touched.
- **Same results on both platforms.** Replicate 1 of both baselines gives the same criteria
  (to 4 decimals) on Argon and on the Windows PC (R 4.5.0, glmnet 4.1.10).
- **Jobs.** See `argon/runjob_sensitivity.txt` for the job commands.
  - A pilot ran replicate 1 of all 38 settings.
  - Five UI jobs then ran model 1 (200 replicates) and model 6 (4 x 50 replicates). Model 1
    and one model 6 block finished in 2.7 h.
  - The other three model 6 jobs were slower, because they shared nodes. Two were stopped
    after 2.8 h, with 610 tasks left. The third had finished on its own just before.
  - The 610 tasks were finished in 7 min by seven jobs running the claiming driver: 3 on UI,
    1 on UI-HM (80 slots) and 3 on all.q (`-ckpt user -r y`). Each task ran exactly once.
    None of the jobs was evicted.
- **Time per fit.** Each worker had one of a node's 40 hardware threads, so the seconds are
  about 2-3 times those of a single fit on the Windows PC.
- **Tasks that were run twice.** Replicate 1 came from the pilot. A task that a job had queued
  before replicate 1 was copied in was run again, with the same result, since the fits are
  deterministic.

## Results

Plots: `sensitivity_plots.pdf` (pages: rpe, rr, sse, tpr, fpr, support, neg, sign, seconds,
and the six suni2D fits against adalasso_uni and lasso). The same pages are in `figures/`.
All numbers: `sensitivity_summary.csv`.

**rpe**, mean over 200 replicates; the best method of each row is in bold. Standard errors are
at most 0.04, except model 1 at n = 50 and 75 (up to 0.17). Column key:
- `zt`: suni2D_zeta_tau with `standardize = FALSE`; `zt_std`: the same with `TRUE`;
- `uni`, `uni_loo`: uniLasso without and with LOO;
- `ada_uni`, `ada_lasso`: the two adaptive lassos.

Model 1, no sign conflict (baseline n = 100, p = 200, SNR = 50.8):

| SNR | zt | zt_std | uni | uni_loo | lasso | ada_uni | ada_lasso |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.79 | 0.292 | 0.339 | 0.432 | **0.270** | 0.330 | 0.291 | 0.379 |
| 3.2 | 0.369 | 0.462 | 0.468 | **0.329** | 0.462 | 0.360 | 0.500 |
| 12.7 | 0.446 | 0.554 | 0.477 | **0.407** | 0.554 | 0.442 | 0.468 |
| 25.4 | 0.514 | 0.594 | 0.529 | 0.498 | 0.595 | 0.508 | **0.447** |
| **50.8** | 0.578 | 0.621 | 0.600 | 0.700 | 0.620 | 0.573 | **0.433** |
| 101.7 | 0.670 | 0.634 | 0.727 | 1.158 | 0.624 | 0.668 | **0.383** |

| n | zt | zt_std | uni | uni_loo | lasso | ada_uni | ada_lasso |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 50 | 2.398 | 2.150 | 2.503 | 2.715 | 2.105 | 2.339 | **1.726** |
| **100** | 0.578 | 0.621 | 0.600 | 0.700 | 0.620 | 0.573 | **0.433** |
| 200 | 0.195 | 0.237 | 0.201 | 0.233 | 0.236 | 0.195 | **0.153** |
| 400 | 0.077 | 0.107 | 0.077 | 0.086 | 0.109 | 0.078 | **0.061** |

| p | zt | zt_std | uni | uni_loo | lasso | ada_uni | ada_lasso |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 50 | 0.382 | 0.390 | 0.380 | 0.689 | 0.394 | 0.381 | **0.357** |
| **200** | 0.578 | 0.621 | 0.600 | 0.700 | 0.620 | 0.573 | **0.433** |
| 800 | 0.921 | 0.930 | 1.174 | 0.871 | 0.916 | 0.914 | **0.520** |
| 1600 | 1.111 | 1.124 | 1.478 | 0.972 | 1.114 | 1.112 | **0.563** |

Model 6, sign conflict (baseline n = 200, p = 500, SNR = 3):

| SNR | zt | zt_std | uni | uni_loo | lasso | ada_uni | ada_lasso |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.19 | 0.169 | 0.166 | 0.459 | **0.162** | 0.167 | 0.166 | 0.179 |
| 0.75 | 0.298 | 0.338 | 0.563 | **0.289** | 0.339 | 0.298 | 0.332 |
| 1.5 | 0.411 | 0.483 | 0.687 | **0.407** | 0.482 | 0.411 | 0.452 |
| **3** | 0.463 | 0.655 | 0.935 | 0.650 | 0.653 | **0.462** | 0.482 |
| 6 | 0.460 | 0.682 | 1.447 | 1.150 | 0.682 | 0.458 | **0.230** |
| 24 | 0.519 | 0.679 | 4.773 | 4.192 | 0.678 | 0.515 | **0.102** |

| n | zt | zt_std | uni | uni_loo | lasso | ada_uni | ada_lasso |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | 1.101 | 1.241 | 1.544 | **1.045** | 1.231 | 1.099 | 1.217 |
| 150 | 0.708 | 0.872 | 1.173 | 0.749 | 0.870 | **0.705** | 0.778 |
| **200** | 0.463 | 0.655 | 0.935 | 0.650 | 0.653 | **0.462** | 0.482 |
| 300 | 0.237 | 0.372 | 0.731 | 0.571 | 0.371 | 0.236 | **0.152** |
| 800 | 0.041 | 0.108 | 0.544 | 0.498 | 0.108 | 0.041 | **0.026** |

| p | zt | zt_std | uni | uni_loo | lasso | ada_uni | ada_lasso |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 50 | 0.167 | 0.204 | 0.593 | 0.581 | 0.204 | 0.165 | **0.134** |
| 250 | 0.358 | 0.486 | 0.755 | 0.622 | 0.486 | 0.358 | **0.299** |
| **500** | 0.463 | 0.655 | 0.935 | 0.650 | 0.653 | **0.462** | 0.482 |
| 1000 | 0.600 | 0.773 | 1.230 | 0.688 | 0.771 | **0.598** | 0.629 |
| 2000 | 0.685 | 0.862 | 1.449 | 0.751 | 0.861 | **0.684** | 0.735 |

**Findings.**

1. **suni2D matches adalasso_uni, and with `standardize = TRUE` it matches the lasso, at every
   SNR, n and p.**
   - The rpe gap between suni2D and adalasso_uni is at most 0.004 in model 6. In model 1 it is
     at most 0.06, at n = 50, where the SE is 0.17.
   - zeta_tau, lambda_alpha and sum_rate agree just as closely (`suni2D_rpe` page).
   - So CV keeps the sign penalty weak in every setting. Below, "suni2D" means all of these.
2. **Model 1 (no sign conflict): the SNR decides the ranking.**
   - At low SNR (up to about 13), uniLasso_loo is best, and suni2D is close behind (0.29 vs
     0.27 at SNR 0.8). The lasso is worse than suni2D there, by 0.04-0.11.
   - At high SNR, adalasso_lasso wins by a wide margin, and its rpe even falls as the SNR grows
     beyond 13. uniLasso_loo gets steadily worse: worst of all at SNR 51 and 102 (0.70, 1.16),
     and its rr stops falling.
   - suni2D beats the lasso up to SNR 51 (by 0.04 there). At SNR 102 the lasso is slightly
     better (0.62 vs 0.67).
3. **Model 1, n and p.**
   - Every rpe falls roughly like 1/n. adalasso_lasso is best at every n, 20-30% below
     suni2D.
   - The lasso falls behind suni2D as n grows. At n = 50-75 they are level (the lasso is
     ahead at n = 50, within 2 SE). At n = 100 the lasso is 7% worse, and at n = 400 40%
     worse (0.109 vs 0.077).
   - In p, adalasso_lasso degrades least (0.36 to 0.56 from p = 50 to 1600). suni2D and the lasso
     nearly triple (0.38 to 1.11). uniLasso without LOO degrades fastest (1.48) as its support
     grows from 19 to 49.
   - uniLasso_loo is almost flat in p. It is the worst method for p up to 200 but beats suni2D
     and the lasso from p = 800 on.
   - suni2D's edge over the lasso is largest at p = 100-400 and gone by p = 800.
4. **Model 6 (sign conflict).**
   - **uniLasso fails, and more data does not help.** Neither uniLasso fit ever estimates a
     negative coefficient (`neg` at most 0.035 in every setting). Their rpe grows with the SNR
     (4.2-4.8 at SNR 24) and levels off in n at about 0.5. This is a bias floor that neither
     the SNR nor n can remove.
   - **At low SNR (0.75 or less), uniLasso_loo, suni2D, the lasso and adalasso_lasso tie**
     (within 0.05). No method finds the negative coefficients there (`neg` at most 0.05).
     uniLasso without LOO is 2-3 times worse: at SNR 0.19 it selects 83 variables and is worse
     than the null predictor (rr 2.4).
   - **suni2D vs adalasso_lasso.** suni2D is best at moderate information: SNR 1.5-3, n
     150-200, and p of 500 or more. There it finds the negative coefficients first (`neg` at
     SNR 3: 0.77 vs 0.64 for the lasso and 0.52 for adalasso_lasso; at p = 1000: 0.50 vs 0.37
     and 0.27). Once the signal is strong (SNR 6 or more, or n 300 or more), adalasso_lasso is
     far ahead: 0.10 vs 0.52 at SNR 24, 0.026 vs 0.041 at n = 800. At SNR 6 or more, suni2D's
     rpe stays at 0.46-0.52, while adalasso_lasso keeps falling.
   - **The lasso** is worse than suni2D in every setting except the lowest SNR (0.19, a tie).
     It flattens at 0.68 in SNR, and at n = 800 it is 2.6 times worse than suni2D.
   - **In p,** the share of negative coefficients found falls for every method. suni2D keeps the
     most: 0.25 at p = 2000, vs 0.15 for the lasso and 0.10 for adalasso_lasso. uniLasso_loo is
     almost flat in p and comes close to suni2D at p = 2000 (0.75 vs 0.69).
5. **Model 1's baseline in `linear_tuned` depends on its one fixed design.**
   - Over random designs, every method's baseline rpe is higher than in `linear_tuned`.
     uniLasso_loo moves most: from second best (0.43) to worst (0.70).
   - A check on the first 60 replicates of `linear_tuned` model 1 refitted uniLasso_loo,
     uniLasso and the lasso. It reproduced `linear_tuned`'s rpe exactly. On that fixed design,
     uniLasso_loo's population rpe is 0.49, against 0.415 on its 30 test rows. uniLasso's is
     0.44 (0.44 on the 30 rows) and the lasso's 0.53 (0.54).
   - So the 30-row test set flatters uniLasso_loo by about 0.08. The rest of the gap comes from
     that particular design draw.
6. **Computing time.** Seconds per fit, including CV, with one hardware thread each (`seconds`
   page):
   - At the baselines, each suni2D fit takes 8-14 s in model 1 and 38-54 s in model 6. The
     lasso takes 0.3-0.5 s, so suni2D is about 30 and 100 times slower.
   - The suni2D fits get slower as the SNR falls: zeta_tau takes 30 s at SNR 0.8 and 7 s at
     SNR 102 in model 1.
   - Their time grows with p, but more slowly than p. From p = 50 to 1600, zeta_tau goes from
     3 s to 26 s.
   - The `_std`, lambda_alpha and sum_rate fits are slowest near n = p: model 1 at n = 200,
     model 6 at n = 600 (up to 480 s). zeta_tau with `standardize = FALSE` grows only slowly
     in n.
